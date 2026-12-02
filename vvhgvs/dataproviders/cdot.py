# -*- coding: utf-8 -*-
"""vvhgvs data provider backed by cdot (https://github.com/SACGF/cdot) transcript data, instead of VVTA

cdot serves transcript and alignment data from JSON files (no database), or from a cdot REST server
such as https://cdotlib.org. This wraps a cdot biocommons data provider (cdot.hgvs.dataproviders) and
answers vvhgvs queries the way the VVTA provider (uta.py) does: rows that can be indexed by position
or column name, the VVTA-only queries (get_tx_limits, get_agg_exon_aln, get_tx_seq_anno...), the
'genebuild' alignment method for Ensembl transcripts, and vvhgvs exceptions.

Sequences come from vvhgvs' SeqFetcher (HGVS_SEQREPO_DIR), as for VVTA.

    from vvhgvs.dataproviders.cdot import connect
    hdp = connect(["cdot-0.2.38.refseq.grch37_grch38.json.gz", "cdot-0.2.38.ensembl.grch37_grch38.json.gz"])
    hdp = connect(rest_url="https://cdotlib.org")
"""

from collections import OrderedDict
import functools
import re

import hgvs.exceptions
from bioutils.assemblies import make_ac_name_map
from bioutils.digests import seq_md5
from psycopg2.extras import DictRow

import vvhgvs.exceptions
from ..exceptions import HGVSDataNotAvailableError, HGVSError
from .interface import Interface
from .seqfetcher import SeqFetcher

# RefSeq predicted models, which VVTA doesn't have
PREDICTED_PREFIXES = ("XM_", "XR_")
# cdot calls every alignment 'splign', VVTA uses 'genebuild' for Ensembl
SPLIGN = "splign"
GENEBUILD = "genebuild"


def connect(json_files=None, rest_url=None, seqfetcher=None, include_predicted=False, include_suppressed=False,
            mode=None, cache=None):
    """ CdotDataProvider for cdot JSON files, or a cdot REST server.

        json_files: use the "all-builds" files, which have every genome build of a transcript (a later file
        replaces an earlier one's transcripts and genes). List Ensembl before RefSeq, so genes have RefSeq's
        records, which have HGNC IDs """
    if json_files:
        from cdot.hgvs.dataproviders import JSONDataProvider
        cdot_hdp = JSONDataProvider(json_files)
    else:
        from cdot.hgvs.dataproviders import RESTDataProvider
        cdot_hdp = RESTDataProvider(url=rest_url)
    return CdotDataProvider(cdot_hdp, seqfetcher=seqfetcher, include_predicted=include_predicted,
                            include_suppressed=include_suppressed, mode=mode, cache=cache)


def _aln_method(tx_ac):
    return GENEBUILD if tx_ac.startswith("ENST") else SPLIGN


class _Columns(object):
    """ The cursor parts psycopg2's DictRow needs, so rows behave exactly like VVTA ones """
    def __init__(self, columns):
        self.index = OrderedDict((c, i) for i, c in enumerate(columns))
        self.description = columns

    def row(self, values):
        r = DictRow(self)
        r[:] = values
        return r

    def from_dict(self, d, **kwargs):
        d = dict(d, **kwargs)
        return self.row([d.get(c) for c in self.description])


_GENE = _Columns(["hgnc_id", "hgnc", "maploc", "descr", "summary", "aliases", "added"])
_TX_EXON = _Columns(["tx_ac", "alt_ac", "alt_aln_method", "alt_strand", "ord", "tx_start_i", "tx_end_i",
                     "alt_start_i", "alt_end_i", "cigar"])
_AGG_EXON_ALN = _Columns(["alt_strand", "mapped_start", "not_quite_cigar", "mapped_end", "cds_start_i", "cds_end_i",
                          "transcript_exon_start_end", "mapped_exon_start_end"])
_TX_FOR_GENE = _Columns(["hgnc", "cds_start_i", "cds_end_i", "tx_ac", "alt_ac", "alt_aln_method"])
_TX_FOR_REGION = _Columns(["tx_ac", "alt_ac", "alt_strand", "alt_aln_method", "start_i", "end_i"])
_TX_LIMITS = _Columns(["ac", "cds_start_i", "cds_end_i", "length", "hgnc"])
_TX_IDENTITY_INFO = _Columns(["tx_ac", "alt_ac", "alt_aln_method", "cds_start_i", "cds_end_i", "lengths", "hgnc"])
_TX_MAPPING_OPTION = _Columns(["tx_ac", "alt_ac", "alt_aln_method"])
_TX_MAPPING_OPTION_GAP_WARN = _Columns(["tx_ac", "alt_ac", "alt_aln_method", "gapped", "alt_strand"])
_TX_SEQ_ANNO = _Columns(["len", "seq_id", "descr"])

_CIGAR_ELEMENT = re.compile(r"\d+[=DIMNX]")
# VVTA flags an alignment as gapped if it has indels, or an intron under 10bp (in Ensembl these are usually
# genomic deletions)
_GAPPED_CIGAR = re.compile(r"[DI]|(^|\D)\dN")


def _vv_exceptions(method):
    """ cdot raises biocommons hgvs exceptions, vvhgvs callers catch vvhgvs ones """
    @functools.wraps(method)
    def wrapper(*args, **kwargs):
        try:
            return method(*args, **kwargs)
        except hgvs.exceptions.HGVSError as e:
            vv_exception = getattr(vvhgvs.exceptions, type(e).__name__, HGVSError)
            raise vv_exception(str(e)) from e
    return wrapper


class CdotDataProvider(Interface):
    required_version = "0.9"  # The VVTA schema version these results match

    def __init__(self, cdot_hdp, seqfetcher=None, include_predicted=False, include_suppressed=False, mode=None,
                 cache=None):
        """ cdot_hdp: a cdot.hgvs.dataproviders data provider (eg JSONDataProvider or RESTDataProvider)
            include_predicted: list RefSeq predicted models (XM_, XR_) for a gene or region.
            include_suppressed: list transcripts NCBI has suppressed for a gene or region (VVTA doesn't).
            Both can still be looked up directly either way """
        self.cdot_hdp = cdot_hdp
        self.include_predicted = include_predicted
        self.include_suppressed = include_suppressed
        self._symbols_by_hgnc_id = None
        self.seqfetcher = seqfetcher or SeqFetcher()
        super(CdotDataProvider, self).__init__(mode=mode, cache=cache)

    def __str__(self):
        return "{}({})".format(type(self).__name__, type(self.cdot_hdp).__name__)

    def data_version(self):
        version = getattr(self.cdot_hdp, "cdot_data_version", None)
        if version is None and hasattr(self.cdot_hdp, "capabilities"):
            version = self.cdot_hdp.capabilities.get("data_version")
        if isinstance(version, tuple):
            version = ".".join(map(str, version))
        return "cdot_{}".format(version)

    def schema_version(self):
        return self.required_version

    def sequence_source(self):
        return self.seqfetcher.source

    def get_seq(self, ac, start_i=None, end_i=None):
        return self.seqfetcher.fetch_seq(ac, start_i, end_i)

    def get_assembly_map(self, assembly_name):
        return make_ac_name_map(assembly_name)

    def get_acs_for_protein_seq(self, seq):
        """ cdot has no protein sequences, so this is only the MD5 accession (which VVTA also appends) """
        return ["MD5_" + seq_md5(seq)]

    # Genes

    def _gene_row(self, gene_info, cdot_gene):
        """ VVTA's 'aliases' column holds the gene's previous HGNC symbols """
        hgnc_id = cdot_gene.get("hgnc")
        return _GENE.from_dict(gene_info, hgnc_id="HGNC:" + hgnc_id if hgnc_id else None,
                               aliases=",".join(cdot_gene.get("previous_symbols") or []))

    def _get_cdot_gene(self, gene):
        return self.cdot_hdp._get_gene(gene)

    @_vv_exceptions
    def get_gene_info(self, gene):
        gene_info = self.cdot_hdp.get_gene_info(gene)
        if gene_info is None:
            return None
        return self._gene_row(gene_info, self._get_cdot_gene(gene) or {})

    def _genes(self):
        """ All cdot gene records. Only local (JSON) providers have these """
        return getattr(self.cdot_hdp, "genes", {})

    @_vv_exceptions
    def get_gene_info_by_id(self, gene_id):
        hgnc_id = gene_id.replace("HGNC:", "")
        for symbol, gene in self._genes().items():
            if gene.get("hgnc") == hgnc_id:
                return self.get_gene_info(symbol)
        return None

    @_vv_exceptions
    def get_gene_info_by_alias(self, gene_alias):
        rows = []
        for symbol, gene in self._genes().items():
            if gene_alias in (gene.get("previous_symbols") or []):
                rows.append(self.get_gene_info(symbol))
        return rows

    def _symbol(self, tx_ac, symbol):
        """ The current HGNC symbol of a transcript's gene. Transcripts keep the symbol from the release they
            came from, while gene records have the current one """
        if self._symbols_by_hgnc_id is None:
            self._symbols_by_hgnc_id = {g["hgnc"]: g.get("gene_symbol") for g in self._genes().values()
                                        if g.get("hgnc")}
        hgnc_id = (self._get_cdot_transcript(tx_ac) or {}).get("hgnc")
        return self._symbols_by_hgnc_id.get(hgnc_id) or symbol

    def _get_cdot_transcript(self, tx_ac):
        if hasattr(self.cdot_hdp, "get_transcript"):
            return self.cdot_hdp.get_transcript(tx_ac)
        return None

    # Transcripts

    def _cdot_aln_method(self, tx_ac, alt_aln_method):
        """ cdot's alt_aln_method for a VVTA one, or None if this transcript has no alignments by that method """
        if alt_aln_method == _aln_method(tx_ac):
            return SPLIGN
        return None

    @_vv_exceptions
    def get_tx_exons(self, tx_ac, alt_ac, alt_aln_method):
        rows = []
        if self._cdot_aln_method(tx_ac, alt_aln_method):
            for exon in self.cdot_hdp.get_tx_exons(tx_ac, alt_ac, SPLIGN) or []:
                rows.append(_TX_EXON.from_dict(exon, alt_aln_method=alt_aln_method))
        if not rows:
            raise HGVSDataNotAvailableError(
                "No tx_exons for (tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})".format(
                    tx_ac=tx_ac, alt_ac=alt_ac, alt_aln_method=alt_aln_method))
        rows.sort(key=lambda r: r["alt_start_i"])
        ex0 = 0 if (rows[0]["alt_strand"] == 1) else -1
        if rows[ex0]["tx_start_i"] != 0:
            raise HGVSDataNotAvailableError("Alignment is incomplete; cannot use transcript for mapping"
                                            "(tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})".format(
                                                tx_ac=tx_ac, alt_ac=alt_ac, alt_aln_method=alt_aln_method))
        return rows

    @_vv_exceptions
    def get_agg_exon_aln(self, tx_ac, alt_ac, alt_aln_method):
        """ The whole alignment in one row, None unless the transcript exons start at 0 and are adjacent.
            not_quite_cigar is the exon cigars joined by '<intron length>N', in genomic order """
        try:
            exons = self.get_tx_exons(tx_ac, alt_ac, alt_aln_method)
        except HGVSDataNotAvailableError:
            return None
        strand = exons[0]["alt_strand"]
        by_ord = sorted(exons, key=lambda e: e["ord"])
        tx_starts = [e["tx_start_i"] for e in by_ord]
        tx_ends = [e["tx_end_i"] for e in by_ord]
        if tx_starts[0] != 0 or tx_starts[1:] != tx_ends[:-1]:
            return None

        cigar = []
        for i, exon in enumerate(exons):  # genomic order
            if i:
                cigar.append("{}N".format(exon["alt_start_i"] - exons[i - 1]["alt_end_i"]))
            elements = _CIGAR_ELEMENT.findall(exon["cigar"])
            if strand == -1:
                elements.reverse()
            cigar.extend(elements)

        tx_info = self.get_tx_limits(tx_ac)
        return _AGG_EXON_ALN.row([
            strand,
            exons[0]["alt_start_i"],
            "".join(cigar),
            exons[-1]["alt_end_i"],
            tx_info["cds_start_i"],
            tx_info["cds_end_i"],
            [tx_starts, tx_ends],
            [[e["alt_start_i"] for e in by_ord], [e["alt_end_i"] for e in by_ord]],
        ])

    def _transcript_rows(self, columns, cdot_rows, listing=False):
        """ listing: rows for a gene or region, which leave out predicted and suppressed transcripts """
        rows = []
        for r in cdot_rows or []:
            tx_ac = r["tx_ac"]
            if listing:
                if not self.include_predicted and tx_ac.startswith(PREDICTED_PREFIXES):
                    continue
                if not self.include_suppressed and (self._get_cdot_transcript(tx_ac) or {}).get("suppressed"):
                    continue
            row = columns.from_dict(r, alt_aln_method=_aln_method(tx_ac))
            if "hgnc" in columns.index:
                row["hgnc"] = self._symbol(tx_ac, row["hgnc"])
            rows.append(row)
        return rows

    @_vv_exceptions
    def get_tx_for_gene(self, gene):
        return self._transcript_rows(_TX_FOR_GENE, self.cdot_hdp.get_tx_for_gene(gene), listing=True)

    @_vv_exceptions
    def get_tx_for_gene_id(self, gene_id):
        hgnc_id = gene_id.replace("HGNC:", "")
        for symbol, gene in self._genes().items():
            if gene.get("hgnc") == hgnc_id:
                return self.get_tx_for_gene(symbol)
        return []

    @_vv_exceptions
    def get_tx_for_region(self, alt_ac, alt_aln_method, start_i, end_i):
        """ Transcripts with tx_start < end_i and start_i <= tx_end, as VVTA returns """
        if alt_aln_method not in (SPLIGN, GENEBUILD):
            return []
        if start_i > end_i:
            start_i, end_i = end_i, start_i
        # cdot returns tx_start <= end_i and tx_end > start_i
        cdot_rows = self.cdot_hdp.get_tx_for_region(alt_ac, SPLIGN, start_i - 1, end_i - 1)
        rows = self._transcript_rows(_TX_FOR_REGION, cdot_rows, listing=True)
        return [r for r in rows if r["alt_aln_method"] == alt_aln_method]

    def _get_cdot_tx_identity_info(self, tx_ac):
        tx_info = self.cdot_hdp.get_tx_identity_info(tx_ac)
        if tx_info is None:
            raise HGVSDataNotAvailableError("No transcript definition for (tx_ac={tx_ac})".format(tx_ac=tx_ac))
        return tx_info

    def _get_tx_length(self, tx_ac, tx_info):
        """ The transcript sequence length, as VVTA uses. The exons can be shorter (eg no polyA tail), so they
            are only used when the sequence isn't available """
        try:
            return len(self.get_seq(tx_ac))
        except Exception:
            return sum(tx_info["lengths"])

    @_vv_exceptions
    def get_tx_identity_info(self, tx_ac):
        tx_info = self._get_cdot_tx_identity_info(tx_ac)
        return _TX_IDENTITY_INFO.from_dict(tx_info, alt_ac=None, alt_aln_method=None,
                                           lengths=[self._get_tx_length(tx_ac, tx_info)],
                                           hgnc=self._symbol(tx_ac, tx_info["hgnc"]))

    @_vv_exceptions
    def get_tx_limits(self, tx_ac):
        tx_info = self._get_cdot_tx_identity_info(tx_ac)
        return _TX_LIMITS.from_dict(tx_info, ac=tx_ac, length=self._get_tx_length(tx_ac, tx_info),
                                    hgnc=self._symbol(tx_ac, tx_info["hgnc"]))

    @_vv_exceptions
    def get_tx_info(self, tx_ac, alt_ac, alt_aln_method):
        tx_info = None
        if self._cdot_aln_method(tx_ac, alt_aln_method):
            tx_info = self.cdot_hdp.get_tx_info(tx_ac, alt_ac, SPLIGN)
        if tx_info is None:
            raise HGVSDataNotAvailableError(
                "No tx_info for (tx_ac={tx_ac},alt_ac={alt_ac},alt_aln_method={alt_aln_method})".format(
                    tx_ac=tx_ac, alt_ac=alt_ac, alt_aln_method=alt_aln_method))
        return _TX_FOR_GENE.from_dict(tx_info, alt_aln_method=alt_aln_method, hgnc=self._symbol(tx_ac, tx_info["hgnc"]))

    @_vv_exceptions
    def get_tx_mapping_options(self, tx_ac, gap_warn=False):
        rows = self._transcript_rows(_TX_MAPPING_OPTION, self.cdot_hdp.get_tx_mapping_options(tx_ac))
        if not gap_warn:
            return rows
        gap_warn_rows = []
        for r in rows:
            if agg := self.get_agg_exon_aln(tx_ac, r["alt_ac"], r["alt_aln_method"]):
                gapped = bool(_GAPPED_CIGAR.search(agg["not_quite_cigar"]))
                gap_warn_rows.append(_TX_MAPPING_OPTION_GAP_WARN.row(list(r) + [gapped, agg["alt_strand"]]))
        return gap_warn_rows

    def get_similar_transcripts(self, tx_ac):
        """ VVTA's tx_similarity_v, not in cdot (and not used by vvhgvs or VariantValidator) """
        return []

    @_vv_exceptions
    def get_pro_ac_for_tx_ac(self, tx_ac):
        return self.cdot_hdp.get_pro_ac_for_tx_ac(tx_ac)

    @_vv_exceptions
    def get_tx_seq_anno(self, tx_ac):
        """ (length, seq_id, descr). cdot doesn't have the sequence digest, only the length """
        tx_info = self.cdot_hdp.get_tx_identity_info(tx_ac)
        if tx_info is None:
            return None
        transcript = self.cdot_hdp.get_transcript(tx_ac) if hasattr(self.cdot_hdp, "get_transcript") else None
        descr = (transcript or {}).get("description")
        return _TX_SEQ_ANNO.row([self._get_tx_length(tx_ac, tx_info), None, descr])
