# -*- coding: utf-8 -*-
""" CdotDataProvider answers like the VVTA provider. Expected values are VVTA's (vvta_2025_02) where the data
    is the same. No database or network: cdot data is a small JSON file, sequences come from a mock """
import os
import unittest

try:
    from cdot.hgvs.dataproviders import JSONDataProvider
except ImportError:
    raise unittest.SkipTest("cdot is not installed (pip install vvhgvs[cdot])")

from vvhgvs.dataproviders.cdot import CdotDataProvider
from vvhgvs.exceptions import HGVSDataNotAvailableError

CDOT_JSON = os.path.join(os.path.dirname(__file__), "data", "cdot_test.json.gz")

BRCA1 = "NM_007294.4"  # - strand
BRCA1_ENST = "ENST00000357654.9"
COL1A1 = "NM_000088.4"  # + strand
GAPPED = "NM_001375640.1"  # 1bp insertion in its last exon on GRCh37, none on GRCh38
CHR17_38 = "NC_000017.11"


class MockSeqFetcher(object):
    source = "mock"

    def __init__(self, lengths):
        self.lengths = lengths

    def fetch_seq(self, ac, start_i=None, end_i=None):
        if ac not in self.lengths:
            raise HGVSDataNotAvailableError("No sequence for " + ac)
        return "A" * self.lengths[ac]


class TestCdotDataProvider(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        seqfetcher = MockSeqFetcher({BRCA1: 7088})
        cls.hdp = CdotDataProvider(JSONDataProvider([CDOT_JSON]), seqfetcher=seqfetcher)

    def test_rows_index_and_key(self):
        """ VariantValidator reads rows by position and by column name, as for psycopg2 rows """
        row = self.hdp.get_tx_info(BRCA1, CHR17_38, "splign")
        self.assertEqual(list(row), ["BRCA1", 113, 5705, BRCA1, CHR17_38, "splign"])
        self.assertEqual((row[3], row["tx_ac"]), (BRCA1, BRCA1))
        self.assertEqual(dict(row)["cds_end_i"], 5705)

    def test_tx_identity_info(self):
        """ VVTA has the transcript sequence length (incl polyA), and no alt_ac/alt_aln_method """
        info = self.hdp.get_tx_identity_info(BRCA1)
        self.assertEqual(list(info), [BRCA1, None, None, 113, 5705, [7088], "BRCA1"])
        limits = self.hdp.get_tx_limits(BRCA1)
        self.assertEqual(dict(limits), {"ac": BRCA1, "cds_start_i": 113, "cds_end_i": 5705, "length": 7088,
                                        "hgnc": "BRCA1"})
        # No sequence - the length of the exons
        self.assertEqual(self.hdp.get_tx_limits(COL1A1)["length"], 5914)
        self.assertEqual(self.hdp.get_tx_seq_anno(BRCA1)[0], 7088)

    def test_tx_exons(self):
        exons = self.hdp.get_tx_exons(BRCA1, CHR17_38, "splign")
        self.assertEqual(len(exons), 23)
        self.assertEqual(list(exons[0]), [BRCA1, CHR17_38, "splign", -1, 22, 5580, 7088, 43044294, 43045802,
                                          "1508="])
        self.assertEqual([e["alt_start_i"] for e in exons], sorted(e["alt_start_i"] for e in exons))

    def test_ensembl_genebuild(self):
        """ VVTA's alignment method for Ensembl is 'genebuild' """
        self.assertEqual(self.hdp.get_tx_info(BRCA1_ENST, CHR17_38, "genebuild")["alt_aln_method"], "genebuild")
        self.assertEqual(self.hdp.get_tx_exons(BRCA1_ENST, CHR17_38, "genebuild")[0]["alt_aln_method"],
                         "genebuild")
        with self.assertRaises(HGVSDataNotAvailableError):
            self.hdp.get_tx_info(BRCA1_ENST, CHR17_38, "splign")
        with self.assertRaises(HGVSDataNotAvailableError):
            self.hdp.get_tx_exons(BRCA1, CHR17_38, "genebuild")
        options = {(o["alt_ac"], o["alt_aln_method"]) for o in self.hdp.get_tx_mapping_options(BRCA1_ENST)}
        self.assertIn((CHR17_38, "genebuild"), options)

    def test_agg_exon_aln(self):
        """ The whole alignment as one cigar, in genomic order (checked against VVTA) """
        agg = self.hdp.get_agg_exon_aln(BRCA1, CHR17_38, "splign")
        self.assertEqual((agg["alt_strand"], agg["mapped_start"], agg["mapped_end"]), (-1, 43044294, 43125364))
        self.assertTrue(agg["not_quite_cigar"].startswith("1508=1840N61=1417N74="))
        self.assertTrue(agg["not_quite_cigar"].endswith("1155N94="))
        self.assertEqual(agg["transcript_exon_start_end"][0][:3], [0, 94, 193])
        self.assertEqual(agg["mapped_exon_start_end"][0][0], 43125270)  # exon 1, on the - strand

        gapped = self.hdp.get_agg_exon_aln(GAPPED, "NC_000019.9", "splign")
        self.assertIn("1I", gapped["not_quite_cigar"])

    def test_mapping_options_gap_warn(self):
        options = self.hdp.get_tx_mapping_options(GAPPED, gap_warn=True)
        # As VVTA
        self.assertEqual({(o["alt_ac"], o["gapped"], o["alt_strand"]) for o in options},
                         {("NC_000019.9", True, 1), ("NC_000019.10", False, 1), ("NT_187693.1", True, 1),
                          ("NW_003571054.1", False, 1), ("NW_003571060.1", True, 1), ("NW_004166865.1", False, 1)})
        options = self.hdp.get_tx_mapping_options(BRCA1, gap_warn=True)
        self.assertFalse(any(o["gapped"] for o in options))

    def test_tx_for_region(self):
        """ VVTA returns transcripts with start < region end and region start <= end """
        start, end = 43044294, 43125364  # BRCA1
        for region_start, region_end, found in [(end, end + 1, True), (start - 1, start, False),
                                                (start, start + 1, True), (end + 1, end + 2, False)]:
            txs = {r["tx_ac"] for r in self.hdp.get_tx_for_region(CHR17_38, "splign", region_start, region_end)}
            self.assertEqual(BRCA1 in txs, found, (region_start, region_end))
        txs = {r["tx_ac"] for r in self.hdp.get_tx_for_region(CHR17_38, "genebuild", start, start + 1)}
        self.assertEqual(txs, {BRCA1_ENST})

    def test_predicted_models_not_listed(self):
        """ VVTA has no XM_/XR_ """
        txs = {r["tx_ac"] for r in self.hdp.get_tx_for_gene("BRCA1")}
        self.assertIn(BRCA1, txs)
        self.assertFalse(any(tx.startswith(("XM_", "XR_")) for tx in txs))
        hdp = CdotDataProvider(self.hdp.cdot_hdp, seqfetcher=self.hdp.seqfetcher, include_predicted=True)
        self.assertTrue(any(r["tx_ac"].startswith("XM_") for r in hdp.get_tx_for_gene("BRCA1")))

    def test_gene_info(self):
        gene = self.hdp.get_gene_info("BRCA1")
        self.assertEqual((gene[0], gene[1], gene[3]), ("HGNC:1100", "BRCA1", "BRCA1 DNA repair associated"))
        self.assertEqual(self.hdp.get_gene_info_by_id("HGNC:1100")["hgnc"], "BRCA1")

    def test_previous_symbols(self):
        """ VVTA's gene 'aliases' column has the previous HGNC symbols, which VariantValidator reports """
        self.assertEqual(self.hdp.get_gene_info("P3H1")["aliases"], "LEPRE1")
        [gene] = self.hdp.get_gene_info_by_alias("LEPRE1")
        self.assertEqual(gene[1], "P3H1")

    def test_current_symbol(self):
        """ Transcripts have the symbol from their release, VVTA has the current one """
        self.assertEqual(self.hdp.get_tx_identity_info("ENST00000563094.1")["hgnc"], "UTP4")

    def test_suppressed_not_listed(self):
        """ VVTA leaves transcripts NCBI suppressed out of gene and region queries, but can look them up """
        tx_ac = "NM_001287484.1"
        transcript = self.hdp.cdot_hdp.get_transcript(tx_ac)
        self.assertTrue(transcript["suppressed"])
        gene = transcript["gene_name"]
        self.assertNotIn(tx_ac, {r["tx_ac"] for r in self.hdp.get_tx_for_gene(gene)})
        self.assertEqual(self.hdp.get_tx_identity_info(tx_ac)["tx_ac"], tx_ac)
        hdp = CdotDataProvider(self.hdp.cdot_hdp, seqfetcher=self.hdp.seqfetcher, include_suppressed=True)
        self.assertIn(tx_ac, {r["tx_ac"] for r in hdp.get_tx_for_gene(gene)})

    def test_vvhgvs_exceptions(self):
        """ VariantValidator catches vvhgvs exceptions, not biocommons hgvs ones """
        with self.assertRaises(HGVSDataNotAvailableError):
            self.hdp.get_tx_identity_info("NM_999999.9")
        with self.assertRaises(HGVSDataNotAvailableError):
            self.hdp.get_tx_exons(BRCA1, "NC_000017.99", "splign")
        self.assertIsNone(self.hdp.get_agg_exon_aln(BRCA1, "NC_000017.99", "splign"))

    def test_versions(self):
        self.assertEqual(self.hdp.schema_version(), "0.9")
        self.assertTrue(self.hdp.data_version().startswith("cdot_0.2."))


if __name__ == "__main__":
    unittest.main()
