# Copyright 2026 Contributors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Unit tests for gtex_cli subcommands and tissue normalization."""

import pathlib
import sys
_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / 'scripts', _root / 'skills' / 'gtex_databasee_visualize' / 'scripts', _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
import unittest
import gtex_cli


class TestGTExCLI(unittest.TestCase):

    def setUp(self):
        self.ontology = gtex_cli.load_tissue_ontology()

    def test_tissue_normalization(self):
        # Exact ID
        self.assertEqual(gtex_cli.normalize_tissue_id("Whole_Blood", self.ontology), "Whole_Blood")
        # Display Name
        self.assertEqual(gtex_cli.normalize_tissue_id("Whole Blood", self.ontology), "Whole_Blood")
        # Hyphenated Name
        self.assertEqual(gtex_cli.normalize_tissue_id("Esophagus - Muscularis", self.ontology), "Esophagus_Muscularis")
        # Lowercase alias
        self.assertEqual(gtex_cli.normalize_tissue_id("whole_blood", self.ontology), "Whole_Blood")
        # Invalid tissue name raises ValueError
        with self.assertRaises(ValueError):
            gtex_cli.normalize_tissue_id("Non_Existent_Organ", self.ontology)

    def test_resolve_gencode_id_mock(self):
        res = gtex_cli.resolve_gencode_id("TNF", mock=True)
        self.assertIn("data", res)
        records = res["data"]
        self.assertGreaterEqual(len(records), 1)
        self.assertEqual(records[0]["geneSymbol"], "TNF")
        self.assertEqual(records[0]["gencodeId"], "ENSG00000232810.2")

    def test_get_median_expression_mock(self):
        res = gtex_cli.get_median_expression("ENSG00000232810.2", mock=True)
        records = res.get("data", [])
        self.assertEqual(len(records), 54)

    def test_get_median_expression_tissue_filter(self):
        res = gtex_cli.get_median_expression("ENSG00000232810.2", tissues=["Whole Blood", "Spleen"], mock=True)
        records = res.get("data", [])
        self.assertEqual(len(records), 2)
        tissue_ids = {r["tissueSiteDetailId"] for r in records}
        self.assertEqual(tissue_ids, {"Whole_Blood", "Spleen"})

    def test_get_top_expressed_tissues_mock(self):
        res = gtex_cli.get_top_expressed_tissues("ENSG00000232810.2", n=3, mock=True)
        records = res.get("data", [])
        self.assertEqual(len(records), 3)
        self.assertGreaterEqual(records[0]["median"], records[1]["median"])
        self.assertGreaterEqual(records[1]["median"], records[2]["median"])

    def test_get_gene_eqtls_mock(self):
        res = gtex_cli.get_gene_eqtls("ENSG00000232810.2", mock=True)
        records = res.get("data", [])
        self.assertGreaterEqual(len(records), 15)
        self.assertIn("pValue", records[0])
        self.assertIn("nes", records[0])

    def test_get_eqtls_in_region_mock(self):
        res = gtex_cli.get_eqtls_in_region("chr17", 7010000, 7060000, "Esophagus - Muscularis", mock=True)
        records = res.get("data", [])
        self.assertGreater(len(records), 0)

    def test_region_span_limit_exceeded(self):
        with self.assertRaises(ValueError):
            gtex_cli.get_eqtls_in_region("chr1", 1000, 9500000, "Whole_Blood", mock=True)


if __name__ == "__main__":
    unittest.main()
