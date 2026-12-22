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

import json
import os
import pathlib
import subprocess
import sys
import unittest
from unittest import mock
import urllib.error

_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / "scripts", _root / "skills" / "gtex_databasee_visualize" / "scripts", _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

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
        # Empty / whitespace tissue tokens fail closed
        for bad in ("", "   ", "\t"):
            with self.assertRaises(ValueError):
                gtex_cli.normalize_tissue_id(bad, self.ontology)
        # Lowercase hyphenated canonical IDs resolve cleanly
        self.assertEqual(
            gtex_cli.normalize_tissue_id("brain_spinal_cord_cervical_c-1", self.ontology),
            "Brain_Spinal_cord_cervical_c-1",
        )
        self.assertEqual(
            gtex_cli.normalize_tissue_id("cells_ebv-transformed_lymphocytes", self.ontology),
            "Cells_EBV-transformed_lymphocytes",
        )
        # Ambiguous prefixes/substrings fail closed
        for ambig in ("a", "heart"):
            with self.assertRaises(ValueError):
                gtex_cli.normalize_tissue_id(ambig, self.ontology)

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
        with self.assertRaises(gtex_cli.RegionValidationError):
            gtex_cli.get_eqtls_in_region("chr1", 1000, 9500000, "Whole_Blood", mock=True)

    def test_region_validation_and_exit_code_2(self):
        with self.assertRaises(gtex_cli.RegionValidationError):
            gtex_cli.get_eqtls_in_region("chr17", 7100000, 7000000, "Esophagus_Muscularis", mock=True)
        with self.assertRaises(gtex_cli.RegionValidationError):
            gtex_cli.get_eqtls_in_region("chr17", -10, 7000000, "Esophagus_Muscularis", mock=True)
        with self.assertRaises(gtex_cli.RegionValidationError):
            gtex_cli.get_eqtls_in_region("chr17;bad", 100, 200, "Esophagus_Muscularis", mock=True)

        self.assertEqual(gtex_cli.normalize_chromosome("CHR17"), "chr17")
        self.assertEqual(gtex_cli.normalize_chromosome("x"), "chrX")

        # Mock region query filters strictly by tissue and chromosome
        wrong_tissue = gtex_cli.get_eqtls_in_region("chr17", 7010000, 7060000, "Whole_Blood", mock=True)
        self.assertEqual(wrong_tissue["data"], [])
        wrong_chrom = gtex_cli.get_eqtls_in_region("chr1", 7010000, 7060000, "Esophagus_Muscularis", mock=True)
        self.assertEqual(wrong_chrom["data"], [])

        proc = subprocess.run(
            [
                sys.executable,
                str(_root / "scripts" / "gtex_cli.py"),
                "get-eqtls-in-region",
                "chr1",
                "1000",
                "9500000",
                "Whole_Blood",
                "--mock",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 2, proc.stderr)

    def test_trailing_comma_and_empty_tissues_rejected_by_cli(self):
        for flag_val in ("Whole Blood,", ""):
            proc = subprocess.run(
                [
                    sys.executable,
                    str(_root / "scripts" / "gtex_cli.py"),
                    "get-median-expression",
                    "ENSG00000232810.2",
                    "--tissues",
                    flag_val,
                    "--mock",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertNotEqual(proc.returncode, 0, f"Expected failure for --tissues={flag_val!r}")

    def test_negative_and_zero_top_n_rejected(self):
        for bad_n in (-1, 0, True):
            with self.assertRaises(ValueError):
                gtex_cli.get_top_expressed_tissues("ENSG00000232810.2", n=bad_n, mock=True)

    def test_deterministic_synthetic_mock_gencode_id(self):
        ids = []
        for seed in ("1", "2"):
            env = {**os.environ, "PYTHONHASHSEED": seed}
            proc = subprocess.run(
                [
                    sys.executable,
                    str(_root / "scripts" / "gtex_cli.py"),
                    "resolve-gencode-id",
                    "NOVEL_SYNTH_GENE",
                    "--mock",
                ],
                capture_output=True,
                text=True,
                env=env,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            ids.append(json.loads(proc.stdout)["data"][0]["gencodeId"])
        self.assertEqual(ids[0], ids[1])

    def test_client_validation_pagination_shapes_and_mock_hint(self):
        for bad_qps in (0, -1.0, float("nan"), float("inf"), True):
            with self.assertRaises(ValueError):
                gtex_cli.GTExClient(qps=bad_qps)

        client = gtex_cli.GTExClient(qps=100.0)

        class _FakeResp:
            def __init__(self, payload_bytes: bytes):
                self._bytes = payload_bytes

            def read(self):
                return self._bytes

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        # paging_info: null should not raise AttributeError
        with mock.patch("urllib.request.urlopen", return_value=_FakeResp(b'{"data": [{"id": 1}], "paging_info": null}')):
            res = client.get("reference/gene", {"geneId": "TNF"})
            self.assertEqual(res, {"data": [{"id": 1}]})

        # Non-object payload raises clean ValueError
        with mock.patch("urllib.request.urlopen", return_value=_FakeResp(b'[1, 2, 3]')):
            with self.assertRaises(ValueError):
                client.get("reference/gene", {"geneId": "TNF"})

        # Network error logs --mock suggestion
        with mock.patch("urllib.request.urlopen", side_effect=urllib.error.URLError("offline")):
            with self.assertLogs("gtex_cli", level="ERROR") as cm:
                with self.assertRaises(urllib.error.URLError):
                    client.get("reference/gene", {"geneId": "TNF"})
            self.assertTrue(any("--mock" in msg for msg in cm.output))

    def test_write_output_rejects_nan(self):
        with self.assertRaises(ValueError):
            gtex_cli.write_output({"bad": float("nan")}, None)

    def test_gencode_id_region_numeric_and_empty_output_boundaries(self):
        # Empty/whitespace/non-str gencode_id fails closed across all gene endpoints
        for bad_id in ("", "   ", None, 123):
            with self.assertRaises(ValueError):
                gtex_cli.get_median_expression(bad_id, mock=True)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                gtex_cli.get_top_expressed_tissues(bad_id, mock=True)  # type: ignore[arg-type]
            with self.assertRaises(ValueError):
                gtex_cli.get_gene_eqtls(bad_id, mock=True)  # type: ignore[arg-type]

        # Non-integer coordinates raise RegionValidationError (not TypeError)
        for bad_start, bad_end in ((1.5, 100), (None, 100), ("10", 100), (True, 100)):
            with self.assertRaises(gtex_cli.RegionValidationError):
                gtex_cli.validate_genomic_region("chr17", bad_start, bad_end)  # type: ignore[arg-type]

        # Non-numeric containers raise clean ValueError
        with self.assertRaises(ValueError):
            gtex_cli.parse_finite_float([], "median")
        for bad_int in (True, float("inf"), float("nan"), 1.5, "abc", []):
            with self.assertRaises(ValueError):
                gtex_cli.parse_int(bad_int, "count")

        # Explicit empty output path fails closed rather than printing to stdout
        for bad_out in ("", "   "):
            with self.assertRaises(ValueError):
                gtex_cli.write_output({"ok": True}, bad_out)

    def test_pagination_cap_warning_and_inconsistent_dict_page_rejected(self):
        client = gtex_cli.GTExClient(qps=100.0)

        class _FakeResp:
            def __init__(self, payload_bytes: bytes):
                self._bytes = payload_bytes

            def read(self):
                return self._bytes

            def __enter__(self):
                return self

            def __exit__(self, *args):
                return False

        # Non-finite numberOfPages raises ValueError
        with self.assertRaises(ValueError):
            gtex_cli._parse_num_pages({"numberOfPages": float("inf")})

        # Excessive numberOfPages logs a truncation warning and caps cleanly
        with self.assertLogs("gtex_cli", level="WARNING") as cm:
            capped = gtex_cli._parse_num_pages({"numberOfPages": gtex_cli.MAX_PAGINATION_PAGES + 50})
        self.assertEqual(capped, gtex_cli.MAX_PAGINATION_PAGES)
        self.assertTrue(any("capping pagination" in msg for msg in cm.output))

        # Page 1 returning dict after page 0 list raises ValueError instead of discarding page 0
        pages = iter([
            _FakeResp(b'{"data": [{"id": 1}], "paging_info": {"numberOfPages": 2}}'),
            _FakeResp(b'{"data": {"unexpected": true}}'),
        ])
        with mock.patch("urllib.request.urlopen", side_effect=lambda *a, **kw: next(pages)):
            with self.assertRaises(ValueError):
                client.get("reference/gene", {"geneId": "TNF"})

    def test_cli_arg_parser_dispatches_all_five_subcommands_in_mock_mode(self):
        parser = gtex_cli._build_arg_parser()

        # 1. resolve-gencode-id
        args = parser.parse_args(["resolve-gencode-id", "TNF", "--mock"])
        res = args.handler(args)
        self.assertGreaterEqual(len(res.get("data", [])), 1)
        self.assertEqual(res["data"][0]["geneSymbol"], "TNF")
        self.assertEqual(res["data"][0]["gencodeId"], "ENSG00000232810.2")

        # 2. get-median-expression with --tissues
        args = parser.parse_args(
            ["get-median-expression", "ENSG00000232810.2", "--tissues", "Whole Blood,Spleen", "--mock"]
        )
        res = args.handler(args)
        records = res.get("data", [])
        self.assertEqual(len(records), 2)
        self.assertEqual({r["tissueSiteDetailId"] for r in records}, {"Whole_Blood", "Spleen"})
        self.assertEqual(res.get("requested_tissues"), ["Whole_Blood", "Spleen"])

        # 3. get-top-expressed-tissues with --n
        args = parser.parse_args(
            ["get-top-expressed-tissues", "ENSG00000232810.2", "--n", "3", "--mock"]
        )
        res = args.handler(args)
        records = res.get("data", [])
        self.assertEqual(len(records), 3)
        self.assertGreaterEqual(records[0]["median"], records[1]["median"])
        self.assertGreaterEqual(records[1]["median"], records[2]["median"])

        # 4. get-gene-eqtls with --tissues
        args = parser.parse_args(
            ["get-gene-eqtls", "ENSG00000232810.2", "--tissues", "Whole Blood,Spleen", "--mock"]
        )
        res = args.handler(args)
        records = res.get("data", [])
        self.assertGreater(len(records), 0)
        self.assertTrue(all(r["tissueSiteDetailId"] in {"Whole_Blood", "Spleen"} for r in records))
        self.assertIn("pValue", records[0])
        self.assertIn("nes", records[0])

        # 5. get-eqtls-in-region with valid coordinates and tissue alias
        args = parser.parse_args(
            ["get-eqtls-in-region", "chr17", "7010000", "7060000", "Esophagus - Muscularis", "--mock"]
        )
        res = args.handler(args)
        records = res.get("data", [])
        self.assertGreater(len(records), 0)
        self.assertTrue(all(r["tissueSiteDetailId"] == "Esophagus_Muscularis" for r in records))


if __name__ == "__main__":
    unittest.main()
