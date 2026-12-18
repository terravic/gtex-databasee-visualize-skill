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

"""Unit tests for expression transformations, Tau calculations, and organ clustering."""

import json
import pathlib
import subprocess
import sys
import tempfile
import unittest
from xml.etree import ElementTree as ET

_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / "scripts", _root / "skills" / "gtex_databasee_visualize" / "scripts", _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

import visualize_expression


class TestVisualizeExpression(unittest.TestCase):

    def test_tau_calculation_uniform(self):
        # When all tissues have identical expression, Tau is 0.0 (ubiquitous)
        vals = [10.0] * 54
        tau = visualize_expression.calculate_tau(vals)
        self.assertEqual(tau, 0.0)
        self.assertEqual(visualize_expression.classify_tau(tau), "Ubiquitous / Broadly Expressed")

    def test_tau_calculation_strictly_specific(self):
        # When exactly 1 tissue has expression and 53 tissues have 0.0, Tau is 1.0
        vals = [100.0] + [0.0] * 53
        tau = visualize_expression.calculate_tau(vals)
        self.assertEqual(tau, 1.0)
        self.assertEqual(visualize_expression.classify_tau(tau), "Highly Tissue-Specific")

    def test_tau_calculation_zero_expression(self):
        vals = [0.0] * 54
        tau = visualize_expression.calculate_tau(vals)
        self.assertEqual(tau, 0.0)

    def test_dynamic_ratio(self):
        vals = [10.0, 20.0, 30.0, 40.0, 50.0]
        # median of nonzero is 30.0; max is 50.0; ratio = 50 / 30 = 1.67
        ratio = visualize_expression.calculate_dynamic_ratio(vals)
        self.assertEqual(ratio, 1.67)

    def test_process_expression_data_organ_systems(self):
        ontology = visualize_expression.load_ontology()
        mock_records = [
            {"tissueSiteDetailId": "Whole_Blood", "median": 50.0},
            {"tissueSiteDetailId": "Spleen", "median": 40.0},
            {"tissueSiteDetailId": "Lung", "median": 20.0}
        ]
        result = visualize_expression.process_expression_data(
            mock_records, ontology, gene_symbol="TEST", gencode_id="ENSG00000000001.1"
        )
        self.assertEqual(result["gene_symbol"], "TEST")
        self.assertEqual(len(result["expression"]), 54)
        self.assertEqual(len(result["organ_systems"]), 9)

        # Check top tissue
        self.assertEqual(result["expression"][0]["tissue_id"], "Whole_Blood")
        self.assertEqual(result["expression"][0]["rank"], 1)

    def test_render_svg_chart(self):
        ontology = visualize_expression.load_ontology()
        data = visualize_expression.process_expression_data([], ontology, gene_symbol="TNF")
        svg = visualize_expression.render_svg_chart(data)
        self.assertIn("<svg", svg)
        self.assertIn("</svg>", svg)
        self.assertIn("TNF", svg)

    def test_requested_tissues_subset_avoids_zero_fill_distortion(self):
        ontology = visualize_expression.load_ontology()
        subset_records = [
            {"tissueSiteDetailId": "Whole_Blood", "median": 48.5},
            {"tissueSiteDetailId": "Spleen", "median": 42.1},
        ]
        result = visualize_expression.process_expression_data(
            subset_records,
            ontology,
            gene_symbol="TNF",
            gencode_id="ENSG00000232810.2",
            requested_tissues=["Whole_Blood", "Spleen"],
        )
        self.assertEqual(result["metrics"]["total_tissues"], 2)
        self.assertEqual(result["metrics"]["active_tissue_count"], 2)
        self.assertEqual(len(result["organ_systems"]), 1)
        self.assertLess(result["metrics"]["tau_index"], 0.2)

    def test_invalid_metrics_and_shapes_fail_closed(self):
        ontology = visualize_expression.load_ontology()
        for bad_median in (float("nan"), float("inf"), -2.0, True):
            with self.assertRaises(ValueError):
                visualize_expression.process_expression_data(
                    [{"tissueSiteDetailId": "Whole_Blood", "median": bad_median}],
                    ontology,
                )
        with self.assertRaises(ValueError):
            visualize_expression.process_expression_data("not-a-list", ontology)  # type: ignore[arg-type]

        # None median defaults cleanly to 0.0
        res = visualize_expression.process_expression_data(
            [{"tissueSiteDetailId": "Whole_Blood", "median": None}],
            ontology,
            requested_tissues=["Whole_Blood"],
        )
        self.assertEqual(res["expression"][0]["median_tpm"], 0.0)

    def test_render_svg_escapes_xml_special_chars(self):
        data = {
            "gene_symbol": 'TNF & <script>alert("x")</script>',
            "expression": [
                {"tissue_name": 'Blood & <img src="x">', "median_tpm": 42.0, "color": '#0D9488" onclick="x'}
            ],
        }
        svg = visualize_expression.render_svg_chart(data)
        self.assertNotIn("<script>", svg)
        root_elem = ET.fromstring(svg)
        self.assertTrue(root_elem.tag.endswith("svg"))

    def test_cli_reads_utf8_bom_json(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bom_in = pathlib.Path(tmpdir) / "bom_expr.json"
            out_json = pathlib.Path(tmpdir) / "out.json"
            payload = {"data": [{"tissueSiteDetailId": "Whole_Blood", "median": 12.5}], "requested_tissues": ["Whole_Blood"]}
            bom_in.write_bytes(b"\xef\xbb\xbf" + json.dumps(payload).encode("utf-8"))
            proc = subprocess.run(
                [sys.executable, str(_root / "scripts" / "visualize_expression.py"), "-i", str(bom_in), "-o", str(out_json)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out_data = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(out_data["metrics"]["total_tissues"], 1)

    def test_malformed_requested_tissues_and_empty_output_flags_fail_closed(self):
        ontology = visualize_expression.load_ontology()
        for bad_req in ("Whole_Blood", 123, [None], [""], ["   "], [42]):
            with self.assertRaises(ValueError):
                visualize_expression.process_expression_data(
                    [{"tissueSiteDetailId": "Whole_Blood", "median": 10.0}],
                    ontology,
                    requested_tissues=bad_req,  # type: ignore[arg-type]
                )

        with tempfile.TemporaryDirectory() as tmpdir:
            in_file = pathlib.Path(tmpdir) / "expr.json"
            in_file.write_text(
                json.dumps({"data": [{"tissueSiteDetailId": "Whole_Blood", "median": 5.0}]}),
                encoding="utf-8",
            )
            for flag in ("--output_json", "--output_html"):
                proc = subprocess.run(
                    [sys.executable, str(_root / "scripts" / "visualize_expression.py"), "-i", str(in_file), flag, ""],
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                    check=False,
                )
                self.assertNotEqual(proc.returncode, 0, f"Expected failure for {flag}=''")


if __name__ == "__main__":
    unittest.main()
