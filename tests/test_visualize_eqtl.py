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

"""Unit tests for eQTL statistical transformations and lead variant identification."""

import json
import pathlib
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from xml.etree import ElementTree as ET

_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / "scripts", _root / "skills" / "gtex_databasee_visualize" / "scripts", _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

import visualize_eqtl


class TestVisualizeEQTL(unittest.TestCase):

    def test_variant_id_parsing(self):
        parsed = visualize_eqtl.parse_variant_id("chr6_31575200_C_T_b38")
        self.assertEqual(parsed["chromosome"], "chr6")
        self.assertEqual(parsed["position"], 31575200)
        self.assertEqual(parsed["ref"], "C")
        self.assertEqual(parsed["alt"], "T")
        self.assertEqual(parsed["build"], "b38")

    def test_neg_log10_calculation(self):
        self.assertAlmostEqual(visualize_eqtl.calculate_neg_log10(1e-5), 5.0, places=2)
        self.assertAlmostEqual(visualize_eqtl.calculate_neg_log10(1e-12), 12.0, places=2)
        self.assertEqual(visualize_eqtl.calculate_neg_log10(1.0), 0.0)
        self.assertEqual(visualize_eqtl.calculate_neg_log10(0.0), 300.0)

    def test_lead_variant_flagging(self):
        ontology = visualize_eqtl.load_ontology()
        records = [
            {
                "variantId": "chr6_31575200_C_T_b38",
                "snpId": "rs1",
                "tissueSiteDetailId": "Whole_Blood",
                "pValue": 1e-10,
                "nes": 0.5
            },
            {
                "variantId": "chr6_31575900_G_A_b38",
                "snpId": "rs2",
                "tissueSiteDetailId": "Whole_Blood",
                "pValue": 1e-15,  # More significant lead variant
                "nes": 0.8
            },
            {
                "variantId": "chr6_31575200_C_T_b38",
                "snpId": "rs1",
                "tissueSiteDetailId": "Spleen",
                "pValue": 1e-8,
                "nes": 0.4
            }
        ]
        res = visualize_eqtl.process_eqtl_data(records, ontology)
        self.assertEqual(res["total_records"], 3)
        self.assertEqual(res["lead_variant_count"], 2)

        whole_blood_leads = [r for r in res["records"] if r["tissue_id"] == "Whole_Blood" and r["is_lead"]]
        self.assertEqual(len(whole_blood_leads), 1)
        self.assertEqual(whole_blood_leads[0]["rs_id"], "rs2")

    def test_volcano_svg_rendering(self):
        ontology = visualize_eqtl.load_ontology()
        records = [
            {"variantId": "chr6_31575200_C_T_b38", "snpId": "rs1", "tissueSiteDetailId": "Whole_Blood", "pValue": 1e-12, "nes": 0.84}
        ]
        res = visualize_eqtl.process_eqtl_data(records, ontology)
        svg = visualize_eqtl.render_volcano_svg(res)
        self.assertIn("<svg", svg)
        self.assertIn("</svg>", svg)
        self.assertIn("p = 1e-5", svg)

    def test_edge_values_null_fields_and_nan_rejection(self):
        self.assertEqual(visualize_eqtl.calculate_neg_log10(1e-320), 300.0)
        for bad_p in (float("nan"), float("inf"), -0.1, True):
            with self.assertRaises(ValueError):
                visualize_eqtl.calculate_neg_log10(bad_p)

        self.assertEqual(visualize_eqtl.parse_variant_id(None)["position"], 0)

        ontology = visualize_eqtl.load_ontology()
        res = visualize_eqtl.process_eqtl_data(
            [{"variantId": None, "tissueSiteDetailId": None, "pValue": None, "nes": 0.0, "maf": None}],
            ontology,
        )
        self.assertEqual(res["records"][0]["effect_direction"], "neutral")
        self.assertEqual(res["records"][0]["p_value"], 1.0)

        with self.assertRaises(ValueError):
            visualize_eqtl.process_eqtl_data([{"variantId": "chr6_1_A_G_b38", "nes": float("nan")}], ontology)

    def test_volcano_svg_escapes_xml_special_chars(self):
        ontology = visualize_eqtl.load_ontology()
        res = visualize_eqtl.process_eqtl_data(
            [{
                "variantId": "chr6_31575200_C_T_b38",
                "snpId": 'rs1 & <script>alert("x")</script>',
                "tissueSiteDetailId": "Whole_Blood",
                "pValue": 1e-12,
                "nes": 0.5,
            }],
            ontology,
        )
        res["records"][0]["tissue_name"] = 'Blood < & "quoted"'
        svg = visualize_eqtl.render_volcano_svg(res)
        self.assertNotIn("<script>", svg)
        root_elem = ET.fromstring(svg)
        self.assertTrue(root_elem.tag.endswith("svg"))

    def test_load_ontology_fails_closed_when_missing(self):
        with mock.patch.object(pathlib.Path, "exists", return_value=False):
            with self.assertRaises(FileNotFoundError):
                visualize_eqtl.load_ontology()

    def test_cli_reads_utf8_bom_json(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bom_in = pathlib.Path(tmpdir) / "bom_eqtl.json"
            out_json = pathlib.Path(tmpdir) / "out.json"
            payload = {"data": [{"variantId": "chr6_31575200_C_T_b38", "snpId": "rs1800629", "tissueSiteDetailId": "Whole_Blood", "pValue": 1e-12, "nes": 0.8}]}
            bom_in.write_bytes(b"\xef\xbb\xbf" + json.dumps(payload).encode("utf-8"))
            proc = subprocess.run(
                [sys.executable, str(_root / "scripts" / "visualize_eqtl.py"), "-i", str(bom_in), "-o", str(out_json)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            out_data = json.loads(out_json.read_text(encoding="utf-8"))
            self.assertEqual(out_data["total_records"], 1)

    def test_negative_maf_bad_tss_padded_tissue_and_empty_output_flags(self):
        ontology = visualize_eqtl.load_ontology()
        with self.assertRaises(ValueError):
            visualize_eqtl.process_eqtl_data(
                [{"variantId": "chr6_1_C_T_b38", "tissueSiteDetailId": "Whole_Blood", "pValue": 1e-6, "nes": 0.2, "maf": -0.05}],
                ontology,
            )
        for bad_tss in (float("inf"), True, 12.5, "not-an-int"):
            with self.assertRaises(ValueError):
                visualize_eqtl.process_eqtl_data(
                    [{"variantId": "chr6_1_C_T_b38", "tissueSiteDetailId": "Whole_Blood", "pValue": 1e-6, "nes": 0.2, "tssDistance": bad_tss}],
                    ontology,
                )

        padded = visualize_eqtl.process_eqtl_data(
            [{"variantId": "chr6_1_C_T_b38", "tissueSiteDetailId": " Whole_Blood ", "pValue": 1e-6, "nes": 0.2}],
            ontology,
        )
        self.assertEqual(padded["records"][0]["tissue_id"], "Whole_Blood")
        self.assertEqual(padded["records"][0]["organ_system"], "Hemic / Immune")

        with tempfile.TemporaryDirectory() as tmpdir:
            in_file = pathlib.Path(tmpdir) / "eqtl.json"
            in_file.write_text(json.dumps({"data": []}), encoding="utf-8")
            for flag in ("--output_json", "--output_html"):
                proc = subprocess.run(
                    [sys.executable, str(_root / "scripts" / "visualize_eqtl.py"), "-i", str(in_file), flag, ""],
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                    check=False,
                )
                self.assertNotEqual(proc.returncode, 0, f"Expected failure for {flag}=''")


if __name__ == "__main__":
    unittest.main()
