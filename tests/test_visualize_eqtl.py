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

import pathlib
import sys
_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / 'scripts', _root / 'skills' / 'gtex_databasee_visualize' / 'scripts', _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
import unittest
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


if __name__ == "__main__":
    unittest.main()
