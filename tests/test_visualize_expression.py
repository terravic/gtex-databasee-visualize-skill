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

import pathlib
import sys
_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / 'scripts', _root / 'skills' / 'gtex_databasee_visualize' / 'scripts', _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
import unittest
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


if __name__ == "__main__":
    unittest.main()
