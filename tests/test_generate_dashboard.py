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

"""Unit tests for dashboard HTML payload construction and rendering."""

import pathlib
import sys
_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / 'scripts', _root / 'skills' / 'gtex_databasee_visualize' / 'scripts', _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
import json
import unittest
import generate_dashboard


class TestGenerateDashboard(unittest.TestCase):

    def test_dashboard_payload_and_html(self):
        gene_data = {
            "data": [
                {
                    "geneSymbol": "TNF",
                    "gencodeId": "ENSG00000232810.2",
                    "geneType": "protein_coding",
                    "chromosome": "chr6",
                    "start": 31575565,
                    "end": 31578336,
                    "strand": "+",
                    "description": "tumor necrosis factor"
                }
            ]
        }
        expr_data = {
            "data": [
                {"tissueSiteDetailId": "Whole_Blood", "median": 48.5},
                {"tissueSiteDetailId": "Spleen", "median": 42.1}
            ]
        }
        eqtl_data = {
            "data": [
                {"variantId": "chr6_31575200_C_T_b38", "snpId": "rs1800629", "tissueSiteDetailId": "Whole_Blood", "pValue": 1e-12, "nes": 0.84}
            ]
        }
        ontology = generate_dashboard.load_ontology()
        payload = generate_dashboard.assemble_dashboard_payload(
            gene_data, expr_data, eqtl_data=eqtl_data, ontology=ontology
        )

        self.assertEqual(payload["metadata"]["gene_symbol"], "TNF")
        self.assertEqual(payload["metrics"]["total_tissues"], 54)
        self.assertEqual(payload["metrics"]["total_eqtls"], 1)

        html = generate_dashboard.generate_dashboard_html(payload)
        self.assertIn('id="physics-viewport"', html)
        self.assertIn('id="gtex-dashboard-data"', html)
        self.assertIn("The GTEx Consortium", html)
        self.assertIn("post-mortem adult human donor tissues", html)
        self.assertIn("TNF", html)
        self.assertIn("rs1800629", html)

    def test_javascript_syntax_validity(self):
        """Verify that JavaScript inside the dashboard HTML has zero syntax errors."""
        import subprocess
        import re
        import shutil

        fixtures_dir = _root / "sample_data"
        with open(fixtures_dir / "tnf_gene.json") as f:
            gene_data = json.load(f)
        with open(fixtures_dir / "tnf_median_expression.json") as f:
            expr_data = json.load(f)
        with open(fixtures_dir / "tnf_eqtls.json") as f:
            eqtl_data = json.load(f)

        ontology = generate_dashboard.load_ontology()
        payload = generate_dashboard.assemble_dashboard_payload(
            gene_data, expr_data, eqtl_data=eqtl_data, ontology=ontology
        )
        html = generate_dashboard.generate_dashboard_html(payload)

        # Find scripts that are executable JS (excluding type="application/json" and external src scripts)
        script_pattern = r"<script(?![^>]*src=)([^>]*)>(.*?)</script>"
        matches = re.findall(script_pattern, html, re.DOTALL)
        self.assertGreaterEqual(len(matches), 1)

        node_bin = shutil.which("node")
        for attrs, script_content in matches:
            if 'type="application/json"' in attrs:
                # Validate it is valid JSON
                parsed = json.loads(script_content.strip())
                self.assertIn("metadata", parsed)
            else:
                # Validate it is valid JavaScript
                if node_bin:
                    cmd = [node_bin, "-e", f"new Function({json.dumps(script_content)})"]
                    res = subprocess.run(cmd, capture_output=True, text=True)
                    self.assertEqual(
                        res.returncode, 0,
                        f"JavaScript syntax error: {res.stderr}"
                    )


if __name__ == "__main__":
    unittest.main()

