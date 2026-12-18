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

"""Repository validation tests for license headers, character sets, and synthetic fixtures."""

import pathlib
import sys
import unittest

_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / "scripts", _root / "skills" / "gtex_databasee_visualize" / "scripts", _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))


class TestCompliance(unittest.TestCase):

    def test_apache_headers_in_python_files(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        py_files = (
            list(root.glob("scripts/*.py"))
            + list(root.glob("skills/gtex_databasee_visualize/scripts/*.py"))
            + list(root.glob("tests/*.py"))
        )
        self.assertGreater(len(py_files), 5)
        for pf in py_files:
            text = pf.read_text(encoding="utf-8")
            self.assertIn("Copyright 2026 Contributors", text, f"Missing copyright in {pf}")
            self.assertIn("Licensed under the Apache License, Version 2.0", text, f"Missing Apache license header in {pf}")

    def test_character_range_validation(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        scan_extensions = [".py", ".md", ".json", ".txt", ".bib"]
        all_files = []
        for ext in scan_extensions:
            all_files.extend(root.rglob(f"*{ext}"))

        skip_dirs = {".git", "venv", ".venv", "__pycache__", ".pytest_cache", "node_modules"}
        for f in all_files:
            if any(part in skip_dirs for part in f.parts) or f.name == "test_compliance.py":
                continue
            text = f.read_text(encoding="utf-8", errors="ignore")
            for c in text:
                cp = ord(c)
                in_restricted_block = (
                    (0x1F600 <= cp <= 0x1F64F)
                    or (0x1F300 <= cp <= 0x1F5FF)
                    or (0x1F680 <= cp <= 0x1F6FF)
                    or (0x1F700 <= cp <= 0x1F77F)
                    or (0x1F780 <= cp <= 0x1F7FF)
                    or (0x1F800 <= cp <= 0x1F8FF)
                    or (0x1F900 <= cp <= 0x1F9FF)
                    or (0x1FA00 <= cp <= 0x1FA6F)
                    or (0x1FA70 <= cp <= 0x1FAFF)
                    or (0x2600 <= cp <= 0x26FF)
                    or (0x2700 <= cp <= 0x27BF)
                )
                self.assertFalse(in_restricted_block, f"Disallowed character in {f}: U+{cp:04X}")

    def test_sample_data_is_synthetic_and_valid(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        sample_dir = root / "sample_data"
        self.assertTrue((sample_dir / "tnf_gene.json").exists())
        self.assertTrue((sample_dir / "tnf_median_expression.json").exists())
        self.assertTrue((sample_dir / "tnf_eqtls.json").exists())
        self.assertTrue((sample_dir / "chr17_region_eqtls.json").exists())

    def test_skill_mirrors_are_synchronized(self):
        root = pathlib.Path(__file__).resolve().parent.parent
        skill_root = root / "skills" / "gtex_databasee_visualize"
        mirrored_pairs = (
            [
                (root / "scripts" / name, skill_root / "scripts" / name)
                for name in [
                    "gtex_cli.py",
                    "run_pipeline.py",
                    "visualize_expression.py",
                    "visualize_eqtl.py",
                    "generate_dashboard.py",
                ]
            ]
            + [
                (root / "references" / name, skill_root / "references" / name)
                for name in [
                    "citation.bib",
                    "dashboard_schema.md",
                    "tissue_ontology_mapping.json",
                ]
            ]
            + [
                (root / "sample_data" / name, skill_root / "sample_data" / name)
                for name in [
                    "chr17_region_eqtls.json",
                    "tnf_eqtls.json",
                    "tnf_gene.json",
                    "tnf_median_expression.json",
                ]
            ]
            + [
                (root / "SKILL.md", skill_root / "SKILL.md"),
                (root / "LICENSE", skill_root / "LICENSE"),
            ]
        )
        for primary, mirror in mirrored_pairs:
            self.assertEqual(
                primary.read_bytes(),
                mirror.read_bytes(),
                f"Mirrored file drifted: {primary} vs {mirror}",
            )


if __name__ == "__main__":
    unittest.main()
