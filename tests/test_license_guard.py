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

"""Unit tests for GTEx workspace license guard."""

import pathlib
import sys
_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / 'scripts', _root / 'skills' / 'gtex_databasee_visualize' / 'scripts', _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
import pathlib
import tempfile
import unittest

import gtex_cli


class TestLicenseGuard(unittest.TestCase):

    def test_license_guard_creates_file_when_missing(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_root = pathlib.Path(tmpdir)
            license_file = tmp_root / ".licenses" / "gtex_databasee_visualize_LICENSE.txt"
            self.assertFalse(license_file.exists())

            gtex_cli.check_and_enforce_license_guard(tmp_root)
            self.assertTrue(license_file.exists())

            content = license_file.read_text(encoding="utf-8")
            self.assertIn("GTEx Portal terms of use", content)
            self.assertIn("Timestamp:", content)

    def test_license_guard_preserves_existing_file(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_root = pathlib.Path(tmpdir)
            lic_dir = tmp_root / ".licenses"
            lic_dir.mkdir(parents=True)
            license_file = lic_dir / "gtex_databasee_visualize_LICENSE.txt"
            existing_content = "Existing custom license text"
            license_file.write_text(existing_content, encoding="utf-8")

            gtex_cli.check_and_enforce_license_guard(tmp_root)
            self.assertEqual(license_file.read_text(encoding="utf-8"), existing_content)


if __name__ == "__main__":
    unittest.main()
