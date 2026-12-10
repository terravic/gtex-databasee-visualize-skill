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

import contextlib
import io
import json
import pathlib
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / "scripts", _root / "skills" / "gtex_databasee_visualize" / "scripts", _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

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

    def test_license_guard_writes_notice_to_stderr_not_stdout(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_root = pathlib.Path(tmpdir)
            stdout_buf = io.StringIO()
            stderr_buf = io.StringIO()
            with contextlib.redirect_stdout(stdout_buf), contextlib.redirect_stderr(stderr_buf):
                gtex_cli.check_and_enforce_license_guard(tmp_root)

            self.assertEqual(stdout_buf.getvalue(), "")
            self.assertIn("GTEx Portal terms of use", stderr_buf.getvalue())

    def test_license_guard_survives_readonly_workspace(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_root = pathlib.Path(tmpdir)
            stderr_buf = io.StringIO()
            with mock.patch.object(pathlib.Path, "mkdir", side_effect=PermissionError("read-only filesystem")):
                with contextlib.redirect_stderr(stderr_buf):
                    gtex_cli.check_and_enforce_license_guard(tmp_root)
            self.assertIn("GTEx Portal terms of use", stderr_buf.getvalue())

    def test_cli_stdout_is_valid_json_when_license_missing(self):
        proc = subprocess.run(
            [sys.executable, str(_root / "scripts" / "gtex_cli.py"), "resolve-gencode-id", "TNF", "--mock"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        parsed = json.loads(proc.stdout)
        self.assertEqual(parsed["data"][0]["geneSymbol"], "TNF")


if __name__ == "__main__":
    unittest.main()
