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

"""System and integration tests for run_pipeline end-to-end execution."""

import pathlib
import sys
_root = pathlib.Path(__file__).resolve().parent.parent
for _d in [_root / 'scripts', _root / 'skills' / 'gtex_databasee_visualize' / 'scripts', _root]:
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
import pathlib
import subprocess
import sys
import tempfile
import unittest

import run_pipeline


class TestRunPipeline(unittest.TestCase):

    def test_pipeline_in_process_mock(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            res = run_pipeline.run_pipeline(
                gene="TNF",
                mock=True,
                output_dir=tmpdir
            )
            self.assertEqual(res["gene_symbol"], "TNF")
            self.assertEqual(res["gencode_id"], "ENSG00000232810.2")
            self.assertTrue(pathlib.Path(res["dashboard_path"]).exists())
            self.assertGreater(pathlib.Path(res["dashboard_path"]).stat().st_size, 1000)

    def test_pipeline_cli_invocation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                sys.executable,
                "scripts/run_pipeline.py",
                "--gene", "TNF",
                "--mock",
                "-o", tmpdir
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, f"CLI stderr: {proc.stderr}")
            self.assertTrue((pathlib.Path(tmpdir) / "dashboard.html").exists())
            self.assertTrue((pathlib.Path(tmpdir) / "median_expression.json").exists())

    def test_skill_path_cli_invocation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                sys.executable,
                "skills/gtex_databasee_visualize/scripts/run_pipeline.py",
                "--gene", "TNF",
                "--mock",
                "-o", tmpdir
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, f"CLI stderr: {proc.stderr}")
            self.assertTrue((pathlib.Path(tmpdir) / "dashboard.html").exists())


if __name__ == "__main__":
    unittest.main()
