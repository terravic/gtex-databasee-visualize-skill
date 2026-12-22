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
        root_dashboard = _root / "dashboard.html"
        before_bytes = root_dashboard.read_bytes() if root_dashboard.exists() else None
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                sys.executable,
                str(_root / "scripts" / "run_pipeline.py"),
                "--gene", "TNF",
                "--mock",
                "-o", tmpdir
            ]
            # Execute outside repo root to verify CWD independence
            proc = subprocess.run(cmd, cwd=tmpdir, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, f"CLI stderr: {proc.stderr}")
            self.assertTrue((pathlib.Path(tmpdir) / "dashboard.html").exists())
            self.assertTrue((pathlib.Path(tmpdir) / "median_expression.json").exists())
        if before_bytes is not None:
            self.assertEqual(root_dashboard.read_bytes(), before_bytes)

    def test_skill_path_cli_invocation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cmd = [
                sys.executable,
                str(_root / "skills" / "gtex_databasee_visualize" / "scripts" / "run_pipeline.py"),
                "--gene", "TNF",
                "--mock",
                "-o", tmpdir
            ]
            proc = subprocess.run(cmd, cwd=tmpdir, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, f"CLI stderr: {proc.stderr}")
            self.assertTrue((pathlib.Path(tmpdir) / "dashboard.html").exists())

    def test_region_mode_skips_gene_endpoints_and_avoids_tnf_contamination(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            with (
                mock.patch.object(gtex_cli, "get_median_expression", side_effect=AssertionError("must not query expression in region mode")),
                mock.patch.object(gtex_cli, "get_gene_eqtls", side_effect=AssertionError("must not query gene eQTLs in region mode")),
            ):
                res = run_pipeline.run_pipeline(
                    region="CHR17:7000000-7100000",
                    tissue="Esophagus - Muscularis",
                    mock=True,
                    output_dir=tmpdir,
                )
            self.assertEqual(res["gene_symbol"], "chr17:7000000-7100000")
            self.assertEqual(res["metrics"]["total_tissues"], 0)
            eqtls = json.loads((pathlib.Path(tmpdir) / "processed_eqtls.json").read_text(encoding="utf-8"))
            self.assertGreater(eqtls["total_records"], 0)
            chroms = {r["chromosome"] for r in eqtls["records"]}
            self.assertEqual(chroms, {"chr17"})

    def test_region_validation_exits_with_code_2(self):
        for bad_region in ("chr1:1000-9500000", "chr17:7100000-7000000"):
            with tempfile.TemporaryDirectory() as tmpdir:
                proc = subprocess.run(
                    [
                        sys.executable,
                        str(_root / "scripts" / "run_pipeline.py"),
                        "--region", bad_region,
                        "--mock",
                        "-o", tmpdir,
                    ],
                    cwd=tmpdir,
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(proc.returncode, 2, f"Expected exit 2 for {bad_region}, got {proc.returncode}: {proc.stderr}")

    def test_empty_expression_fails_with_exit_1(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            with mock.patch.object(gtex_cli, "get_median_expression", return_value={"data": []}):
                with self.assertRaises(ValueError):
                    run_pipeline.run_pipeline(gene="TNF", mock=True, output_dir=tmpdir)

    def test_tissue_filter_subset_does_not_zero_fill_and_rejects_empty_tokens(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            res = run_pipeline.run_pipeline(
                gene="TNF",
                tissue="Whole Blood,Spleen",
                mock=True,
                output_dir=tmpdir,
            )
            self.assertEqual(res["metrics"]["total_tissues"], 2)
            self.assertEqual(res["metrics"]["active_tissue_count"], 2)
            self.assertLess(res["metrics"]["tau_index"], 0.2)

            for bad_tissue in ("Whole Blood,", ""):
                with self.assertRaises(ValueError):
                    run_pipeline.run_pipeline(gene="TNF", tissue=bad_tissue, mock=True, output_dir=tmpdir)

            with self.assertRaises(ValueError):
                run_pipeline.run_pipeline(gene="TNF", top_n=-1, mock=True, output_dir=tmpdir)

    def test_programmatic_parity_mutually_exclusive_targets_empty_ids_and_mirror_root_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            # Multiple targets fail closed identically to CLI mutual exclusion
            with self.assertRaises(ValueError):
                run_pipeline.run_pipeline(
                    gene="TNF",
                    region="chr17:7000000-7100000",
                    mock=True,
                    output_dir=tmpdir,
                )

            # Whitespace gencode_id and empty output_dir fail closed
            with self.assertRaises(ValueError):
                run_pipeline.run_pipeline(gencode_id="   ", mock=True, output_dir=tmpdir)
            with self.assertRaises(ValueError):
                run_pipeline.run_pipeline(gene="TNF", mock=True, output_dir="   ")

            # Resolved gene record missing gencodeId fails closed before querying expression
            with mock.patch.object(gtex_cli, "resolve_gencode_id", return_value={"data": [{"geneSymbol": "TNF"}]}):
                with self.assertRaises(ValueError):
                    run_pipeline.run_pipeline(gene="TNF", mock=True, output_dir=tmpdir)

            # Explicit mirror_root=True fails closed when root write fails
            orig_write = gtex_cli.write_text_atomic

            def _fail_root_mirror(path, content):
                if path.name == "dashboard.html" and path.parent == gtex_cli.find_workspace_root().resolve():
                    raise PermissionError("read-only workspace root")
                return orig_write(path, content)

            with mock.patch.object(gtex_cli, "write_text_atomic", side_effect=_fail_root_mirror):
                with self.assertRaises(PermissionError):
                    run_pipeline.run_pipeline(gene="TNF", mock=True, output_dir=tmpdir, mirror_root=True)

    def test_write_dashboard_artifact_rejects_symlinks_without_following(self):
        fixtures_dir = _root / "sample_data"
        gene_data = json.loads((fixtures_dir / "tnf_gene.json").read_text(encoding="utf-8"))
        expr_data = json.loads((fixtures_dir / "tnf_median_expression.json").read_text(encoding="utf-8"))
        ontology = gtex_cli.load_tissue_ontology()
        payload = run_pipeline.generate_dashboard.assemble_dashboard_payload(
            gene_data, expr_data, ontology=ontology, system_theme="dark"
        )

        with tempfile.TemporaryDirectory() as tmpdir:
            base = pathlib.Path(tmpdir)
            ws_root = base / "workspace"
            out_dir = ws_root / "out"
            outside = base / "outside"
            ws_root.mkdir()
            out_dir.mkdir()
            outside.mkdir()

            def _make_symlink(link_path: pathlib.Path, target_path: pathlib.Path) -> None:
                try:
                    link_path.symlink_to(target_path)
                except (OSError, NotImplementedError) as exc:
                    self.skipTest(f"Symlink creation unsupported in this environment: {exc}")

            # 1. Symlink at ws_root/dashboard.html pointing to an existing outside file
            existing_target = outside / "sensitive.txt"
            existing_target.write_text("SENTINEL_UNMODIFIED", encoding="utf-8")
            root_link = ws_root / "dashboard.html"
            _make_symlink(root_link, existing_target)

            with self.assertRaises(ValueError):
                run_pipeline._write_dashboard_artifact(
                    out_dir, ws_root, payload, title="Test", mirror_root=True
                )
            self.assertEqual(existing_target.read_text(encoding="utf-8"), "SENTINEL_UNMODIFIED")
            self.assertFalse((out_dir / "dashboard.html").exists())
            root_link.unlink()

            # 2. Dangling symlink at ws_root/dashboard.html pointing outside ws_root
            dangling_target = outside / "created_outside.html"
            _make_symlink(root_link, dangling_target)

            with self.assertRaises(ValueError):
                run_pipeline._write_dashboard_artifact(
                    out_dir, ws_root, payload, title="Test", mirror_root=True
                )
            self.assertFalse(dangling_target.exists())
            self.assertFalse((out_dir / "dashboard.html").exists())
            root_link.unlink()

            # 3. Symlink at out_dir/dashboard.html pointing outside out_dir
            out_link = out_dir / "dashboard.html"
            _make_symlink(out_link, existing_target)

            with self.assertRaises(ValueError):
                run_pipeline._write_dashboard_artifact(
                    out_dir, ws_root, payload, title="Test", mirror_root=False
                )
            self.assertEqual(existing_target.read_text(encoding="utf-8"), "SENTINEL_UNMODIFIED")
            out_link.unlink()

            # 4. Regular paths with mirror_root=True succeed and mirror identically
            display_path = run_pipeline._write_dashboard_artifact(
                out_dir, ws_root, payload, title="Test", mirror_root=True
            )
            self.assertEqual(display_path, "./out/dashboard.html")
            self.assertEqual(
                (out_dir / "dashboard.html").read_bytes(),
                (ws_root / "dashboard.html").read_bytes(),
            )


if __name__ == "__main__":
    unittest.main()
