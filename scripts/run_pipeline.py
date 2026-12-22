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

"""Master orchestrator pipeline running end-to-end GTEx queries, statistical analysis, and dashboard generation."""

import argparse
import json
import logging
import pathlib
import re
import sys

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import gtex_cli
import visualize_expression
import visualize_eqtl
import generate_dashboard

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("run_pipeline")

_REGION_RE = re.compile(r"^([^:\s]+):(\d+)-(\d+)$")


def parse_region_string(region_str: str) -> tuple[str, int, int]:
    """Parse chr:start-end or chrX:start-end format."""
    if not isinstance(region_str, str):
        raise gtex_cli.RegionValidationError(f"Invalid genomic region format: {region_str!r}")
    match = _REGION_RE.match(region_str.strip())
    if not match:
        raise gtex_cli.RegionValidationError(
            f"Invalid genomic region format: '{region_str}'. Expected format like 'chr17:7000000-7100000'."
        )
    return gtex_cli.validate_genomic_region(match.group(1), int(match.group(2)), int(match.group(3)))


def _write_json(path: pathlib.Path, payload: dict) -> None:
    gtex_cli.write_text_atomic(path, json.dumps(payload, indent=2, allow_nan=False))


def _resolve_target(
    gene: str | None,
    gencode_id: str | None,
    parsed_region: tuple[str, int, int] | None,
    mock: bool,
) -> tuple[dict, dict, str, str]:
    if gene is not None:
        logger.info("Resolving gene symbol: %s", gene)
        gene_resp = gtex_cli.resolve_gencode_id(gene, mock=mock)
        records = gene_resp.get("data", []) if isinstance(gene_resp, dict) else []
        if not isinstance(records, list) or not records:
            raise ValueError(f"Could not resolve gene symbol: {gene}")
        gene_record = records[0]
        if not isinstance(gene_record, dict):
            raise ValueError(f"Expected dict gene record for {gene}, got {type(gene_record).__name__}")
        resolved_gencode = gtex_cli.validate_gencode_id(gene_record.get("gencodeId"))
        resolved_symbol = str(gene_record.get("geneSymbol") or gene.strip())
        return gene_resp, gene_record, resolved_symbol, resolved_gencode

    if gencode_id is not None:
        clean_id = gtex_cli.validate_gencode_id(gencode_id)
        logger.info("Using provided GENCODE ID: %s", clean_id)
        gene_record = {
            "geneSymbol": clean_id.split(".")[0],
            "gencodeId": clean_id,
            "description": f"Gene identifier {clean_id}",
            "geneType": "protein_coding",
            "chromosome": "chr1",
            "start": 1,
            "end": 1000,
            "strand": "+",
        }
        return {"data": [gene_record]}, gene_record, gene_record["geneSymbol"], clean_id

    if parsed_region is not None:
        chrom, start, end = parsed_region
        logger.info("Targeting chromosomal region: %s:%d-%d", chrom, start, end)
        region_label = f"{chrom}:{start}-{end}"
        gene_record = {
            "geneSymbol": region_label,
            "gencodeId": "REGIONAL_QUERY",
            "description": f"Regional locus {region_label}",
            "geneType": "genomic_region",
            "chromosome": chrom,
            "start": start,
            "end": end,
            "strand": "+",
        }
        return {"data": [gene_record]}, gene_record, region_label, "REGIONAL_QUERY"

    raise ValueError("Must specify at least one target: --gene, --gencode_id, or --region.")


def _fetch_region_eqtls(
    chrom: str,
    start: int,
    end: int,
    tissue_list: list[str] | None,
    mock: bool,
    ontology: dict,
) -> dict:
    target_tissues = tissue_list if tissue_list else ["Whole_Blood"]
    region_records = []
    for target_tissue in target_tissues:
        logger.info("Fetching regional eQTLs for %s:%d-%d in %s", chrom, start, end, target_tissue)
        res = gtex_cli.get_eqtls_in_region(
            chrom, start, end, target_tissue, mock=mock, ontology=ontology
        )
        region_records.extend(res.get("data", []))
    return {"data": region_records}


def _fetch_target_datasets(
    parsed_region: tuple[str, int, int] | None,
    resolved_gencode_id: str,
    tissue_list: list[str] | None,
    mock: bool,
    ontology: dict,
) -> tuple[dict, dict, dict | None]:
    if parsed_region is not None:
        region_eqtl_resp = _fetch_region_eqtls(*parsed_region, tissue_list, mock, ontology)
        return {"data": [], "requested_tissues": []}, {"data": []}, region_eqtl_resp

    logger.info("Fetching median tissue expression for %s", resolved_gencode_id)
    expr_resp = gtex_cli.get_median_expression(
        resolved_gencode_id, tissues=tissue_list, mock=mock, ontology=ontology
    )
    if not expr_resp.get("data"):
        raise ValueError(f"No median expression records found for {resolved_gencode_id}.")

    logger.info("Fetching cis-eQTL associations for %s", resolved_gencode_id)
    eqtl_resp = gtex_cli.get_gene_eqtls(
        resolved_gencode_id, tissues=tissue_list, mock=mock, ontology=ontology
    )
    return expr_resp, eqtl_resp, None


def _write_dashboard_artifact(
    out_path: pathlib.Path,
    ws_root: pathlib.Path,
    dashboard_payload: dict,
    *,
    title: str,
    mirror_root: bool,
) -> str:
    out_dir = out_path.resolve()
    ws_root_resolved = ws_root.resolve()
    dashboard_file = out_dir / "dashboard.html"
    if dashboard_file.is_symlink():
        raise ValueError(f"Refusing to follow or overwrite symlink at {dashboard_file}")
    root_dashboard = ws_root_resolved / "dashboard.html"
    if mirror_root and root_dashboard.is_symlink():
        raise ValueError(f"Refusing to follow or overwrite symlink at {root_dashboard}")

    dashboard_html = generate_dashboard.generate_dashboard_html(dashboard_payload, title=title)
    gtex_cli.write_text_atomic(dashboard_file, dashboard_html)
    try:
        display_dash_path = "./" + dashboard_file.relative_to(ws_root_resolved).as_posix()
    except ValueError:
        display_dash_path = str(dashboard_file)
    logger.info("Interactive web dashboard written to %s", display_dash_path)

    if mirror_root and dashboard_file != root_dashboard:
        gtex_cli.write_text_atomic(root_dashboard, dashboard_html)
    return display_dash_path


def _print_summary(
    gene_symbol: str,
    gencode_id: str,
    metrics: dict,
    processed_eqtls: dict,
    top_tissues: list[dict],
    top_n: int,
    display_dash_path: str,
) -> None:
    print()
    print("=" * 70)
    print("GTEx DATABASE VISUALIZATION SUMMARY")
    print("=" * 70)
    print(f"Target Symbol:       {gene_symbol}")
    print(f"GENCODE ID:          {gencode_id}")
    print(f"Tau Specificity:     {metrics['tau_index']} ({metrics['specificity_category']})")
    print(f"Peak Expression:     {metrics['max_tpm']} TPM in {metrics['top_tissue']}")
    print(f"Dynamic Range:       {metrics['dynamic_ratio']}x")
    print(f"Active Tissues:      {metrics['active_tissue_count']} / {metrics['total_tissues']}")
    print(f"Significant eQTLs:   {processed_eqtls['total_records']} (Across {processed_eqtls['tissues_with_eqtls']} tissues)")
    print("-" * 70)
    print(f"Top {top_n} Expressing Tissues:")
    for idx, tissue in enumerate(top_tissues, start=1):
        print(f"  {idx}. {tissue['tissue_name']:<35} {tissue['median_tpm']:>7.2f} TPM  ({tissue['organ_system']})")
    print("-" * 70)
    print(f"Dashboard Artifact:  {display_dash_path}")
    print("=" * 70)
    print()


def run_pipeline(
    gene: str | None = None,
    gencode_id: str | None = None,
    region: str | None = None,
    tissue: str | None = None,
    top_n: int = 5,
    output_dir: str = "./output",
    mock: bool = False,
    mirror_root: bool = False,
) -> dict:
    """Execute complete query, analysis, and visualization pipeline."""
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n <= 0:
        raise ValueError(f"top_n must be a positive integer, got {top_n!r}")

    provided_targets = [
        name for name, val in (("gene", gene), ("gencode_id", gencode_id), ("region", region))
        if val is not None
    ]
    if not provided_targets:
        raise ValueError("Must specify at least one target: --gene, --gencode_id, or --region.")
    if len(provided_targets) > 1:
        raise ValueError(
            f"Targets are mutually exclusive; specify only one of --gene, --gencode_id, or --region (got {provided_targets})."
        )

    out_path = gtex_cli.validate_path_arg(output_dir, "--output_dir").resolve()
    ws_root = gtex_cli.find_workspace_root()
    gtex_cli.check_and_enforce_license_guard(ws_root)

    ontology = gtex_cli.load_tissue_ontology()
    raw_tissues = gtex_cli.parse_tissue_csv(tissue)
    tissue_list = gtex_cli.normalize_tissue_list(raw_tissues, ontology) if raw_tissues is not None else None
    parsed_region = parse_region_string(region) if region is not None else None

    gene_resp, gene_record, resolved_gene_symbol, resolved_gencode_id = _resolve_target(
        gene, gencode_id, parsed_region, mock
    )
    out_path.mkdir(parents=True, exist_ok=True)
    _write_json(out_path / "gene_resolution.json", gene_resp)

    expr_resp, eqtl_resp, region_eqtl_resp = _fetch_target_datasets(
        parsed_region, resolved_gencode_id, tissue_list, mock, ontology
    )
    _write_json(out_path / "median_expression.json", expr_resp)
    _write_json(out_path / "gene_eqtls.json", eqtl_resp)
    if region_eqtl_resp is not None:
        _write_json(out_path / "region_eqtls.json", region_eqtl_resp)

    enriched_expr = visualize_expression.process_expression_data(
        expr_resp.get("data", []),
        ontology,
        gene_symbol=resolved_gene_symbol,
        gencode_id=resolved_gencode_id,
        requested_tissues=expr_resp.get("requested_tissues"),
    )
    _write_json(out_path / "enriched_expression.json", enriched_expr)

    combined_eqtls = list(eqtl_resp.get("data", []))
    if region_eqtl_resp:
        combined_eqtls.extend(region_eqtl_resp.get("data", []))

    processed_eqtls = visualize_eqtl.process_eqtl_data(
        combined_eqtls,
        ontology,
        default_chrom=str(gene_record.get("chromosome") or "chr1"),
        default_start=gtex_cli.parse_int(gene_record.get("start"), "gene start", default=0),
    )
    _write_json(out_path / "processed_eqtls.json", processed_eqtls)

    dashboard_payload = generate_dashboard.assemble_dashboard_payload(
        gene_resp,
        expr_resp,
        eqtl_data=eqtl_resp,
        region_eqtl_data=region_eqtl_resp,
        ontology=ontology,
        expr_summary=enriched_expr,
        eqtl_summary=processed_eqtls,
    )
    display_dash_path = _write_dashboard_artifact(
        out_path,
        ws_root,
        dashboard_payload,
        title=f"GTEx Expression & eQTL Atlas - {resolved_gene_symbol}",
        mirror_root=mirror_root,
    )

    top_tissues = enriched_expr["expression"][:top_n]
    metrics = enriched_expr["metrics"]
    _print_summary(
        resolved_gene_symbol,
        resolved_gencode_id,
        metrics,
        processed_eqtls,
        top_tissues,
        top_n,
        display_dash_path,
    )

    return {
        "gene_symbol": resolved_gene_symbol,
        "gencode_id": resolved_gencode_id,
        "metrics": metrics,
        "top_tissues": top_tissues,
        "dashboard_path": display_dash_path,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Unified GTEx end-to-end analytical pipeline and interactive web dashboard builder."
    )
    target_group = parser.add_mutually_exclusive_group(required=True)
    target_group.add_argument("-g", "--gene", help="HGNC Gene Symbol (e.g. TNF, TP53)")
    target_group.add_argument("-i", "--gencode_id", help="Versioned GENCODE identifier (e.g. ENSG00000232810.2)")
    target_group.add_argument("-r", "--region", help="Chromosomal region (e.g. chr17:7000000-7100000)")

    parser.add_argument("-t", "--tissue", help="Tissue site filter (comma-separated or single name)")
    parser.add_argument("--top_n", type=int, default=5, help="Number of top tissues to highlight in summary (default: 5)")
    parser.add_argument("-o", "--output_dir", default="./output", help="Directory to save generated outputs and dashboard.html")
    parser.add_argument("--mock", action="store_true", help="Run deterministic offline pipeline using fixture data")
    parser.add_argument("--mirror-root", action="store_true", help="Also copy generated dashboard.html to workspace root")

    args = parser.parse_args()

    try:
        run_pipeline(
            gene=args.gene,
            gencode_id=args.gencode_id,
            region=args.region,
            tissue=args.tissue,
            top_n=args.top_n,
            output_dir=args.output_dir,
            mock=args.mock,
            mirror_root=args.mirror_root
        )
    except gtex_cli.RegionValidationError as e:
        logger.error("Validation failed: %s", e)
        sys.exit(2)
    except Exception as e:
        logger.error("Pipeline failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()