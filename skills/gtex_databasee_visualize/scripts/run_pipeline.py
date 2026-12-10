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

# Ensure local script directory is in sys.path
SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import gtex_cli
import visualize_expression
import visualize_eqtl
import generate_dashboard

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("run_pipeline")


def parse_region_string(region_str: str) -> tuple[str, int, int]:
    """Parse chr:start-end or chrX:start-end format."""
    if not isinstance(region_str, str):
        raise gtex_cli.RegionValidationError(f"Invalid genomic region format: {region_str!r}")
    pattern = r"^(chr[0-9XYMT]+|[0-9XYMT]+):(\d+)-(\d+)$"
    m = re.match(pattern, region_str.strip(), re.IGNORECASE)
    if not m:
        raise gtex_cli.RegionValidationError(
            f"Invalid genomic region format: '{region_str}'. Expected format like 'chr17:7000000-7100000'."
        )
    chrom = gtex_cli.normalize_chromosome(m.group(1))
    start = int(m.group(2))
    end = int(m.group(3))
    if start < 0 or start >= end:
        raise gtex_cli.RegionValidationError(f"Start coordinate ({start}) must be >= 0 and less than end coordinate ({end}).")
    if end - start > 8000000:
        raise gtex_cli.RegionValidationError(
            f"Region span ({end - start} bp) exceeds maximum allowable GTEx limit of 8 Mb (8,000,000 bp)."
        )
    return chrom, start, end


def run_pipeline(
    gene: str | None = None,
    gencode_id: str | None = None,
    region: str | None = None,
    tissue: str | None = None,
    top_n: int = 5,
    output_dir: str = "./output",
    mock: bool = False,
    mirror_root: bool = False
) -> dict:
    """Execute complete query, analysis, and visualization pipeline."""
    if isinstance(top_n, bool) or not isinstance(top_n, int) or top_n <= 0:
        raise ValueError(f"top_n must be a positive integer, got {top_n!r}")

    # 1. Enforce pre-flight workspace license guard
    ws_root = gtex_cli.find_workspace_root()
    gtex_cli.check_and_enforce_license_guard(ws_root)

    ontology = gtex_cli.load_tissue_ontology()
    tissue_list = (
        gtex_cli.normalize_tissue_list([t.strip() for t in tissue.split(",")], ontology)
        if tissue is not None
        else None
    )

    parsed_region: tuple[str, int, int] | None = None
    if region:
        parsed_region = parse_region_string(region)

    out_path = pathlib.Path(output_dir).expanduser().resolve()
    out_path.mkdir(parents=True, exist_ok=True)

    resolved_gene_symbol = gene
    resolved_gencode_id = gencode_id
    gene_record = None

    # Step A: Resolve Gene / GENCODE ID / Regional Locus
    if gene:
        logger.info("Resolving gene symbol: %s", gene)
        gene_resp = gtex_cli.resolve_gencode_id(gene, mock=mock)
        gene_file = out_path / "gene_resolution.json"
        gene_file.write_text(json.dumps(gene_resp, indent=2, allow_nan=False), encoding="utf-8")

        records = gene_resp.get("data", [])
        if not records:
            raise ValueError(f"Could not resolve gene symbol: {gene}")
        gene_record = records[0]
        resolved_gencode_id = gene_record.get("gencodeId")
        resolved_gene_symbol = gene_record.get("geneSymbol", gene)
    elif gencode_id:
        logger.info("Using provided GENCODE ID: %s", gencode_id)
        gene_resp = {
            "data": [
                {
                    "geneSymbol": gencode_id.split(".")[0],
                    "gencodeId": gencode_id,
                    "description": f"Gene identifier {gencode_id}",
                    "geneType": "protein_coding",
                    "chromosome": "chr1",
                    "start": 1,
                    "end": 1000,
                    "strand": "+"
                }
            ]
        }
        gene_file = out_path / "gene_resolution.json"
        gene_file.write_text(json.dumps(gene_resp, indent=2, allow_nan=False), encoding="utf-8")
        gene_record = gene_resp["data"][0]
        resolved_gene_symbol = gene_record["geneSymbol"]
    elif parsed_region is not None:
        chrom, start, end = parsed_region
        logger.info("Targeting chromosomal region: %s:%d-%d", chrom, start, end)
        resolved_gene_symbol = f"{chrom}:{start}-{end}"
        resolved_gencode_id = "REGIONAL_QUERY"
        gene_record = {
            "geneSymbol": resolved_gene_symbol,
            "gencodeId": resolved_gencode_id,
            "description": f"Regional locus {chrom}:{start}-{end}",
            "geneType": "genomic_region",
            "chromosome": chrom,
            "start": start,
            "end": end,
            "strand": "+"
        }
        gene_resp = {"data": [gene_record]}
        (out_path / "gene_resolution.json").write_text(json.dumps(gene_resp, indent=2, allow_nan=False), encoding="utf-8")
    else:
        raise ValueError("Must specify at least one target: --gene, --gencode_id, or --region.")

    # Step B & C: Fetch Median Expression and Gene cis-eQTLs (gene/gencode queries only)
    if parsed_region is not None:
        expr_resp = {"data": [], "requested_tissues": []}
        eqtl_resp = {"data": []}
    else:
        logger.info("Fetching median tissue expression for %s", resolved_gencode_id)
        expr_resp = gtex_cli.get_median_expression(resolved_gencode_id, tissues=tissue_list, mock=mock)
        if not expr_resp.get("data"):
            raise ValueError(f"No median expression records found for {resolved_gencode_id}.")

        logger.info("Fetching cis-eQTL associations for %s", resolved_gencode_id)
        eqtl_resp = gtex_cli.get_gene_eqtls(resolved_gencode_id, tissues=tissue_list, mock=mock)

    (out_path / "median_expression.json").write_text(json.dumps(expr_resp, indent=2, allow_nan=False), encoding="utf-8")
    (out_path / "gene_eqtls.json").write_text(json.dumps(eqtl_resp, indent=2, allow_nan=False), encoding="utf-8")

    # Step D: Fetch Regional eQTLs if requested
    region_eqtl_resp = None
    if parsed_region is not None:
        chrom, start, end = parsed_region
        target_tissues = tissue_list if tissue_list else ["Whole_Blood"]
        region_records = []
        for target_tissue in target_tissues:
            logger.info("Fetching regional eQTLs for %s:%d-%d in %s", chrom, start, end, target_tissue)
            res = gtex_cli.get_eqtls_in_region(chrom, start, end, target_tissue, mock=mock)
            region_records.extend(res.get("data", []))
        region_eqtl_resp = {"data": region_records}
        (out_path / "region_eqtls.json").write_text(json.dumps(region_eqtl_resp, indent=2, allow_nan=False), encoding="utf-8")

    # Step E: Analytical Processing (Expression & Specificity)
    enriched_expr = visualize_expression.process_expression_data(
        expr_resp.get("data", []),
        ontology,
        gene_symbol=resolved_gene_symbol,
        gencode_id=resolved_gencode_id,
        requested_tissues=expr_resp.get("requested_tissues"),
    )
    (out_path / "enriched_expression.json").write_text(json.dumps(enriched_expr, indent=2, allow_nan=False), encoding="utf-8")

    # Step F: Analytical Processing (eQTL significance & Lead Variants)
    combined_eqtls = list(eqtl_resp.get("data", []))
    if region_eqtl_resp:
        combined_eqtls.extend(region_eqtl_resp.get("data", []))

    processed_eqtls = visualize_eqtl.process_eqtl_data(
        combined_eqtls,
        ontology,
        default_chrom=str(gene_record.get("chromosome") or ""),
        default_start=int(gene_record.get("start") or 0),
    )
    (out_path / "processed_eqtls.json").write_text(json.dumps(processed_eqtls, indent=2, allow_nan=False), encoding="utf-8")

    # Step G: Dashboard Assembly
    dashboard_file = out_path / "dashboard.html"
    dashboard_payload = generate_dashboard.assemble_dashboard_payload(
        gene_resp,
        expr_resp,
        eqtl_data=eqtl_resp,
        region_eqtl_data=region_eqtl_resp,
        ontology=ontology
    )
    dashboard_html = generate_dashboard.generate_dashboard_html(
        dashboard_payload,
        title=f"GTEx Expression & eQTL Atlas - {resolved_gene_symbol}"
    )
    dashboard_file.write_text(dashboard_html, encoding="utf-8")
    try:
        display_dash_path = "./" + dashboard_file.relative_to(ws_root).as_posix()
    except ValueError:
        display_dash_path = str(dashboard_file)
    logger.info("Interactive web dashboard written to %s", display_dash_path)

    if mirror_root:
        try:
            (ws_root / "dashboard.html").write_text(dashboard_html, encoding="utf-8")
        except OSError as e:
            logger.warning("Could not mirror dashboard.html to workspace root: %s", e)

    # Step H: Output Summary
    top_tissues = enriched_expr.get("expression", [])[:top_n]
    metrics = enriched_expr.get("metrics", {})

    print()
    print("=" * 70)
    print("GTEx DATABASE VISUALIZATION SUMMARY")
    print("=" * 70)
    print(f"Target Symbol:       {resolved_gene_symbol}")
    print(f"GENCODE ID:          {resolved_gencode_id}")
    print(f"Tau Specificity:     {metrics.get('tau_index', 0.0)} ({metrics.get('specificity_category')})")
    print(f"Peak Expression:     {metrics.get('max_tpm', 0.0)} TPM in {metrics.get('top_tissue')}")
    print(f"Dynamic Range:       {metrics.get('dynamic_ratio', 0.0)}x")
    print(f"Active Tissues:      {metrics.get('active_tissue_count', 0)} / {metrics.get('total_tissues', 0)}")
    print(f"Significant eQTLs:   {processed_eqtls.get('total_records', 0)} (Across {processed_eqtls.get('tissues_with_eqtls', 0)} tissues)")
    print("-" * 70)
    print(f"Top {top_n} Expressing Tissues:")
    for idx, t in enumerate(top_tissues, start=1):
        print(f"  {idx}. {t['tissue_name']:<35} {t['median_tpm']:>7.2f} TPM  ({t['organ_system']})")
    print("-" * 70)
    print(f"Dashboard Artifact:  {display_dash_path}")
    print("=" * 70)
    print()

    return {
        "gene_symbol": resolved_gene_symbol,
        "gencode_id": resolved_gencode_id,
        "metrics": metrics,
        "top_tissues": top_tissues,
        "dashboard_path": display_dash_path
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