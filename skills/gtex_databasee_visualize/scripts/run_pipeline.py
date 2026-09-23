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
import os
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
    pattern = r"^(chr[0-9XYM]+|[0-9XYM]+):(\d+)-(\d+)$"
    m = re.match(pattern, region_str, re.IGNORECASE)
    if not m:
        raise ValueError(
            f"Invalid genomic region format: '{region_str}'. Expected format like 'chr17:7000000-7100000'."
        )
    chrom = m.group(1)
    if not chrom.lower().startswith("chr"):
        chrom = f"chr{chrom}"
    start = int(m.group(2))
    end = int(m.group(3))
    if start >= end:
        raise ValueError(f"Start coordinate ({start}) must be less than end coordinate ({end}).")
    if end - start > 8000000:
        raise ValueError(f"Region span ({end - start} bp) exceeds maximum allowable GTEx limit of 8 Mb (8,000,000 bp).")
    return chrom, start, end


def run_pipeline(
    gene: str | None = None,
    gencode_id: str | None = None,
    region: str | None = None,
    tissue: str | None = None,
    top_n: int = 5,
    output_dir: str = "./output",
    mock: bool = False
) -> dict:
    """Execute complete query, analysis, and visualization pipeline."""
    # 1. Enforce pre-flight workspace license guard
    ws_root = gtex_cli.find_workspace_root()
    gtex_cli.check_and_enforce_license_guard(ws_root)

    out_path = pathlib.Path(output_dir).resolve()
    out_path.mkdir(parents=True, exist_ok=True)

    tissue_list = [t.strip() for t in tissue.split(",")] if tissue else None
    ontology = gtex_cli.load_tissue_ontology()

    resolved_gene_symbol = gene
    resolved_gencode_id = gencode_id
    gene_record = None

    # Step A: Resolve Gene / GENCODE ID
    if gene:
        logger.info("Resolving gene symbol: %s", gene)
        gene_resp = gtex_cli.resolve_gencode_id(gene, mock=mock)
        gene_file = out_path / "gene_resolution.json"
        gene_file.write_text(json.dumps(gene_resp, indent=2), encoding="utf-8")

        records = gene_resp.get("data", [])
        if not records:
            raise ValueError(f"Could not resolve gene symbol: {gene}")
        gene_record = records[0]
        resolved_gencode_id = gene_record.get("gencodeId")
        resolved_gene_symbol = gene_record.get("geneSymbol", gene)
    elif gencode_id:
        logger.info("Using provided GENCODE ID: %s", gencode_id)
        # Synthesize basic gene record or lookup symbol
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
        gene_file.write_text(json.dumps(gene_resp, indent=2), encoding="utf-8")
        gene_record = gene_resp["data"][0]
        resolved_gene_symbol = gene_record["geneSymbol"]
    elif region:
        chrom, start, end = parse_region_string(region)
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
        (out_path / "gene_resolution.json").write_text(json.dumps(gene_resp, indent=2), encoding="utf-8")
    else:
        raise ValueError("Must specify at least one target: --gene, --gencode_id, or --region.")

    # Step B: Fetch Median Expression
    logger.info("Fetching median tissue expression for %s", resolved_gencode_id)
    expr_resp = gtex_cli.get_median_expression(resolved_gencode_id, tissues=tissue_list, mock=mock)
    expr_file = out_path / "median_expression.json"
    expr_file.write_text(json.dumps(expr_resp, indent=2), encoding="utf-8")

    # Step C: Fetch Gene cis-eQTLs
    logger.info("Fetching cis-eQTL associations for %s", resolved_gencode_id)
    eqtl_resp = gtex_cli.get_gene_eqtls(resolved_gencode_id, tissues=tissue_list, mock=mock)
    eqtl_file = out_path / "gene_eqtls.json"
    eqtl_file.write_text(json.dumps(eqtl_resp, indent=2), encoding="utf-8")

    # Step D: Fetch Regional eQTLs if requested
    region_eqtl_resp = None
    if region:
        chrom, start, end = parse_region_string(region)
        target_tissue = tissue_list[0] if tissue_list else "Whole_Blood"
        logger.info("Fetching regional eQTLs for %s:%d-%d in %s", chrom, start, end, target_tissue)
        region_eqtl_resp = gtex_cli.get_eqtls_in_region(chrom, start, end, target_tissue, mock=mock)
        reg_file = out_path / "region_eqtls.json"
        reg_file.write_text(json.dumps(region_eqtl_resp, indent=2), encoding="utf-8")

    # Step E: Analytical Processing (Expression & Specificity)
    enriched_expr = visualize_expression.process_expression_data(
        expr_resp.get("data", []),
        ontology,
        gene_symbol=resolved_gene_symbol,
        gencode_id=resolved_gencode_id
    )
    (out_path / "enriched_expression.json").write_text(json.dumps(enriched_expr, indent=2), encoding="utf-8")

    # Step F: Analytical Processing (eQTL significance & Lead Variants)
    combined_eqtls = list(eqtl_resp.get("data", []))
    if region_eqtl_resp:
        combined_eqtls.extend(region_eqtl_resp.get("data", []))

    processed_eqtls = visualize_eqtl.process_eqtl_data(combined_eqtls, ontology)
    (out_path / "processed_eqtls.json").write_text(json.dumps(processed_eqtls, indent=2), encoding="utf-8")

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
        display_dash_path = "./" + str(dashboard_file.relative_to(ws_root))
    except ValueError:
        display_dash_path = str(pathlib.Path(output_dir) / "dashboard.html")
    logger.info("Interactive web dashboard written to %s", display_dash_path)
    # Also mirror to workspace root for direct local inspection
    try:
        (ws_root / "dashboard.html").write_text(dashboard_html, encoding="utf-8")
    except Exception as e:
        logger.debug("Could not mirror dashboard.html to workspace root: %s", e)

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
    print(f"Active Tissues:      {metrics.get('active_tissue_count', 0)} / {metrics.get('total_tissues', 54)}")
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

    args = parser.parse_args()

    try:
        run_pipeline(
            gene=args.gene,
            gencode_id=args.gencode_id,
            region=args.region,
            tissue=args.tissue,
            top_n=args.top_n,
            output_dir=args.output_dir,
            mock=args.mock
        )
    except Exception as e:
        logger.error("Pipeline failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()