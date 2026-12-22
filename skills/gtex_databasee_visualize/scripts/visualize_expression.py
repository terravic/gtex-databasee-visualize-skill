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

"""Expression Atlas, organ-system clustering, and Yanai Tau tissue-specificity engine."""

import argparse
import html
import json
import logging
import math
import pathlib
import statistics
import sys

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import gtex_cli

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("visualize_expression")

TAU_SPECIFIC_THRESHOLD = 0.85
TAU_SELECTIVE_THRESHOLD = 0.50
ACTIVE_TPM_THRESHOLD = 0.1

find_workspace_root = gtex_cli.find_workspace_root


def load_ontology() -> dict:
    """Load canonical tissue mapping dictionary."""
    return gtex_cli.load_tissue_ontology()


def calculate_tau(expression_values: list[float]) -> float:
    """Calculate Yanai Tau specificity index across tissue median expression values.

    Formula: tau = sum(1 - (x_i / x_max)) / (N - 1)
    """
    vals = [gtex_cli.parse_finite_float(v, "expression value", min_value=0.0) for v in expression_values]
    n = len(vals)
    if n <= 1:
        return 0.0

    x_max = max(vals)
    if x_max <= 0.0:
        return 0.0

    total = sum(1.0 - (val / x_max) for val in vals)
    return round(total / (n - 1), 4)


def classify_tau(tau: float) -> str:
    """Assign classification label based on Yanai Tau score."""
    if tau >= TAU_SPECIFIC_THRESHOLD:
        return "Highly Tissue-Specific"
    if tau >= TAU_SELECTIVE_THRESHOLD:
        return "Moderately Selective"
    return "Ubiquitous / Broadly Expressed"


def calculate_dynamic_ratio(expression_values: list[float]) -> float:
    """Calculate maximum TPM divided by median of nonzero TPMs."""
    vals = [gtex_cli.parse_finite_float(v, "expression value", min_value=0.0) for v in expression_values]
    non_zeros = [v for v in vals if v > 0.0]
    if not non_zeros:
        return 0.0

    return round(max(non_zeros) / statistics.median(non_zeros), 2)


def _index_raw_expression(input_records: list[dict]) -> dict[str, float]:
    if not isinstance(input_records, list):
        raise ValueError(f"Expression records must be a list, got {type(input_records).__name__}")

    raw_by_tissue: dict[str, float] = {}
    for record in input_records:
        if not isinstance(record, dict):
            raise ValueError(f"Expected dict expression record, got {type(record).__name__}")
        tid = record.get("tissueSiteDetailId")
        if tid is None:
            continue
        if not isinstance(tid, str):
            raise ValueError(f"Invalid tissueSiteDetailId: {tid!r}")
        tid = tid.strip()
        if not tid:
            continue
        raw_by_tissue[tid] = gtex_cli.parse_finite_float(
            record.get("median"), f"median TPM for {tid}", min_value=0.0
        )
    return raw_by_tissue


def _aggregate_organ_systems(
    enriched_tissues: list[dict],
    raw_values_by_tid: dict[str, float],
) -> list[dict]:
    # Organ system level aggregations (using unrounded tissue values for parity)
    systems_map: dict[str, dict] = {}
    for tissue in enriched_tissues:
        sys_name = tissue["organ_system"]
        group = systems_map.setdefault(
            sys_name,
            {"tissues": [], "values": [], "primary_color": tissue["color"]},
        )
        group["tissues"].append(tissue["tissue_name"])
        group["values"].append(raw_values_by_tid[tissue["tissue_id"]])

    organ_systems = []
    for sys_name, group in systems_map.items():
        vals = sorted(group["values"])
        organ_systems.append({
            "name": sys_name,
            "tissue_count": len(vals),
            "median_tpm": round(statistics.median(vals), 4),
            "mean_tpm": round(statistics.fmean(vals), 4),
            "max_tpm": round(vals[-1], 4),
            "min_tpm": round(vals[0], 4),
            "tissues": group["tissues"],
            "primary_color": group["primary_color"],
        })

    organ_systems.sort(key=lambda s: (-s["median_tpm"], s["name"]))
    return organ_systems


def _resolve_target_tissues(
    requested_tissues: list[str] | tuple[str, ...] | None,
    ontology: dict,
    raw_by_tissue: dict[str, float],
) -> list[str]:
    # Restrict universe to explicitly requested tissues when filtered; avoid fabricating 0.0 for excluded sites
    if requested_tissues is None:
        return [*ontology, *(tid for tid in raw_by_tissue if tid not in ontology)]
    if not isinstance(requested_tissues, (list, tuple)):
        raise ValueError(
            f"requested_tissues must be a list of tissue IDs, got {type(requested_tissues).__name__}"
        )
    clean_requested: list[str] = []
    for item in requested_tissues:
        if not isinstance(item, str) or not item.strip():
            raise ValueError(f"Invalid tissue ID in requested_tissues: {item!r}")
        clean_requested.append(item.strip())
    return list(dict.fromkeys((*clean_requested, *raw_by_tissue)))


def process_expression_data(
    input_records: list[dict],
    ontology: dict,
    gene_symbol: str = "Unknown",
    gencode_id: str = "Unknown",
    requested_tissues: list[str] | None = None,
) -> dict:
    """Enrich median expression records with log2 transforms, organ systems, and metrics."""
    raw_by_tissue = _index_raw_expression(input_records)
    target_tissues = _resolve_target_tissues(requested_tissues, ontology, raw_by_tissue)

    enriched_tissues = []
    values_for_tau = []
    raw_values_by_tid: dict[str, float] = {}

    for tid in target_tissues:
        val = raw_by_tissue.get(tid, 0.0)
        meta = ontology.get(tid, {})
        values_for_tau.append(val)
        raw_values_by_tid[tid] = val
        enriched_tissues.append({
            "tissue_id": tid,
            "tissue_name": meta.get("name", tid.replace("_", " ")),
            "organ_system": meta.get("organ_system", "Other"),
            "color": meta.get("color", "#64748B"),
            "uberon_id": meta.get("uberon_id", ""),
            "median_tpm": round(val, 4),
            "log2_tpm": round(math.log2(val + 1.0), 4),
        })

    # Sort tissues descending by raw expression for deterministic ranking
    enriched_tissues.sort(key=lambda t: (-raw_values_by_tid[t["tissue_id"]], t["tissue_name"]))
    for idx, tissue in enumerate(enriched_tissues, start=1):
        tissue["rank"] = idx

    # Calculate global metrics from unrounded finite values
    tau_score = calculate_tau(values_for_tau)
    organ_systems = _aggregate_organ_systems(enriched_tissues, raw_values_by_tid)

    return {
        "gene_symbol": gene_symbol,
        "gencode_id": gencode_id,
        "metrics": {
            "tau_index": tau_score,
            "specificity_category": classify_tau(tau_score),
            "dynamic_ratio": calculate_dynamic_ratio(values_for_tau),
            "max_tpm": round(max(values_for_tau), 4) if values_for_tau else 0.0,
            "top_tissue": enriched_tissues[0]["tissue_name"] if enriched_tissues else "None",
            "active_tissue_count": sum(1 for v in values_for_tau if v >= ACTIVE_TPM_THRESHOLD),
            "total_tissues": len(enriched_tissues),
        },
        "expression": enriched_tissues,
        "organ_systems": organ_systems,
    }


def render_svg_chart(data: dict) -> str:
    """Render an accessible, responsive SVG horizontal bar chart snippet."""
    tissues = data.get("expression", [])[:25]  # Top 25 for preview snippet
    gene_symbol = html.escape(str(data.get("gene_symbol", "")), quote=True)
    if not tissues:
        return f'<svg xmlns="http://www.w3.org/2000/svg"><text>{gene_symbol} - No expression data available</text></svg>'

    chart_width = 800
    bar_height = 18
    gap = 6
    left_margin = 240
    right_margin = 80
    top_margin = 40
    chart_height = top_margin + len(tissues) * (bar_height + gap) + 30
    plot_width = chart_width - left_margin - right_margin

    max_val = max((t["median_tpm"] for t in tissues), default=1.0)
    if max_val == 0:
        max_val = 1.0

    svg_lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {chart_width} {chart_height}" class="w-full h-auto font-sans">',
        '  <style>',
        '    .label { font-size: 11px; fill: var(--text-main, #0f172a); text-anchor: end; dominant-baseline: middle; }',
        '    .val { font-size: 10px; fill: var(--text-muted, #64748b); dominant-baseline: middle; }',
        '    .title { font-size: 14px; font-weight: 600; fill: var(--text-main, #0f172a); }',
        '  </style>',
        f'  <text x="{left_margin}" y="22" class="title">{gene_symbol} - Median Tissue Expression (TPM)</text>'
    ]

    for idx, t in enumerate(tissues):
        y = top_margin + idx * (bar_height + gap)
        val = t["median_tpm"]
        w = (val / max_val) * plot_width
        color = html.escape(str(t.get("color", "#3b82f6")), quote=True)
        label = str(t["tissue_name"])
        if len(label) > 28:
            label = label[:26] + "..."
        safe_label = html.escape(label, quote=True)

        svg_lines.append(
            f'  <text x="{left_margin - 10}" y="{y + bar_height / 2}" class="label">{safe_label}</text>'
        )
        svg_lines.append(
            f'  <rect x="{left_margin}" y="{y}" width="{w:.1f}" height="{bar_height}" fill="{color}" rx="3" />'
        )
        svg_lines.append(
            f'  <text x="{left_margin + w + 6}" y="{y + bar_height / 2}" class="val">{val:.1f}</text>'
        )

    svg_lines.append("</svg>")
    return "\n".join(svg_lines)


def main():
    parser = argparse.ArgumentParser(
        description="Compute expression metrics, Yanai Tau specificity index, and organ clustering."
    )
    parser.add_argument("--input_json", "-i", required=True, help="Input JSON file from get-median-expression")
    parser.add_argument("--gene_symbol", "-g", default="Gene", help="HGNC gene symbol")
    parser.add_argument("--gencode_id", "-c", default="", help="Versioned GENCODE ID")
    parser.add_argument("--output_json", "-o", help="Path to save enriched JSON metrics")
    parser.add_argument("--output_html", help="Path to save HTML / SVG chart fragment")

    args = parser.parse_args()

    try:
        input_path = gtex_cli.validate_path_arg(args.input_json, "--input_json")
        out_json = (
            gtex_cli.validate_path_arg(args.output_json, "--output_json")
            if args.output_json is not None
            else None
        )
        out_html = (
            gtex_cli.validate_path_arg(args.output_html, "--output_html")
            if args.output_html is not None
            else None
        )

        with open(input_path, "r", encoding="utf-8-sig") as f:
            raw_payload = json.load(f)
        if isinstance(raw_payload, dict):
            records = raw_payload.get("data", [])
            requested_tissues = raw_payload.get("requested_tissues")
        else:
            records = raw_payload
            requested_tissues = None

        ontology = load_ontology()
        enriched = process_expression_data(
            records,
            ontology,
            gene_symbol=args.gene_symbol,
            gencode_id=args.gencode_id,
            requested_tissues=requested_tissues
        )

        if out_json is not None:
            gtex_cli.write_text_atomic(out_json, json.dumps(enriched, indent=2, allow_nan=False))
            logger.info("Enriched expression metrics saved to %s", out_json)

        if out_html is not None:
            svg = render_svg_chart(enriched)
            html_snippet = f"""<div class="p-4 border rounded-lg bg-white dark:bg-slate-900">
{svg}
</div>"""
            gtex_cli.write_text_atomic(out_html, html_snippet)
            logger.info("Chart fragment saved to %s", out_html)

        if out_json is None and out_html is None:
            print(json.dumps(enriched, indent=2, allow_nan=False))

    except Exception as e:
        logger.error("Expression visualization failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
