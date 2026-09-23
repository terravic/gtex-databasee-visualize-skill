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
import json
import logging
import math
import os
import pathlib
import sys

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("visualize_expression")


def find_workspace_root() -> pathlib.Path:
    current = pathlib.Path(__file__).resolve().parent
    for p in [current, current.parent, current.parent.parent]:
        if (p / "references").exists() or (p / "SKILL_LICENSES.md").exists():
            return p
    return current.parent


def load_ontology() -> dict:
    candidates = [
        pathlib.Path(__file__).resolve().parent.parent / "references" / "tissue_ontology_mapping.json",
        pathlib.Path(__file__).resolve().parent.parent.parent / "references" / "tissue_ontology_mapping.json",
        find_workspace_root() / "references" / "tissue_ontology_mapping.json",
        find_workspace_root() / "skills" / "gtex_databasee_visualize" / "references" / "tissue_ontology_mapping.json"
    ]
    for c in candidates:
        if c.exists():
            with open(c, "r", encoding="utf-8") as f:
                return json.load(f)
    raise FileNotFoundError(f"tissue_ontology_mapping.json not found in {candidates}")


def calculate_tau(expression_values: list[float]) -> float:
    """Calculate Yanai Tau specificity index across tissue median expression values.

    Formula: tau = sum(1 - (x_i / x_max)) / (N - 1)
    """
    n = len(expression_values)
    if n <= 1:
        return 0.0

    x_max = max(expression_values)
    if x_max <= 0.0:
        return 0.0

    total = sum(1.0 - (val / x_max) for val in expression_values)
    tau = total / (n - 1)
    return round(float(tau), 4)


def classify_tau(tau: float) -> str:
    """Assign classification label based on Yanai Tau score."""
    if tau >= 0.85:
        return "Highly Tissue-Specific"
    elif tau >= 0.50:
        return "Moderately Selective"
    else:
        return "Ubiquitous / Broadly Expressed"


def calculate_dynamic_ratio(expression_values: list[float]) -> float:
    """Calculate maximum TPM divided by median of nonzero TPMs."""
    non_zeros = sorted([v for v in expression_values if v > 0.0])
    if not non_zeros:
        return 0.0

    mid = len(non_zeros) // 2
    if len(non_zeros) % 2 == 1:
        median_nonzero = non_zeros[mid]
    else:
        median_nonzero = (non_zeros[mid - 1] + non_zeros[mid]) / 2.0

    if median_nonzero <= 0.0:
        return 0.0

    return round(float(max(expression_values) / median_nonzero), 2)


def process_expression_data(
    input_records: list[dict],
    ontology: dict,
    gene_symbol: str = "Unknown",
    gencode_id: str = "Unknown"
) -> dict:
    """Enrich median expression records with log2 transforms, organ systems, and metrics."""
    # Build lookup of input records by tissue site detail ID
    raw_by_tissue = {}
    for r in input_records:
        tid = r.get("tissueSiteDetailId")
        if tid:
            raw_by_tissue[tid] = float(r.get("median", 0.0))

    enriched_tissues = []
    values_for_tau = []

    for tid, meta in ontology.items():
        val = raw_by_tissue.get(tid, 0.0)
        values_for_tau.append(val)
        log2_val = round(math.log2(val + 1.0), 4)
        enriched_tissues.append({
            "tissue_id": tid,
            "tissue_name": meta.get("name", tid),
            "organ_system": meta.get("organ_system", "Other"),
            "color": meta.get("color", "#64748B"),
            "uberon_id": meta.get("uberon_id", ""),
            "median_tpm": round(val, 2),
            "log2_tpm": log2_val
        })

    # Sort tissues descending by expression for ranking
    enriched_tissues.sort(key=lambda t: t["median_tpm"], reverse=True)
    for idx, t in enumerate(enriched_tissues, start=1):
        t["rank"] = idx

    # Calculate global metrics
    tau_score = calculate_tau(values_for_tau)
    tau_category = classify_tau(tau_score)
    dynamic_ratio = calculate_dynamic_ratio(values_for_tau)
    max_tpm = enriched_tissues[0]["median_tpm"] if enriched_tissues else 0.0
    top_tissue = enriched_tissues[0]["tissue_name"] if enriched_tissues else "None"
    active_count = sum(1 for v in values_for_tau if v >= 0.1)

    # Organ system level aggregations
    systems_map = {}
    for t in enriched_tissues:
        sys_name = t["organ_system"]
        if sys_name not in systems_map:
            systems_map[sys_name] = {"tissues": [], "values": [], "colors": []}
        systems_map[sys_name]["tissues"].append(t["tissue_name"])
        systems_map[sys_name]["values"].append(t["median_tpm"])
        systems_map[sys_name]["colors"].append(t["color"])

    organ_systems = []
    for sys_name, data in systems_map.items():
        vals = sorted(data["values"])
        mid = len(vals) // 2
        sys_median = vals[mid] if len(vals) % 2 == 1 else (vals[mid - 1] + vals[mid]) / 2.0
        organ_systems.append({
            "name": sys_name,
            "tissue_count": len(data["tissues"]),
            "median_tpm": round(sys_median, 2),
            "max_tpm": round(max(vals), 2) if vals else 0.0,
            "tissues": data["tissues"],
            "primary_color": data["colors"][0] if data["colors"] else "#64748B"
        })

    organ_systems.sort(key=lambda s: s["median_tpm"], reverse=True)

    return {
        "gene_symbol": gene_symbol,
        "gencode_id": gencode_id,
        "metrics": {
            "tau_index": tau_score,
            "specificity_category": tau_category,
            "dynamic_ratio": dynamic_ratio,
            "max_tpm": max_tpm,
            "top_tissue": top_tissue,
            "active_tissue_count": active_count,
            "total_tissues": len(enriched_tissues)
        },
        "expression": enriched_tissues,
        "organ_systems": organ_systems
    }


def render_svg_chart(data: dict) -> str:
    """Render an accessible, responsive SVG horizontal bar chart snippet."""
    tissues = data.get("expression", [])[:25]  # Top 25 for preview snippet
    if not tissues:
        return "<svg><text>No expression data available</text></svg>"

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
        f'  <style>',
        f'    .label {{ font-size: 11px; fill: var(--text-main, #0f172a); text-anchor: end; dominant-baseline: middle; }}',
        f'    .val {{ font-size: 10px; fill: var(--text-muted, #64748b); dominant-baseline: middle; }}',
        f'    .title {{ font-size: 14px; font-weight: 600; fill: var(--text-main, #0f172a); }}',
        f'    .grid {{ stroke: var(--border-color, #e2e8f0); stroke-width: 1; stroke-dasharray: 2,2; }}',
        f'  </style>',
        f'  <text x="{left_margin}" y="22" class="title">{data.get("gene_symbol")} - Median Tissue Expression (TPM)</text>'
    ]

    for idx, t in enumerate(tissues):
        y = top_margin + idx * (bar_height + gap)
        val = t["median_tpm"]
        w = (val / max_val) * plot_width
        color = t.get("color", "#3b82f6")
        label = t["tissue_name"]
        if len(label) > 28:
            label = label[:26] + "..."

        svg_lines.append(
            f'  <text x="{left_margin - 10}" y="{y + bar_height / 2}" class="label">{label}</text>'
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

    input_path = pathlib.Path(args.input_json)
    if not input_path.exists():
        logger.error("Input file %s does not exist", input_path)
        sys.exit(1)

    try:
        with open(input_path, "r", encoding="utf-8") as f:
            raw_payload = json.load(f)
        records = raw_payload.get("data", []) if isinstance(raw_payload, dict) else raw_payload

        ontology = load_ontology()
        enriched = process_expression_data(
            records,
            ontology,
            gene_symbol=args.gene_symbol,
            gencode_id=args.gencode_id
        )

        if args.output_json:
            out_json = pathlib.Path(args.output_json)
            out_json.parent.mkdir(parents=True, exist_ok=True)
            out_json.write_text(json.dumps(enriched, indent=2), encoding="utf-8")
            logger.info("Enriched expression metrics saved to %s", out_json)

        if args.output_html:
            svg = render_svg_chart(enriched)
            out_html = pathlib.Path(args.output_html)
            out_html.parent.mkdir(parents=True, exist_ok=True)
            html_snippet = f"""<div class="p-4 border rounded-lg bg-white dark:bg-slate-900">
{svg}
</div>"""
            out_html.write_text(html_snippet, encoding="utf-8")
            logger.info("Chart fragment saved to %s", out_html)

        if not args.output_json and not args.output_html:
            print(json.dumps(enriched, indent=2))

    except Exception as e:
        logger.error("Expression visualization failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
