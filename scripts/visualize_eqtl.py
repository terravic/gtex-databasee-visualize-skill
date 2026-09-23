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

"""eQTL statistical transformations, lead variant identification, and volcano / locus mapping."""

import argparse
import json
import logging
import math
import os
import pathlib
import sys

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("visualize_eqtl")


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
    return {}


def parse_variant_id(variant_id: str) -> dict:
    """Parse canonical GTEx variant identifier (e.g., chr6_31575200_C_T_b38)."""
    parts = variant_id.split("_")
    if len(parts) >= 4:
        chrom = parts[0]
        try:
            pos = int(parts[1])
        except ValueError:
            pos = 0
        ref = parts[2]
        alt = parts[3]
        build = parts[4] if len(parts) > 4 else "b38"
        return {"chromosome": chrom, "position": pos, "ref": ref, "alt": alt, "build": build}
    return {"chromosome": "", "position": 0, "ref": "", "alt": "", "build": ""}


def calculate_neg_log10(p_val: float) -> float:
    """Calculate -log10(p-value) safely avoiding math domain errors."""
    if p_val <= 0.0:
        return 300.0  # Cap underflow
    if p_val >= 1.0:
        return 0.0
    return round(-math.log10(p_val), 4)


def process_eqtl_data(records: list[dict], ontology: dict) -> dict:
    """Transform raw eQTL records into structured analytical dataset."""
    parsed_records = []
    by_tissue = {}

    for r in records:
        vid = r.get("variantId", "")
        parsed_v = parse_variant_id(vid)
        p_val = float(r.get("pValue", 1.0))
        nes = float(r.get("nes", 0.0))
        tid = r.get("tissueSiteDetailId", "")
        tissue_meta = ontology.get(tid, {})
        tissue_name = tissue_meta.get("name", tid.replace("_", " "))

        record = {
            "variant_id": vid,
            "rs_id": r.get("snpId") or r.get("rsId") or vid,
            "gene_symbol": r.get("geneSymbol", ""),
            "gencode_id": r.get("gencodeId", ""),
            "chromosome": parsed_v["chromosome"],
            "position": parsed_v["position"],
            "ref_allele": parsed_v["ref"],
            "alt_allele": parsed_v["alt"],
            "tissue_id": tid,
            "tissue_name": tissue_name,
            "tissue_color": tissue_meta.get("color", "#2563eb"),
            "organ_system": tissue_meta.get("organ_system", "Other"),
            "p_value": p_val,
            "neg_log10_p_value": calculate_neg_log10(p_val),
            "nes": round(nes, 4),
            "effect_direction": "positive" if nes > 0 else "negative",
            "tss_distance": r.get("tssDistance", 0),
            "maf": r.get("maf", 0.0),
            "is_lead": False
        }
        parsed_records.append(record)

        if tid not in by_tissue:
            by_tissue[tid] = []
        by_tissue[tid].append(record)

    # Flag lead variant per tissue (minimal p-value)
    for tid, recs in by_tissue.items():
        if recs:
            lead = min(recs, key=lambda x: (x["p_value"], -abs(x["nes"])))
            lead["is_lead"] = True

    # Sort records by statistical significance
    parsed_records.sort(key=lambda x: x["p_value"])

    lead_variants = [r for r in parsed_records if r["is_lead"]]

    return {
        "total_records": len(parsed_records),
        "lead_variant_count": len(lead_variants),
        "tissues_with_eqtls": len(by_tissue),
        "records": parsed_records,
        "lead_variants": lead_variants
    }


def render_volcano_svg(data: dict) -> str:
    """Render a standalone SVG volcano plot (NES vs -log10 p-value)."""
    records = data.get("records", [])
    if not records:
        return "<svg><text>No eQTL association records available</text></svg>"

    w = 700
    h = 380
    pad_left = 60
    pad_right = 30
    pad_top = 40
    pad_bottom = 50

    plot_w = w - pad_left - pad_right
    plot_h = h - pad_top - pad_bottom

    max_p = max((r["neg_log10_p_value"] for r in records), default=10.0)
    max_p = max(max_p, 10.0) * 1.1

    max_abs_nes = max((abs(r["nes"]) for r in records), default=1.0)
    max_abs_nes = max(max_abs_nes, 1.0) * 1.15

    sig_threshold = -math.log10(1e-5)  # 5.0
    thresh_y = pad_top + plot_h - (sig_threshold / max_p) * plot_h

    def scale_x(nes_val):
        return pad_left + ((nes_val + max_abs_nes) / (2 * max_abs_nes)) * plot_w

    def scale_y(pval_log):
        return pad_top + plot_h - (pval_log / max_p) * plot_h

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" class="w-full h-auto font-sans">',
        f'  <style>',
        f'    .axis {{ stroke: var(--border-color, #cbd5e1); stroke-width: 1; }}',
        f'    .thresh {{ stroke: #ef4444; stroke-width: 1; stroke-dasharray: 4,4; }}',
        f'    .label {{ font-size: 11px; fill: var(--text-muted, #64748b); text-anchor: middle; }}',
        f'    .title {{ font-size: 13px; font-weight: 600; fill: var(--text-main, #0f172a); text-anchor: middle; }}',
        f'  </style>',
        f'  <text x="{w / 2}" y="24" class="title">cis-eQTL Volcano Distribution (NES vs -log10 p-value)</text>',
        f'  <line x1="{pad_left}" y1="{pad_top + plot_h}" x2="{pad_left + plot_w}" y2="{pad_top + plot_h}" class="axis" />',
        f'  <line x1="{pad_left}" y1="{pad_top}" x2="{pad_left}" y2="{pad_top + plot_h}" class="axis" />',
        f'  <line x1="{pad_left}" y1="{thresh_y}" x2="{pad_left + plot_w}" y2="{thresh_y}" class="thresh" />',
        f'  <text x="{pad_left + plot_w - 5}" y="{thresh_y - 4}" fill="#ef4444" font-size="9" text-anchor="end">p = 1e-5</text>'
    ]

    for r in records:
        cx = scale_x(r["nes"])
        cy = scale_y(r["neg_log10_p_value"])
        color = r.get("tissue_color", "#2563eb")
        radius = 5 if r.get("is_lead") else 3
        stroke = ' stroke="#0f172a" stroke-width="1.5"' if r.get("is_lead") else ""
        svg.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius}" fill="{color}" opacity="0.8"{stroke}>')
        svg.append(f'    <title>{r["rs_id"]} ({r["tissue_name"]}): NES={r["nes"]}, p={r["p_value"]:.2e}</title>')
        svg.append('  </circle>')

    # Axis Labels
    svg.append(f'  <text x="{pad_left + plot_w / 2}" y="{h - 15}" class="label">Normalized Effect Size (NES)</text>')
    svg.append(
        f'  <text x="18" y="{pad_top + plot_h / 2}" class="label" transform="rotate(-90 18 {pad_top + plot_h / 2})">-log10(p-value)</text>'
    )
    svg.append("</svg>")
    return "\n".join(svg)


def main():
    parser = argparse.ArgumentParser(
        description="Compute eQTL significance metrics, lead variant flags, and volcano plots."
    )
    parser.add_argument("--eqtl_json", "-i", required=True, help="Input eQTL JSON file")
    parser.add_argument("--output_json", "-o", help="Path to save enriched eQTL summary JSON")
    parser.add_argument("--output_html", help="Path to save HTML / SVG chart fragment")

    args = parser.parse_args()

    input_path = pathlib.Path(args.eqtl_json)
    if not input_path.exists():
        logger.error("Input file %s does not exist", input_path)
        sys.exit(1)

    try:
        with open(input_path, "r", encoding="utf-8") as f:
            raw_payload = json.load(f)
        records = raw_payload.get("data", []) if isinstance(raw_payload, dict) else raw_payload

        ontology = load_ontology()
        processed = process_eqtl_data(records, ontology)

        if args.output_json:
            out_json = pathlib.Path(args.output_json)
            out_json.parent.mkdir(parents=True, exist_ok=True)
            out_json.write_text(json.dumps(processed, indent=2), encoding="utf-8")
            logger.info("Processed eQTL dataset saved to %s", out_json)

        if args.output_html:
            svg = render_volcano_svg(processed)
            out_html = pathlib.Path(args.output_html)
            out_html.parent.mkdir(parents=True, exist_ok=True)
            html_snippet = f"""<div class="p-4 border rounded-lg bg-white dark:bg-slate-900">
{svg}
</div>"""
            out_html.write_text(html_snippet, encoding="utf-8")
            logger.info("Volcano plot chart fragment saved to %s", out_html)

        if not args.output_json and not args.output_html:
            print(json.dumps(processed, indent=2))

    except Exception as e:
        logger.error("eQTL visualization failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
