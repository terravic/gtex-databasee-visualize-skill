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
import html
import json
import logging
import math
import pathlib
import sys

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import gtex_cli

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("visualize_eqtl")

MAX_NEG_LOG10_P = 300.0  # Cap underflow when p-value is 0 or subnormal
EQTL_SIGNIFICANCE_THRESHOLD = 1e-5

find_workspace_root = gtex_cli.find_workspace_root


def load_ontology() -> dict:
    """Load canonical tissue mapping dictionary."""
    return gtex_cli.load_tissue_ontology()


def _empty_variant_record() -> dict:
    return {"chromosome": "", "position": 0, "ref": "", "alt": "", "build": ""}


def parse_variant_id(variant_id: str | None) -> dict:
    """Parse canonical GTEx variant identifier (e.g., chr6_31575200_C_T_b38)."""
    if not isinstance(variant_id, str) or not variant_id:
        return _empty_variant_record()
    parts = variant_id.split("_")
    if len(parts) < 4:
        return _empty_variant_record()
    try:
        pos = int(parts[1])
    except ValueError:
        pos = 0
    return {
        "chromosome": parts[0],
        "position": pos,
        "ref": parts[2],
        "alt": parts[3],
        "build": parts[4] if len(parts) > 4 else "b38",
    }


def calculate_neg_log10(p_val: float) -> float:
    """Calculate -log10(p-value) safely avoiding math domain errors."""
    if isinstance(p_val, bool) or not isinstance(p_val, (int, float)) or not math.isfinite(p_val) or p_val < 0.0:
        raise ValueError(f"Invalid p-value: {p_val!r}")
    if p_val == 0.0:
        return MAX_NEG_LOG10_P
    if p_val >= 1.0:
        return 0.0
    return min(MAX_NEG_LOG10_P, round(-math.log10(p_val), 4))


def _parse_tss_distance(raw_tss, pos_v: int, default_start: int) -> int:
    if raw_tss is None:
        return int(pos_v - default_start) if default_start else 0
    return gtex_cli.parse_int(raw_tss, "tssDistance")


def _classify_effect_direction(nes: float) -> str:
    if nes > 0:
        return "positive"
    if nes < 0:
        return "negative"
    return "neutral"


def _normalize_eqtl_record(
    raw_record: dict,
    ontology: dict,
    default_chrom: str,
    default_start: int,
) -> dict:
    if not isinstance(raw_record, dict):
        raise ValueError(f"Expected dict eQTL record, got {type(raw_record).__name__}")

    raw_vid = raw_record.get("variantId")
    vid = "" if raw_vid is None else str(raw_vid)
    parsed_v = parse_variant_id(vid)

    p_val = gtex_cli.parse_finite_float(raw_record.get("pValue"), "pValue", default=1.0)
    neg_log10 = calculate_neg_log10(p_val)
    nes = gtex_cli.parse_finite_float(raw_record.get("nes"), "nes", default=0.0)
    maf = gtex_cli.parse_finite_float(raw_record.get("maf"), "maf", default=0.0, min_value=0.0)

    raw_tid = raw_record.get("tissueSiteDetailId")
    tid = "" if raw_tid is None else str(raw_tid).strip()
    tissue_meta = ontology.get(tid, {})

    chrom_v = parsed_v["chromosome"] or default_chrom
    pos_v = parsed_v["position"] if parsed_v["chromosome"] else default_start

    return {
        "variant_id": vid,
        "rs_id": str(raw_record.get("snpId") or raw_record.get("rsId") or vid),
        "gene_symbol": "" if raw_record.get("geneSymbol") is None else str(raw_record.get("geneSymbol")),
        "gencode_id": "" if raw_record.get("gencodeId") is None else str(raw_record.get("gencodeId")),
        "chromosome": chrom_v,
        "position": pos_v,
        "ref_allele": parsed_v["ref"],
        "alt_allele": parsed_v["alt"],
        "tissue_id": tid,
        "tissue_name": tissue_meta.get("name", tid.replace("_", " ")),
        "tissue_color": tissue_meta.get("color", "#2563eb"),
        "organ_system": tissue_meta.get("organ_system", "Other"),
        "p_value": p_val,
        "neg_log10_p_value": neg_log10,
        "nes": round(nes, 4),
        "effect_direction": _classify_effect_direction(nes),
        "tss_distance": _parse_tss_distance(raw_record.get("tssDistance"), pos_v, default_start),
        "maf": round(maf, 4),
        "is_lead": False,
    }


def process_eqtl_data(
    records: list[dict],
    ontology: dict,
    default_chrom: str = "",
    default_start: int = 0,
) -> dict:
    """Transform raw eQTL records into structured analytical dataset."""
    if not isinstance(records, list):
        raise ValueError(f"eQTL records must be a list, got {type(records).__name__}")

    parsed_records = []
    # Track lead variant per tissue in a single pass (minimal p-value, tie-broken by larger |NES|)
    lead_by_tissue: dict[str, tuple[tuple[float, float], dict]] = {}

    for raw_record in records:
        record = _normalize_eqtl_record(raw_record, ontology, default_chrom, default_start)
        parsed_records.append(record)
        tid = record["tissue_id"]
        rank_key = (record["p_value"], -abs(record["nes"]))
        if tid not in lead_by_tissue or rank_key < lead_by_tissue[tid][0]:
            lead_by_tissue[tid] = (rank_key, record)

    for _, lead_record in lead_by_tissue.values():
        lead_record["is_lead"] = True

    parsed_records.sort(key=lambda x: (x["p_value"], -abs(x["nes"])))
    lead_variants = [r for r in parsed_records if r["is_lead"]]

    return {
        "total_records": len(parsed_records),
        "lead_variant_count": len(lead_variants),
        "tissues_with_eqtls": len(lead_by_tissue),
        "records": parsed_records,
        "lead_variants": lead_variants,
    }


def render_volcano_svg(data: dict) -> str:
    """Render a standalone SVG volcano plot (NES vs -log10 p-value)."""
    records = data.get("records", [])
    if not records:
        return '<svg xmlns="http://www.w3.org/2000/svg"><text>No eQTL association records available</text></svg>'

    w = 700
    h = 380
    pad_left = 60
    pad_right = 30
    pad_top = 40
    pad_bottom = 50

    plot_w = w - pad_left - pad_right
    plot_h = h - pad_top - pad_bottom

    max_p = max(max(r["neg_log10_p_value"] for r in records), 10.0) * 1.1
    max_abs_nes = max(max(abs(r["nes"]) for r in records), 1.0) * 1.15

    sig_threshold = -math.log10(EQTL_SIGNIFICANCE_THRESHOLD)
    thresh_y = pad_top + plot_h - (sig_threshold / max_p) * plot_h

    def scale_x(nes_val):
        return pad_left + ((nes_val + max_abs_nes) / (2 * max_abs_nes)) * plot_w

    def scale_y(pval_log):
        return pad_top + plot_h - (pval_log / max_p) * plot_h

    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" class="w-full h-auto font-sans">',
        '  <style>',
        '    .axis { stroke: var(--border-color, #cbd5e1); stroke-width: 1; }',
        '    .thresh { stroke: #ef4444; stroke-width: 1; stroke-dasharray: 4,4; }',
        '    .label { font-size: 11px; fill: var(--text-muted, #64748b); text-anchor: middle; }',
        '    .title { font-size: 13px; font-weight: 600; fill: var(--text-main, #0f172a); text-anchor: middle; }',
        '  </style>',
        f'  <text x="{w / 2}" y="24" class="title">cis-eQTL Volcano Distribution (NES vs -log10 p-value)</text>',
        f'  <line x1="{pad_left}" y1="{pad_top + plot_h}" x2="{pad_left + plot_w}" y2="{pad_top + plot_h}" class="axis" />',
        f'  <line x1="{pad_left}" y1="{pad_top}" x2="{pad_left}" y2="{pad_top + plot_h}" class="axis" />',
        f'  <line x1="{pad_left}" y1="{thresh_y}" x2="{pad_left + plot_w}" y2="{thresh_y}" class="thresh" />',
        f'  <text x="{pad_left + plot_w - 5}" y="{thresh_y - 4}" fill="#ef4444" font-size="9" text-anchor="end">p = 1e-5</text>'
    ]

    for r in records:
        cx = scale_x(r["nes"])
        cy = scale_y(r["neg_log10_p_value"])
        color = html.escape(str(r.get("tissue_color", "#2563eb")), quote=True)
        rs_id = html.escape(str(r["rs_id"]), quote=True)
        tissue_name = html.escape(str(r["tissue_name"]), quote=True)
        radius = 5 if r.get("is_lead") else 3
        stroke = ' stroke="#0f172a" stroke-width="1.5"' if r.get("is_lead") else ""
        svg.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius}" fill="{color}" opacity="0.8"{stroke}>')
        svg.append(f'    <title>{rs_id} ({tissue_name}): NES={r["nes"]}, p={r["p_value"]:.2e}</title>')
        svg.append('  </circle>')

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

    try:
        input_path = gtex_cli.validate_path_arg(args.eqtl_json, "--eqtl_json")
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
        records = raw_payload.get("data", []) if isinstance(raw_payload, dict) else raw_payload

        ontology = load_ontology()
        processed = process_eqtl_data(records, ontology)

        if out_json is not None:
            gtex_cli.write_text_atomic(out_json, json.dumps(processed, indent=2, allow_nan=False))
            logger.info("Processed eQTL dataset saved to %s", out_json)

        if out_html is not None:
            svg = render_volcano_svg(processed)
            html_snippet = f"""<div class="p-4 border rounded-lg bg-white dark:bg-slate-900">
{svg}
</div>"""
            gtex_cli.write_text_atomic(out_html, html_snippet)
            logger.info("Volcano plot chart fragment saved to %s", out_html)

        if out_json is None and out_html is None:
            print(json.dumps(processed, indent=2, allow_nan=False))

    except Exception as e:
        logger.error("eQTL visualization failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
