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

"""Standalone interactive HTML dashboard generator with physics organ constellation."""

import argparse
from datetime import datetime, timezone
import json
import logging
import math
import os
import pathlib
import sys

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("generate_dashboard")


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


def calculate_tau(expression_values: list[float]) -> float:
    n = len(expression_values)
    if n <= 1:
        return 0.0
    x_max = max(expression_values)
    if x_max <= 0.0:
        return 0.0
    total = sum(1.0 - (val / x_max) for val in expression_values)
    return round(float(total / (n - 1)), 4)


def classify_tau(tau: float) -> str:
    if tau >= 0.85:
        return "Highly Tissue-Specific"
    elif tau >= 0.50:
        return "Moderately Selective"
    else:
        return "Ubiquitous / Broadly Expressed"


def calculate_dynamic_ratio(expression_values: list[float]) -> float:
    non_zeros = sorted([v for v in expression_values if v > 0.0])
    if not non_zeros:
        return 0.0
    mid = len(non_zeros) // 2
    median_val = non_zeros[mid] if len(non_zeros) % 2 == 1 else (non_zeros[mid - 1] + non_zeros[mid]) / 2.0
    if median_val <= 0.0:
        return 0.0
    return round(float(max(expression_values) / median_val), 2)


def assemble_dashboard_payload(
    gene_data: dict,
    expression_data: dict,
    eqtl_data: dict | None = None,
    region_eqtl_data: dict | None = None,
    ontology: dict | None = None
) -> dict:
    if ontology is None:
        ontology = load_ontology()

    # 1. Parse gene metadata
    gene_records = gene_data.get("data", []) if isinstance(gene_data, dict) else gene_data
    gene_info = gene_records[0] if (gene_records and isinstance(gene_records, list)) else {}
    gene_symbol = gene_info.get("geneSymbol") or gene_info.get("geneSymbolUpper") or "GENE"
    gencode_id = gene_info.get("gencodeId") or ""
    gene_desc = gene_info.get("description", "Human Gene Locus")
    gene_type = gene_info.get("geneType", "protein_coding")
    chrom = gene_info.get("chromosome", "chr1")
    start_pos = gene_info.get("start", 0)
    end_pos = gene_info.get("end", 0)
    strand = gene_info.get("strand", "+")

    # 2. Parse expression
    expr_records = expression_data.get("data", []) if isinstance(expression_data, dict) else expression_data
    raw_by_tissue = {}
    for r in expr_records:
        tid = r.get("tissueSiteDetailId")
        if tid:
            raw_by_tissue[tid] = float(r.get("median", 0.0))

    enriched_tissues = []
    tau_vals = []
    for tid, meta in ontology.items():
        val = raw_by_tissue.get(tid, 0.0)
        tau_vals.append(val)
        log2_val = round(math.log2(val + 1.0), 4)
        enriched_tissues.append({
            "tissue_id": tid,
            "tissue_name": meta.get("name", tid.replace("_", " ")),
            "organ_system": meta.get("organ_system", "Other"),
            "uberon_id": meta.get("uberon_id", ""),
            "color": meta.get("color", "#2563eb"),
            "median_tpm": round(val, 4),
            "log2_tpm": log2_val
        })

    for tid, val in raw_by_tissue.items():
        if tid not in ontology:
            tau_vals.append(val)
            enriched_tissues.append({
                "tissue_id": tid,
                "tissue_name": tid.replace("_", " "),
                "organ_system": "Other",
                "uberon_id": "",
                "color": "#64748b",
                "median_tpm": round(val, 4),
                "log2_tpm": round(math.log2(val + 1.0), 4)
            })

    enriched_tissues.sort(key=lambda x: (-x["median_tpm"], x["tissue_name"]))
    for rank_idx, item in enumerate(enriched_tissues, start=1):
        item["rank"] = rank_idx

    tau_score = calculate_tau(tau_vals)
    tau_category = classify_tau(tau_score)
    dynamic_ratio = calculate_dynamic_ratio(tau_vals)
    max_tpm = enriched_tissues[0]["median_tpm"] if enriched_tissues else 0.0
    top_tissue = enriched_tissues[0]["tissue_name"] if enriched_tissues else "None"
    active_tissues = sum(1 for v in tau_vals if v >= 0.1)

    # 3. Organ systems aggregation
    organs_map = {}
    for item in enriched_tissues:
        os_name = item["organ_system"]
        if os_name not in organs_map:
            organs_map[os_name] = {
                "values": [],
                "tissues": [],
                "color": item["color"]
            }
        organs_map[os_name]["values"].append(item["median_tpm"])
        organs_map[os_name]["tissues"].append(item["tissue_name"])

    organ_systems = []
    for os_name, info in organs_map.items():
        s_vals = sorted(info["values"])
        n = len(s_vals)
        med = s_vals[n // 2] if n % 2 == 1 else (s_vals[n // 2 - 1] + s_vals[n // 2]) / 2.0
        organ_systems.append({
            "name": os_name,
            "median_tpm": round(med, 4),
            "max_tpm": round(max(s_vals), 4),
            "tissue_count": n,
            "tissues": info["tissues"],
            "color": info["color"]
        })
    organ_systems.sort(key=lambda x: -x["median_tpm"])

    # 4. Parse eQTLs
    raw_eqtls = []
    if eqtl_data:
        raw_eqtls.extend(eqtl_data.get("data", []) if isinstance(eqtl_data, dict) else eqtl_data)
    if region_eqtl_data:
        raw_eqtls.extend(region_eqtl_data.get("data", []) if isinstance(region_eqtl_data, dict) else region_eqtl_data)

    parsed_eqtls = []
    eqtl_by_tissue = {}
    for r in raw_eqtls:
        vid = r.get("variantId", "")
        parts = vid.split("_")
        chrom_v = parts[0] if len(parts) >= 4 else chrom
        try:
            pos_v = int(parts[1]) if len(parts) >= 4 else start_pos
        except ValueError:
            pos_v = start_pos

        p_val = float(r.get("pValue", 1.0))
        neg_log10 = 300.0 if p_val <= 0.0 else round(-math.log10(min(p_val, 1.0)), 4)
        nes = float(r.get("nes", 0.0))
        tid = r.get("tissueSiteDetailId", "")
        meta = ontology.get(tid, {})

        item = {
            "variant_id": vid,
            "rs_id": r.get("snpId") or r.get("rsId") or vid,
            "chromosome": chrom_v,
            "position": pos_v,
            "tissue_id": tid,
            "tissue_name": meta.get("name", tid.replace("_", " ")),
            "tissue_color": meta.get("color", "#2563eb"),
            "organ_system": meta.get("organ_system", "Other"),
            "p_value": p_val,
            "neg_log10_p_value": neg_log10,
            "nes": round(nes, 4),
            "effect_direction": "positive" if nes > 0 else "negative",
            "tss_distance": r.get("tssDistance", 0),
            "maf": r.get("maf", 0.0),
            "is_lead": False
        }
        parsed_eqtls.append(item)
        if tid not in eqtl_by_tissue:
            eqtl_by_tissue[tid] = []
        eqtl_by_tissue[tid].append(item)

    for tid, recs in eqtl_by_tissue.items():
        if recs:
            best = min(recs, key=lambda x: (x["p_value"], -abs(x["nes"])))
            best["is_lead"] = True

    parsed_eqtls.sort(key=lambda x: x["p_value"])
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    return {
        "metadata": {
            "gene_symbol": gene_symbol,
            "gencode_id": gencode_id,
            "gene_name": gene_desc,
            "gene_type": gene_type,
            "chromosome": chrom,
            "start": start_pos,
            "end": end_pos,
            "strand": strand,
            "dataset": "gtex_v10",
            "gencode_version": "v39",
            "generated_at": now_utc
        },
        "metrics": {
            "tau_index": tau_score,
            "specificity_category": tau_category,
            "dynamic_ratio": dynamic_ratio,
            "max_tpm": max_tpm,
            "top_tissue": top_tissue,
            "active_tissue_count": active_tissues,
            "total_tissues": len(enriched_tissues),
            "total_eqtls": len(parsed_eqtls)
        },
        "expression": enriched_tissues,
        "organ_systems": organ_systems,
        "eqtls": parsed_eqtls,
        "citation": {
            "text": "The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318-1330 (2020). doi:10.1126/science.aaz1776",
            "disclaimer": "GTEx expression baselines and eQTL regulatory associations are derived from post-mortem adult human donor tissues, represent baseline normal expression, and are intended strictly for scientific research purposes rather than clinical diagnostic or medical decision-making."
        }
    }


def generate_dashboard_html(payload: dict, title: str | None = None) -> str:
    """Construct complete self-contained HTML dashboard with dynamic SVG physics rendering."""
    json_island = json.dumps(payload)
    gene_symbol = payload["metadata"]["gene_symbol"]
    gencode_id = payload["metadata"]["gencode_id"]
    page_title = title or f"GTEx Expression & Regulatory Atlas - {gene_symbol}"

    tmpl = """<!DOCTYPE html>
<html lang="en" class="dark">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>__PAGE_TITLE__</title>
  <style>
    :root {
      --bg-main: #f8fafc;
      --bg-card: #ffffff;
      --border-color: #e2e8f0;
      --text-main: #0f172a;
      --text-muted: #64748b;
      --accent: #2563eb;
      --viewport-bg: #f1f5f9;
    }
    html.dark {
      --bg-main: #0b0f19;
      --bg-card: #131b2e;
      --border-color: #1e293b;
      --text-main: #f8fafc;
      --text-muted: #94a3b8;
      --accent: #3b82f6;
      --viewport-bg: #090d16;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      background-color: var(--bg-main);
      color: var(--text-main);
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
      transition: background-color 0.2s ease, color 0.2s ease;
      padding: 1.5rem;
    }
    .max-w-7xl { max-width: 80rem; margin-left: auto; margin-right: auto; }
    .space-y-6 > * + * { margin-top: 1.5rem; }
    .space-y-4 > * + * { margin-top: 1rem; }
    .space-y-3 > * + * { margin-top: 0.75rem; }
    .space-y-1 > * + * { margin-top: 0.25rem; }
    .space-x-6 > * + * { margin-left: 1.5rem; }
    .card {
      background-color: var(--bg-card);
      border: 1px solid var(--border-color);
      border-radius: 0.5rem;
    }
    .p-6 { padding: 1.5rem; }
    .p-5 { padding: 1.25rem; }
    .p-4 { padding: 1rem; }
    .p-3 { padding: 0.75rem; }
    .p-2\\.5 { padding: 0.625rem; }
    .px-3 { padding-left: 0.75rem; padding-right: 0.75rem; }
    .py-1\\.5 { padding-top: 0.375rem; padding-bottom: 0.375rem; }
    .px-2\\.5 { padding-left: 0.625rem; padding-right: 0.625rem; }
    .py-1 { padding-top: 0.25rem; padding-bottom: 0.25rem; }
    .py-0\\.5 { padding-top: 0.125rem; padding-bottom: 0.125rem; }
    .pb-3 { padding-bottom: 0.75rem; }
    .flex { display: flex; }
    .flex-wrap { flex-wrap: wrap; }
    .items-center { align-items: center; }
    .items-baseline { align-items: baseline; }
    .justify-between { justify-content: space-between; }
    .gap-4 { gap: 1rem; }
    .gap-3 { gap: 0.75rem; }
    .gap-2 { gap: 0.5rem; }
    .gap-1 { gap: 0.25rem; }
    .grid { display: grid; }
    .grid-cols-2 { grid-template-columns: repeat(2, minmax(0, 1fr)); }
    @media (min-width: 768px) {
      .md\\:flex-row { flex-direction: row; }
      .md\\:items-center { align-items: center; }
      .md\\:justify-between { justify-content: space-between; }
      .md\\:grid-cols-5 { grid-template-columns: repeat(5, minmax(0, 1fr)); }
      .md\\:grid-cols-3 { grid-template-columns: repeat(3, minmax(0, 1fr)); }
    }
    .text-2xl { font-size: 1.5rem; line-height: 2rem; }
    .text-xl { font-size: 1.25rem; line-height: 1.75rem; }
    .text-lg { font-size: 1.125rem; line-height: 1.75rem; }
    .text-sm { font-size: 0.875rem; line-height: 1.25rem; }
    .text-xs { font-size: 0.75rem; line-height: 1rem; }
    .font-bold { font-weight: 700; }
    .font-semibold { font-weight: 600; }
    .font-medium { font-weight: 500; }
    .font-black { font-weight: 900; }
    .font-mono { font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; }
    .uppercase { text-transform: uppercase; }
    .tracking-wider { letter-spacing: 0.05em; }
    .tracking-tight { letter-spacing: -0.025em; }
    .rounded-full { border-radius: 9999px; }
    .rounded-lg { border-radius: 0.5rem; }
    .rounded { border-radius: 0.25rem; }
    .border-b { border-bottom: 1px solid var(--border-color); }
    .border { border: 1px solid var(--border-color); }
    .hidden { display: none !important; }
    .w-full { width: 100%; }
    .h-auto { height: auto; }
    .block { display: block; }
    .relative { position: relative; }
    .absolute { position: absolute; }
    .overflow-x-auto { overflow-x: auto; }
    .overflow-hidden { overflow: hidden; }
    .text-right { text-align: right; }
    .text-center { text-align: center; }
    .text-left { text-align: left; }
    .bg-blue-600 { background-color: #2563eb; color: #ffffff; border: none; cursor: pointer; }
    .bg-slate-200 { background-color: var(--border-color); color: var(--text-main); border: none; cursor: pointer; }
    .text-blue-600 { color: #2563eb; }
    .text-purple-600 { color: #9333ea; }
    .text-emerald-600 { color: #059669; }
    .text-rose-600 { color: #e11d48; }
    .text-slate-500, .text-slate-400 { color: var(--text-muted); }
    .tab-active {
      border-bottom: 2px solid var(--accent);
      color: var(--accent);
      font-weight: 600;
      background: transparent;
      border-top: none; border-left: none; border-right: none;
      cursor: pointer;
    }
    .tab-inactive {
      border-bottom: 2px solid transparent;
      color: var(--text-muted);
      background: transparent;
      border-top: none; border-left: none; border-right: none;
      cursor: pointer;
    }
    .tab-inactive:hover {
      color: var(--text-main);
    }
    #physics-viewport {
      background-color: var(--viewport-bg);
      cursor: grab;
      border-radius: 0.375rem;
      touch-action: none;
    }
    #physics-viewport:active {
      cursor: grabbing;
    }
    table { border-collapse: collapse; width: 100%; }
    th, td { border-bottom: 1px solid var(--border-color); padding: 0.65rem 0.75rem; }
  </style>
</head>
<body class="min-h-screen">

  <!-- EMBEDDED DATA ISLAND -->
  <script id="gtex-dashboard-data" type="application/json">
__JSON_ISLAND__
  </script>

  <div class="max-w-7xl space-y-6">

    <!-- HEADER SECTION -->
    <header class="card p-6">
      <div class="flex flex-wrap items-center justify-between gap-4">
        <div>
          <div class="flex items-center gap-3">
            <h1 class="text-2xl font-bold tracking-tight" style="margin:0;">__GENE_SYMBOL__</h1>
            <span class="px-2.5 py-0.5 text-xs font-medium rounded-full border">
              __GENE_TYPE__
            </span>
            <span id="header-tau-badge" class="px-2.5 py-0.5 text-xs font-semibold rounded-full border">
              __TAU_CATEGORY__
            </span>
          </div>
          <p class="text-sm text-slate-500" style="margin: 0.35rem 0 0 0;">
            __GENE_NAME__ | GENCODE: <span class="font-mono text-xs">__GENCODE_ID__</span> | Coordinates: <span class="font-mono text-xs">__COORDINATES__</span>
          </p>
        </div>
        <div class="flex items-center gap-4">
          <button id="theme-toggle-btn" class="p-2.5 rounded-lg border bg-slate-200" onclick="toggleTheme()" aria-label="Toggle theme">
            <svg id="theme-icon-sun" class="hidden" width="16" height="16" xmlns="http://www.w3.org/2000/svg" fill="none" viewBox="0 0 24 24" stroke="currentColor" stroke-width="2">
              <circle cx="12" cy="12" r="5" fill="currentColor"></circle>
              <line x1="12" y1="1" x2="12" y2="3"></line>
              <line x1="12" y1="21" x2="12" y2="23"></line>
              <line x1="4.22" y1="4.22" x2="5.64" y2="5.64"></line>
              <line x1="18.36" y1="18.36" x2="19.78" y2="19.78"></line>
              <line x1="1" y1="12" x2="3" y2="12"></line>
              <line x1="21" y1="12" x2="23" y2="12"></line>
              <line x1="4.22" y1="19.78" x2="5.64" y2="18.36"></line>
              <line x1="18.36" y1="5.64" x2="19.78" y2="4.22"></line>
            </svg>
            <svg id="theme-icon-moon" class="hidden" width="16" height="16" xmlns="http://www.w3.org/2000/svg" fill="none" viewBox="0 0 24 24" stroke="currentColor" stroke-width="2">
              <path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z" fill="currentColor"></path>
            </svg>
          </button>
          <div class="text-right text-xs text-slate-400">
            <div>Dataset: <span class="font-semibold">__DATASET__</span> (__GENCODE_VER__)</div>
            <div>Generated: __GENERATED_AT__</div>
          </div>
        </div>
      </div>
    </header>

    <!-- KPI CARDS GRID -->
    <section class="grid grid-cols-2 md:grid-cols-5 gap-4">
      <div class="card p-4">
        <div class="text-xs uppercase tracking-wider text-slate-500">Top Expressing Tissue</div>
        <div class="text-lg font-bold" title="__TOP_TISSUE__">__TOP_TISSUE__</div>
        <div class="text-xs text-slate-400">Peak: __MAX_TPM__ TPM</div>
      </div>
      <div class="card p-4">
        <div class="text-xs uppercase tracking-wider text-slate-500">Max Median TPM</div>
        <div class="text-xl font-bold text-blue-600">__MAX_TPM__</div>
        <div class="text-xs text-slate-400">Transcripts Per Million</div>
      </div>
      <div class="card p-4">
        <div class="text-xs uppercase tracking-wider text-slate-500">Tau Specificity Index</div>
        <div class="text-xl font-bold text-purple-600">__TAU_INDEX__</div>
        <div class="text-xs text-slate-400">0.0 (Ubiquitous) - 1.0 (Specific)</div>
      </div>
      <div class="card p-4">
        <div class="text-xs uppercase tracking-wider text-slate-500">Active Tissues</div>
        <div class="text-xl font-bold text-emerald-600">__ACTIVE_TISSUES__ / __TOTAL_TISSUES__</div>
        <div class="text-xs text-slate-400">Median TPM &gt;= 0.1</div>
      </div>
      <div class="card p-4">
        <div class="text-xs uppercase tracking-wider text-slate-500">Significant cis-eQTLs</div>
        <div class="text-xl font-bold text-rose-600">__TOTAL_EQTLS__</div>
        <div class="text-xs text-slate-400">Regulatory Associations</div>
      </div>
    </section>

    <!-- NAVIGATION TABS -->
    <nav class="flex border-b space-x-6 text-sm overflow-x-auto">
      <button id="tab-btn-expression" class="pb-3 tab-active" onclick="switchTab('expression')">
        Expression Atlas (54 Tissues)
      </button>
      <button id="tab-btn-physics" class="pb-3 tab-inactive" onclick="switchTab('physics')">
        Organ Constellation (Physics Network)
      </button>
      <button id="tab-btn-organs" class="pb-3 tab-inactive" onclick="switchTab('organs')">
        Organ System Breakdown
      </button>
      <button id="tab-btn-eqtls" class="pb-3 tab-inactive" onclick="switchTab('eqtls')">
        eQTL Regulatory Landscape
      </button>
      <button id="tab-btn-table" class="pb-3 tab-inactive" onclick="switchTab('table')">
        Data Explorer &amp; Export
      </button>
    </nav>

    <!-- TAB 1: EXPRESSION ATLAS -->
    <section id="tab-content-expression" class="space-y-4">
      <div class="card p-4 flex flex-wrap items-center justify-between gap-4">
        <div class="text-sm font-semibold">
          54-Tissue Quantitative RNA Expression Profile
        </div>
        <div class="flex items-center gap-4 text-xs">
          <div class="flex items-center gap-2">
            <span class="text-slate-500">Scale:</span>
            <button id="scale-linear" class="px-2.5 py-1 rounded bg-blue-600 font-medium" onclick="setScale('linear')">Linear TPM</button>
            <button id="scale-log2" class="px-2.5 py-1 rounded bg-slate-200" onclick="setScale('log2')">log2(TPM + 1)</button>
          </div>
          <div class="flex items-center gap-2">
            <span class="text-slate-500">Sort:</span>
            <button id="sort-val" class="px-2.5 py-1 rounded bg-blue-600 font-medium" onclick="setSort('value')">Expression Value</button>
            <button id="sort-organ" class="px-2.5 py-1 rounded bg-slate-200" onclick="setSort('organ')">Organ System</button>
            <button id="sort-alpha" class="px-2.5 py-1 rounded bg-slate-200" onclick="setSort('alpha')">Alphabetical</button>
          </div>
        </div>
      </div>
      <div class="card p-6 overflow-x-auto">
        <div id="expression-chart-container" class="w-full"></div>
      </div>
    </section>

    <!-- TAB 2: PHYSICS ORGAN CONSTELLATION -->
    <section id="tab-content-physics" class="space-y-4 hidden">
      <div class="card p-4 flex flex-wrap items-center justify-between gap-4">
        <div>
          <div class="text-sm font-semibold">
            Interactive Physics-Driven Organ Constellation
          </div>
          <div class="text-xs text-slate-500">
            Real-time spring-mass physics simulation clustering 54 tissues around 9 anatomical organ hubs. Node radius reflects median expression (TPM). Drag nodes to explore.
          </div>
        </div>
        <div class="flex items-center gap-3 text-xs">
          <select id="physics-organ-filter" class="px-2.5 py-1 rounded border" onchange="filterPhysicsOrgan(this.value)">
            <option value="ALL">All 9 Organ Systems</option>
          </select>
          <button id="physics-pause-btn" class="px-2.5 py-1 rounded bg-slate-200 font-medium" onclick="togglePhysicsSimulation()">
            Pause Physics
          </button>
          <button class="px-2.5 py-1 rounded bg-blue-600 font-medium" onclick="resetPhysicsNetwork()">
            Reset Network
          </button>
        </div>
      </div>
      <div class="card p-4 relative overflow-hidden">
        <svg id="physics-viewport" viewBox="0 0 1000 600" width="1000" height="600" class="w-full h-auto block"></svg>
        <div id="physics-tooltip" class="absolute hidden card p-3 text-xs space-y-1 border" style="pointer-events:none; z-index:20;"></div>
      </div>
    </section>

    <!-- TAB 3: ORGAN SYSTEM BREAKDOWN -->
    <section id="tab-content-organs" class="space-y-4 hidden">
      <div class="card p-4">
        <div class="text-sm font-semibold">
          Hierarchical Clustering across 9 Physiological Organ Systems
        </div>
        <div class="text-xs text-slate-500">
          Median expression aggregated across all representative tissue sites within each physiological system.
        </div>
      </div>
      <div id="organ-systems-grid" class="grid md:grid-cols-3 gap-4"></div>
    </section>

    <!-- TAB 4: eQTL REGULATORY LANDSCAPE -->
    <section id="tab-content-eqtls" class="space-y-4 hidden">
      <div class="card p-4 flex flex-wrap items-center justify-between gap-4">
        <div>
          <div class="text-sm font-semibold">
            cis-eQTL Regulatory Association Map
          </div>
          <div class="text-xs text-slate-500">
            Normalized Effect Size (NES) slope versus statistical significance (-log10 p-value). Lead variants per tissue are highlighted.
          </div>
        </div>
        <div class="text-xs text-slate-400">
          Threshold: p &lt;= 1e-5 (-log10 p &gt;= 5.0)
        </div>
      </div>
      <div class="card p-6 overflow-x-auto">
        <div id="eqtl-volcano-container" class="w-full"></div>
      </div>
    </section>

    <!-- TAB 5: TABULAR EXPLORER & EXPORT -->
    <section id="tab-content-table" class="space-y-4 hidden">
      <div class="card p-4 flex flex-wrap items-center justify-between gap-4">
        <div class="flex items-center gap-3">
          <input type="text" id="table-search" placeholder="Search tissue, variant, or organ..." class="px-3 py-1.5 text-xs rounded border" oninput="renderTable()">
          <select id="table-dataset-select" class="px-3 py-1.5 text-xs rounded border" onchange="renderTable()">
            <option value="expression">54 Tissue Expression Atlas</option>
            <option value="eqtls">cis-eQTL Associations</option>
          </select>
        </div>
        <button class="px-3 py-1.5 text-xs rounded bg-blue-600 font-medium" onclick="exportCSV()">
          Export Table as CSV
        </button>
      </div>
      <div class="card overflow-x-auto">
        <table class="w-full text-left text-xs">
          <thead id="table-thead"></thead>
          <tbody id="table-tbody"></tbody>
        </table>
      </div>
    </section>

    <!-- FOOTER SECTION -->
    <footer class="card p-6 text-xs text-slate-500 space-y-3">
      <div class="font-semibold">Mandatory Academic Citation</div>
      <p>
        __CITATION_TEXT__
      </p>
      <div class="font-semibold">Scientific Non-Clinical Disclaimer</div>
      <p class="text-slate-400">
        __DISCLAIMER_TEXT__
      </p>
    </footer>

  </div>

  <!-- APPLICATION LOGIC & CHARTS ENGINE -->
  <script>
    const gtexData = JSON.parse(document.getElementById("gtex-dashboard-data").textContent);

    let currentTab = "expression";
    let currentScale = "linear";
    let currentSort = "value";
    let isDarkMode = true;

    function initTheme() {
      const stored = localStorage.getItem("gtex_theme");
      if (stored === "light") {
        isDarkMode = false;
        document.documentElement.classList.remove("dark");
      } else {
        isDarkMode = true;
        document.documentElement.classList.add("dark");
      }
      updateThemeIcons();
    }

    function toggleTheme() {
      isDarkMode = !isDarkMode;
      if (isDarkMode) {
        document.documentElement.classList.add("dark");
        localStorage.setItem("gtex_theme", "dark");
      } else {
        document.documentElement.classList.remove("dark");
        localStorage.setItem("gtex_theme", "light");
      }
      updateThemeIcons();
      if (currentTab === "expression") renderExpressionChart();
      if (currentTab === "eqtls") renderEqtlChart();
      if (currentTab === "physics" && physicsInitialized) drawPhysics();
    }

    function updateThemeIcons() {
      const sun = document.getElementById("theme-icon-sun");
      const moon = document.getElementById("theme-icon-moon");
      if (isDarkMode) {
        sun.classList.remove("hidden");
        moon.classList.add("hidden");
      } else {
        sun.classList.add("hidden");
        moon.classList.remove("hidden");
      }
    }

    function switchTab(tabId) {
      currentTab = tabId;
      ["expression", "physics", "organs", "eqtls", "table"].forEach(t => {
        const btn = document.getElementById("tab-btn-" + t);
        const sec = document.getElementById("tab-content-" + t);
        if (t === tabId) {
          btn.className = "pb-3 tab-active";
          sec.classList.remove("hidden");
        } else {
          btn.className = "pb-3 tab-inactive";
          sec.classList.add("hidden");
        }
      });
      if (tabId === "expression") renderExpressionChart();
      if (tabId === "physics") initPhysicsNetwork();
      if (tabId === "organs") renderOrganSystems();
      if (tabId === "eqtls") renderEqtlChart();
      if (tabId === "table") renderTable();
    }

    function setScale(scale) {
      currentScale = scale;
      document.getElementById("scale-linear").className = scale === "linear" ? "px-2.5 py-1 rounded bg-blue-600 font-medium" : "px-2.5 py-1 rounded bg-slate-200";
      document.getElementById("scale-log2").className = scale === "log2" ? "px-2.5 py-1 rounded bg-blue-600 font-medium" : "px-2.5 py-1 rounded bg-slate-200";
      renderExpressionChart();
    }

    function setSort(sortMode) {
      currentSort = sortMode;
      ["value", "organ", "alpha"].forEach(sm => {
        const btn = document.getElementById("sort-" + (sm === "value" ? "val" : sm));
        if (btn) {
          btn.className = sm === sortMode ? "px-2.5 py-1 rounded bg-blue-600 font-medium" : "px-2.5 py-1 rounded bg-slate-200";
        }
      });
      renderExpressionChart();
    }

    function renderExpressionChart() {
      const container = document.getElementById("expression-chart-container");
      let items = [...gtexData.expression];

      if (currentSort === "value") {
        items.sort((a, b) => b.median_tpm - a.median_tpm);
      } else if (currentSort === "organ") {
        items.sort((a, b) => a.organ_system.localeCompare(b.organ_system) || b.median_tpm - a.median_tpm);
      } else if (currentSort === "alpha") {
        items.sort((a, b) => a.tissue_name.localeCompare(b.tissue_name));
      }

      const barHeight = 16;
      const gap = 5;
      const leftMargin = 260;
      const rightMargin = 80;
      const chartWidth = 900;
      const chartHeight = 50 + items.length * (barHeight + gap);
      const plotWidth = chartWidth - leftMargin - rightMargin;

      const maxVal = currentScale === "linear" 
        ? Math.max(...items.map(t => t.median_tpm), 1.0)
        : Math.max(...items.map(t => t.log2_tpm), 1.0);

      let svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + chartWidth + ' ' + chartHeight + '" class="w-full h-auto">';
      svg += '<style>' +
        '.t-label { font-size: 11px; fill: var(--text-main, #0f172a); text-anchor: end; dominant-baseline: middle; }' +
        '.t-val { font-size: 10px; fill: var(--text-muted, #64748b); dominant-baseline: middle; }' +
        '</style>';

      const unitLabel = currentScale === "linear" ? "Median TPM" : "log2(TPM + 1)";
      svg += '<text x="' + leftMargin + '" y="20" font-size="12" font-weight="600" fill="var(--text-muted, #64748b)">Scale: ' + unitLabel + '</text>';

      items.forEach((item, idx) => {
        const y = 35 + idx * (barHeight + gap);
        const val = currentScale === "linear" ? item.median_tpm : item.log2_tpm;
        const w = Math.max(1, (val / maxVal) * plotWidth);
        const color = item.color || "#2563eb";
        const label = item.tissue_name.length > 32 ? item.tissue_name.substring(0, 30) + "..." : item.tissue_name;

        svg += '<text x="' + (leftMargin - 12) + '" y="' + (y + barHeight / 2) + '" class="t-label">' + label + '</text>';
        svg += '<rect x="' + leftMargin + '" y="' + y + '" width="' + w.toFixed(1) + '" height="' + barHeight + '" fill="' + color + '" rx="2">' +
               '<title>' + item.tissue_name + ' (' + item.organ_system + '): ' + item.median_tpm + ' TPM</title>' +
               '</rect>';
        svg += '<text x="' + (leftMargin + w + 8) + '" y="' + (y + barHeight / 2) + '" class="t-val">' + val.toFixed(2) + '</text>';
      });

      svg += '</svg>';
      container.innerHTML = svg;
    }

    // -------------------------------------------------------------
    // PHYSICS ORGAN CONSTELLATION SIMULATION ENGINE
    // -------------------------------------------------------------
    let physicsNodes = [];
    let physicsEdges = [];
    let physicsAnimId = null;
    let physicsInitialized = false;
    let physicsRunning = true;
    let draggedNode = null;
    let hoveredNode = null;
    let selectedOrganFilter = "ALL";
    const VIEWPORT_W = 1000;
    const VIEWPORT_H = 600;

    function initPhysicsNetwork() {
      const viewport = document.getElementById("physics-viewport");
      if (!viewport) return;

      if (!physicsInitialized) {
        const select = document.getElementById("physics-organ-filter");
        select.innerHTML = '<option value="ALL">All 9 Organ Systems</option>';
        (gtexData.organ_systems || []).forEach(os => {
          select.innerHTML += '<option value="' + os.name + '">' + os.name + ' (' + os.tissue_count + ')</option>';
        });

        viewport.addEventListener("mousedown", onViewportMouseDown);
        window.addEventListener("mousemove", onViewportMouseMove);
        window.addEventListener("mouseup", onViewportMouseUp);
        viewport.addEventListener("touchstart", onViewportTouchStart, { passive: false });
        window.addEventListener("touchmove", onViewportTouchMove, { passive: false });
        window.addEventListener("touchend", onViewportTouchEnd);

        setupPhysicsNodes();
        physicsInitialized = true;
      }

      if (!physicsAnimId && physicsRunning) {
        physicsLoop();
      }
    }

    function setupPhysicsNodes() {
      const cx = VIEWPORT_W / 2;
      const cy = VIEWPORT_H / 2;
      physicsNodes = [];
      physicsEdges = [];

      const organSystems = gtexData.organ_systems || [];
      const numOrgans = organSystems.length;

      const hubMap = {};
      organSystems.forEach((os, i) => {
        const angle = (i / numOrgans) * Math.PI * 2;
        const dist = 180;
        const node = {
          id: "hub_" + os.name,
          type: "hub",
          name: os.name,
          organ_system: os.name,
          x: cx + Math.cos(angle) * dist,
          y: cy + Math.sin(angle) * dist,
          vx: 0,
          vy: 0,
          radius: 20 + Math.min(15, os.median_tpm * 0.4),
          color: os.color || "#3b82f6",
          median_tpm: os.median_tpm,
          tissue_count: os.tissue_count,
          mass: 5.0
        };
        physicsNodes.push(node);
        hubMap[os.name] = node;
      });

      (gtexData.expression || []).forEach((t, idx) => {
        const hub = hubMap[t.organ_system];
        const angle = Math.random() * Math.PI * 2;
        const dist = 40 + Math.random() * 60;
        const startX = hub ? hub.x + Math.cos(angle) * dist : cx + (Math.random() - 0.5) * 300;
        const startY = hub ? hub.y + Math.sin(angle) * dist : cy + (Math.random() - 0.5) * 300;

        const radius = Math.max(5, Math.min(22, 5 + t.log2_tpm * 2.8));

        const node = {
          id: "tissue_" + t.tissue_id,
          type: "tissue",
          name: t.tissue_name,
          organ_system: t.organ_system,
          x: startX,
          y: startY,
          vx: (Math.random() - 0.5) * 0.5,
          vy: (Math.random() - 0.5) * 0.5,
          radius: radius,
          color: t.color || "#2563eb",
          median_tpm: t.median_tpm,
          log2_tpm: t.log2_tpm,
          rank: t.rank,
          mass: 1.0 + t.log2_tpm * 0.2
        };
        physicsNodes.push(node);

        if (hub) {
          physicsEdges.push({
            source: node,
            target: hub,
            length: 65 + (54 - t.rank) * 0.5,
            stiffness: 0.04
          });
        }
      });
    }

    function filterPhysicsOrgan(organName) {
      selectedOrganFilter = organName;
      drawPhysics();
    }

    function togglePhysicsSimulation() {
      physicsRunning = !physicsRunning;
      const btn = document.getElementById("physics-pause-btn");
      if (physicsRunning) {
        btn.textContent = "Pause Physics";
        physicsLoop();
      } else {
        btn.textContent = "Resume Physics";
        cancelAnimationFrame(physicsAnimId);
        physicsAnimId = null;
      }
    }

    function resetPhysicsNetwork() {
      setupPhysicsNodes();
      if (!physicsRunning) {
        physicsRunning = true;
        document.getElementById("physics-pause-btn").textContent = "Pause Physics";
      }
      if (!physicsAnimId) physicsLoop();
    }

    function updatePhysics() {
      const cx = VIEWPORT_W / 2;
      const cy = VIEWPORT_H / 2;
      const damping = 0.88;
      const kRepulsion = 1200;
      const kCenterGravity = 0.0015;

      for (let i = 0; i < physicsNodes.length; i++) {
        const n1 = physicsNodes[i];
        if (selectedOrganFilter !== "ALL" && n1.organ_system !== selectedOrganFilter) continue;

        for (let j = i + 1; j < physicsNodes.length; j++) {
          const n2 = physicsNodes[j];
          if (selectedOrganFilter !== "ALL" && n2.organ_system !== selectedOrganFilter) continue;

          const dx = n2.x - n1.x;
          const dy = n2.y - n1.y;
          const distSq = dx * dx + dy * dy || 1;
          const dist = Math.sqrt(distSq);
          const minDist = n1.radius + n2.radius + 6;

          let force = (kRepulsion / distSq);
          if (dist < minDist) {
            force += (minDist - dist) * 0.3;
          }

          const fx = (dx / dist) * force;
          const fy = (dy / dist) * force;

          if (n1 !== draggedNode) {
            n1.vx -= fx / n1.mass;
            n1.vy -= fy / n1.mass;
          }
          if (n2 !== draggedNode) {
            n2.vx += fx / n2.mass;
            n2.vy += fy / n2.mass;
          }
        }
      }

      physicsEdges.forEach(e => {
        if (selectedOrganFilter !== "ALL" && e.source.organ_system !== selectedOrganFilter) return;

        const dx = e.target.x - e.source.x;
        const dy = e.target.y - e.source.y;
        const dist = Math.sqrt(dx * dx + dy * dy) || 1;
        const displacement = dist - e.length;
        const force = displacement * e.stiffness;

        const fx = (dx / dist) * force;
        const fy = (dy / dist) * force;

        if (e.source !== draggedNode) {
          e.source.vx += fx / e.source.mass;
          e.source.vy += fy / e.source.mass;
        }
        if (e.target !== draggedNode) {
          e.target.vx -= fx / e.target.mass;
          e.target.vy -= fy / e.target.mass;
        }
      });

      physicsNodes.forEach(n => {
        if (n === draggedNode) return;
        n.vx += (cx - n.x) * kCenterGravity;
        n.vy += (cy - n.y) * kCenterGravity;
        n.vx *= damping;
        n.vy *= damping;
        n.x += n.vx;
        n.y += n.vy;
        n.x = Math.max(n.radius + 10, Math.min(VIEWPORT_W - n.radius - 10, n.x));
        n.y = Math.max(n.radius + 10, Math.min(VIEWPORT_H - n.radius - 10, n.y));
      });
    }

    function drawPhysics() {
      const viewport = document.getElementById("physics-viewport");
      if (!viewport) return;

      const isDark = document.documentElement.classList.contains("dark");
      const edgeStroke = isDark ? "rgba(148, 163, 184, 0.22)" : "rgba(148, 163, 184, 0.45)";
      let out = "";

      physicsEdges.forEach(e => {
        if (selectedOrganFilter !== "ALL" && e.source.organ_system !== selectedOrganFilter) return;
        out += '<line x1="' + e.source.x.toFixed(1) + '" y1="' + e.source.y.toFixed(1) +
               '" x2="' + e.target.x.toFixed(1) + '" y2="' + e.target.y.toFixed(1) +
               '" stroke="' + edgeStroke + '" stroke-width="1.2" />';
      });

      physicsNodes.forEach(n => {
        const isDimmed = selectedOrganFilter !== "ALL" && n.organ_system !== selectedOrganFilter;
        const alpha = isDimmed ? 0.15 : 1.0;

        if (n.type === "hub") {
          const strokeCol = isDark ? "#ffffff" : "#0f172a";
          out += '<circle cx="' + n.x.toFixed(1) + '" cy="' + n.y.toFixed(1) + '" r="' + n.radius.toFixed(1) +
                 '" fill="' + n.color + '" fill-opacity="' + alpha + '" stroke="' + strokeCol + '" stroke-width="2.5" />';
          out += '<text x="' + n.x.toFixed(1) + '" y="' + (n.y + n.radius + 13).toFixed(1) +
                 '" text-anchor="middle" font-size="10" font-weight="700" fill="' + strokeCol + '" opacity="' + alpha + '">' + n.name + '</text>';
        } else {
          const strokeCol = isDark ? "rgba(255,255,255,0.7)" : "rgba(15,23,42,0.6)";
          const sw = (n === hoveredNode || n === draggedNode) ? 2.5 : 1.0;
          out += '<circle cx="' + n.x.toFixed(1) + '" cy="' + n.y.toFixed(1) + '" r="' + n.radius.toFixed(1) +
                 '" fill="' + n.color + '" fill-opacity="' + alpha + '" stroke="' + strokeCol + '" stroke-width="' + sw + '" />';
          if (n.rank <= 5 && !isDimmed) {
            const lblCol = isDark ? "#cbd5e1" : "#334155";
            out += '<text x="' + n.x.toFixed(1) + '" y="' + (n.y + n.radius + 11).toFixed(1) +
                   '" text-anchor="middle" font-size="9" fill="' + lblCol + '">' + n.name.substring(0, 16) + '</text>';
          }
        }
      });

      viewport.innerHTML = out;
    }

    function physicsLoop() {
      if (physicsRunning) {
        updatePhysics();
        drawPhysics();
        physicsAnimId = requestAnimationFrame(physicsLoop);
      }
    }

    function getViewportCoords(evt) {
      const viewport = document.getElementById("physics-viewport");
      const rect = viewport.getBoundingClientRect();
      const scaleX = VIEWPORT_W / rect.width;
      const scaleY = VIEWPORT_H / rect.height;
      return {
        x: (evt.clientX - rect.left) * scaleX,
        y: (evt.clientY - rect.top) * scaleY,
        clientX: evt.clientX,
        clientY: evt.clientY
      };
    }

    function findNodeAt(x, y) {
      for (let i = physicsNodes.length - 1; i >= 0; i--) {
        const n = physicsNodes[i];
        if (selectedOrganFilter !== "ALL" && n.organ_system !== selectedOrganFilter) continue;
        const dx = n.x - x;
        const dy = n.y - y;
        if (dx * dx + dy * dy <= (n.radius + 4) * (n.radius + 4)) {
          return n;
        }
      }
      return null;
    }

    function onViewportMouseDown(evt) {
      const pos = getViewportCoords(evt);
      const hit = findNodeAt(pos.x, pos.y);
      if (hit) {
        draggedNode = hit;
        hit.vx = 0;
        hit.vy = 0;
      }
    }

    function onViewportMouseMove(evt) {
      const pos = getViewportCoords(evt);
      if (draggedNode) {
        draggedNode.x = pos.x;
        draggedNode.y = pos.y;
        draggedNode.vx = 0;
        draggedNode.vy = 0;
      } else {
        const hit = findNodeAt(pos.x, pos.y);
        hoveredNode = hit;
        const tooltip = document.getElementById("physics-tooltip");
        if (hit) {
          tooltip.classList.remove("hidden");
          tooltip.style.left = (pos.clientX - document.getElementById("tab-content-physics").getBoundingClientRect().left + 15) + "px";
          tooltip.style.top = (pos.clientY - document.getElementById("tab-content-physics").getBoundingClientRect().top + 10) + "px";

          if (hit.type === "hub") {
            tooltip.innerHTML = '<div class="font-bold text-sm" style="color: ' + hit.color + '">' + hit.name + ' (Organ System Hub)</div>' +
                                '<div>Median Expression: <span class="font-mono font-bold">' + hit.median_tpm + ' TPM</span></div>' +
                                '<div>Tissues Connected: <span class="font-mono">' + hit.tissue_count + '</span></div>';
          } else {
            tooltip.innerHTML = '<div class="font-bold text-sm" style="color: ' + hit.color + '">' + hit.name + '</div>' +
                                '<div>Organ System: <span class="font-semibold">' + hit.organ_system + '</span></div>' +
                                '<div>Expression: <span class="font-mono font-bold text-blue-600">' + hit.median_tpm + ' TPM</span> (log2: ' + hit.log2_tpm + ')</div>' +
                                '<div>Rank across 54 tissues: <span class="font-mono font-bold">#' + hit.rank + '</span></div>';
          }
        } else {
          tooltip.classList.add("hidden");
        }
      }
    }

    function onViewportMouseUp() {
      draggedNode = null;
    }

    function onViewportTouchStart(evt) {
      if (evt.touches.length === 1) {
        const touch = evt.touches[0];
        const pos = getViewportCoords(touch);
        const hit = findNodeAt(pos.x, pos.y);
        if (hit) {
          draggedNode = hit;
          hit.vx = 0;
          hit.vy = 0;
          evt.preventDefault();
        }
      }
    }

    function onViewportTouchMove(evt) {
      if (draggedNode && evt.touches.length === 1) {
        const touch = evt.touches[0];
        const pos = getViewportCoords(touch);
        draggedNode.x = pos.x;
        draggedNode.y = pos.y;
        draggedNode.vx = 0;
        draggedNode.vy = 0;
        evt.preventDefault();
      }
    }

    function onViewportTouchEnd() {
      draggedNode = null;
    }

    function renderOrganSystems() {
      const grid = document.getElementById("organ-systems-grid");
      grid.innerHTML = "";
      const systems = gtexData.organ_systems || [];

      systems.forEach(s => {
        const card = document.createElement("div");
        card.className = "card p-5 space-y-3";
        const tissueTags = s.tissues.map(t => '<span class="px-2.5 py-0.5 rounded border text-xs">' + t + '</span>').join("");
        card.innerHTML = 
          '<div class="flex items-center justify-between">' +
            '<h3 class="font-bold text-sm tracking-tight" style="color: ' + s.color + '; margin:0;">' + s.name + '</h3>' +
            '<span class="text-xs px-2.5 py-0.5 rounded border font-mono">' + s.tissue_count + ' tissues</span>' +
          '</div>' +
          '<div class="flex items-baseline gap-2">' +
            '<span class="text-2xl font-black">' + s.median_tpm + '</span>' +
            '<span class="text-xs text-slate-400">System Median TPM</span>' +
          '</div>' +
          '<div class="text-xs text-slate-500">' +
            '<div class="font-semibold text-slate-400">Tissue Sites Included:</div>' +
            '<div class="flex flex-wrap gap-1">' + tissueTags + '</div>' +
          '</div>';
        grid.appendChild(card);
      });
    }

    function renderEqtlChart() {
      const container = document.getElementById("eqtl-volcano-container");
      const eqtls = gtexData.eqtls || [];
      if (eqtls.length === 0) {
        container.innerHTML = '<div class="p-6 text-center text-sm text-slate-400">No significant cis-eQTL associations reported for this locus in GTEx v10.</div>';
        return;
      }

      const w = 850;
      const h = 420;
      const padL = 70;
      const padR = 40;
      const padT = 40;
      const padB = 60;
      const plotW = w - padL - padR;
      const plotH = h - padT - padB;

      const maxP = Math.max(...eqtls.map(e => e.neg_log10_p_value), 10.0) * 1.15;
      const maxNES = Math.max(...eqtls.map(e => Math.abs(e.nes)), 1.0) * 1.2;
      const threshP = 5.0;
      const threshY = padT + plotH - (threshP / maxP) * plotH;

      const scaleX = (nes) => padL + ((nes + maxNES) / (2 * maxNES)) * plotW;
      const scaleY = (lp) => padT + plotH - (lp / maxP) * plotH;

      let svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + w + ' ' + h + '" class="w-full h-auto">';
      svg += '<style>' +
        '.ax-line { stroke: var(--border-color, #cbd5e1); stroke-width: 1; }' +
        '.th-line { stroke: #ef4444; stroke-width: 1.5; stroke-dasharray: 4,4; }' +
        '.ax-lbl { font-size: 11px; fill: var(--text-muted, #64748b); text-anchor: middle; }' +
        '</style>';

      svg += '<line x1="' + padL + '" y1="' + (padT + plotH) + '" x2="' + (padL + plotW) + '" y2="' + (padT + plotH) + '" class="ax-line" />';
      svg += '<line x1="' + padL + '" y1="' + padT + '" x2="' + padL + '" y2="' + (padT + plotH) + '" class="ax-line" />';
      svg += '<line x1="' + scaleX(0) + '" y1="' + padT + '" x2="' + scaleX(0) + '" y2="' + (padT + plotH) + '" stroke="#cbd5e1" stroke-width="1" stroke-dasharray="2,2" />';
      svg += '<line x1="' + padL + '" y1="' + threshY + '" x2="' + (padL + plotW) + '" y2="' + threshY + '" class="th-line" />';
      svg += '<text x="' + (padL + plotW - 6) + '" y="' + (threshY - 6) + '" fill="#ef4444" font-size="10" font-weight="600" text-anchor="end">Significance Threshold (p = 1e-5)</text>';

      eqtls.forEach(e => {
        const cx = scaleX(e.nes);
        const cy = scaleY(e.neg_log10_p_value);
        const col = e.tissue_color || "#2563eb";
        const r = e.is_lead ? 5.5 : 3.5;
        const stroke = e.is_lead ? ' stroke="#0f172a" stroke-width="1.5"' : '';

        const tip = [
          e.rs_id + ' | ' + e.tissue_name,
          'NES: ' + e.nes + ' (Slope)',
          'p-value: ' + e.p_value.toExponential(2) + ' (-log10: ' + e.neg_log10_p_value + ')',
          'TSS Distance: ' + e.tss_distance + ' bp',
          'Lead: ' + e.is_lead
        ].join(String.fromCharCode(10));

        svg += '<circle cx="' + cx.toFixed(1) + '" cy="' + cy.toFixed(1) + '" r="' + r + '" fill="' + col + '" opacity="0.85"' + stroke + '>' +
               '<title>' + tip + '</title>' +
               '</circle>';
      });

      svg += '<text x="' + (padL + plotW / 2) + '" y="' + (h - 18) + '" class="ax-lbl font-semibold">Normalized Effect Size (NES Slope)</text>';
      svg += '<text x="22" y="' + (padT + plotH / 2) + '" class="ax-lbl font-semibold" transform="rotate(-90 22 ' + (padT + plotH / 2) + ')">-log10(p-value)</text>';

      svg += '</svg>';
      container.innerHTML = svg;
    }

    function renderTable() {
      const q = document.getElementById("table-search").value.toLowerCase();
      const dataset = document.getElementById("table-dataset-select").value;
      const thead = document.getElementById("table-thead");
      const tbody = document.getElementById("table-tbody");

      if (dataset === "expression") {
        thead.innerHTML = '<tr><th class="p-3">Rank</th><th class="p-3">Tissue Site</th><th class="p-3">Organ System</th><th class="p-3 text-right">Median TPM</th><th class="p-3 text-right">log2(TPM + 1)</th></tr>';
        const filtered = gtexData.expression.filter(t => 
          t.tissue_name.toLowerCase().includes(q) || 
          t.organ_system.toLowerCase().includes(q)
        );
        tbody.innerHTML = filtered.map(t => 
          '<tr>' +
            '<td class="p-3 font-mono text-slate-400">' + t.rank + '</td>' +
            '<td class="p-3 font-medium">' + t.tissue_name + '</td>' +
            '<td class="p-3"><span class="px-2.5 py-0.5 rounded text-xs" style="background-color: ' + t.color + '20; color: ' + t.color + '">' + t.organ_system + '</span></td>' +
            '<td class="p-3 text-right font-mono font-bold">' + t.median_tpm.toFixed(2) + '</td>' +
            '<td class="p-3 text-right font-mono text-slate-400">' + t.log2_tpm.toFixed(2) + '</td>' +
          '</tr>'
        ).join("");
      } else {
        thead.innerHTML = '<tr><th class="p-3">Variant (rsID)</th><th class="p-3">Tissue Site</th><th class="p-3">Position</th><th class="p-3 text-right">p-value</th><th class="p-3 text-right">-log10(p)</th><th class="p-3 text-right">NES</th><th class="p-3 text-center">Lead</th></tr>';
        const filtered = (gtexData.eqtls || []).filter(e => 
          e.rs_id.toLowerCase().includes(q) || 
          e.tissue_name.toLowerCase().includes(q) ||
          e.variant_id.toLowerCase().includes(q)
        );
        tbody.innerHTML = filtered.map(e => 
          '<tr>' +
            '<td class="p-3 font-mono font-medium">' + e.rs_id + '</td>' +
            '<td class="p-3">' + e.tissue_name + '</td>' +
            '<td class="p-3 font-mono text-slate-400">' + e.chromosome + ':' + e.position + '</td>' +
            '<td class="p-3 text-right font-mono">' + e.p_value.toExponential(2) + '</td>' +
            '<td class="p-3 text-right font-mono font-bold">' + e.neg_log10_p_value.toFixed(2) + '</td>' +
            '<td class="p-3 text-right font-mono font-bold ' + (e.nes > 0 ? 'text-emerald-600' : 'text-rose-600') + '">' + (e.nes > 0 ? '+' : '') + e.nes.toFixed(3) + '</td>' +
            '<td class="p-3 text-center">' + (e.is_lead ? '<span class="px-2.5 py-0.5 rounded border text-xs font-bold">LEAD</span>' : '-') + '</td>' +
          '</tr>'
        ).join("");
      }
    }

    function exportCSV() {
      const dataset = document.getElementById("table-dataset-select").value;
      const NL = String.fromCharCode(10);
      let csv = "";
      if (dataset === "expression") {
        csv = "Rank,Tissue_Site,Organ_System,Median_TPM,Log2_TPM" + NL;
        gtexData.expression.forEach(t => {
          csv += '"' + t.rank + '","' + t.tissue_name + '","' + t.organ_system + '","' + t.median_tpm + '","' + t.log2_tpm + '"' + NL;
        });
      } else {
        csv = "Variant_ID,rsID,Tissue,Chromosome,Position,p_value,neg_log10_p_value,NES,Lead_Variant" + NL;
        (gtexData.eqtls || []).forEach(e => {
          csv += '"' + e.variant_id + '","' + e.rs_id + '","' + e.tissue_name + '","' + e.chromosome + '","' + e.position + '","' + e.p_value + '","' + e.neg_log10_p_value + '","' + e.nes + '","' + e.is_lead + '"' + NL;
        });
      }
      const blob = new Blob([csv], { type: "text/csv;charset=utf-8;" });
      const url = URL.createObjectURL(blob);
      const link = document.createElement("a");
      link.setAttribute("href", url);
      link.setAttribute("download", "gtex_" + gtexData.metadata.gene_symbol + "_" + dataset + ".csv");
      document.body.appendChild(link);
      link.click();
      document.body.removeChild(link);
    }

    initTheme();
    switchTab("expression");
  </script>

</body>
</html>"""

    replacements = {
        "__PAGE_TITLE__": page_title,
        "__JSON_ISLAND__": json_island,
        "__GENE_SYMBOL__": gene_symbol,
        "__GENE_TYPE__": payload["metadata"]["gene_type"],
        "__TAU_CATEGORY__": payload["metrics"]["specificity_category"],
        "__GENE_NAME__": payload["metadata"]["gene_name"],
        "__GENCODE_ID__": gencode_id,
        "__COORDINATES__": f"{payload['metadata']['chromosome']}:{payload['metadata']['start']}-{payload['metadata']['end']} ({payload['metadata']['strand']})",
        "__DATASET__": payload["metadata"]["dataset"],
        "__GENCODE_VER__": payload["metadata"]["gencode_version"],
        "__GENERATED_AT__": payload["metadata"]["generated_at"],
        "__TOP_TISSUE__": payload["metrics"]["top_tissue"],
        "__MAX_TPM__": str(payload["metrics"]["max_tpm"]),
        "__TAU_INDEX__": str(payload["metrics"]["tau_index"]),
        "__ACTIVE_TISSUES__": str(payload["metrics"]["active_tissue_count"]),
        "__TOTAL_TISSUES__": str(payload["metrics"]["total_tissues"]),
        "__TOTAL_EQTLS__": str(payload["metrics"]["total_eqtls"]),
        "__CITATION_TEXT__": payload["citation"]["text"],
        "__DISCLAIMER_TEXT__": payload["citation"]["disclaimer"]
    }

    html_out = tmpl
    for k, v in replacements.items():
        html_out = html_out.replace(k, v)

    return html_out


def main():
    parser = argparse.ArgumentParser(
        description="Compile GTEx expression and eQTL datasets into a self-contained interactive HTML dashboard."
    )
    parser.add_argument("--gene_json", required=True, help="Gene metadata JSON file")
    parser.add_argument("--expression_json", required=True, help="Median expression JSON file")
    parser.add_argument("--eqtl_json", help="Gene cis-eQTL JSON file (optional)")
    parser.add_argument("--region_eqtl_json", help="Regional cis-eQTL JSON file (optional)")
    parser.add_argument("--output", "-o", required=True, help="Target path for generated dashboard.html")
    parser.add_argument("--title", help="Custom dashboard header title")

    args = parser.parse_args()

    try:
        with open(args.gene_json, "r", encoding="utf-8") as f:
            gene_data = json.load(f)
        with open(args.expression_json, "r", encoding="utf-8") as f:
            expression_data = json.load(f)

        eqtl_data = None
        if args.eqtl_json and pathlib.Path(args.eqtl_json).exists():
            with open(args.eqtl_json, "r", encoding="utf-8") as f:
                eqtl_data = json.load(f)

        region_eqtl_data = None
        if args.region_eqtl_json and pathlib.Path(args.region_eqtl_json).exists():
            with open(args.region_eqtl_json, "r", encoding="utf-8") as f:
                region_eqtl_data = json.load(f)

        ontology = load_ontology()
        payload = assemble_dashboard_payload(
            gene_data,
            expression_data,
            eqtl_data=eqtl_data,
            region_eqtl_data=region_eqtl_data,
            ontology=ontology
        )

        html_content = generate_dashboard_html(payload, title=args.title)

        out_path = pathlib.Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(html_content, encoding="utf-8")
        logger.info("Successfully compiled standalone dashboard to %s", out_path)

    except Exception as e:
        logger.error("Failed to generate dashboard: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
