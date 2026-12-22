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

"""Standalone interactive HTML dashboard generator adhering strictly to DESIGN.md."""

import argparse
import configparser
from datetime import datetime, timezone
import html
import json
import logging
import os
import pathlib
import re
import subprocess
import sys

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import gtex_cli
import visualize_eqtl
import visualize_expression

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("generate_dashboard")

# Semantic Data Visualization Palette (DESIGN.md Section 5)
PALETTE_TEAL = "#0D9488"     # Primary data series, baseline metrics, structural bonds, nominal nodes
PALETTE_AMBER = "#D97706"    # Secondary data series, warning thresholds, intermediate intensity
PALETTE_INDIGO = "#4F46E5"   # Comparison series, distinct molecular groups, specialized network nodes
PALETTE_EMERALD = "#059669"  # Passing metrics, positive outcomes, validated states
PALETTE_ROSE = "#E11D48"     # Critical alerts, negative trends, threshold violations

SEMANTIC_ORGAN_PALETTE = {
    "Hemic / Immune": PALETTE_ROSE,
    "Respiratory": PALETTE_TEAL,
    "Digestive / Gastrointestinal": PALETTE_AMBER,
    "Adipose / Integumentary": PALETTE_INDIGO,
    "Endocrine": PALETTE_EMERALD,
    "Reproductive": PALETTE_TEAL,
    "Cardiovascular": PALETTE_ROSE,
    "Musculoskeletal": PALETTE_AMBER,
    "Central Nervous System": PALETTE_INDIGO,
    "Other": PALETTE_TEAL,
}

find_workspace_root = gtex_cli.find_workspace_root


def _detect_darwin_theme() -> str:
    proc = subprocess.run(
        ["defaults", "read", "-g", "AppleInterfaceStyle"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=1.5,
        check=False,
    )
    if proc.returncode == 0 and "dark" in proc.stdout.strip().lower():
        return "dark"
    return "light"


def _detect_win32_theme() -> str:
    import winreg  # type: ignore

    key_path = r"Software\Microsoft\Windows\CurrentVersion\Themes\Personalize"
    with winreg.OpenKey(winreg.HKEY_CURRENT_USER, key_path) as key:
        val, _ = winreg.QueryValueEx(key, "AppsUseLightTheme")
        return "light" if int(val) == 1 else "dark"


def _detect_gnome_theme() -> str | None:
    for cmd in (
        ["gsettings", "get", "org.gnome.desktop.interface", "color-scheme"],
        ["gsettings", "get", "org.gnome.desktop.interface", "gtk-theme"],
    ):
        try:
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=1.5,
                check=False,
            )
        except FileNotFoundError:
            return None
        except Exception:
            continue
        out = proc.stdout.strip().lower()
        if proc.returncode != 0 or not out:
            continue
        if "dark" in out:
            return "dark"
        if "light" in out or "default" in out:
            return "light"
    return None


def _detect_kde_theme() -> str | None:
    kde_cfg = pathlib.Path.home() / ".config" / "kdeglobals"
    parser = configparser.ConfigParser(interpolation=None, strict=False)
    try:
        if not parser.read(kde_cfg, encoding="utf-8-sig"):
            return None
    except (OSError, configparser.Error, UnicodeError):
        return None
    scheme = (
        parser.get("General", "ColorScheme", fallback="")
        or parser.get("KDE", "LookAndFeelPackage", fallback="")
    ).strip().lower()
    if "dark" in scheme:
        return "dark"
    return "light" if scheme else None


def _detect_linux_theme() -> str:
    gtk_theme = os.environ.get("GTK_THEME", "").lower()
    if "dark" in gtk_theme:
        return "dark"
    if "light" in gtk_theme:
        return "light"
    return _detect_gnome_theme() or _detect_kde_theme() or "dark"


def detect_host_system_theme() -> str:
    """Detect native host OS appearance preference (macOS, Windows, Linux) as backend fallback."""
    try:
        if sys.platform == "darwin":
            return _detect_darwin_theme()
        if sys.platform == "win32":
            return _detect_win32_theme()
        return _detect_linux_theme()
    except Exception:
        return "dark"


def load_ontology() -> dict:
    """Load canonical tissue mapping dictionary."""
    return gtex_cli.load_tissue_ontology()


def semantic_color_for_organ(organ_system: str) -> str:
    return SEMANTIC_ORGAN_PALETTE.get(organ_system, PALETTE_TEAL)


def _classify_tissue_role(median_tpm: float, max_tpm: float) -> tuple[str, str]:
    ratio = (median_tpm / max_tpm) if max_tpm > 0 else 0.0
    if ratio >= 0.65:
        return "peak", PALETTE_ROSE
    if ratio >= 0.25:
        return "elevated", PALETTE_INDIGO
    if ratio >= 0.10:
        return "intermediate", PALETTE_AMBER
    if median_tpm >= visualize_expression.ACTIVE_TPM_THRESHOLD:
        return "nominal", PALETTE_TEAL
    return "baseline", PALETTE_EMERALD


def _classify_tau_status(tau_score: float) -> str:
    if tau_score >= visualize_expression.TAU_SPECIFIC_THRESHOLD:
        return "CRITICAL_SPECIFIC"
    if tau_score >= visualize_expression.TAU_SELECTIVE_THRESHOLD:
        return "WARNING_SELECTIVE"
    return "NOMINAL_UBIQUITOUS"


def _tau_badge_class(tau_score: float) -> str:
    if tau_score >= visualize_expression.TAU_SPECIFIC_THRESHOLD:
        return "status-badge status-critical"
    if tau_score >= visualize_expression.TAU_SELECTIVE_THRESHOLD:
        return "status-badge status-warning"
    return "status-badge status-nominal"


def _parse_gene_metadata(gene_data) -> dict:
    gene_records = gene_data.get("data", []) if isinstance(gene_data, dict) else gene_data
    if not isinstance(gene_records, list):
        raise ValueError(f"Gene records must be a list, got {type(gene_records).__name__}")
    gene_info = gene_records[0] if gene_records else {}
    if not isinstance(gene_info, dict):
        raise ValueError(f"Expected dict gene record, got {type(gene_info).__name__}")

    raw_start = gene_info.get("start")
    raw_end = gene_info.get("end")
    return {
        "gene_symbol": str(gene_info.get("geneSymbol") or gene_info.get("geneSymbolUpper") or "GENE"),
        "gencode_id": str(gene_info.get("gencodeId") or ""),
        "gene_name": str(gene_info.get("description") or "Human Gene Locus"),
        "gene_type": str(gene_info.get("geneType") or "protein_coding"),
        "chromosome": str(gene_info.get("chromosome") or "chr1"),
        "start": gtex_cli.parse_int(raw_start, "gene start", default=0),
        "end": gtex_cli.parse_int(raw_end, "gene end", default=0),
        "strand": str(gene_info.get("strand") or "+"),
    }


def _collect_eqtl_records(eqtl_data: dict | None, region_eqtl_data: dict | None) -> list[dict]:
    raw_eqtls = []
    for source in (eqtl_data, region_eqtl_data):
        if source is None:
            continue
        recs = source.get("data", []) if isinstance(source, dict) else source
        if not isinstance(recs, list):
            raise ValueError(f"eQTL records must be a list, got {type(recs).__name__}")
        raw_eqtls.extend(recs)
    return raw_eqtls


def _resolve_system_theme(system_theme: str | None) -> str:
    if system_theme is None:
        return detect_host_system_theme()
    if not isinstance(system_theme, str) or system_theme not in ("light", "dark"):
        raise ValueError(f"system_theme must be 'light' or 'dark', got {system_theme!r}")
    return system_theme


def _prepare_expression_sections(
    expression_data,
    ontology: dict,
    gene_meta: dict,
    expr_summary: dict | None,
) -> tuple[dict, list[dict], list[dict]]:
    if expr_summary is None:
        if isinstance(expression_data, dict):
            expr_records = expression_data.get("data", [])
            requested_tissues = expression_data.get("requested_tissues")
        else:
            expr_records = expression_data
            requested_tissues = None

        expr_summary = visualize_expression.process_expression_data(
            expr_records,
            ontology,
            gene_symbol=gene_meta["gene_symbol"],
            gencode_id=gene_meta["gencode_id"],
            requested_tissues=requested_tissues,
        )

    expr_metrics = expr_summary["metrics"]
    max_tpm_val = expr_metrics["max_tpm"]

    enriched_tissues = []
    for item in expr_summary["expression"]:
        sem_col = semantic_color_for_organ(item["organ_system"])
        sem_role, role_col = _classify_tissue_role(item["median_tpm"], max_tpm_val)
        enriched_tissues.append({
            **item,
            "color": sem_col,
            "ontology_color": item["color"],
            "semantic_role": sem_role,
            "semantic_color": role_col,
        })

    organ_systems = [
        {
            "name": os_item["name"],
            "median_tpm": os_item["median_tpm"],
            "mean_tpm": os_item["mean_tpm"],
            "max_tpm": os_item["max_tpm"],
            "min_tpm": os_item["min_tpm"],
            "tissue_count": os_item["tissue_count"],
            "tissues": os_item["tissues"],
            "color": semantic_color_for_organ(os_item["name"]),
        }
        for os_item in expr_summary["organ_systems"]
    ]
    return expr_metrics, enriched_tissues, organ_systems


def _prepare_eqtl_section(
    eqtl_data: dict | None,
    region_eqtl_data: dict | None,
    ontology: dict,
    gene_meta: dict,
    eqtl_summary: dict | None,
) -> tuple[dict, list[dict]]:
    if eqtl_summary is None:
        raw_eqtls = _collect_eqtl_records(eqtl_data, region_eqtl_data)
        eqtl_summary = visualize_eqtl.process_eqtl_data(
            raw_eqtls,
            ontology,
            default_chrom=gene_meta["chromosome"],
            default_start=gene_meta["start"],
        )

    parsed_eqtls = [
        {**rec, "tissue_color": semantic_color_for_organ(rec["organ_system"])}
        for rec in eqtl_summary["records"]
    ]
    return eqtl_summary, parsed_eqtls


def assemble_dashboard_payload(
    gene_data: dict,
    expression_data: dict,
    eqtl_data: dict | None = None,
    region_eqtl_data: dict | None = None,
    ontology: dict | None = None,
    *,
    expr_summary: dict | None = None,
    eqtl_summary: dict | None = None,
    system_theme: str | None = None,
) -> dict:
    if ontology is None:
        ontology = load_ontology()

    gene_meta = _parse_gene_metadata(gene_data)
    expr_metrics, enriched_tissues, organ_systems = _prepare_expression_sections(
        expression_data, ontology, gene_meta, expr_summary
    )
    eqtl_summary, parsed_eqtls = _prepare_eqtl_section(
        eqtl_data, region_eqtl_data, ontology, gene_meta, eqtl_summary
    )

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    host_theme = _resolve_system_theme(system_theme)
    tau_score = expr_metrics["tau_index"]
    lead_top = parsed_eqtls[0]["rs_id"] if parsed_eqtls else "None"

    return {
        "system_theme": host_theme,
        "metadata": {
            **gene_meta,
            "dataset": gtex_cli.DEFAULT_DATASET,
            "gencode_version": gtex_cli.DEFAULT_GENCODE,
            "generated_at": now_utc,
            "system_theme": host_theme,
        },
        "metrics": {
            "tau_index": tau_score,
            "specificity_category": expr_metrics["specificity_category"],
            "dynamic_ratio": expr_metrics["dynamic_ratio"],
            "max_tpm": expr_metrics["max_tpm"],
            "top_tissue": expr_metrics["top_tissue"],
            "active_tissue_count": expr_metrics["active_tissue_count"],
            "total_tissues": expr_metrics["total_tissues"],
            "total_eqtls": len(parsed_eqtls),
            "lead_eqtl_count": eqtl_summary["lead_variant_count"],
            "top_lead_variant": lead_top,
        },
        "validation": {
            "license_guard": "VERIFIED",
            "schema_version": f"{gtex_cli.DEFAULT_DATASET}_{gtex_cli.DEFAULT_GENCODE}",
            "rate_limit_qps": gtex_cli.DEFAULT_QPS,
            "tau_status": _classify_tau_status(tau_score),
            "eqtl_threshold_p": visualize_eqtl.EQTL_SIGNIFICANCE_THRESHOLD,
            "eqtl_status": "SIGNIFICANT_LOCI" if parsed_eqtls else "NOMINAL_BASELINE",
        },
        "expression": enriched_tissues,
        "organ_systems": organ_systems,
        "eqtls": parsed_eqtls,
        "citation": {
            "text": "The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318-1330 (2020). doi:10.1126/science.aaz1776",
            "disclaimer": "GTEx expression baselines and eQTL regulatory associations are derived from post-mortem adult human donor tissues, represent baseline normal expression, and are intended strictly for scientific research purposes rather than clinical diagnostic or medical decision-making.",
        },
    }


DASHBOARD_HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en" class="__SYSTEM_THEME__" data-theme="__SYSTEM_THEME__">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <meta name="description" content="GTEx v10 Quantitative RNA Expression Baselines, 3D Structural Data Diagram, Interactive Relationship Node Map, and cis-eQTL Regulatory Atlas for __GENE_SYMBOL__ (__GENCODE_ID__).">
  <title>__PAGE_TITLE__</title>
  <style>
    :root,
    html.light,
    html[data-theme="light"] {
      --bg-main: #FAFAF9;
      --bg-card: #FFFFFF;
      --border-color: #E7E5E4;
      --text-primary: #1C1917;
      --text-secondary: #787774;
      --surface-hover: #F5F5F4;
      --palette-teal: #0D9488;
      --palette-amber: #D97706;
      --palette-indigo: #4F46E5;
      --palette-emerald: #059669;
      --palette-rose: #E11D48;
      --font-sans: 'DM Sans', 'Geist Sans', -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif;
      --font-serif: 'Instrument Serif', Georgia, Cambria, "Times New Roman", Times, serif;
      --font-mono: 'IBM Plex Mono', 'Geist Mono', ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
      --radius-surface: 6px;
    }

    html.dark,
    html[data-theme="dark"] {
      --bg-main: #0D0E11;
      --bg-card: #16171D;
      --border-color: #292A30;
      --text-primary: #ECE8E2;
      --text-secondary: #9A9895;
      --surface-hover: #1E2028;
    }

    * {
      box-sizing: border-box;
    }

    body {
      margin: 0;
      background-color: var(--bg-main);
      color: var(--text-primary);
      font-family: var(--font-sans);
      font-size: 14px;
      line-height: 1.5;
      -webkit-font-smoothing: antialiased;
      padding: 1.25rem;
      transition: background-color 0.15s ease, color 0.15s ease;
    }

    .dashboard-shell {
      max-width: 1400px;
      margin: 0 auto;
      display: flex;
      flex-direction: column;
      gap: 1rem;
    }

    /* Typography Hierarchy */
    .font-mono,
    table td.num,
    table th.num,
    .kpi-value {
      font-family: var(--font-mono);
      font-variant-numeric: tabular-nums;
    }

    /* Flat Solid Surfaces & Single-Level Bento Grid */
    .bento-grid {
      display: grid;
      gap: 0.75rem;
    }

    .bento-kpi-grid {
      grid-template-columns: repeat(2, minmax(0, 1fr));
    }

    .bento-split-grid {
      grid-template-columns: 1fr;
    }

    .bento-organs-grid {
      grid-template-columns: 1fr;
    }

    @media (min-width: 768px) {
      .bento-kpi-grid {
        grid-template-columns: repeat(5, minmax(0, 1fr));
      }
      .bento-organs-grid {
        grid-template-columns: repeat(3, minmax(0, 1fr));
      }
    }

    @media (min-width: 1024px) {
      .bento-split-grid {
        grid-template-columns: 7fr 5fr;
      }
    }

    .bento-cell {
      background-color: var(--bg-card);
      border: 1px solid var(--border-color);
      border-radius: var(--radius-surface);
      padding: 1rem 1.25rem;
    }

    .cell-divider {
      border-top: 1px solid var(--border-color);
      margin: 0.75rem 0;
    }

    /* Header & Top Navigation Bar */
    .top-header {
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      justify-content: space-between;
      gap: 1rem;
    }

    .gene-title-row {
      display: flex;
      flex-wrap: wrap;
      align-items: baseline;
      gap: 0.75rem;
    }

    .gene-title {
      font-family: var(--font-serif);
      font-size: 2.25rem;
      line-height: 1.1;
      margin: 0;
      color: var(--text-primary);
    }

    .gene-subtitle {
      margin: 0.35rem 0 0 0;
      font-size: 0.8125rem;
      color: var(--text-secondary);
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      gap: 0.5rem;
    }

    /* High-Signal Status Indicators */
    .status-badge {
      display: inline-flex;
      align-items: center;
      padding: 0.15rem 0.5rem;
      font-family: var(--font-mono);
      font-size: 0.75rem;
      font-weight: 500;
      border-radius: var(--radius-surface);
      border: 1px solid var(--border-color);
      background-color: var(--bg-main);
      color: var(--text-secondary);
    }

    .status-nominal {
      color: var(--text-secondary);
      border-color: var(--border-color);
    }

    .status-validated {
      color: var(--palette-emerald);
      border-color: var(--palette-emerald);
    }

    .status-warning {
      color: var(--palette-amber);
      border-color: var(--palette-amber);
    }

    .status-critical {
      color: var(--palette-rose);
      border-color: var(--palette-rose);
    }

    .status-indigo {
      color: var(--palette-indigo);
      border-color: var(--palette-indigo);
    }

    .status-teal {
      color: var(--palette-teal);
      border-color: var(--palette-teal);
    }

    /* Three-Icon Theme Selector (DESIGN.md Section 3) */
    .header-controls {
      display: flex;
      align-items: center;
      gap: 1rem;
    }

    .theme-selector-group {
      display: inline-flex;
      align-items: center;
      background-color: var(--bg-main);
      border: 1px solid var(--border-color);
      border-radius: var(--radius-surface);
      padding: 2px;
      gap: 2px;
    }

    .theme-icon-btn {
      display: inline-flex;
      align-items: center;
      justify-content: center;
      width: 30px;
      height: 28px;
      padding: 0;
      border: 1px solid transparent;
      border-radius: 4px;
      background: transparent;
      color: var(--text-secondary);
      cursor: pointer;
      transition: background-color 0.12s ease, color 0.12s ease, border-color 0.12s ease;
    }

    .theme-icon-btn:hover {
      color: var(--text-primary);
      background-color: var(--surface-hover);
    }

    .theme-icon-btn.active {
      background-color: var(--bg-card);
      color: var(--palette-teal);
      border-color: var(--border-color);
    }

    .telemetry-meta {
      text-align: right;
      font-family: var(--font-mono);
      font-size: 0.75rem;
      color: var(--text-secondary);
      line-height: 1.4;
    }

    /* KPI Bento Cells */
    .kpi-label {
      font-size: 0.75rem;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: 0.04em;
      color: var(--text-secondary);
      margin-bottom: 0.35rem;
    }

    .kpi-value {
      font-size: 1.5rem;
      font-weight: 600;
      line-height: 1.2;
      color: var(--text-primary);
      margin-bottom: 0.25rem;
      white-space: nowrap;
      overflow: hidden;
      text-overflow: ellipsis;
    }

    .kpi-sub {
      font-family: var(--font-mono);
      font-size: 0.75rem;
      color: var(--text-secondary);
    }

    /* Navigation Bar */
    .view-nav {
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      justify-content: space-between;
      background-color: var(--bg-card);
      border: 1px solid var(--border-color);
      border-radius: var(--radius-surface);
      padding: 0.35rem 0.75rem;
      gap: 0.5rem;
    }

    .nav-tabs {
      display: flex;
      flex-wrap: wrap;
      gap: 0.25rem;
    }

    .nav-tab-btn {
      font-family: var(--font-sans);
      font-size: 0.8125rem;
      font-weight: 500;
      padding: 0.45rem 0.85rem;
      border-radius: 4px;
      border: 1px solid transparent;
      background: transparent;
      color: var(--text-secondary);
      cursor: pointer;
      transition: background-color 0.12s ease, color 0.12s ease, border-color 0.12s ease;
    }

    .nav-tab-btn:hover {
      color: var(--text-primary);
      background-color: var(--surface-hover);
    }

    .nav-tab-btn.tab-active {
      background-color: var(--bg-main);
      color: var(--text-primary);
      border-color: var(--border-color);
      font-weight: 600;
    }

    /* Section Headers & Control Surfaces */
    .section-header-bar {
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      justify-content: space-between;
      gap: 0.75rem;
      padding-bottom: 0.75rem;
      margin-bottom: 0.75rem;
      border-bottom: 1px solid var(--border-color);
    }

    .section-title {
      font-family: var(--font-serif);
      font-size: 1.35rem;
      font-weight: 400;
      margin: 0;
      color: var(--text-primary);
    }

    .section-desc {
      font-size: 0.75rem;
      color: var(--text-secondary);
      margin: 0.15rem 0 0 0;
    }

    .control-group {
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      gap: 0.4rem;
      font-size: 0.75rem;
    }

    .control-label {
      color: var(--text-secondary);
      font-family: var(--font-mono);
      font-size: 0.75rem;
      margin-right: 0.15rem;
    }

    .ctrl-btn {
      font-family: var(--font-mono);
      font-size: 0.75rem;
      font-weight: 500;
      padding: 0.3rem 0.65rem;
      border-radius: var(--radius-surface);
      border: 1px solid var(--border-color);
      background-color: var(--bg-main);
      color: var(--text-secondary);
      cursor: pointer;
      transition: all 0.12s ease;
    }

    .ctrl-btn:hover {
      color: var(--text-primary);
      border-color: var(--text-secondary);
    }

    .ctrl-btn.ctrl-active {
      background-color: var(--palette-teal);
      color: #FFFFFF;
      border-color: var(--palette-teal);
    }

    .ctrl-select,
    .ctrl-input {
      font-family: var(--font-mono);
      font-size: 0.75rem;
      padding: 0.3rem 0.6rem;
      border-radius: var(--radius-surface);
      border: 1px solid var(--border-color);
      background-color: var(--bg-main);
      color: var(--text-primary);
      outline: none;
    }

    .ctrl-select:focus,
    .ctrl-input:focus {
      border-color: var(--palette-teal);
    }

    .theme-icon-btn:focus-visible,
    .nav-tab-btn:focus-visible,
    .ctrl-btn:focus-visible,
    .ctrl-select:focus-visible,
    .ctrl-input:focus-visible {
      outline: 2px solid var(--palette-teal);
      outline-offset: 2px;
    }

    /* Uncluttered Viewport Surfaces */
    #physics-viewport,
    #structural-3d-canvas {
      background-color: var(--bg-card);
      border: 1px solid var(--border-color);
      border-radius: var(--radius-surface);
      cursor: grab;
      touch-action: none;
      display: block;
      width: 100%;
      height: auto;
    }

    #physics-viewport:active,
    #structural-3d-canvas:active {
      cursor: grabbing;
    }

    .floating-tooltip {
      position: absolute;
      pointer-events: none;
      z-index: 30;
      background-color: var(--bg-card);
      border: 1px solid var(--border-color);
      border-radius: var(--radius-surface);
      padding: 0.6rem 0.75rem;
      font-size: 0.75rem;
      min-width: 210px;
    }

    /* Tables (DESIGN.md Section 4) */
    .data-table-wrap {
      overflow-x: auto;
    }

    table.data-table {
      width: 100%;
      border-collapse: collapse;
      font-size: 0.75rem;
      text-align: left;
    }

    table.data-table th {
      font-family: var(--font-mono);
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: 0.03em;
      color: var(--text-secondary);
      padding: 0.6rem 0.75rem;
      border-bottom: 1px solid var(--border-color);
      background-color: var(--bg-main);
    }

    table.data-table td {
      padding: 0.55rem 0.75rem;
      border-bottom: 1px solid var(--border-color);
      color: var(--text-primary);
      font-variant-numeric: tabular-nums;
    }

    table.data-table tbody tr:hover {
      background-color: var(--surface-hover);
    }

    /* Semantic Color Utilities */
    .text-teal { color: var(--palette-teal); }
    .text-amber { color: var(--palette-amber); }
    .text-indigo { color: var(--palette-indigo); }
    .text-emerald { color: var(--palette-emerald); }
    .text-rose { color: var(--palette-rose); }
    .text-muted { color: var(--text-secondary); }
    .text-right { text-align: right; }
    .text-center { text-align: center; }
    .hidden { display: none !important; }

    /* Organ System Flat Bento Cell */
    .organ-tag-list {
      display: flex;
      flex-wrap: wrap;
      gap: 0.25rem;
      margin-top: 0.5rem;
    }

    .organ-tissue-tag {
      font-family: var(--font-mono);
      font-size: 0.6875rem;
      padding: 0.1rem 0.4rem;
      border: 1px solid var(--border-color);
      border-radius: 4px;
      color: var(--text-secondary);
      background-color: var(--bg-main);
    }

    /* Provenance & Validation Grid */
    .provenance-grid {
      display: grid;
      grid-template-columns: 1fr;
      gap: 0.75rem;
    }

    @media (min-width: 768px) {
      .provenance-grid {
        grid-template-columns: repeat(3, minmax(0, 1fr));
      }
    }
  </style>
</head>
<body>

  <!-- EMBEDDED DATA ISLAND -->
  <script id="gtex-dashboard-data" type="application/json">
__JSON_ISLAND__
  </script>

  <div class="dashboard-shell">

    <!-- TOP HEADER BENTO CELL -->
    <header class="bento-cell top-header">
      <div>
        <div class="gene-title-row">
          <h1 id="header-gene-symbol" class="gene-title">__GENE_SYMBOL__</h1>
          <span id="header-gene-type" class="status-badge status-nominal">__GENE_TYPE__</span>
          <span id="header-tau-badge" class="__TAU_BADGE_CLASS__">__TAU_CATEGORY__</span>
          <span id="header-validation-badge" class="status-badge status-validated">LICENSE_GUARD: VERIFIED</span>
          <span id="header-sse-badge" class="status-badge status-nominal">MODE: STANDALONE_READY</span>
        </div>
        <p class="gene-subtitle">
          <span id="header-gene-name">__GENE_NAME__</span>
          <span>|</span>
          <span>GENCODE: <strong id="header-gencode-id" class="font-mono">__GENCODE_ID__</strong></span>
          <span>|</span>
          <span>Locus: <strong id="header-coordinates" class="font-mono">__COORDINATES__</strong></span>
        </p>
      </div>

      <div class="header-controls">
        <!-- Three-Icon Theme Selector (Sun, Moon, Computer Monitor) -->
        <div class="theme-selector-group" role="group" aria-label="Theme Mode Selector">
          <button id="theme-btn-light" type="button" class="theme-icon-btn" title="Light Theme" aria-label="Light Theme" data-theme-mode="light" aria-pressed="false" onclick="setThemeMode('light')">
            <svg width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <circle cx="12" cy="12" r="4"></circle>
              <line x1="12" y1="2" x2="12" y2="4"></line>
              <line x1="12" y1="20" x2="12" y2="22"></line>
              <line x1="4.93" y1="4.93" x2="6.34" y2="6.34"></line>
              <line x1="17.66" y1="17.66" x2="19.07" y2="19.07"></line>
              <line x1="2" y1="12" x2="4" y2="12"></line>
              <line x1="20" y1="12" x2="22" y2="12"></line>
              <line x1="6.34" y1="17.66" x2="4.93" y2="19.07"></line>
              <line x1="19.07" y1="4.93" x2="17.66" y2="6.34"></line>
            </svg>
          </button>
          <button id="theme-btn-dark" type="button" class="theme-icon-btn active" title="Dark Theme" aria-label="Dark Theme" data-theme-mode="dark" aria-pressed="true" onclick="setThemeMode('dark')">
            <svg width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"></path>
            </svg>
          </button>
          <button id="theme-btn-system" type="button" class="theme-icon-btn" title="System Theme" aria-label="System Theme" data-theme-mode="system" aria-pressed="false" onclick="setThemeMode('system')">
            <svg width="15" height="15" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <rect x="2" y="3" width="20" height="14" rx="2" ry="2"></rect>
              <line x1="8" y1="21" x2="16" y2="21"></line>
              <line x1="12" y1="17" x2="12" y2="21"></line>
            </svg>
          </button>
        </div>

        <div class="telemetry-meta">
          <div>Release: <span id="header-dataset">__DATASET__</span> (<span id="header-gencode-ver">__GENCODE_VER__</span>)</div>
          <div>Synced: <span id="header-generated-at">__GENERATED_AT__</span></div>
        </div>
      </div>
    </header>

    <!-- SINGLE-LEVEL BENTO KPI SUMMARY ROW -->
    <section class="bento-grid bento-kpi-grid" aria-label="Key Quantitative Metrics">
      <div class="bento-cell">
        <div class="kpi-label">Top Expressing Tissue</div>
        <div id="kpi-top-tissue" class="kpi-value" title="__TOP_TISSUE__">__TOP_TISSUE__</div>
        <div id="kpi-top-tissue-sub" class="kpi-sub">Peak: __MAX_TPM__ TPM</div>
      </div>
      <div class="bento-cell">
        <div class="kpi-label">Max Median TPM</div>
        <div id="kpi-max-tpm" class="kpi-value text-teal">__MAX_TPM__</div>
        <div id="kpi-dynamic-ratio" class="kpi-sub">Dynamic Ratio: __DYNAMIC_RATIO__x</div>
      </div>
      <div class="bento-cell">
        <div class="kpi-label">Yanai Tau Specificity</div>
        <div id="kpi-tau-index" class="kpi-value text-indigo">__TAU_INDEX__</div>
        <div class="kpi-sub">0.0 (Ubiquitous) to 1.0 (Specific)</div>
      </div>
      <div class="bento-cell">
        <div class="kpi-label">Active Tissue Sites</div>
        <div id="kpi-active-tissues" class="kpi-value text-emerald">__ACTIVE_TISSUES__ / __TOTAL_TISSUES__</div>
        <div class="kpi-sub">Validated Median TPM &gt;= 0.1</div>
      </div>
      <div class="bento-cell">
        <div class="kpi-label">Significant cis-eQTLs</div>
        <div id="kpi-total-eqtls" class="kpi-value text-rose">__TOTAL_EQTLS__</div>
        <div id="kpi-lead-variant" class="kpi-sub">Top Lead: __TOP_LEAD_VARIANT__</div>
      </div>
    </section>

    <!-- VIEW NAVIGATION BAR -->
    <nav class="view-nav" aria-label="Dashboard Sections">
      <div class="nav-tabs" role="tablist" aria-label="Dashboard Views">
        <button id="tab-btn-expression" type="button" role="tab" aria-selected="true" aria-controls="tab-content-expression" class="nav-tab-btn tab-active" onclick="switchTab('expression')">
          Expression Atlas (54 Tissues)
        </button>
        <button id="tab-btn-physics" type="button" role="tab" aria-selected="false" aria-controls="tab-content-physics" class="nav-tab-btn" onclick="switchTab('physics')">
          Interactive Relationship Node Map
        </button>
        <button id="tab-btn-structural" type="button" role="tab" aria-selected="false" aria-controls="tab-content-structural" class="nav-tab-btn" onclick="switchTab('structural')">
          Structural Data Diagram (3D)
        </button>
        <button id="tab-btn-organs" type="button" role="tab" aria-selected="false" aria-controls="tab-content-organs" class="nav-tab-btn" onclick="switchTab('organs')">
          Organ System Matrix &amp; Breakdown
        </button>
        <button id="tab-btn-eqtls" type="button" role="tab" aria-selected="false" aria-controls="tab-content-eqtls" class="nav-tab-btn" onclick="switchTab('eqtls')">
          cis-eQTL Regulatory Landscape
        </button>
        <button id="tab-btn-table" type="button" role="tab" aria-selected="false" aria-controls="tab-content-table" class="nav-tab-btn" onclick="switchTab('table')">
          Data Explorer &amp; Export
        </button>
      </div>
      <div class="control-group">
        <span class="control-label">Palette:</span>
        <span class="status-badge status-teal" title="Primary series &amp; nominal baseline">#0D9488</span>
        <span class="status-badge status-warning" title="Intermediate intensity &amp; warning threshold">#D97706</span>
        <span class="status-badge status-indigo" title="Comparison series &amp; specialized groups">#4F46E5</span>
        <span class="status-badge status-validated" title="Validated state &amp; positive effect">#059669</span>
        <span class="status-badge status-critical" title="Peak concentration &amp; critical threshold">#E11D48</span>
      </div>
    </nav>

    <!-- TAB 1: 54-TISSUE QUANTITATIVE EXPRESSION ATLAS -->
    <section id="tab-content-expression" role="tabpanel" aria-labelledby="tab-btn-expression" class="bento-cell">
      <div class="section-header-bar">
        <div>
          <h2 class="section-title">54-Tissue Quantitative RNA Expression Profile</h2>
          <p class="section-desc">Baseline transcript abundance across adult non-diseased tissue sites with quantitative axis gridlines and semantic intensity encoding.</p>
        </div>
        <div class="control-group">
          <span class="control-label">Scale:</span>
          <button id="scale-linear" type="button" class="ctrl-btn ctrl-active" aria-pressed="true" onclick="setScale('linear')">Linear TPM</button>
          <button id="scale-log2" type="button" class="ctrl-btn" aria-pressed="false" onclick="setScale('log2')">log2(TPM + 1)</button>
          <span class="control-label" style="margin-left: 0.5rem;">Sort:</span>
          <button id="sort-val" type="button" class="ctrl-btn ctrl-active" aria-pressed="true" onclick="setSort('value')">Expression Value</button>
          <button id="sort-organ" type="button" class="ctrl-btn" aria-pressed="false" onclick="setSort('organ')">Organ System</button>
          <button id="sort-alpha" type="button" class="ctrl-btn" aria-pressed="false" onclick="setSort('alpha')">Alphabetical</button>
        </div>
      </div>
      <div id="expression-chart-container" class="data-table-wrap"></div>
    </section>

    <!-- TAB 2: INTERACTIVE RELATIONSHIP NODE MAP -->
    <section id="tab-content-physics" role="tabpanel" aria-labelledby="tab-btn-physics" class="bento-cell hidden">
      <div class="section-header-bar">
        <div>
          <h2 class="section-title">Interactive Relationship Node Map</h2>
          <p class="section-desc">Deterministic spring-mass topology clustering 54 tissues around 9 anatomical organ hubs. Scroll to zoom, drag background to pan, or drag nodes to inspect.</p>
        </div>
        <div class="control-group">
          <label for="physics-organ-filter" class="control-label">System:</label>
          <select id="physics-organ-filter" class="ctrl-select" onchange="filterPhysicsOrgan(this.value)">
            <option value="ALL">All 9 Organ Systems</option>
          </select>
          <button id="physics-pause-btn" type="button" class="ctrl-btn" aria-pressed="false" onclick="togglePhysicsSimulation()">Pause Physics</button>
          <button id="physics-zoom-in-btn" type="button" class="ctrl-btn" onclick="zoomPhysicsViewport(1.2)">Zoom +</button>
          <button id="physics-zoom-out-btn" type="button" class="ctrl-btn" onclick="zoomPhysicsViewport(0.833)">Zoom -</button>
          <button id="physics-reset-btn" type="button" class="ctrl-btn ctrl-active" onclick="resetPhysicsNetwork()">Reset Network</button>
        </div>
      </div>
      <div id="physics-stage" style="position: relative; overflow: hidden;">
        <svg id="physics-viewport" viewBox="0 0 1000 580" width="1000" height="580"></svg>
        <div id="physics-tooltip" class="floating-tooltip hidden"></div>
      </div>
    </section>

    <!-- TAB 3: STRUCTURAL DATA DIAGRAM (3D GENOMIC & MOLECULAR LOCUS VIEW) -->
    <section id="tab-content-structural" role="tabpanel" aria-labelledby="tab-btn-structural" class="bento-cell hidden">
      <div class="section-header-bar">
        <div>
          <h2 class="section-title">Structural Data Diagram</h2>
          <p class="section-desc">Interactive 3D chromosomal locus conformation and cis-eQTL spatial regulatory geometry (__COORDINATES__). Uses hardware WebGL with automatic deterministic 3D software projection fallback.</p>
        </div>
        <div class="control-group">
          <span id="structural-renderer-badge" class="status-badge status-teal">RENDERER: INITIALIZING</span>
          <button id="structural-rotate-btn" type="button" class="ctrl-btn ctrl-active" aria-pressed="true" onclick="toggleStructuralAutoRotate()">Auto-Rotate: ON</button>
          <button id="structural-mode-btn" type="button" class="ctrl-btn" onclick="toggleStructuralProjectionMode()">Switch Renderer</button>
          <button id="structural-zoom-in-btn" type="button" class="ctrl-btn" onclick="zoomStructural3D(1.18)">Zoom +</button>
          <button id="structural-zoom-out-btn" type="button" class="ctrl-btn" onclick="zoomStructural3D(0.85)">Zoom -</button>
          <button id="structural-reset-btn" type="button" class="ctrl-btn" onclick="resetStructural3D()">Reset Camera</button>
        </div>
      </div>
      <div class="bento-grid bento-split-grid">
        <div style="position: relative; overflow: hidden;">
          <canvas id="structural-3d-canvas" width="820" height="480" aria-label="Structural Data Diagram 3D Canvas"></canvas>
          <div id="structural-3d-tooltip" class="floating-tooltip hidden"></div>
        </div>
        <div class="bento-cell" style="display: flex; flex-direction: column; justify-content: space-between;">
          <div>
            <div class="kpi-label">Spatial Conformation &amp; Locus Geometry</div>
            <div id="structural-locus-summary" class="font-mono" style="font-size: 0.75rem; margin-bottom: 0.75rem;"></div>
            <div class="cell-divider"></div>
            <div class="kpi-label">3D Color &amp; Bond Encoding</div>
            <ul style="margin: 0.4rem 0; padding-left: 1.1rem; font-size: 0.75rem; color: var(--text-secondary); line-height: 1.6;">
              <li><strong class="text-teal">Vibrant Teal (#0D9488):</strong> Chromosomal helical backbone &amp; TSS structural bonds</li>
              <li><strong class="text-emerald">Functional Emerald (#059669):</strong> Positive-slope (NES &gt; 0) validated lead variants</li>
              <li><strong class="text-rose">Deep Rose (#E11D48):</strong> Peak significance / negative-slope regulatory variants</li>
              <li><strong class="text-indigo">Vivid Indigo (#4F46E5):</strong> Organ-system transcriptional anchor nodes</li>
              <li><strong class="text-amber">Energetic Amber (#D97706):</strong> Distal cis-regulatory elements (&gt;1 kb from TSS)</li>
            </ul>
          </div>
          <div>
            <div class="cell-divider"></div>
            <div class="kpi-label">Selected 3D Node Telemetry</div>
            <div id="structural-selected-Readout" class="font-mono" style="font-size: 0.75rem; color: var(--text-secondary);">
              Drag canvas to orbit 3D geometry, scroll to zoom, or hover over any locus node to inspect spatial coordinates.
            </div>
          </div>
        </div>
      </div>
    </section>

    <!-- TAB 4: ORGAN SYSTEM CONCENTRATION MATRIX & BREAKDOWN -->
    <section id="tab-content-organs" role="tabpanel" aria-labelledby="tab-btn-organs" class="bento-cell hidden">
      <div class="section-header-bar">
        <div>
          <h2 class="section-title">Organ System Concentration Matrix &amp; Breakdown</h2>
          <p class="section-desc">Heatmap concentration gradient transitioning smoothly from surface background through Vibrant Teal (#0D9488) and Vivid Indigo (#4F46E5) to Deep Rose (#E11D48).</p>
        </div>
        <div class="control-group">
          <span class="control-label">Gradient:</span>
          <span class="font-mono" style="font-size: 0.7rem; color: var(--text-secondary);">Surface -&gt; #0D9488 -&gt; #4F46E5 -&gt; #E11D48</span>
        </div>
      </div>
      <div id="organ-heatmap-container" class="data-table-wrap" style="margin-bottom: 1rem;"></div>
      <div class="cell-divider"></div>
      <div id="organ-systems-grid" class="bento-grid bento-organs-grid"></div>
    </section>

    <!-- TAB 5: cis-eQTL REGULATORY LANDSCAPE -->
    <section id="tab-content-eqtls" role="tabpanel" aria-labelledby="tab-btn-eqtls" class="bento-cell hidden">
      <div class="section-header-bar">
        <div>
          <h2 class="section-title">cis-eQTL Regulatory Association Map</h2>
          <p class="section-desc">Normalized Effect Size (NES slope) plotted against statistical significance (-log10 p-value). Lead variants per tissue are highlighted.</p>
        </div>
        <div class="control-group">
          <span class="status-badge status-critical">Threshold: p &lt;= 1e-5 (-log10 p &gt;= 5.0)</span>
          <span class="status-badge status-validated">Positive NES (#059669)</span>
          <span class="status-badge status-indigo">Lead Variant Ring (#4F46E5)</span>
        </div>
      </div>
      <div id="eqtl-volcano-container" class="data-table-wrap"></div>
    </section>

    <!-- TAB 6: DATA EXPLORER & EXPORT -->
    <section id="tab-content-table" role="tabpanel" aria-labelledby="tab-btn-table" class="bento-cell hidden">
      <div class="section-header-bar">
        <div>
          <h2 class="section-title">Tabular Data Explorer &amp; Export</h2>
          <p class="section-desc">Searchable empirical records formatted with tabular monospaced numerals and thin horizontal row dividers.</p>
        </div>
        <div class="control-group">
          <input type="text" id="table-search" aria-label="Filter table rows" placeholder="Search tissue, rsID, variant, or organ..." class="ctrl-input" oninput="debouncedRenderTable()">
          <select id="table-dataset-select" aria-label="Select table dataset" class="ctrl-select" onchange="renderTable()">
            <option value="expression">54 Tissue Expression Atlas</option>
            <option value="eqtls">cis-eQTL Associations</option>
          </select>
          <button id="export-csv-btn" type="button" class="ctrl-btn ctrl-active" onclick="exportCSV()">Export Table as CSV</button>
        </div>
      </div>
      <div class="data-table-wrap">
        <table class="data-table">
          <thead id="table-thead"></thead>
          <tbody id="table-tbody"></tbody>
        </table>
      </div>
    </section>

    <!-- PROVENANCE, VALIDATION RECORDS & CITATION FOOTER -->
    <footer class="bento-cell">
      <div class="provenance-grid">
        <div>
          <div class="kpi-label">Empirical Provenance &amp; Telemetry</div>
          <div class="font-mono" style="font-size: 0.75rem; color: var(--text-secondary); line-height: 1.6;">
            <div>Target Symbol: <strong id="footer-gene-symbol" style="color: var(--text-primary);">__GENE_SYMBOL__</strong> (<span id="footer-gencode-id">__GENCODE_ID__</span>)</div>
            <div>Dataset Build: <span id="footer-dataset">__DATASET__</span> / GENCODE <span id="footer-gencode-ver">__GENCODE_VER__</span></div>
            <div>Validation State: <span id="footer-validation-state" class="text-emerald">VERIFIED_EMPIRICAL_PAYLOAD</span></div>
            <div>Host OS Fallback Theme: <span id="footer-system-theme">__SYSTEM_THEME__</span></div>
          </div>
        </div>
        <div>
          <div class="kpi-label">Mandatory Academic Citation</div>
          <p id="footer-citation-text" style="margin: 0; font-size: 0.75rem; color: var(--text-secondary); line-height: 1.5;">
            __CITATION_TEXT__
          </p>
        </div>
        <div>
          <div class="kpi-label">Scientific Non-Clinical Disclaimer</div>
          <p id="footer-disclaimer-text" style="margin: 0; font-size: 0.75rem; color: var(--text-secondary); line-height: 1.5;">
            __DISCLAIMER_TEXT__
          </p>
        </div>
      </div>
    </footer>

  </div>

  <!-- APPLICATION LOGIC, THEME ENGINE, 2D SVG CHARTS, 3D WEBGL/SOFTWARE ENGINE & SSE LIVE SYNC -->
  <script>
    let gtexData = JSON.parse(document.getElementById("gtex-dashboard-data").textContent);

    function escapeHtml(val) {
      return String(val ?? "")
        .replace(/&/g, "&amp;")
        .replace(/</g, "&lt;")
        .replace(/>/g, "&gt;")
        .replace(/"/g, "&quot;")
        .replace(/'/g, "&#39;");
    }

    function toSafeCount(val) {
      if (typeof val !== "number" && typeof val !== "string") return 0;
      if (typeof val === "string" && val.trim() === "") return 0;
      const num = Number(val);
      return Number.isFinite(num) && num >= 0 ? Math.trunc(num) : 0;
    }

    // Semantic Data Visualization Palette (DESIGN.md Section 5)
    const PALETTE = {
      teal: "#0D9488",
      amber: "#D97706",
      indigo: "#4F46E5",
      emerald: "#059669",
      rose: "#E11D48"
    };

    const THEME_TOKENS = {
      light: {
        bgMain: "#FAFAF9",
        bgCard: "#FFFFFF",
        border: "#E7E5E4",
        textPrimary: "#1C1917",
        textSecondary: "#787774",
        gridLine: "#E7E5E4"
      },
      dark: {
        bgMain: "#0D0E11",
        bgCard: "#16171D",
        border: "#292A30",
        textPrimary: "#ECE8E2",
        textSecondary: "#9A9895",
        gridLine: "#292A30"
      }
    };

    let currentTab = "expression";
    let currentScale = "linear";
    let currentSort = "value";
    let themeMode = "system";
    let isDarkMode = true;
    let mediaQueryList = null;

    // -------------------------------------------------------------
    // 1. LIGHT, DARK & SYSTEM THEME ENGINE (DESIGN.md Section 3)
    // -------------------------------------------------------------
    function resolveSystemDarkPreference() {
      if (typeof window !== "undefined" && typeof window.matchMedia === "function") {
        try {
          const mql = window.matchMedia("(prefers-color-scheme: dark)");
          if (typeof mql.matches === "boolean") {
            return mql.matches;
          }
        } catch (e) {}
      }
      const fallback = (gtexData && (gtexData.system_theme || (gtexData.metadata && gtexData.metadata.system_theme))) || "dark";
      return String(fallback).toLowerCase() === "dark";
    }

    function resolveThemeIsDark(mode) {
      if (mode === "dark") return true;
      if (mode === "light") return false;
      return resolveSystemDarkPreference();
    }

    function applyResolvedTheme(dark, mode, { skipRender = false } = {}) {
      isDarkMode = Boolean(dark);
      const root = document.documentElement;
      if (isDarkMode) {
        root.classList.add("dark");
        root.classList.remove("light");
        root.setAttribute("data-theme", "dark");
      } else {
        root.classList.remove("dark");
        root.classList.add("light");
        root.setAttribute("data-theme", "light");
      }
      root.setAttribute("data-theme-mode", mode);

      const modes = ["light", "dark", "system"];
      modes.forEach(m => {
        const btn = document.getElementById("theme-btn-" + m);
        if (btn) {
          if (m === mode) {
            btn.classList.add("active");
            btn.setAttribute("aria-pressed", "true");
          } else {
            btn.classList.remove("active");
            btn.setAttribute("aria-pressed", "false");
          }
        }
      });

      markAllTabsDirty();
      if (!skipRender) {
        rerenderActiveViews();
      }
    }

    function setThemeMode(mode) {
      if (mode !== "light" && mode !== "dark" && mode !== "system") {
        mode = "system";
      }
      themeMode = mode;
      try {
        localStorage.setItem("gtex_theme_mode", mode);
      } catch (e) {}

      applyResolvedTheme(resolveThemeIsDark(mode), mode);
    }

    function initTheme({ skipRender = false } = {}) {
      let stored = null;
      try {
        stored = localStorage.getItem("gtex_theme_mode");
      } catch (e) {}

      if (stored === "light" || stored === "dark" || stored === "system") {
        themeMode = stored;
      } else {
        themeMode = "system";
      }

      if (typeof window !== "undefined" && typeof window.matchMedia === "function") {
        try {
          mediaQueryList = window.matchMedia("(prefers-color-scheme: dark)");
          const onSystemChange = (evt) => {
            if (themeMode === "system") {
              applyResolvedTheme(Boolean(evt.matches), "system");
            }
          };
          if (typeof mediaQueryList.addEventListener === "function") {
            mediaQueryList.addEventListener("change", onSystemChange);
          } else if (typeof mediaQueryList.addListener === "function") {
            mediaQueryList.addListener(onSystemChange);
          }
        } catch (e) {}
      }

      applyResolvedTheme(resolveThemeIsDark(themeMode), themeMode, { skipRender });
    }

    function activeThemeTokens() {
      return isDarkMode ? THEME_TOKENS.dark : THEME_TOKENS.light;
    }

    // -------------------------------------------------------------
    // 2. COLOR INTERPOLATION & SEMANTIC HEATMAP ENGINE (Section 5)
    // -------------------------------------------------------------
    function hexToRgb(hex) {
      const clean = String(hex).replace("#", "").trim();
      const num = parseInt(clean, 16);
      return {
        r: (num >> 16) & 255,
        g: (num >> 8) & 255,
        b: num & 255
      };
    }

    function rgbToHex(r, g, b) {
      const toHex = (n) => Math.max(0, Math.min(255, Math.round(n))).toString(16).padStart(2, "0");
      return "#" + toHex(r) + toHex(g) + toHex(b);
    }

    function interpolateHex(hexA, hexB, t) {
      const a = hexToRgb(hexA);
      const b = hexToRgb(hexB);
      const clamped = Math.max(0, Math.min(1, t));
      return rgbToHex(
        a.r + (b.r - a.r) * clamped,
        a.g + (b.g - a.g) * clamped,
        a.b + (b.b - a.b) * clamped
      );
    }

    function heatmapGradientColor(normValue) {
      // Smooth transition: Surface Background -> Vibrant Teal (#0D9488) -> Vivid Indigo (#4F46E5) -> Deep Rose (#E11D48)
      const surfaceHex = activeThemeTokens().bgCard;
      const t = Math.max(0, Math.min(1, normValue));
      if (t <= 0.33) {
        return interpolateHex(surfaceHex, PALETTE.teal, t / 0.33);
      } else if (t <= 0.66) {
        return interpolateHex(PALETTE.teal, PALETTE.indigo, (t - 0.33) / 0.33);
      } else {
        return interpolateHex(PALETTE.indigo, PALETTE.rose, (t - 0.66) / 0.34);
      }
    }

    function semanticColorForTissue(item, maxTpm) {
      const ratio = maxTpm > 0 ? (item.median_tpm / maxTpm) : 0;
      if (ratio >= 0.65) return PALETTE.rose;
      if (ratio >= 0.25) return PALETTE.indigo;
      if (ratio >= 0.10) return PALETTE.amber;
      if (item.median_tpm >= 0.1) return PALETTE.teal;
      return PALETTE.emerald;
    }

    function semanticColorForOrganRatio(ratio) {
      if (ratio >= 0.65) return PALETTE.rose;
      if (ratio >= 0.25) return PALETTE.indigo;
      if (ratio >= 0.10) return PALETTE.amber;
      return PALETTE.teal;
    }

    function semanticColorForNes(nes) {
      if (nes > 0) return PALETTE.emerald;
      if (nes < 0) return PALETTE.rose;
      return PALETTE.teal;
    }

    function semanticColorForEqtl3D(eqtl) {
      if (eqtl.is_lead) return semanticColorForNes(eqtl.nes);
      return Math.abs(eqtl.tss_distance) > 1000 ? PALETTE.amber : PALETTE.indigo;
    }

    function nesTextClass(nes) {
      if (nes > 0) return "text-emerald";
      if (nes < 0) return "text-rose";
      return "text-muted";
    }

    function tauBadgeClassForValue(tv) {
      if (tv >= 0.85) return "status-badge status-critical";
      if (tv >= 0.50) return "status-badge status-warning";
      return "status-badge status-nominal";
    }

    // -------------------------------------------------------------
    // 3. NAVIGATION & INCREMENTAL VIEW RE-RENDERING
    // -------------------------------------------------------------
    let initialViewsRendered = false;
    const TAB_RENDERERS = Object.assign(Object.create(null), {
      expression: renderExpressionChart,
      physics: initPhysicsNetwork,
      structural: initStructural3D,
      organs: renderOrganSystems,
      eqtls: renderEqtlChart,
      table: renderTable
    });
    const TAB_IDS = Object.keys(TAB_RENDERERS);
    const dirtyTabs = Object.create(null);
    TAB_IDS.forEach(id => { dirtyTabs[id] = true; });

    function markAllTabsDirty() {
      TAB_IDS.forEach(id => { dirtyTabs[id] = true; });
    }

    function renderTabView(tabId) {
      if (!Object.prototype.hasOwnProperty.call(TAB_RENDERERS, tabId)) return;
      TAB_RENDERERS[tabId]();
      dirtyTabs[tabId] = false;
    }

    function switchTab(tabId) {
      if (!Object.prototype.hasOwnProperty.call(TAB_RENDERERS, tabId)) return;
      currentTab = tabId;
      TAB_IDS.forEach(t => {
        const btn = document.getElementById("tab-btn-" + t);
        const sec = document.getElementById("tab-content-" + t);
        if (btn && sec) {
          if (t === tabId) {
            btn.className = "nav-tab-btn tab-active";
            btn.setAttribute("aria-selected", "true");
            sec.classList.remove("hidden");
          } else {
            btn.className = "nav-tab-btn";
            btn.setAttribute("aria-selected", "false");
            sec.classList.add("hidden");
          }
        }
      });
      rerenderActiveViews();
    }

    function rerenderActiveViews() {
      if (!initialViewsRendered) {
        renderTabView("expression");
        renderTabView("organs");
        renderTabView("eqtls");
        renderTabView("table");
        initialViewsRendered = true;
        if (currentTab === "physics" || currentTab === "structural") {
          renderTabView(currentTab);
        }
        return;
      }
      if (dirtyTabs[currentTab] || currentTab === "physics" || currentTab === "structural") {
        renderTabView(currentTab);
      }
    }

    function setScale(scale) {
      currentScale = scale;
      const linBtn = document.getElementById("scale-linear");
      const logBtn = document.getElementById("scale-log2");
      if (linBtn) {
        linBtn.className = scale === "linear" ? "ctrl-btn ctrl-active" : "ctrl-btn";
        linBtn.setAttribute("aria-pressed", scale === "linear" ? "true" : "false");
      }
      if (logBtn) {
        logBtn.className = scale === "log2" ? "ctrl-btn ctrl-active" : "ctrl-btn";
        logBtn.setAttribute("aria-pressed", scale === "log2" ? "true" : "false");
      }
      renderExpressionChart();
    }

    function setSort(sortMode) {
      currentSort = sortMode;
      ["value", "organ", "alpha"].forEach(sm => {
        const btn = document.getElementById("sort-" + (sm === "value" ? "val" : sm));
        if (btn) {
          btn.className = sm === sortMode ? "ctrl-btn ctrl-active" : "ctrl-btn";
          btn.setAttribute("aria-pressed", sm === sortMode ? "true" : "false");
        }
      });
      renderExpressionChart();
    }

    // -------------------------------------------------------------
    // 4. 54-TISSUE QUANTITATIVE EXPRESSION ATLAS (SVG)
    // -------------------------------------------------------------
    function renderExpressionChart() {
      const container = document.getElementById("expression-chart-container");
      if (!container) return;
      const items = [...(gtexData.expression || [])];
      if (items.length === 0) {
        container.innerHTML = '<div style="padding: 1.5rem; text-align: center; color: var(--text-secondary);">No median tissue expression records available for this query.</div>';
        return;
      }

      if (currentSort === "value") {
        items.sort((a, b) => b.median_tpm - a.median_tpm || a.tissue_name.localeCompare(b.tissue_name));
      } else if (currentSort === "organ") {
        items.sort((a, b) => a.organ_system.localeCompare(b.organ_system) || b.median_tpm - a.median_tpm);
      } else if (currentSort === "alpha") {
        items.sort((a, b) => a.tissue_name.localeCompare(b.tissue_name));
      }

      const tokens = activeThemeTokens();
      const barHeight = 16;
      const gap = 5;
      const leftMargin = 265;
      const rightMargin = 85;
      const topMargin = 38;
      const bottomMargin = 26;
      const chartWidth = 960;
      const chartHeight = topMargin + bottomMargin + Math.max(1, items.length) * (barHeight + gap);
      const plotWidth = chartWidth - leftMargin - rightMargin;

      const maxTpm = Math.max(...items.map(t => t.median_tpm), 1.0);
      const maxVal = currentScale === "linear"
        ? maxTpm
        : Math.max(...items.map(t => t.log2_tpm), 1.0);

      let svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + chartWidth + ' ' + chartHeight + '" style="width: 100%; height: auto; display: block; background: transparent;">';
      svg += '<style>' +
        '.t-label { font-family: var(--font-sans); font-size: 11px; fill: ' + tokens.textPrimary + '; text-anchor: end; dominant-baseline: middle; }' +
        '.t-val { font-family: var(--font-mono); font-size: 10px; fill: ' + tokens.textSecondary + '; dominant-baseline: middle; font-variant-numeric: tabular-nums; }' +
        '.ax-tick { font-family: var(--font-mono); font-size: 10px; fill: ' + tokens.textSecondary + '; text-anchor: middle; }' +
        '</style>';

      // Quantitative Axis Gridlines (strictly reserved for chart axes per DESIGN.md)
      const ticks = 5;
      for (let i = 0; i <= ticks; i++) {
        const frac = i / ticks;
        const gx = leftMargin + frac * plotWidth;
        const tickVal = (frac * maxVal).toFixed(currentScale === "linear" ? 1 : 2);
        svg += '<line x1="' + gx.toFixed(1) + '" y1="' + (topMargin - 6) + '" x2="' + gx.toFixed(1) + '" y2="' + (chartHeight - bottomMargin) + '" stroke="' + tokens.gridLine + '" stroke-width="1" />';
        svg += '<text x="' + gx.toFixed(1) + '" y="' + (topMargin - 12) + '" class="ax-tick">' + tickVal + '</text>';
      }

      const unitLabel = currentScale === "linear" ? "Median TPM" : "log2(TPM + 1)";
      svg += '<text x="' + leftMargin + '" y="14" font-family="var(--font-mono)" font-size="11" font-weight="600" fill="' + tokens.textSecondary + '">Quantitative Axis: ' + unitLabel + '</text>';

      items.forEach((item, idx) => {
        const y = topMargin + idx * (barHeight + gap);
        const val = currentScale === "linear" ? item.median_tpm : item.log2_tpm;
        const w = Math.max(2, (val / maxVal) * plotWidth);
        const barColor = escapeHtml(semanticColorForTissue(item, maxTpm));
        const rawLabel = String(item.tissue_name || "");
        const label = escapeHtml(rawLabel.length > 34 ? rawLabel.substring(0, 32) + "..." : rawLabel);

        svg += '<text x="' + (leftMargin - 10) + '" y="' + (y + barHeight / 2) + '" class="t-label">' + label + '</text>';
        svg += '<rect x="' + leftMargin + '" y="' + y + '" width="' + w.toFixed(1) + '" height="' + barHeight + '" fill="' + barColor + '" rx="2" data-tissue="' + escapeHtml(item.tissue_id) + '">' +
               '<title>' + escapeHtml(item.tissue_name) + ' (' + escapeHtml(item.organ_system) + '): ' + escapeHtml(item.median_tpm) + ' TPM | log2: ' + escapeHtml(item.log2_tpm) + '</title>' +
               '</rect>';
        svg += '<text x="' + (leftMargin + w + 8) + '" y="' + (y + barHeight / 2) + '" class="t-val">' + val.toFixed(2) + '</text>';
      });

      svg += '</svg>';
      container.innerHTML = svg;
    }

    // -------------------------------------------------------------
    // 5. INTERACTIVE RELATIONSHIP NODE MAP (DETERMINISTIC PHYSICS + PAN/ZOOM)
    // -------------------------------------------------------------
    const ALL_ORGANS_FILTER = "ALL";
    let physicsNodes = [];
    let physicsEdges = [];
    let physicsAnimId = null;
    let physicsInitialized = false;
    let physicsRunning = true;
    let draggedNode = null;
    let hoveredNode = null;
    let lastHoveredPhysicsNode = null;
    let selectedOrganFilter = ALL_ORGANS_FILTER;
    let physicsZoom = 1.0;
    let physicsPanX = 0.0;
    let physicsPanY = 0.0;
    let isPanningViewport = false;
    let panStartClientX = 0;
    let panStartClientY = 0;
    let panOriginX = 0;
    let panOriginY = 0;
    const VIEWPORT_W = 1000;
    const VIEWPORT_H = 580;

    function isNodeVisibleInFilter(node) {
      return selectedOrganFilter === ALL_ORGANS_FILTER || node.organ_system === selectedOrganFilter;
    }

    function computeHubRadius(medianTpm) {
      return 19 + Math.min(14, medianTpm * 0.35);
    }

    function computeTissueRadius(log2Tpm) {
      return Math.max(5.5, Math.min(20, 5.5 + log2Tpm * 2.6));
    }

    function populateOrganFilterDropdown() {
      const select = document.getElementById("physics-organ-filter");
      if (!select) return;
      const systems = gtexData.organ_systems || [];
      const currentVal = selectedOrganFilter || select.value || ALL_ORGANS_FILTER;
      const hasCurrent = currentVal !== ALL_ORGANS_FILTER && systems.some(os => os.name === currentVal);
      selectedOrganFilter = hasCurrent ? currentVal : ALL_ORGANS_FILTER;

      select.textContent = "";
      const allOpt = document.createElement("option");
      allOpt.value = ALL_ORGANS_FILTER;
      allOpt.textContent = "All " + systems.length + " Organ Systems";
      allOpt.selected = selectedOrganFilter === ALL_ORGANS_FILTER;
      select.appendChild(allOpt);

      systems.forEach(os => {
        const opt = document.createElement("option");
        const name = String(os.name || "");
        const count = toSafeCount(os.tissue_count);
        opt.value = name;
        opt.textContent = name + " (" + count + ")";
        opt.selected = name === selectedOrganFilter;
        select.appendChild(opt);
      });
      select.value = selectedOrganFilter;
    }

    function initPhysicsNetwork() {
      const viewport = document.getElementById("physics-viewport");
      if (!viewport) return;

      populateOrganFilterDropdown();

      if (!physicsInitialized) {
        viewport.addEventListener("mousedown", onViewportMouseDown);
        window.addEventListener("mousemove", onViewportMouseMove);
        window.addEventListener("mouseup", onViewportMouseUp);
        viewport.addEventListener("wheel", onViewportWheel, { passive: false });
        viewport.addEventListener("touchstart", onViewportTouchStart, { passive: false });
        window.addEventListener("touchmove", onViewportTouchMove, { passive: false });
        window.addEventListener("touchend", onViewportTouchEnd);

        setupPhysicsNodes();
        physicsInitialized = true;
      }

      wakeOrDrawPhysics();
    }

    function setupPhysicsNodes() {
      const cx = VIEWPORT_W / 2;
      const cy = VIEWPORT_H / 2;
      physicsNodes = [];
      physicsEdges = [];

      const organSystems = gtexData.organ_systems || [];
      const numOrgans = Math.max(1, organSystems.length);
      const maxOrganTpm = Math.max(...organSystems.map(o => o.median_tpm), 1.0);
      const maxTissueTpm = Math.max(...(gtexData.expression || []).map(t => t.median_tpm), 1.0);

      const hubMap = {};
      organSystems.forEach((os, i) => {
        const angle = (i / numOrgans) * Math.PI * 2 - Math.PI / 2;
        const dist = 175;
        const ratio = os.median_tpm / maxOrganTpm;
        const semColor = semanticColorForOrganRatio(ratio);
        const node = {
          id: "hub_" + os.name,
          type: "hub",
          name: os.name,
          organ_system: os.name,
          x: cx + Math.cos(angle) * dist,
          y: cy + Math.sin(angle) * dist,
          vx: 0,
          vy: 0,
          radius: computeHubRadius(os.median_tpm),
          color: semColor,
          median_tpm: os.median_tpm,
          tissue_count: os.tissue_count,
          mass: 6.0
        };
        physicsNodes.push(node);
        hubMap[os.name] = node;
      });

      // Deterministic golden-angle placement around each organ hub
      (gtexData.expression || []).forEach((t, idx) => {
        const hub = hubMap[t.organ_system];
        const goldenAngle = idx * 2.399963229728653;
        const dist = 48 + (idx % 5) * 14;
        const startX = hub ? hub.x + Math.cos(goldenAngle) * dist : cx + Math.cos(goldenAngle) * 200;
        const startY = hub ? hub.y + Math.sin(goldenAngle) * dist : cy + Math.sin(goldenAngle) * 200;
        const semColor = semanticColorForTissue(t, maxTissueTpm);

        const node = {
          id: "tissue_" + t.tissue_id,
          type: "tissue",
          name: t.tissue_name,
          organ_system: t.organ_system,
          x: startX,
          y: startY,
          vx: 0,
          vy: 0,
          radius: computeTissueRadius(t.log2_tpm),
          color: semColor,
          median_tpm: t.median_tpm,
          log2_tpm: t.log2_tpm,
          rank: t.rank,
          mass: 1.0 + t.log2_tpm * 0.2
        };
        physicsNodes.push(node);

        if (hub) {
          const totalSites = Math.max(54, (gtexData.expression || []).length);
          physicsEdges.push({
            source: node,
            target: hub,
            length: Math.max(36, 58 + (totalSites - t.rank) * 0.45),
            stiffness: 0.045,
            color: semColor,
            rgb: hexToRgb(semColor)
          });
        }
      });
    }

    function wakePhysicsLoop() {
      if (physicsRunning && !physicsAnimId && currentTab === "physics") {
        physicsLoop();
        return true;
      }
      return false;
    }

    function wakeOrDrawPhysics() {
      if (!wakePhysicsLoop()) {
        drawPhysics();
      }
    }

    function zoomPhysicsViewport(factor) {
      physicsZoom = Math.max(0.45, Math.min(2.75, physicsZoom * factor));
      drawPhysics();
    }

    function filterPhysicsOrgan(organName) {
      selectedOrganFilter = organName;
      wakeOrDrawPhysics();
    }

    function togglePhysicsSimulation() {
      physicsRunning = !physicsRunning;
      const btn = document.getElementById("physics-pause-btn");
      if (btn) {
        btn.textContent = physicsRunning ? "Pause Physics" : "Resume Physics";
        btn.setAttribute("aria-pressed", physicsRunning ? "false" : "true");
      }
      if (physicsRunning) {
        physicsLoop();
      } else if (physicsAnimId) {
        cancelAnimationFrame(physicsAnimId);
        physicsAnimId = null;
      }
    }

    function resetPhysicsNetwork() {
      physicsZoom = 1.0;
      physicsPanX = 0.0;
      physicsPanY = 0.0;
      draggedNode = null;
      hoveredNode = null;
      isPanningViewport = false;
      lastHoveredPhysicsNode = null;
      const tooltip = document.getElementById("physics-tooltip");
      if (tooltip) tooltip.classList.add("hidden");
      setupPhysicsNodes();
      if (!physicsRunning) {
        physicsRunning = true;
        const btn = document.getElementById("physics-pause-btn");
        if (btn) {
          btn.textContent = "Pause Physics";
          btn.setAttribute("aria-pressed", "false");
        }
      }
      wakeOrDrawPhysics();
    }

    function applyRepulsionForces() {
      const kRepulsion = 1100;
      for (let i = 0; i < physicsNodes.length; i++) {
        const n1 = physicsNodes[i];
        if (!isNodeVisibleInFilter(n1)) continue;

        for (let j = i + 1; j < physicsNodes.length; j++) {
          const n2 = physicsNodes[j];
          if (!isNodeVisibleInFilter(n2)) continue;

          const dx = n2.x - n1.x;
          const dy = n2.y - n1.y;
          const distSq = dx * dx + dy * dy || 1;
          const dist = Math.sqrt(distSq);
          const minDist = n1.radius + n2.radius + 5;

          let force = kRepulsion / distSq;
          if (dist < minDist) {
            force += (minDist - dist) * 0.32;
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
    }

    function applySpringForces() {
      physicsEdges.forEach(e => {
        if (!isNodeVisibleInFilter(e.source)) return;

        const dx = e.target.x - e.source.x;
        const dy = e.target.y - e.source.y;
        const dist = Math.sqrt(dx * dx + dy * dy) || 1;
        const force = (dist - e.length) * e.stiffness;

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
    }

    function integratePhysicsStep() {
      const cx = VIEWPORT_W / 2;
      const cy = VIEWPORT_H / 2;
      const damping = 0.86;
      const kCenterGravity = 0.0016;
      let kineticEnergy = 0;

      physicsNodes.forEach(n => {
        if (n === draggedNode) return;
        n.vx += (cx - n.x) * kCenterGravity;
        n.vy += (cy - n.y) * kCenterGravity;
        n.vx *= damping;
        n.vy *= damping;
        n.x += n.vx;
        n.y += n.vy;
        n.x = Math.max(n.radius + 14, Math.min(VIEWPORT_W - n.radius - 14, n.x));
        n.y = Math.max(n.radius + 14, Math.min(VIEWPORT_H - n.radius - 14, n.y));
        kineticEnergy += n.vx * n.vx + n.vy * n.vy;
      });
      return kineticEnergy;
    }

    function updatePhysics() {
      applyRepulsionForces();
      applySpringForces();
      return integratePhysicsStep();
    }

    function drawPhysics() {
      const viewport = document.getElementById("physics-viewport");
      if (!viewport) return;

      const tokens = activeThemeTokens();
      const tx = (VIEWPORT_W / 2) * (1 - physicsZoom) + physicsPanX;
      const ty = (VIEWPORT_H / 2) * (1 - physicsZoom) + physicsPanY;
      const edgeAlpha = isDarkMode ? 0.36 : 0.42;

      const parts = [
        '<g id="physics-transform-group" transform="translate(' + tx.toFixed(1) + ',' + ty.toFixed(1) + ') scale(' + physicsZoom.toFixed(3) + ')">'
      ];

      // Semi-transparent edge strokes derived from connected node state (DESIGN.md Section 5)
      physicsEdges.forEach(e => {
        if (!isNodeVisibleInFilter(e.source)) return;
        const rgb = e.rgb || hexToRgb(e.color || PALETTE.teal);
        const edgeStroke = "rgba(" + rgb.r + "," + rgb.g + "," + rgb.b + "," + edgeAlpha + ")";
        parts.push(
          '<line x1="' + e.source.x.toFixed(1) + '" y1="' + e.source.y.toFixed(1) +
          '" x2="' + e.target.x.toFixed(1) + '" y2="' + e.target.y.toFixed(1) +
          '" stroke="' + edgeStroke + '" stroke-width="1.35" />'
        );
      });

      physicsNodes.forEach(n => {
        const isDimmed = !isNodeVisibleInFilter(n);
        const alpha = isDimmed ? 0.15 : 1.0;

        if (n.type === "hub") {
          parts.push(
            '<circle cx="' + n.x.toFixed(1) + '" cy="' + n.y.toFixed(1) + '" r="' + n.radius.toFixed(1) +
            '" fill="' + escapeHtml(n.color) + '" fill-opacity="' + alpha + '" stroke="' + tokens.textPrimary + '" stroke-width="2" data-node-id="' + escapeHtml(n.id) + '" />',
            '<text x="' + n.x.toFixed(1) + '" y="' + (n.y + n.radius + 13).toFixed(1) +
            '" text-anchor="middle" font-family="var(--font-sans)" font-size="10" font-weight="600" fill="' + tokens.textPrimary + '" opacity="' + alpha + '">' + escapeHtml(n.name) + '</text>'
          );
        } else {
          const sw = (n === hoveredNode || n === draggedNode) ? 2.5 : 1.2;
          parts.push(
            '<circle cx="' + n.x.toFixed(1) + '" cy="' + n.y.toFixed(1) + '" r="' + n.radius.toFixed(1) +
            '" fill="' + escapeHtml(n.color) + '" fill-opacity="' + alpha + '" stroke="' + tokens.bgCard + '" stroke-width="' + sw + '" data-node-id="' + escapeHtml(n.id) + '" />'
          );
          if (n.rank <= 6 && !isDimmed) {
            parts.push(
              '<text x="' + n.x.toFixed(1) + '" y="' + (n.y + n.radius + 11).toFixed(1) +
              '" text-anchor="middle" font-family="var(--font-mono)" font-size="9" fill="' + tokens.textSecondary + '">' + escapeHtml(String(n.name || "").substring(0, 18)) + '</text>'
            );
          }
        }
      });

      parts.push('</g>');
      viewport.innerHTML = parts.join("");
    }

    function physicsLoop() {
      if (physicsRunning && currentTab === "physics") {
        const kineticEnergy = updatePhysics();
        drawPhysics();
        if (draggedNode || kineticEnergy >= 0.001) {
          physicsAnimId = requestAnimationFrame(physicsLoop);
        } else {
          physicsAnimId = null;
        }
      } else {
        physicsAnimId = null;
      }
    }

    function getViewportCoords(evt) {
      const viewport = document.getElementById("physics-viewport");
      const rect = viewport.getBoundingClientRect();
      const scaleX = VIEWPORT_W / (rect.width || VIEWPORT_W);
      const scaleY = VIEWPORT_H / (rect.height || VIEWPORT_H);
      const rawX = (evt.clientX - rect.left) * scaleX;
      const rawY = (evt.clientY - rect.top) * scaleY;
      const tx = (VIEWPORT_W / 2) * (1 - physicsZoom) + physicsPanX;
      const ty = (VIEWPORT_H / 2) * (1 - physicsZoom) + physicsPanY;
      return {
        x: (rawX - tx) / physicsZoom,
        y: (rawY - ty) / physicsZoom,
        clientX: evt.clientX,
        clientY: evt.clientY
      };
    }

    function findNodeAt(x, y) {
      for (let i = physicsNodes.length - 1; i >= 0; i--) {
        const n = physicsNodes[i];
        if (!isNodeVisibleInFilter(n)) continue;
        const dx = n.x - x;
        const dy = n.y - y;
        if (dx * dx + dy * dy <= (n.radius + 5) * (n.radius + 5)) {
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
        wakePhysicsLoop();
      } else {
        isPanningViewport = true;
        panStartClientX = evt.clientX;
        panStartClientY = evt.clientY;
        panOriginX = physicsPanX;
        panOriginY = physicsPanY;
      }
    }

    function updatePhysicsTooltip(hit, pos) {
      const tooltip = document.getElementById("physics-tooltip");
      if (!tooltip) return;
      const stage = document.getElementById("physics-stage");
      if (!hit || !stage) {
        tooltip.classList.add("hidden");
        lastHoveredPhysicsNode = null;
        return;
      }
      const stageRect = stage.getBoundingClientRect();
      tooltip.classList.remove("hidden");
      tooltip.style.left = Math.min(stageRect.width - 230, Math.max(12, pos.clientX - stageRect.left + 14)) + "px";
      tooltip.style.top = Math.max(12, pos.clientY - stageRect.top - 10) + "px";

      if (hit === lastHoveredPhysicsNode) return;
      lastHoveredPhysicsNode = hit;

      if (hit.type === "hub") {
        tooltip.innerHTML =
          '<div style="font-weight: 600; color: ' + escapeHtml(hit.color) + '; margin-bottom: 4px;">' + escapeHtml(hit.name) + ' (Organ Hub)</div>' +
          '<div class="font-mono">System Median: <strong>' + escapeHtml(hit.median_tpm) + ' TPM</strong></div>' +
          '<div class="font-mono">Connected Sites: <strong>' + escapeHtml(hit.tissue_count) + '</strong></div>';
      } else {
        const totalSites = (gtexData.expression || []).length;
        tooltip.innerHTML =
          '<div style="font-weight: 600; color: ' + escapeHtml(hit.color) + '; margin-bottom: 4px;">' + escapeHtml(hit.name) + '</div>' +
          '<div>System: <strong>' + escapeHtml(hit.organ_system) + '</strong></div>' +
          '<div class="font-mono">Median: <strong class="text-teal">' + escapeHtml(hit.median_tpm) + ' TPM</strong> (log2: ' + escapeHtml(hit.log2_tpm) + ')</div>' +
          '<div class="font-mono">Atlas Rank: <strong>#' + escapeHtml(hit.rank) + ' / ' + totalSites + '</strong></div>';
      }
    }

    function onViewportMouseMove(evt) {
      if (currentTab !== "physics") return;
      if (isPanningViewport) {
        const viewport = document.getElementById("physics-viewport");
        const rect = viewport ? viewport.getBoundingClientRect() : { width: VIEWPORT_W, height: VIEWPORT_H };
        const scaleX = VIEWPORT_W / (rect.width || VIEWPORT_W);
        const scaleY = VIEWPORT_H / (rect.height || VIEWPORT_H);
        physicsPanX = panOriginX + (evt.clientX - panStartClientX) * scaleX;
        physicsPanY = panOriginY + (evt.clientY - panStartClientY) * scaleY;
        drawPhysics();
        return;
      }

      const pos = getViewportCoords(evt);
      if (draggedNode) {
        draggedNode.x = pos.x;
        draggedNode.y = pos.y;
        draggedNode.vx = 0;
        draggedNode.vy = 0;
        if (!physicsRunning) drawPhysics();
        return;
      }

      hoveredNode = findNodeAt(pos.x, pos.y);
      updatePhysicsTooltip(hoveredNode, pos);
    }

    function onViewportMouseUp() {
      draggedNode = null;
      isPanningViewport = false;
    }

    function onViewportWheel(evt) {
      evt.preventDefault();
      const factor = evt.deltaY < 0 ? 1.12 : 0.89;
      zoomPhysicsViewport(factor);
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
          wakePhysicsLoop();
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
        if (!physicsRunning) drawPhysics();
        evt.preventDefault();
      }
    }

    function onViewportTouchEnd() {
      draggedNode = null;
    }

    // -------------------------------------------------------------
    // 6. STRUCTURAL DATA DIAGRAM (3D WEBGL + SOFTWARE PROJECTION FALLBACK)
    // -------------------------------------------------------------
    let structuralInitialized = false;
    let structuralNodes = [];
    let structuralBonds = [];
    let structuralRotX = 0.32;
    let structuralRotY = -0.55;
    let structuralZoom = 1.0;
    let structuralAutoRotate = true;
    let structuralAnimId = null;
    let structuralDragging = false;
    let structuralLastX = 0;
    let structuralLastY = 0;
    let structuralProjectedPoints = [];
    let structuralUseWebGL = false;
    let structuralWebGLAvailable = false;
    let lastHoveredStructuralNode = null;

    function buildColorCache(hex) {
      const rgb = hexToRgb(hex);
      return { rgb: rgb, rgbNorm: [rgb.r / 255, rgb.g / 255, rgb.b / 255] };
    }

    function appendBackboneGeometry(meta) {
      const tealColor = buildColorCache(PALETTE.teal);
      const emeraldColor = buildColorCache(PALETTE.emerald);
      const backboneCount = 24;
      const tssIndex = Math.floor(backboneCount / 2);

      for (let i = 0; i < backboneCount; i++) {
        const t = (i / (backboneCount - 1)) * 2 - 1; // -1 to 1
        const angle = i * 0.48;
        const isTss = i === tssIndex;
        const colCache = isTss ? emeraldColor : tealColor;
        structuralNodes.push({
          id: "backbone_" + i,
          kind: isTss ? "tss" : "backbone",
          label: isTss ? (meta.gene_symbol + " TSS (" + meta.chromosome + ":" + meta.start + ")") : ("Locus Segment " + (i + 1)),
          detail: isTss ? "Transcription Start Site Anchor" : ("Chromosomal Helical Coordinate " + meta.chromosome),
          x: t * 185,
          y: Math.sin(angle) * 32,
          z: Math.cos(angle) * 32,
          radius: isTss ? 8.5 : 4.2,
          color: isTss ? PALETTE.emerald : PALETTE.teal,
          rgb: colCache.rgb,
          rgbNorm: colCache.rgbNorm
        });
        if (i > 0) {
          structuralBonds.push({
            a: i - 1,
            b: i,
            color: PALETTE.teal,
            rgb: tealColor.rgb,
            rgbNorm: tealColor.rgbNorm,
            width: 2.0
          });
        }
      }
      return tssIndex;
    }

    function appendEqtlGeometry(eqtls, tssIndex) {
      let maxP = 10.0;
      for (let i = 0; i < eqtls.length; i++) {
        if (eqtls[i].neg_log10_p_value > maxP) maxP = eqtls[i].neg_log10_p_value;
      }
      const eqtlColorMap = {};
      eqtls.forEach((e, idx) => {
        const distNorm = Math.max(-1, Math.min(1, (e.tss_distance || 0) / 2500));
        const pNorm = Math.max(0.15, Math.min(1, e.neg_log10_p_value / maxP));
        const azimuth = idx * 1.15;
        const col = semanticColorForEqtl3D(e);
        if (!eqtlColorMap[col]) eqtlColorMap[col] = buildColorCache(col);
        const colCache = eqtlColorMap[col];

        const nodeIdx = structuralNodes.length;
        structuralNodes.push({
          id: "eqtl_" + idx,
          kind: "eqtl",
          label: e.rs_id + " (" + e.tissue_name + ")",
          detail: "NES: " + (e.nes > 0 ? "+" : "") + e.nes + " | -log10(p): " + e.neg_log10_p_value.toFixed(2) + " | TSS: " + e.tss_distance + "bp",
          x: distNorm * 165,
          y: -(65 + pNorm * 95) * (e.nes >= 0 ? 1 : -1) * 0.75,
          z: Math.sin(azimuth) * (55 + pNorm * 65),
          radius: e.is_lead ? 7.2 : 5.0,
          color: col,
          rgb: colCache.rgb,
          rgbNorm: colCache.rgbNorm,
          isLead: e.is_lead
        });

        structuralBonds.push({
          a: tssIndex,
          b: nodeIdx,
          color: col,
          rgb: colCache.rgb,
          rgbNorm: colCache.rgbNorm,
          width: e.is_lead ? 1.8 : 1.0
        });
      });
    }

    function appendOrganAnchorGeometry(organs, tssIndex) {
      const indigoColor = buildColorCache(PALETTE.indigo);
      const maxOrgTpm = Math.max(...organs.map(o => o.median_tpm), 1.0);
      organs.forEach((os, idx) => {
        const phi = (idx / Math.max(1, organs.length)) * Math.PI * 2;
        const nodeIdx = structuralNodes.length;
        structuralNodes.push({
          id: "organ3d_" + os.name,
          kind: "organ",
          label: os.name + " System Anchor",
          detail: "System Median: " + os.median_tpm + " TPM (" + os.tissue_count + " tissues)",
          x: Math.cos(phi) * 155,
          y: 95,
          z: Math.sin(phi) * 135,
          radius: 5.5 + (os.median_tpm / maxOrgTpm) * 5.0,
          color: PALETTE.indigo,
          rgb: indigoColor.rgb,
          rgbNorm: indigoColor.rgbNorm
        });
        structuralBonds.push({
          a: tssIndex,
          b: nodeIdx,
          color: PALETTE.indigo,
          rgb: indigoColor.rgb,
          rgbNorm: indigoColor.rgbNorm,
          width: 0.9
        });
      });
    }

    function updateStructuralSummaryDom(meta, eqtlCount, organCount) {
      const summaryEl = document.getElementById("structural-locus-summary");
      if (!summaryEl) return;
      const safeMeta = meta || {};
      const safeEqtlCount = toSafeCount(eqtlCount);
      const safeOrganCount = toSafeCount(organCount);

      const makeRow = (prefix, strongText, suffix) => {
        const row = document.createElement("div");
        const pre = document.createElement("span");
        pre.textContent = prefix;
        const strong = document.createElement("strong");
        strong.textContent = String(strongText);
        row.appendChild(pre);
        row.appendChild(strong);
        if (suffix) {
          const suf = document.createElement("span");
          suf.textContent = suffix;
          row.appendChild(suf);
        }
        return row;
      };

      summaryEl.textContent = "";
      summaryEl.appendChild(
        makeRow(
          "Locus: ",
          (safeMeta.chromosome || "chr6") + ":" + (safeMeta.start || 0) + "-" + (safeMeta.end || 0) + " (" + (safeMeta.strand || "+") + ")"
        )
      );
      summaryEl.appendChild(
        makeRow(
          "3D Nodes: ",
          structuralNodes.length,
          " (24 Backbone, " + safeEqtlCount + " cis-eQTLs, " + safeOrganCount + " Organ Anchors)"
        )
      );
      summaryEl.appendChild(makeRow("Structural Bonds: ", structuralBonds.length));
    }

    function buildStructuralGeometry() {
      structuralNodes = [];
      structuralBonds = [];
      lastHoveredStructuralNode = null;
      const meta = gtexData.metadata || {};
      const eqtls = gtexData.eqtls || [];
      const organs = gtexData.organ_systems || [];

      const tssIndex = appendBackboneGeometry(meta);
      appendEqtlGeometry(eqtls, tssIndex);
      appendOrganAnchorGeometry(organs, tssIndex);
      updateStructuralSummaryDom(meta, eqtls.length, organs.length);
    }

    let structuralGlCanvas = null;
    let structuralGlState = null;

    function ensureStructuralWebGL(w, h) {
      if (structuralGlState && structuralGlCanvas) {
        if (structuralGlCanvas.width !== w || structuralGlCanvas.height !== h) {
          structuralGlCanvas.width = w;
          structuralGlCanvas.height = h;
        }
        return structuralGlState;
      }
      try {
        const glCanvas = document.createElement("canvas");
        glCanvas.width = w;
        glCanvas.height = h;
        const gl = glCanvas.getContext("webgl", { antialias: true, preserveDrawingBuffer: true }) ||
                   glCanvas.getContext("experimental-webgl", { antialias: true, preserveDrawingBuffer: true });
        if (!gl) return null;

        const vsSrc =
          "attribute vec3 aPos; attribute vec3 aColor; attribute float aSize; varying vec3 vColor;" +
          "void main() { gl_Position = vec4(aPos, 1.0); gl_PointSize = aSize; vColor = aColor; }";
        const fsSrc =
          "precision mediump float; uniform float uPointMode; uniform float uAlpha; varying vec3 vColor;" +
          "void main() { if (uPointMode > 0.5) { vec2 d = gl_PointCoord - vec2(0.5, 0.5); if (dot(d, d) > 0.25) discard; } gl_FragColor = vec4(vColor, uAlpha); }";

        const compile = (type, src) => {
          const sh = gl.createShader(type);
          gl.shaderSource(sh, src);
          gl.compileShader(sh);
          if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) return null;
          return sh;
        };
        const vs = compile(gl.VERTEX_SHADER, vsSrc);
        const fs = compile(gl.FRAGMENT_SHADER, fsSrc);
        if (!vs || !fs) return null;

        const prog = gl.createProgram();
        gl.attachShader(prog, vs);
        gl.attachShader(prog, fs);
        gl.linkProgram(prog);
        if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) return null;

        structuralGlCanvas = glCanvas;
        structuralGlState = {
          gl: gl,
          prog: prog,
          buf: gl.createBuffer(),
          aPos: gl.getAttribLocation(prog, "aPos"),
          aColor: gl.getAttribLocation(prog, "aColor"),
          aSize: gl.getAttribLocation(prog, "aSize"),
          uPointMode: gl.getUniformLocation(prog, "uPointMode"),
          uAlpha: gl.getUniformLocation(prog, "uAlpha"),
          lineBuf: null,
          pointBuf: null
        };
        return structuralGlState;
      } catch (e) {
        return null;
      }
    }

    const WEBGL_VERTEX_STRIDE = 7;

    function writeNdcVertex(buf, offset, sx, sy, z, rgbNorm, size, w, h) {
      buf[offset] = (sx / w) * 2.0 - 1.0;
      buf[offset + 1] = 1.0 - (sy / h) * 2.0;
      buf[offset + 2] = Math.max(-0.99, Math.min(0.99, z / 600.0));
      buf[offset + 3] = rgbNorm[0];
      buf[offset + 4] = rgbNorm[1];
      buf[offset + 5] = rgbNorm[2];
      buf[offset + 6] = size;
      return offset + WEBGL_VERTEX_STRIDE;
    }

    function bindWebGLVertexAttribs(gl, st) {
      const byteStride = WEBGL_VERTEX_STRIDE * 4;
      gl.enableVertexAttribArray(st.aPos);
      gl.vertexAttribPointer(st.aPos, 3, gl.FLOAT, false, byteStride, 0);
      gl.enableVertexAttribArray(st.aColor);
      gl.vertexAttribPointer(st.aColor, 3, gl.FLOAT, false, byteStride, 3 * 4);
      gl.enableVertexAttribArray(st.aSize);
      gl.vertexAttribPointer(st.aSize, 1, gl.FLOAT, false, byteStride, 6 * 4);
    }

    function drawWebGLLines(gl, st, w, h) {
      const maxLineFloats = structuralBonds.length * WEBGL_VERTEX_STRIDE * 2;
      if (maxLineFloats === 0) return;
      if (!st.lineBuf || st.lineBuf.length < maxLineFloats) {
        st.lineBuf = new Float32Array(maxLineFloats);
      }
      let offset = 0;
      for (let i = 0; i < structuralBonds.length; i++) {
        const b = structuralBonds[i];
        const pa = structuralProjectedPoints[b.a];
        const pb = structuralProjectedPoints[b.b];
        if (!pa || !pb) continue;
        offset = writeNdcVertex(st.lineBuf, offset, pa.sx, pa.sy, pa.z, b.rgbNorm, 1.0, w, h);
        offset = writeNdcVertex(st.lineBuf, offset, pb.sx, pb.sy, pb.z, b.rgbNorm, 1.0, w, h);
      }
      if (offset === 0) return;
      gl.bufferData(gl.ARRAY_BUFFER, st.lineBuf.subarray(0, offset), gl.DYNAMIC_DRAW);
      bindWebGLVertexAttribs(gl, st);
      gl.uniform1f(st.uPointMode, 0.0);
      gl.uniform1f(st.uAlpha, isDarkMode ? 0.45 : 0.52);
      gl.drawArrays(gl.LINES, 0, offset / WEBGL_VERTEX_STRIDE);
    }

    function drawWebGLPoints(gl, st, w, h) {
      const pointFloats = structuralProjectedPoints.length * WEBGL_VERTEX_STRIDE;
      if (pointFloats === 0) return;
      if (!st.pointBuf || st.pointBuf.length < pointFloats) {
        st.pointBuf = new Float32Array(pointFloats);
      }
      let offset = 0;
      for (let i = 0; i < structuralProjectedPoints.length; i++) {
        const item = structuralProjectedPoints[i];
        offset = writeNdcVertex(
          st.pointBuf,
          offset,
          item.sx,
          item.sy,
          item.z,
          item.node.rgbNorm,
          Math.max(5.0, item.r * 2.0),
          w,
          h
        );
      }
      gl.bufferData(gl.ARRAY_BUFFER, st.pointBuf.subarray(0, offset), gl.DYNAMIC_DRAW);
      bindWebGLVertexAttribs(gl, st);
      gl.uniform1f(st.uPointMode, 1.0);
      gl.uniform1f(st.uAlpha, 1.0);
      gl.drawArrays(gl.POINTS, 0, offset / WEBGL_VERTEX_STRIDE);
    }

    function renderStructuralWebGL(w, h, tokens) {
      const st = ensureStructuralWebGL(w, h);
      if (!st) return false;
      const gl = st.gl;
      const bg = hexToRgb(tokens.bgCard);
      gl.viewport(0, 0, w, h);
      gl.clearColor(bg.r / 255, bg.g / 255, bg.b / 255, 1.0);
      gl.enable(gl.DEPTH_TEST);
      gl.depthFunc(gl.LEQUAL);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);

      gl.useProgram(st.prog);
      gl.bindBuffer(gl.ARRAY_BUFFER, st.buf);

      drawWebGLLines(gl, st, w, h);
      drawWebGLPoints(gl, st, w, h);
      return true;
    }

    function onStructuralMouseDown(evt) {
      structuralDragging = true;
      structuralLastX = evt.clientX;
      structuralLastY = evt.clientY;
    }

    function onStructuralMouseMove(evt) {
      if (currentTab !== "structural") return;
      if (!structuralDragging) {
        handleStructuralHover(evt);
        return;
      }
      const dx = evt.clientX - structuralLastX;
      const dy = evt.clientY - structuralLastY;
      structuralLastX = evt.clientX;
      structuralLastY = evt.clientY;
      structuralRotY += dx * 0.0085;
      structuralRotX = Math.max(-1.35, Math.min(1.35, structuralRotX + dy * 0.0085));
      drawStructural3D();
    }

    function onStructuralMouseUp() {
      structuralDragging = false;
    }

    function onStructuralWheel(evt) {
      evt.preventDefault();
      const factor = evt.deltaY < 0 ? 1.12 : 0.89;
      zoomStructural3D(factor);
    }

    function initStructural3D() {
      const canvas = document.getElementById("structural-3d-canvas");
      if (!canvas) return;

      if (!structuralInitialized) {
        buildStructuralGeometry();
        structuralWebGLAvailable = Boolean(ensureStructuralWebGL(canvas.width, canvas.height));
        structuralUseWebGL = structuralWebGLAvailable;
        updateStructuralRendererBadge();

        canvas.addEventListener("mousedown", onStructuralMouseDown);
        window.addEventListener("mousemove", onStructuralMouseMove);
        window.addEventListener("mouseup", onStructuralMouseUp);
        canvas.addEventListener("wheel", onStructuralWheel, { passive: false });

        structuralInitialized = true;
      }

      drawStructural3D();
      if (structuralAutoRotate && !structuralAnimId && currentTab === "structural") {
        structuralLoop();
      }
    }

    function updateStructuralRendererBadge() {
      const badge = document.getElementById("structural-renderer-badge");
      if (!badge) return;
      if (structuralUseWebGL && structuralWebGLAvailable) {
        badge.textContent = "RENDERER: WEBGL_HARDWARE + 3D_PROJECTION";
        badge.className = "status-badge status-validated";
      } else {
        badge.textContent = "RENDERER: SOFTWARE_3D_FALLBACK";
        badge.className = "status-badge status-teal";
      }
    }

    function toggleStructuralProjectionMode() {
      structuralUseWebGL = structuralWebGLAvailable ? !structuralUseWebGL : false;
      updateStructuralRendererBadge();
      drawStructural3D();
    }

    function toggleStructuralAutoRotate() {
      structuralAutoRotate = !structuralAutoRotate;
      const btn = document.getElementById("structural-rotate-btn");
      if (btn) {
        btn.textContent = structuralAutoRotate ? "Auto-Rotate: ON" : "Auto-Rotate: OFF";
        btn.className = structuralAutoRotate ? "ctrl-btn ctrl-active" : "ctrl-btn";
        btn.setAttribute("aria-pressed", structuralAutoRotate ? "true" : "false");
      }
      if (structuralAutoRotate && !structuralAnimId && currentTab === "structural") {
        structuralLoop();
      } else if (!structuralAutoRotate && structuralAnimId) {
        cancelAnimationFrame(structuralAnimId);
        structuralAnimId = null;
      }
    }

    function zoomStructural3D(factor) {
      structuralZoom = Math.max(0.5, Math.min(2.6, structuralZoom * factor));
      drawStructural3D();
    }

    function resetStructural3D() {
      structuralRotX = 0.32;
      structuralRotY = -0.55;
      structuralZoom = 1.0;
      drawStructural3D();
    }

    function project3DPoint(pt, w, h, trig) {
      const cosY = trig ? trig.cosY : Math.cos(structuralRotY);
      const sinY = trig ? trig.sinY : Math.sin(structuralRotY);
      const cosX = trig ? trig.cosX : Math.cos(structuralRotX);
      const sinX = trig ? trig.sinX : Math.sin(structuralRotX);

      const x1 = pt.x * cosY - pt.z * sinY;
      const z1 = pt.x * sinY + pt.z * cosY;
      const y2 = pt.y * cosX - z1 * sinX;
      const z2 = pt.y * sinX + z1 * cosX;

      const fov = 520;
      const viewerDist = 420;
      const depth = Math.max(80, viewerDist + z2);
      const scale = (fov / depth) * structuralZoom;

      return {
        sx: w / 2 + x1 * scale,
        sy: h / 2 + y2 * scale,
        z: z2,
        scale: scale
      };
    }

    function drawStructural2DFallback(ctx, w, h, tokens) {
      ctx.fillStyle = tokens.bgCard;
      ctx.fillRect(0, 0, w, h);

      const bondAlpha = isDarkMode ? 0.42 : 0.48;
      structuralBonds.forEach(b => {
        const pa = structuralProjectedPoints[b.a];
        const pb = structuralProjectedPoints[b.b];
        if (!pa || !pb) return;
        const rgb = b.rgb || hexToRgb(b.color);
        ctx.strokeStyle = "rgba(" + rgb.r + "," + rgb.g + "," + rgb.b + "," + bondAlpha + ")";
        ctx.lineWidth = b.width;
        ctx.beginPath();
        ctx.moveTo(pa.sx, pa.sy);
        ctx.lineTo(pb.sx, pb.sy);
        ctx.stroke();
      });
    }

    function drawStructuralHud(ctx, h, tokens, renderedWithWebGL) {
      ctx.strokeStyle = tokens.gridLine;
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(24, h - 24);
      ctx.lineTo(94, h - 24);
      ctx.moveTo(24, h - 24);
      ctx.lineTo(24, h - 94);
      ctx.stroke();

      ctx.fillStyle = tokens.textSecondary;
      ctx.font = "10px 'IBM Plex Mono', monospace";
      const modeTag = renderedWithWebGL ? "WEBGL" : "SOFTWARE_3D";
      ctx.fillText("3D LOCUS CONFORMATION | " + modeTag + " | ZOOM: " + structuralZoom.toFixed(2) + "x", 32, h - 30);
    }

    function tryCompositeWebGLFrame(ctx, w, h, tokens) {
      if (!structuralUseWebGL || !structuralWebGLAvailable) return false;
      if (!renderStructuralWebGL(w, h, tokens)) return false;
      if (!structuralGlCanvas || typeof ctx.drawImage !== "function") return false;
      ctx.drawImage(structuralGlCanvas, 0, 0, w, h);
      return true;
    }

    function drawStructural2DNodes(ctx, items, tokens) {
      items.forEach(item => {
        const n = item.node;
        ctx.beginPath();
        ctx.arc(item.sx, item.sy, item.r, 0, Math.PI * 2);
        ctx.fillStyle = n.color;
        ctx.fill();
        ctx.lineWidth = n.kind === "tss" || n.isLead ? 2.0 : 1.0;
        ctx.strokeStyle = tokens.textPrimary;
        ctx.stroke();
      });
    }

    function drawStructuralLabels(ctx, items, tokens) {
      const placedLabels = [];
      items.forEach(item => {
        const n = item.node;
        if (n.kind !== "tss" && !n.isLead && n.kind !== "organ") return;
        const lx = item.sx + item.r + 5;
        const ly = item.sy + 3;
        const overlaps = placedLabels.some(pl => Math.abs(pl.x - lx) < 78 && Math.abs(pl.y - ly) < 13);
        if (overlaps) return;

        placedLabels.push({ x: lx, y: ly });
        ctx.fillStyle = tokens.textPrimary;
        ctx.font = "10px 'IBM Plex Mono', monospace";
        const shortLbl = n.label.length > 22 ? n.label.substring(0, 20) + ".." : n.label;
        ctx.fillText(shortLbl, lx, ly);
      });
    }

    function drawStructural3D() {
      const canvas = document.getElementById("structural-3d-canvas");
      if (!canvas) return;
      const ctx = canvas.getContext("2d");
      if (!ctx) return;

      const tokens = activeThemeTokens();
      const w = canvas.width;
      const h = canvas.height;
      const trig = {
        cosY: Math.cos(structuralRotY),
        sinY: Math.sin(structuralRotY),
        cosX: Math.cos(structuralRotX),
        sinX: Math.sin(structuralRotX)
      };

      structuralProjectedPoints = structuralNodes.map((n, idx) => {
        const proj = project3DPoint(n, w, h, trig);
        return {
          idx: idx,
          node: n,
          sx: proj.sx,
          sy: proj.sy,
          z: proj.z,
          r: Math.max(2.5, n.radius * proj.scale)
        };
      });

      const renderedWithWebGL = tryCompositeWebGLFrame(ctx, w, h, tokens);
      if (!renderedWithWebGL) {
        drawStructural2DFallback(ctx, w, h, tokens);
      }

      drawStructuralHud(ctx, h, tokens, renderedWithWebGL);

      // Depth-sort back-to-front; in WebGL mode only label-eligible nodes need sorting
      const toSort = renderedWithWebGL
        ? structuralProjectedPoints.filter(p => p.node.kind === "tss" || p.node.isLead || p.node.kind === "organ")
        : [...structuralProjectedPoints];
      toSort.sort((a, b) => b.z - a.z);
      if (!renderedWithWebGL) {
        drawStructural2DNodes(ctx, toSort, tokens);
      }
      drawStructuralLabels(ctx, toSort, tokens);
    }

    function handleStructuralHover(evt) {
      const canvas = document.getElementById("structural-3d-canvas");
      if (!canvas) return;
      const tooltip = document.getElementById("structural-3d-tooltip");
      const readout = document.getElementById("structural-selected-Readout");

      const rect = canvas.getBoundingClientRect();
      const mx = (evt.clientX - rect.left) * (canvas.width / (rect.width || canvas.width));
      const my = (evt.clientY - rect.top) * (canvas.height / (rect.height || canvas.height));
      if (mx < 0 || mx > canvas.width || my < 0 || my > canvas.height) {
        if (tooltip && lastHoveredStructuralNode) tooltip.classList.add("hidden");
        lastHoveredStructuralNode = null;
        return;
      }

      let hit = null;
      for (let i = 0; i < structuralProjectedPoints.length; i++) {
        const p = structuralProjectedPoints[i];
        const dx = p.sx - mx;
        const dy = p.sy - my;
        if (dx * dx + dy * dy <= (p.r + 5) * (p.r + 5)) {
          if (!hit || p.z < hit.z) {
            hit = p;
          }
        }
      }

      if (!hit) {
        if (tooltip) tooltip.classList.add("hidden");
        lastHoveredStructuralNode = null;
        return;
      }

      if (tooltip) {
        tooltip.classList.remove("hidden");
        tooltip.style.left = Math.min(rect.width - 220, Math.max(10, evt.clientX - rect.left + 14)) + "px";
        tooltip.style.top = Math.max(10, evt.clientY - rect.top - 10) + "px";
      }

      if (hit.node === lastHoveredStructuralNode) return;
      lastHoveredStructuralNode = hit.node;

      if (tooltip) {
        tooltip.innerHTML =
          '<div style="font-weight: 600; color: ' + escapeHtml(hit.node.color) + ';">' + escapeHtml(hit.node.label) + '</div>' +
          '<div class="font-mono">' + escapeHtml(hit.node.detail) + '</div>';
      }
      if (readout) {
        readout.innerHTML =
          '<strong style="color: ' + escapeHtml(hit.node.color) + ';">' + escapeHtml(hit.node.label) + '</strong><br>' +
          escapeHtml(hit.node.detail);
      }
    }

    function structuralLoop() {
      if (structuralAutoRotate && currentTab === "structural") {
        if (!structuralDragging) {
          structuralRotY += 0.0045;
          drawStructural3D();
        }
        structuralAnimId = requestAnimationFrame(structuralLoop);
      } else {
        structuralAnimId = null;
      }
    }

    // -------------------------------------------------------------
    // 7. ORGAN SYSTEM CONCENTRATION MATRIX & BREAKDOWN (Section 5)
    // -------------------------------------------------------------
    function renderOrganHeatmap(heatmapWrap, systems, maxMed, tokens) {
      if (systems.length === 0) {
        heatmapWrap.innerHTML = '<div style="padding: 1.5rem; text-align: center; color: var(--text-secondary);">No organ system expression breakdown available for this query.</div>';
        return;
      }

      const maxPeak = Math.max(...systems.map(s => s.max_tpm || s.median_tpm), 1.0);
      const cellW = 210;
      const rowH = 26;
      const leftW = 240;
      const svgW = leftW + cellW * 3 + 30;
      const svgH = 36 + systems.length * (rowH + 4);

      const parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + svgW + ' ' + svgH + '" style="width: 100%; height: auto; display: block; background: transparent;">'
      ];
      const cols = ["System Median TPM", "Peak Tissue TPM", "Tissue Coverage"];
      cols.forEach((cName, ci) => {
        parts.push('<text x="' + (leftW + ci * cellW + (cellW - 8) / 2) + '" y="20" text-anchor="middle" font-family="var(--font-mono)" font-size="11" font-weight="600" fill="' + tokens.textSecondary + '">' + cName + '</text>');
      });

      systems.forEach((s, ri) => {
        const y = 30 + ri * (rowH + 4);
        const nMed = s.median_tpm / maxMed;
        const nPeak = (s.max_tpm || s.median_tpm) / maxPeak;
        const nCount = Math.min(1, s.tissue_count / 13);

        parts.push('<text x="' + (leftW - 14) + '" y="' + (y + rowH / 2 + 4) + '" text-anchor="end" font-family="var(--font-sans)" font-size="11" font-weight="500" fill="' + tokens.textPrimary + '">' + escapeHtml(s.name) + '</text>');

        const vals = [
          { bg: heatmapGradientColor(nMed), norm: nMed, txt: s.median_tpm.toFixed(2) + " TPM" },
          { bg: heatmapGradientColor(nPeak), norm: nPeak, txt: (s.max_tpm || s.median_tpm).toFixed(2) + " TPM" },
          { bg: heatmapGradientColor(nCount), norm: nCount, txt: s.tissue_count + " sites" }
        ];
        vals.forEach((cell, ci) => {
          const cx = leftW + ci * cellW;
          const txtColor = (!isDarkMode && cell.norm >= 0.28) ? "#FFFFFF" : tokens.textPrimary;
          parts.push(
            '<rect x="' + cx + '" y="' + y + '" width="' + (cellW - 8) + '" height="' + rowH + '" rx="4" fill="' + cell.bg + '" stroke="' + tokens.border + '" stroke-width="1" />',
            '<text x="' + (cx + (cellW - 8) / 2) + '" y="' + (y + rowH / 2 + 4) + '" text-anchor="middle" font-family="var(--font-mono)" font-size="11" font-weight="600" fill="' + txtColor + '">' + escapeHtml(cell.txt) + '</text>'
          );
        });
      });

      parts.push('</svg>');
      heatmapWrap.innerHTML = parts.join("");
    }

    function renderOrganCards(grid, systems, maxMed) {
      grid.innerHTML = "";
      systems.forEach(s => {
        const accent = semanticColorForOrganRatio(s.median_tpm / maxMed);
        const card = document.createElement("div");
        card.className = "bento-cell";
        const tissueTags = (s.tissues || []).map(t => '<span class="organ-tissue-tag">' + escapeHtml(t) + '</span>').join("");
        card.innerHTML =
          '<div style="display: flex; align-items: center; justify-content: space-between; margin-bottom: 0.5rem;">' +
            '<h3 style="margin: 0; font-size: 0.95rem; font-weight: 600; color: ' + accent + ';">' + escapeHtml(s.name) + '</h3>' +
            '<span class="status-badge status-nominal">' + escapeHtml(s.tissue_count) + ' tissues</span>' +
          '</div>' +
          '<div style="display: flex; align-items: baseline; gap: 0.5rem; margin-bottom: 0.5rem;">' +
            '<span class="font-mono" style="font-size: 1.5rem; font-weight: 700;">' + escapeHtml(s.median_tpm) + '</span>' +
            '<span class="font-mono text-muted" style="font-size: 0.75rem;">System Median TPM (Peak: ' + escapeHtml(s.max_tpm !== undefined ? s.max_tpm : s.median_tpm) + ')</span>' +
          '</div>' +
          '<div class="organ-tag-list">' + tissueTags + '</div>';
        grid.appendChild(card);
      });
    }

    function renderOrganSystems() {
      const grid = document.getElementById("organ-systems-grid");
      const heatmapWrap = document.getElementById("organ-heatmap-container");
      const systems = gtexData.organ_systems || [];
      const tokens = activeThemeTokens();
      const maxMed = Math.max(...systems.map(s => s.median_tpm), 1.0);

      if (heatmapWrap) renderOrganHeatmap(heatmapWrap, systems, maxMed, tokens);
      if (grid) renderOrganCards(grid, systems, maxMed);
    }

    // -------------------------------------------------------------
    // 8. cis-eQTL REGULATORY VOLCANO MAP (SVG)
    // -------------------------------------------------------------
    function renderEqtlChart() {
      const container = document.getElementById("eqtl-volcano-container");
      if (!container) return;
      const eqtls = gtexData.eqtls || [];
      if (eqtls.length === 0) {
        container.innerHTML = '<div style="padding: 1.5rem; text-align: center; color: var(--text-secondary);">No significant cis-eQTL associations reported for this locus in GTEx v10.</div>';
        return;
      }

      const tokens = activeThemeTokens();
      const w = 1080;
      const h = 380;
      const padL = 70;
      const padR = 40;
      const padT = 28;
      const padB = 48;
      const plotW = w - padL - padR;
      const plotH = h - padT - padB;

      let rawMaxP = 10.0;
      let rawMaxNES = 1.0;
      for (let i = 0; i < eqtls.length; i++) {
        const eq = eqtls[i];
        if (eq.neg_log10_p_value > rawMaxP) rawMaxP = eq.neg_log10_p_value;
        const absNes = Math.abs(eq.nes);
        if (absNes > rawMaxNES) rawMaxNES = absNes;
      }
      const maxP = rawMaxP * 1.15;
      const maxNES = rawMaxNES * 1.2;
      const threshP = 5.0;
      const threshY = padT + plotH - (threshP / maxP) * plotH;

      const scaleX = (nes) => padL + ((nes + maxNES) / (2 * maxNES)) * plotW;
      const scaleY = (lp) => padT + plotH - (lp / maxP) * plotH;

      const parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + w + ' ' + h + '" style="width: 100%; height: auto; display: block; background: transparent;">'
      ];

      // Subtle Axis Gridlines (#E7E5E4 in light mode, #292A30 in dark mode)
      for (let i = 0; i <= 4; i++) {
        const gy = padT + (i / 4) * plotH;
        const pValLabel = ((1 - i / 4) * maxP).toFixed(1);
        parts.push(
          '<line x1="' + padL + '" y1="' + gy.toFixed(1) + '" x2="' + (padL + plotW) + '" y2="' + gy.toFixed(1) + '" stroke="' + tokens.gridLine + '" stroke-width="1" />',
          '<text x="' + (padL - 10) + '" y="' + (gy + 4).toFixed(1) + '" text-anchor="end" font-family="var(--font-mono)" font-size="10" fill="' + tokens.textSecondary + '">' + pValLabel + '</text>'
        );
      }

      for (let i = 0; i <= 4; i++) {
        const gx = padL + (i / 4) * plotW;
        const nesLabel = (-maxNES + (i / 4) * (2 * maxNES)).toFixed(2);
        parts.push(
          '<line x1="' + gx.toFixed(1) + '" y1="' + padT + '" x2="' + gx.toFixed(1) + '" y2="' + (padT + plotH) + '" stroke="' + tokens.gridLine + '" stroke-width="1" />',
          '<text x="' + gx.toFixed(1) + '" y="' + (padT + plotH + 18) + '" text-anchor="middle" font-family="var(--font-mono)" font-size="10" fill="' + tokens.textSecondary + '">' + nesLabel + '</text>'
        );
      }

      // Zero NES axis & Deep Rose Significance Threshold (p = 1e-5)
      parts.push(
        '<line x1="' + scaleX(0).toFixed(1) + '" y1="' + padT + '" x2="' + scaleX(0).toFixed(1) + '" y2="' + (padT + plotH) + '" stroke="' + PALETTE.amber + '" stroke-width="1.2" stroke-dasharray="3,3" />',
        '<line x1="' + padL + '" y1="' + threshY.toFixed(1) + '" x2="' + (padL + plotW) + '" y2="' + threshY.toFixed(1) + '" stroke="' + PALETTE.rose + '" stroke-width="1.5" stroke-dasharray="4,4" />',
        '<text x="' + (padL + plotW - 6) + '" y="' + (threshY - 6).toFixed(1) + '" fill="' + PALETTE.rose + '" font-family="var(--font-mono)" font-size="10" font-weight="600" text-anchor="end">Significance Threshold (p = 1e-5)</text>'
      );

      const NL = String.fromCharCode(10);
      eqtls.forEach(e => {
        const cx = scaleX(e.nes);
        const cy = scaleY(e.neg_log10_p_value);
        const fillCol = semanticColorForNes(e.nes);
        const r = e.is_lead ? 6.0 : 4.2;
        const strokeAttr = e.is_lead
          ? ' stroke="' + PALETTE.indigo + '" stroke-width="2"'
          : ' stroke="' + tokens.bgCard + '" stroke-width="1"';

        const tip = [
          e.rs_id + " | " + e.tissue_name,
          "NES: " + e.nes + " (Slope)",
          "p-value: " + e.p_value.toExponential(2) + " (-log10: " + e.neg_log10_p_value + ")",
          "TSS Distance: " + e.tss_distance + " bp",
          "Lead: " + e.is_lead
        ].join(NL);

        parts.push(
          '<circle cx="' + cx.toFixed(1) + '" cy="' + cy.toFixed(1) + '" r="' + r + '" fill="' + fillCol + '"' + strokeAttr + ' data-rsid="' + escapeHtml(e.rs_id) + '">' +
          '<title>' + escapeHtml(tip) + '</title>' +
          '</circle>'
        );
      });

      parts.push(
        '<text x="' + (padL + plotW / 2) + '" y="' + (h - 14) + '" text-anchor="middle" font-family="var(--font-mono)" font-size="11" font-weight="600" fill="' + tokens.textSecondary + '">Normalized Effect Size (NES Slope)</text>',
        '<text x="20" y="' + (padT + plotH / 2) + '" text-anchor="middle" font-family="var(--font-mono)" font-size="11" font-weight="600" fill="' + tokens.textSecondary + '" transform="rotate(-90 20 ' + (padT + plotH / 2) + ')">-log10(p-value)</text>',
        '</svg>'
      );
      container.innerHTML = parts.join("");
    }

    // -------------------------------------------------------------
    // 9. TABULAR DATA EXPLORER & CSV EXPORT (Section 4)
    // -------------------------------------------------------------
    let lastRenderedTableDataset = null;
    let tableSearchTimer = null;

    function debouncedRenderTable() {
      if (tableSearchTimer) clearTimeout(tableSearchTimer);
      tableSearchTimer = setTimeout(() => {
        tableSearchTimer = null;
        renderTable();
      }, 120);
    }

    function renderExpressionTable(q, thead, tbody, updateHeader) {
      if (updateHeader) {
        thead.innerHTML =
          '<tr>' +
            '<th class="num">Rank</th>' +
            '<th>Tissue Site</th>' +
            '<th>Organ System</th>' +
            '<th class="num text-right">Median TPM</th>' +
            '<th class="num text-right">log2(TPM + 1)</th>' +
          '</tr>';
      }
      const allRows = gtexData.expression || [];
      const filtered = q
        ? allRows.filter(t => t.tissue_name.toLowerCase().includes(q) || t.organ_system.toLowerCase().includes(q))
        : allRows;
      tbody.innerHTML = filtered.map(t =>
        '<tr>' +
          '<td class="num text-muted">' + escapeHtml(t.rank) + '</td>' +
          '<td><strong>' + escapeHtml(t.tissue_name) + '</strong></td>' +
          '<td><span class="status-badge status-nominal">' + escapeHtml(t.organ_system) + '</span></td>' +
          '<td class="num text-right"><strong class="text-teal">' + t.median_tpm.toFixed(2) + '</strong></td>' +
          '<td class="num text-right text-muted">' + t.log2_tpm.toFixed(2) + '</td>' +
        '</tr>'
      ).join("");
    }

    function renderEqtlTable(q, thead, tbody, updateHeader) {
      if (updateHeader) {
        thead.innerHTML =
          '<tr>' +
            '<th>Variant (rsID)</th>' +
            '<th>Tissue Site</th>' +
            '<th class="num">Genomic Position</th>' +
            '<th class="num text-right">p-value</th>' +
            '<th class="num text-right">-log10(p)</th>' +
            '<th class="num text-right">NES Slope</th>' +
            '<th class="text-center">State</th>' +
          '</tr>';
      }
      const allRows = gtexData.eqtls || [];
      const filtered = q
        ? allRows.filter(e =>
            e.rs_id.toLowerCase().includes(q) ||
            e.tissue_name.toLowerCase().includes(q) ||
            e.variant_id.toLowerCase().includes(q)
          )
        : allRows;
      tbody.innerHTML = filtered.map(e =>
        '<tr>' +
          '<td class="num"><strong>' + escapeHtml(e.rs_id) + '</strong></td>' +
          '<td>' + escapeHtml(e.tissue_name) + '</td>' +
          '<td class="num text-muted">' + escapeHtml(e.chromosome) + ':' + escapeHtml(e.position) + '</td>' +
          '<td class="num text-right">' + e.p_value.toExponential(2) + '</td>' +
          '<td class="num text-right"><strong>' + e.neg_log10_p_value.toFixed(2) + '</strong></td>' +
          '<td class="num text-right"><strong class="' + nesTextClass(e.nes) + '">' + (e.nes > 0 ? '+' : '') + e.nes.toFixed(3) + '</strong></td>' +
          '<td class="text-center">' + (e.is_lead ? '<span class="status-badge status-indigo">LEAD</span>' : '<span class="font-mono text-muted">NOMINAL</span>') + '</td>' +
        '</tr>'
      ).join("");
    }

    function renderTable() {
      const searchEl = document.getElementById("table-search");
      const selectEl = document.getElementById("table-dataset-select");
      const thead = document.getElementById("table-thead");
      const tbody = document.getElementById("table-tbody");
      if (!thead || !tbody) return;

      const q = searchEl ? searchEl.value.toLowerCase().trim() : "";
      const dataset = selectEl ? selectEl.value : "expression";
      const updateHeader = dataset !== lastRenderedTableDataset;
      lastRenderedTableDataset = dataset;

      if (dataset === "expression") {
        renderExpressionTable(q, thead, tbody, updateHeader);
      } else {
        renderEqtlTable(q, thead, tbody, updateHeader);
      }
    }

    function csvCell(v) {
      let s = String(v ?? "");
      if ((/^[\\s]*[=+\\-@]/.test(s) || /^[\\t\\r]/.test(s)) && !/^-?\\d+(\\.\\d+)?([eE][+-]?\\d+)?$/.test(s)) {
        s = "'" + s;
      }
      return '"' + s.replace(/"/g, '""') + '"';
    }

    function exportCSV() {
      const selectEl = document.getElementById("table-dataset-select");
      const dataset = selectEl ? selectEl.value : "expression";
      const NL = String.fromCharCode(10);
      const rows = [];
      if (dataset === "expression") {
        rows.push("Rank,Tissue_Site,Organ_System,Median_TPM,Log2_TPM");
        (gtexData.expression || []).forEach(t => {
          rows.push([t.rank, t.tissue_name, t.organ_system, t.median_tpm, t.log2_tpm].map(csvCell).join(","));
        });
      } else {
        rows.push("Variant_ID,rsID,Tissue,Chromosome,Position,p_value,neg_log10_p_value,NES,Lead_Variant");
        (gtexData.eqtls || []).forEach(e => {
          rows.push([e.variant_id, e.rs_id, e.tissue_name, e.chromosome, e.position, e.p_value, e.neg_log10_p_value, e.nes, e.is_lead].map(csvCell).join(","));
        });
      }
      const csv = rows.join(NL) + NL;
      if (typeof Blob !== "undefined" && typeof URL !== "undefined" && typeof URL.createObjectURL === "function") {
        const blob = new Blob([csv], { type: "text/csv;charset=utf-8;" });
        const url = URL.createObjectURL(blob);
        const link = document.createElement("a");
        const safeSymbol = String((gtexData.metadata && gtexData.metadata.gene_symbol) || "gene")
          .replace(/[^A-Za-z0-9._-]+/g, "_")
          .replace(/^_+|_+$/g, "") || "gene";
        link.setAttribute("href", url);
        link.setAttribute("download", "gtex_" + safeSymbol + "_" + dataset + ".csv");
        document.body.appendChild(link);
        link.click();
        document.body.removeChild(link);
        if (typeof URL.revokeObjectURL === "function") {
          URL.revokeObjectURL(url);
        }
      }
      return csv;
    }

    // -------------------------------------------------------------
    // 10. DYNAMIC INCREMENTAL STATE UPDATES & LIVE SSE STREAMING
    // -------------------------------------------------------------
    function syncDashboardSummaryDom(meta, metrics) {
      const setText = (id, val) => {
        const el = document.getElementById(id);
        if (el && val !== undefined && val !== null) el.textContent = String(val);
      };

      setText("header-gene-symbol", meta.gene_symbol);
      setText("header-gene-type", meta.gene_type);
      setText("header-tau-badge", metrics.specificity_category);
      const tauBadge = document.getElementById("header-tau-badge");
      if (tauBadge && metrics.tau_index !== undefined && metrics.tau_index !== null) {
        tauBadge.className = tauBadgeClassForValue(Number(metrics.tau_index));
      }
      setText("header-gene-name", meta.gene_name);
      setText("header-gencode-id", meta.gencode_id);
      if (meta.chromosome && meta.start !== undefined && meta.end !== undefined) {
        setText("header-coordinates", meta.chromosome + ":" + meta.start + "-" + meta.end + " (" + (meta.strand || "+") + ")");
      }
      setText("header-dataset", meta.dataset);
      setText("header-gencode-ver", meta.gencode_version);
      setText("header-generated-at", meta.generated_at);

      setText("kpi-top-tissue", metrics.top_tissue);
      const topTissueEl = document.getElementById("kpi-top-tissue");
      if (topTissueEl && metrics.top_tissue !== undefined && metrics.top_tissue !== null) {
        topTissueEl.setAttribute("title", String(metrics.top_tissue));
      }
      if (metrics.max_tpm !== undefined && metrics.max_tpm !== null) {
        setText("kpi-top-tissue-sub", "Peak: " + metrics.max_tpm + " TPM");
      }
      setText("kpi-max-tpm", metrics.max_tpm);
      if (metrics.dynamic_ratio !== undefined && metrics.dynamic_ratio !== null) {
        setText("kpi-dynamic-ratio", "Dynamic Ratio: " + metrics.dynamic_ratio + "x");
      }
      setText("kpi-tau-index", metrics.tau_index);
      if (
        metrics.active_tissue_count !== undefined && metrics.active_tissue_count !== null &&
        metrics.total_tissues !== undefined && metrics.total_tissues !== null
      ) {
        setText("kpi-active-tissues", metrics.active_tissue_count + " / " + metrics.total_tissues);
      }
      setText("kpi-total-eqtls", metrics.total_eqtls);
      if (metrics.top_lead_variant !== undefined && metrics.top_lead_variant !== null) {
        setText("kpi-lead-variant", "Top Lead: " + metrics.top_lead_variant);
      }

      setText("footer-gene-symbol", meta.gene_symbol);
      setText("footer-gencode-id", meta.gencode_id);
      setText("footer-dataset", meta.dataset);
      setText("footer-gencode-ver", meta.gencode_version);
    }

    function syncPhysicsNodeMetrics() {
      populateOrganFilterDropdown();
      if (!physicsInitialized) return;
      const expression = gtexData.expression || [];
      const organSystems = gtexData.organ_systems || [];
      const exprById = {};
      expression.forEach(t => { exprById["tissue_" + t.tissue_id] = t; });
      const organById = {};
      organSystems.forEach(os => { organById["hub_" + os.name] = os; });

      const existingTissueCount = physicsNodes.filter(n => n.type === "tissue").length;
      const existingHubCount = physicsNodes.filter(n => n.type === "hub").length;
      const sameTopology =
        existingTissueCount === expression.length &&
        existingHubCount === organSystems.length &&
        physicsNodes.every(n => (n.type === "tissue" ? Boolean(exprById[n.id]) : Boolean(organById[n.id])));

      if (!sameTopology) {
        draggedNode = null;
        hoveredNode = null;
        lastHoveredPhysicsNode = null;
        const tooltip = document.getElementById("physics-tooltip");
        if (tooltip) tooltip.classList.add("hidden");
        setupPhysicsNodes();
        wakePhysicsLoop();
        return;
      }

      const maxTpm = Math.max(...expression.map(t => t.median_tpm), 1.0);
      const maxOrganTpm = Math.max(...organSystems.map(o => o.median_tpm), 1.0);
      physicsNodes.forEach(n => {
        if (n.type === "tissue" && exprById[n.id]) {
          const t = exprById[n.id];
          n.name = t.tissue_name;
          n.organ_system = t.organ_system;
          n.median_tpm = t.median_tpm;
          n.log2_tpm = t.log2_tpm;
          n.rank = t.rank;
          n.radius = computeTissueRadius(t.log2_tpm);
          n.color = semanticColorForTissue(t, maxTpm);
        } else if (n.type === "hub" && organById[n.id]) {
          const os = organById[n.id];
          n.median_tpm = os.median_tpm;
          n.tissue_count = os.tissue_count;
          n.radius = computeHubRadius(os.median_tpm);
          n.color = semanticColorForOrganRatio(os.median_tpm / maxOrganTpm);
        }
      });
      physicsEdges.forEach(e => {
        e.color = e.source.color;
        e.rgb = hexToRgb(e.color);
      });
      wakePhysicsLoop();
    }

    function updateDashboardData(newPayload) {
      if (!newPayload || typeof newPayload !== "object") return;

      // Preserve user viewport state, scroll position, active tab, and camera/pan/zoom
      const savedScrollX = typeof window !== "undefined" ? window.scrollX : 0;
      const savedScrollY = typeof window !== "undefined" ? window.scrollY : 0;

      gtexData = Object.assign({}, gtexData, newPayload, {
        metadata: Object.assign({}, gtexData.metadata || {}, newPayload.metadata || {}),
        metrics: Object.assign({}, gtexData.metrics || {}, newPayload.metrics || {}),
        validation: Object.assign({}, gtexData.validation || {}, newPayload.validation || {}),
        citation: Object.assign({}, gtexData.citation || {}, newPayload.citation || {})
      });
      const dataScript = document.getElementById("gtex-dashboard-data");
      if (dataScript) {
        dataScript.textContent = JSON.stringify(gtexData);
      }

      syncDashboardSummaryDom(gtexData.metadata || {}, gtexData.metrics || {});
      syncPhysicsNodeMetrics();
      if (structuralInitialized) {
        buildStructuralGeometry();
      }
      markAllTabsDirty();
      rerenderActiveViews();

      if (typeof window !== "undefined" && typeof window.scrollTo === "function") {
        window.scrollTo(savedScrollX, savedScrollY);
      }
    }

    function initLiveSSE() {
      if (typeof window === "undefined" || typeof EventSource === "undefined") return;
      if (!window.location || (window.location.protocol !== "http:" && window.location.protocol !== "https:")) return;
      const sseUrl = document.documentElement.getAttribute("data-sse-url");
      if (!sseUrl) return;
      try {
        const source = new EventSource(sseUrl);
        source.addEventListener("open", () => {
          const badge = document.getElementById("header-sse-badge");
          if (badge) {
            badge.textContent = "MODE: LIVE_SSE_CONNECTED";
            badge.className = "status-badge status-validated";
          }
        });
        source.addEventListener("message", (evt) => {
          try {
            updateDashboardData(JSON.parse(evt.data));
          } catch (err) {}
        });
        source.addEventListener("error", () => {
          source.close();
          const badge = document.getElementById("header-sse-badge");
          if (badge) {
            badge.textContent = "MODE: STANDALONE_READY";
            badge.className = "status-badge status-nominal";
          }
        });
      } catch (e) {}
    }

    window.updateDashboardData = updateDashboardData;
    window.setThemeMode = setThemeMode;

    initTheme({ skipRender: true });
    switchTab("expression");
    initLiveSSE();
  </script>

</body>
</html>"""

_TEMPLATE_PLACEHOLDERS = (
    "__JSON_ISLAND__",
    "__PAGE_TITLE__",
    "__GENE_SYMBOL__",
    "__GENE_TYPE__",
    "__TAU_CATEGORY__",
    "__TAU_BADGE_CLASS__",
    "__GENE_NAME__",
    "__GENCODE_ID__",
    "__COORDINATES__",
    "__DATASET__",
    "__GENCODE_VER__",
    "__GENERATED_AT__",
    "__SYSTEM_THEME__",
    "__TOP_TISSUE__",
    "__MAX_TPM__",
    "__DYNAMIC_RATIO__",
    "__TAU_INDEX__",
    "__ACTIVE_TISSUES__",
    "__TOTAL_TISSUES__",
    "__TOTAL_EQTLS__",
    "__TOP_LEAD_VARIANT__",
    "__CITATION_TEXT__",
    "__DISCLAIMER_TEXT__",
)
_TEMPLATE_PLACEHOLDER_RE = re.compile("|".join(re.escape(k) for k in _TEMPLATE_PLACEHOLDERS))


def generate_dashboard_html(payload: dict, title: str | None = None) -> str:
    """Construct complete self-contained HTML dashboard strictly adhering to DESIGN.md."""
    json_island = (
        json.dumps(payload, allow_nan=False)
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )
    meta = payload["metadata"]
    metrics = payload["metrics"]
    gene_symbol = meta["gene_symbol"]
    page_title = title or f"GTEx Expression & eQTL Atlas - {gene_symbol}"

    system_theme = payload.get("system_theme", "dark")
    if system_theme not in ("light", "dark"):
        raise ValueError(f"system_theme must be 'light' or 'dark', got {system_theme!r}")

    escaped_fields = {
        "__PAGE_TITLE__": page_title,
        "__GENE_SYMBOL__": gene_symbol,
        "__GENE_TYPE__": meta["gene_type"],
        "__TAU_CATEGORY__": metrics["specificity_category"],
        "__TAU_BADGE_CLASS__": _tau_badge_class(float(metrics.get("tau_index", 0.0))),
        "__GENE_NAME__": meta["gene_name"],
        "__GENCODE_ID__": meta["gencode_id"],
        "__COORDINATES__": f"{meta['chromosome']}:{meta['start']}-{meta['end']} ({meta['strand']})",
        "__DATASET__": meta["dataset"],
        "__GENCODE_VER__": meta["gencode_version"],
        "__GENERATED_AT__": meta["generated_at"],
        "__SYSTEM_THEME__": system_theme,
        "__TOP_TISSUE__": metrics["top_tissue"],
        "__MAX_TPM__": str(metrics["max_tpm"]),
        "__DYNAMIC_RATIO__": str(metrics.get("dynamic_ratio", 0.0)),
        "__TAU_INDEX__": str(metrics["tau_index"]),
        "__ACTIVE_TISSUES__": str(metrics["active_tissue_count"]),
        "__TOTAL_TISSUES__": str(metrics["total_tissues"]),
        "__TOTAL_EQTLS__": str(metrics["total_eqtls"]),
        "__TOP_LEAD_VARIANT__": str(metrics.get("top_lead_variant", "None")),
        "__CITATION_TEXT__": payload["citation"]["text"],
        "__DISCLAIMER_TEXT__": payload["citation"]["disclaimer"],
    }
    replacements = {
        "__JSON_ISLAND__": json_island,
        **{k: html.escape(str(v), quote=True) for k, v in escaped_fields.items()},
    }
    return _TEMPLATE_PLACEHOLDER_RE.sub(lambda m: replacements[m.group(0)], DASHBOARD_HTML_TEMPLATE)


def _load_json_arg(path_str: str, flag_name: str):
    path = gtex_cli.validate_path_arg(path_str, flag_name)
    if path.is_dir():
        raise IsADirectoryError(f"{flag_name} must be a file, not a directory: {path}")
    try:
        with open(path, "r", encoding="utf-8-sig") as f:
            return json.load(f)
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"{flag_name} file not found: {path}") from exc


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
        gene_data = _load_json_arg(args.gene_json, "--gene_json")
        expression_data = _load_json_arg(args.expression_json, "--expression_json")
        eqtl_data = _load_json_arg(args.eqtl_json, "--eqtl_json") if args.eqtl_json is not None else None
        region_eqtl_data = (
            _load_json_arg(args.region_eqtl_json, "--region_eqtl_json")
            if args.region_eqtl_json is not None
            else None
        )

        ontology = load_ontology()
        payload = assemble_dashboard_payload(
            gene_data,
            expression_data,
            eqtl_data=eqtl_data,
            region_eqtl_data=region_eqtl_data,
            ontology=ontology,
        )

        html_content = generate_dashboard_html(payload, title=args.title)

        out_path = gtex_cli.validate_path_arg(args.output, "--output")
        gtex_cli.write_text_atomic(out_path, html_content)
        logger.info("Successfully compiled standalone dashboard to %s", out_path)

    except Exception as e:
        logger.error("Failed to generate dashboard: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
