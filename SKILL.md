---
name: gtex-databasee-visualize
description: >
  Retrieve, analyze, and visualize quantitative RNA expression baselines and
  eQTL regulatory associations from the GTEx (Genotype-Tissue Expression)
  Project across 54 non-diseased human tissue sites. Generates interactive
  standalone web dashboards featuring 54-tissue expression atlases,
  physics-driven organ constellation networks, anatomical organ-system groupings,
  Yanai Tau tissue-specificity metrics, and eQTL volcano plots. Use when the user
  asks to analyze, visualize, or compare gene expression profiles or regulatory
  variants across human tissues.
---

# GTEx Database Visualize

## Overview
Provides programmatic queries, statistical analysis, and interactive visual dashboards for the GTEx Portal API V2 (dataset `gtex_v10`, GENCODE `v39`). Synthesizes RNA expression baselines across 54 adult human tissue sites and cis-eQTL regulatory variants into self-contained interactive HTML dashboards.

## Prerequisites
1. Python Environment: Python >= 3.10 (standard library only; no external runtime dependencies required).
2. License Guard: Verify that `.licenses/gtex_databasee_visualize_LICENSE.txt` exists in the workspace root. If absent, display the licensing notice to stderr and create the file with an ISO timestamp before querying.

## Core Rules
- Execute Utility Scripts: Invoke the provided Python scripts in `scripts/`. Do not execute un-rate-limited HTTP requests directly against `gtexportal.org`.
- Rate Limiting Compliance: Enforce 1.0 QPS request pacing to respect GTEx Portal API infrastructure.
- Dashboard Delivery: Emit the standalone HTML file at `./output/<target>/dashboard.html` (and optionally mirror to `./dashboard.html` when `--mirror-root` is passed) so it can be opened directly in any web browser or preview pane.
- Attribution: State in output that GTEx Database Visualize was used, citing the GTEx Consortium (Science 2020).

## Interactive Web Dashboard Features
1. Three-Icon Theme Selector (Light, Dark, System): Textless SVG sun, moon, and monitor buttons supporting explicit Light/Dark modes and automatic OS appearance tracking via `prefers-color-scheme` with host fallback.
2. 54-Tissue Quantitative Expression Atlas: Dynamic horizontal bar chart with linear TPM vs log2(TPM + 1) scale toggles and sorting by expression value, anatomical organ system, or alphabetical order.
3. Interactive Relationship Node Map: Real-time 2D spring-mass physics simulation clustering tissues around anatomical organ hubs. Node radius scales with expression level, with interactive dragging, pan/zoom, hover tooltips, and organ filtering.
4. Structural Data Diagram (3D): Interactive 3D chromosomal locus conformation and cis-eQTL spatial regulatory geometry rendered via hardware WebGL with automatic deterministic 2D software 3D projection fallback.
5. Organ System Matrix & Breakdown: Heatmap concentration matrix and aggregated median TPM cards across physiological organ systems.
6. cis-eQTL Regulatory Landscape: Interactive volcano scatter plot graphing normalized effect size (NES slope) against statistical significance (-log10 p-value), highlighting lead variants per tissue.
7. Data Explorer & CSV Export: Searchable data table supporting expression and eQTL views with RFC 4180 formula-safe client-side CSV download.

## Workflows

### 1. Unified End-to-End Pipeline (Recommended)
Run full gene expression profiling, eQTL analysis, and dashboard generation:
```bash
python3 scripts/run_pipeline.py --gene TNF -o ./output/TNF/
```

Profile by GENCODE ID with specific tissues:
```bash
python3 scripts/run_pipeline.py --gencode_id ENSG00000232810.2 --tissue "Whole Blood,Spleen,Liver" -o ./output/TNF_tissues/
```

Analyze chromosomal eQTL locus:
```bash
python3 scripts/run_pipeline.py --region chr17:7000000-7100000 --tissue "Esophagus - Muscularis" -o ./output/chr17_locus/
```

Deterministic offline mock mode (for sandboxed testing without network):
```bash
python3 scripts/run_pipeline.py --gene TNF -o ./output/mock_tnf/ --mock
```

### 2. Modular Subcommands
Query raw endpoints directly using `scripts/gtex_cli.py`:
```bash
# Resolve gene symbol
python3 scripts/gtex_cli.py resolve-gencode-id TNF --output ./output/tnf_id.json

# Fetch median expression
python3 scripts/gtex_cli.py get-median-expression ENSG00000232810.2 --output ./output/tnf_expr.json

# Fetch top 5 expressed tissues
python3 scripts/gtex_cli.py get-top-expressed-tissues ENSG00000232810.2 --n 5 --output ./output/tnf_top.json

# Fetch gene eQTLs
python3 scripts/gtex_cli.py get-gene-eqtls ENSG00000232810.2 --output ./output/tnf_eqtls.json
```
