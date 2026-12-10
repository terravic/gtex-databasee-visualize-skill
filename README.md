# GTEx Database Visualize Agent Skill

An agent skill and command-line toolkit for querying, analyzing, and visualizing human RNA expression baselines and cis-eQTL regulatory associations from the Genotype-Tissue Expression (GTEx) Portal API V2 (`gtex_v10`, GENCODE `v39`) into standalone interactive HTML dashboards.

This project is open-source software licensed under the Apache License, Version 2.0. Refer to the [LICENSE](LICENSE) file in the root directory for full license terms and conditions.

![GTEx Database Visualize Skill Architecture and Interactive Web Dashboard](assets/skill_in_action.png)

---

## 1. Overview

The `gtex-databasee-visualize` skill extends GTEx Portal data retrieval with automated statistical calculations, anatomical ontology grouping, tissue specificity quantification, and client-side visualization. Standard queries against genomic databases return raw JSON payloads spanning 54 non-diseased human tissues and variant association records. This pipeline performs the following operations:

1. Resolves HGNC gene symbols to versioned GENCODE identifiers (for example, `TNF` to `ENSG00000232810.2`).
2. Retrieves median expression profiles (transcripts per million, TPM) across 54 human tissues with 1.0 QPS rate limiting.
3. Groups 54 tissue sites into 9 physiological organ systems based on Uberon anatomical ontology definitions.
4. Computes the Yanai Tau tissue-specificity index (ranging from `0.0` for ubiquitous genes to `1.0` for strictly tissue-restricted genes) and maximum-to-median dynamic expression ratios.
5. Maps cis-eQTL regulatory associations, calculating `-log10(p-value)`, normalized effect size (NES) slopes, and lead variants per tissue site.
6. Compiles self-contained, theme-responsive HTML web dashboards (`dashboard.html`) featuring a three-icon theme selector (Light, Dark, System), a 54-tissue expression bar chart, an interactive 2D spring-mass physics relationship node map, a 3D structural data diagram, an organ-system concentration matrix and breakdown, a cis-eQTL volcano map, and CSV export without requiring an external web server.
7. Supports offline execution (`--mock`) using synthetic JSON fixtures for testing and air-gapped environments.

---

## 2. Project Directory Tree

All paths in this repository are organized relative to the project root directory:

```text
.
|-- LICENSE
|-- README.md
|-- SKILL.md
|-- SKILL_LICENSES.md
|-- dashboard.html
|-- prd.md
|-- requirements.txt
|-- assets/
|   |-- chr17_region_eqtls.json
|   |-- skill_in_action.png
|   |-- tnf_eqtls.json
|   |-- tnf_gene.json
|   `-- tnf_median_expression.json
|-- documents/
|   `-- prd.md
|-- output/
|   `-- test_run/
|       |-- dashboard.html
|       |-- enriched_expression.json
|       |-- gene_eqtls.json
|       |-- gene_resolution.json
|       |-- median_expression.json
|       `-- processed_eqtls.json
|-- references/
|   |-- citation.bib
|   |-- dashboard_schema.md
|   `-- tissue_ontology_mapping.json
|-- sample_data/
|   |-- chr17_region_eqtls.json
|   |-- tnf_eqtls.json
|   |-- tnf_gene.json
|   `-- tnf_median_expression.json
|-- scripts/
|   |-- generate_dashboard.py
|   |-- gtex_cli.py
|   |-- run_pipeline.py
|   |-- visualize_eqtl.py
|   `-- visualize_expression.py
|-- skills/
|   `-- gtex_databasee_visualize/
|       |-- LICENSE
|       |-- SKILL.md
|       |-- references/
|       |   |-- citation.bib
|       |   |-- dashboard_schema.md
|       |   `-- tissue_ontology_mapping.json
|       |-- sample_data/
|       |   |-- chr17_region_eqtls.json
|       |   |-- tnf_eqtls.json
|       |   |-- tnf_gene.json
|       |   `-- tnf_median_expression.json
|       `-- scripts/
|           |-- generate_dashboard.py
|           |-- gtex_cli.py
|           |-- run_pipeline.py
|           |-- visualize_eqtl.py
|           `-- visualize_expression.py
`-- tests/
    |-- conftest.py
    |-- test_compliance.py
    |-- test_generate_dashboard.py
    |-- test_gtex_cli.py
    |-- test_license_guard.py
    |-- test_run_pipeline.py
    |-- test_visualize_eqtl.py
    `-- test_visualize_expression.py
```

---

## 3. Non-Technical User Guide

This section explains how biomedical researchers, students, and non-programmers can use this skill through an AI assistant to explore human gene activity without writing code.

### How It Works in Plain Language
Every human cell carries the same genes, but different organs switch specific genes on or off at different levels. The GTEx Project measured normal gene activity across 54 healthy human tissues (such as whole blood, brain cortex, liver, heart, and lung) and cataloged common DNA differences (called eQTL variants) that increase or decrease a gene's activity.

When you ask your AI assistant a question about a human gene, this skill automatically fetches the reference measurements, calculates whether the gene is broadly active everywhere or restricted to specific organs, and builds an interactive webpage (`./output/<gene>/dashboard.html`) that you can open in any web browser.

### Loading the Skill
Place the `skills/gtex_databasee_visualize/` folder into your AI assistant's skills directory, or load `SKILL.md` in your workspace configuration. Once loaded, you can ask questions in plain English.

### Real-World Examples for Non-Technical Users

#### Example 1: Checking Where a Drug Target is Active in the Human Body
Suppose you are evaluating an inflammatory gene such as `TNF` and want to know which healthy organs produce it most strongly.

- **What to ask:**
  "Where is the TNF gene normally active in the human body, and can you create an interactive dashboard for me to explore?"
- **What the skill produces:**
  1. A plain-language summary showing that `TNF` has its highest baseline activity in immune tissues: **Whole Blood** (`48.50 TPM`), **Spleen** (`42.10 TPM`), and **Lung** (`18.40 TPM`), while showing very low activity in skeletal muscle (`0.45 TPM`) and brain regions (`1.20 TPM`).
  2. An interactive report saved at `./output/TNF/dashboard.html`. Opening this file in your browser lets you toggle between linear and logarithmic scales, drag organ clusters in the 2D constellation map, and download the tissue table as a spreadsheet (`.csv`).

#### Example 2: Determining if a Gene is a General Housekeeping Gene or Organ-Specific
Suppose you want to know whether a gene is active across all tissues (which could cause broad side effects if targeted by a drug) or restricted to one organ system.

- **What to ask:**
  "Is TNF active across all human organs, or is it specific to certain tissue types?"
- **What the skill produces:**
  1. The assistant reports the **Yanai Tau Specificity Index** (`0.9094` on a scale from `0.0` to `1.0`).
  2. Because `0.9094` is above the `0.85` specificity threshold, the skill classifies `TNF` as **Highly Tissue-Specific**, showing that its expression is concentrated in the Hemic/Immune system (`17.02x` higher than the median tissue).

#### Example 3: Exploring Genetic Variants That Influence Gene Activity
Suppose you want to know whether common inherited DNA variants alter how much `TNF` RNA is produced in blood or spleen.

- **What to ask:**
  "Which genetic variants affect TNF expression levels in blood and spleen, and do they increase or decrease its activity?"
- **What the skill produces:**
  1. The skill identifies significant regulatory variants (cis-eQTLs), highlighting the lead variant **`rs1800629`** in Whole Blood (`p = 2.1e-15`, effect slope `+0.84`), which is associated with increased `TNF` expression, and **`rs1800759`** in Lung (`p = 5.4e-07`, effect slope `-0.38`), which is associated with reduced expression.
  2. You can open the **eQTL Regulatory Landscape** tab in `./output/TNF/dashboard.html` to inspect the volcano plot and hover over any dot to view its exact chromosomal coordinates and effect direction.

---

## 4. Technical Prerequisites & Setup

### System Requirements
- Operating System: Linux, macOS, or Windows.
- Python Version: Python 3.10 or higher.
- Shell Environment: Bash, Zsh, or standard command prompt.

### External Dependencies
The core runtime scripts use Python standard library modules only (`urllib.request`, `json`, `math`, `argparse`, `pathlib`, `logging`, `html`, `hashlib`) with built-in 1.0 QPS rate limiting. Automated tests use `requirements.txt`:
- `pytest>=7.0.0` (used for running automated test suites).

### Environment Setup
From the project root directory, create and activate a virtual environment:

```bash
python3 -m venv venv
source venv/bin/activate
pip install --upgrade pip
pip install -r requirements.txt
```

---

## 5. Command-Line Execution Reference

All commands below use relative paths originating from the project root directory.

### 5.1 Unified Master Pipeline (`scripts/run_pipeline.py`)
Run gene resolution, expression retrieval, eQTL parsing, and dashboard generation in a single command.

Profile a gene using offline mock fixtures:
```bash
python3 scripts/run_pipeline.py --gene TNF --mock -o ./output/tnf_mock/
```

Profile a gene against the live GTEx API V2:
```bash
python3 scripts/run_pipeline.py --gene TNF -o ./output/tnf_live/
```

Target a specific versioned GENCODE identifier:
```bash
python3 scripts/run_pipeline.py --gencode_id ENSG00000232810.2 -o ./output/tnf_id/
```

Filter by specific tissues:
```bash
python3 scripts/run_pipeline.py --gene TNF --tissue "Whole Blood,Spleen,Liver" -o ./output/tnf_filtered/ --mock
```

Analyze an 8 Mb chromosomal locus:
```bash
python3 scripts/run_pipeline.py --region chr17:7000000-7100000 --tissue "Esophagus - Muscularis" -o ./output/chr17_locus/ --mock
```

### 5.2 Modular CLI Subcommands (`scripts/gtex_cli.py`)
Query individual API endpoints and save structured JSON outputs to `./output/`:

```bash
# Resolve HGNC symbol to versioned GENCODE ID
python3 scripts/gtex_cli.py resolve-gencode-id TNF --output ./output/tnf_id.json --mock

# Retrieve median TPM across all 54 tissues
python3 scripts/gtex_cli.py get-median-expression ENSG00000232810.2 --output ./output/tnf_expr.json --mock

# Extract top 5 expressing tissues
python3 scripts/gtex_cli.py get-top-expressed-tissues ENSG00000232810.2 --n 5 --output ./output/tnf_top.json --mock

# Retrieve significant cis-eQTL associations
python3 scripts/gtex_cli.py get-gene-eqtls ENSG00000232810.2 --output ./output/tnf_eqtls.json --mock

# Retrieve regional eQTLs within chromosomal window
python3 scripts/gtex_cli.py get-eqtls-in-region chr17 7010000 7060000 "Esophagus - Muscularis" --output ./output/chr17_eqtls.json --mock
```

### 5.3 Running the Test Suite
Execute the automated test suite from the project root directory:

```bash
pytest -v tests/
```

---

## 6. Citations & Legal Attribution

### Academic Citation
Publications or reports incorporating outputs from this tool should cite the GTEx Consortium reference publication:

> The GTEx Consortium. *The GTEx Consortium atlas of genetic regulatory effects across human tissues.* Science 369, 1318-1330 (2020). doi:10.1126/science.aaz1776.

### Scientific Non-Clinical Disclaimer
GTEx expression baselines and eQTL regulatory associations are derived from post-mortem adult human donor tissues, represent baseline normal expression, and are intended strictly for scientific research purposes rather than clinical diagnostic or medical decision-making.

### License Information
This project is licensed under the Apache License, Version 2.0 (the "License"). You may obtain a copy of the License at:

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software distributed under the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the [LICENSE](LICENSE) file in the root directory for the specific language governing permissions and limitations under the License.
