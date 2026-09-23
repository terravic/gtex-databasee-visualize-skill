# Product Requirement Document (PRD)
## Project: gtex-databasee-visualize Agent Skill

### 1. Document Control & Metadata
- Project Name: `gtex-databasee-visualize`
- System Version: 1.1.0
- Target Runtime: Standard Agentic Execution Environments and Python 3.10+ CLI
- Target Dataset: GTEx Portal API V2 (Release `gtex_v10`, GENCODE `v39`)
- License: Apache License 2.0
- Data Classification: Open-Access Summary Statistics and Synthetic Test Fixtures

---

### 2. User Stories & Scope

#### 2.1 Target Personas
1. Computational Biologist / Bioinformatician:
   Requires programmatic command-line access to baseline RNA expression distributions and significant cis-eQTL associations across 54 human tissues, with quantitative metrics such as the Yanai Tau specificity index for target evaluation.
2. Biomedical Researcher / Non-Technical Scientist:
   Requires human-interpretable visual dashboards summarizing gene expression patterns across 9 physiological organ systems to evaluate tissue distribution and genetic regulation without writing code.
3. Automated Science Agent:
   Requires modular, rate-limited, predictable CLI tools with deterministic offline fallbacks and structured JSON outputs to answer biological questions within multi-step workflows.

#### 2.2 In-Scope Capabilities
- Gene symbol resolution to versioned GENCODE identifiers (e.g., `TNF` to `ENSG00000232810.2`) via GTEx Portal API v2 reference endpoints.
- Retrieval of median transcripts per million (TPM) values across 54 adult human tissue sites.
- Quantification of tissue specificity using the Yanai Tau index and calculation of dynamic expression ratios.
- Hierarchical grouping of 54 GTEx tissue sites into 9 physiological organ systems based on standardized Uberon anatomical mappings.
- Retrieval and statistical parsing of single-tissue and regional cis-eQTL regulatory associations, including normalized effect size (NES), p-value significance, and lead variant identification.
- Generation of self-contained, theme-responsive HTML web dashboards (`dashboard.html`) embedding all analytical outputs, interactive SVG bar charts, a 2D spring-mass physics organ constellation network, volcano plots, data tables, and client-side CSV export.
- Visual documentation diagram (`assets/skill_in_action.png`) illustrating the data inputs, processing pipeline, output files, and generated web dashboard layout.
- Deterministic offline execution mode (`--mock`) utilizing synthetic JSON fixtures for testing and air-gapped environments.
- Automated workspace license guard ensuring compliance with GTEx terms of use and Apache 2.0 attribution.

#### 2.3 Out-of-Scope Capabilities
- Direct ingestion or processing of individual-level genotype or protected sequence data (e.g., raw BAM, CRAM, or VCF files requiring dbGaP authorized access).
- Disease-state differential expression or multi-cohort clinical outcome modeling.
- Real-time trans-eQTL genome-wide computations beyond pre-calculated GTEx portal summary statistics.
- Server-side web hosting; all dashboard outputs are generated as static, standalone client-side HTML files.

---

### 3. Technical Architecture

#### 3.1 Interaction Architecture
The skill connects user inquiries or command-line invocations to local orchestration scripts, analytical engines, and the external GTEx Portal API v2.

```
+-------------------------------------------------------------------------------+
|                             Agent Runtime / User                              |
+-------------------------------------------------------------------------------+
                                      |
                                      v
+-------------------------------------------------------------------------------+
|                       skills/gtex_databasee_visualize/                        |
|                                                                               |
|  +--------------------+                                                       |
|  |      SKILL.md      | <--- Skill definitions and operational workflow       |
|  +--------------------+                                                       |
|             |                                                                 |
|             v                                                                 |
|  +--------------------+                                                       |
|  |  run_pipeline.py   | <--- Orchestrator for end-to-end processing           |
|  +--------------------+                                                       |
|        |         |                                                            |
|        |         +---------------------------------------+                    |
|        |                                                 |                    |
|        v                                                 v                    |
|  +---------------+                             +--------------------+         |
|  |  gtex_cli.py  |                             | License Guard      |         |
|  +---------------+                             +--------------------+         |
|    |           |                                         |                    |
|    | Live API  | Offline Mock                            v                    |
|    | (1.0 QPS) |                               +--------------------+         |
|    |           +---------> [ sample_data/ ]    | .licenses/ record  |         |
|    v                       (JSON Fixtures)     +--------------------+         |
|  [ GTEx REST API V2 ]                                                         |
|    (gtexportal.org)                                                           |
|        |                                                                      |
|        +-------------------+                                                  |
|                            |                                                  |
|                            v                                                  |
|        +-----------------------------------------+                            |
|        |          Analytical Modules             |                            |
|        |  - visualize_expression.py              |                            |
|        |    (Tau score, log2 transform, organs)  | <--- [ references/ ]       |
|        |  - visualize_eqtl.py                    |      (ontology mapping,    |
|        |    (-log10 p-val, NES, lead variants)   |       citation)            |
|        +-----------------------------------------+                            |
|                            |                                                  |
|                            v                                                  |
|        +-----------------------------------------+                            |
|        |          generate_dashboard.py          |                            |
|        |  - Self-contained JSON data island      |                            |
|        |  - Embedded zero-dependency CSS         |                            |
|        |  - Interactive SVG & physics network    |                            |
|        +-----------------------------------------+                            |
|                            |                                                  |
|                            v                                                  |
|                  [ ./output/dashboard.html ]                                  |
+-------------------------------------------------------------------------------+
```

#### 3.2 Component Directory Mapping
- `SKILL.md`: Main skill definition file describing capabilities and command invocations.
- `README.md`: Documentation covering system overview, directory tree, non-technical user guide, and CLI reference.
- `prd.md` and `documents/prd.md`: Product Requirement Document specifying architecture, mathematical formulas, and requirements.
- `assets/skill_in_action.png`: Architecture and dashboard preview diagram referenced in `README.md`.
- `scripts/gtex_cli.py`: HTTP client, 1.0 QPS rate limiter, pagination handler, tissue alias normalizer, and offline mock loader.
- `scripts/visualize_expression.py`: Expression parser, organ-system aggregator, dynamic range calculator, and Yanai Tau engine.
- `scripts/visualize_eqtl.py`: cis-eQTL parser, `-log10(p-value)` transformer, and lead variant identification engine.
- `scripts/generate_dashboard.py`: HTML compiler synthesizing analytical data into a standalone, theme-responsive web dashboard (`dashboard.html`).
- `scripts/run_pipeline.py`: Top-level workflow coordinator connecting all subcomponents.
- `references/tissue_ontology_mapping.json`: Mapping dictionary for 54 GTEx sites to 9 organ systems, hex colors, and Uberon IDs.
- `references/citation.bib`: BibTeX record for academic citation.
- `references/dashboard_schema.md`: Technical specification of the dashboard JSON data island schema.
- `sample_data/`: Synthetic JSON fixtures for offline execution and automated regression testing.
- `tests/`: Automated unit, integration, and compliance test suite.

---

### 4. Functional Requirements

#### 4.1 Input Specification & Validation Rules
1. Gene Input:
   - Gene Symbol: Standard HGNC gene symbol (e.g., `TNF`, `TP53`, `GATA4`). Alphanumeric string up to 20 characters.
   - GENCODE ID: Versioned Ensembl identifier (e.g., `ENSG00000232810.2`). Matches regex `^ENSG\d{11}(\.\d+)?$`.
2. Genomic Region Input:
   - Format: `chr<name>:<start>-<end>` (e.g., `chr17:7000000-7100000`).
   - Coordinate constraints: Start must be less than end; span must not exceed 8,000,000 base pairs (8 Mb) per GTEx API query policy.
3. Tissue Site Input:
   - Standard GTEx `tissueSiteDetailId` or text aliases (e.g., `Whole Blood`, `whole_blood`, `Esophagus - Muscularis`). Normalization converts spaces and hyphens to underscores and performs case-insensitive matching against the canonical 54 site dictionary.

#### 4.2 Data Processing & Mathematical Formulations
1. Logarithmic Expression Transformation:
   `y_i = log2(TPM_i + 1)`
   Applied to prevent high-abundance outliers from dominating linear scale visualizations while ensuring zero-expression tissues map cleanly to zero.
2. Tissue Specificity Index (Yanai Tau Score):
   `tau = sum_{i=1}^{N} (1 - x_i / x_max) / (N - 1)`
   Where `N = 54`, `x_i` is the median TPM in tissue `i`, and `x_max = max_i(x_i)`.
   - Classification Categories:
     - `tau >= 0.85`: Highly Tissue-Specific.
     - `0.50 <= tau < 0.85`: Moderately Selective.
     - `tau < 0.50`: Ubiquitous / Broadly Expressed.
3. Expression Dynamic Range:
   `Dynamic Ratio = max(TPM) / median(TPM_{>0})`
   Measures signal amplitude above baseline nonzero physiological expression.
4. Statistical Significance for eQTL Associations:
   `S = -log10(p-value)`
   Evaluated against threshold `p <= 1e-5` (`S >= 5.0`) to highlight regulatory variants.

#### 4.3 Anatomical Organ System Grouping
The 54 canonical GTEx tissue sites are aggregated into 9 organ systems:
1. Central Nervous System (13 sites): Brain amygdala, anterior cingulate cortex, caudate, cerebellar hemisphere, cerebellum, cortex, frontal cortex, hippocampus, hypothalamus, nucleus accumbens, putamen, spinal cord, substantia nigra.
2. Cardiovascular (5 sites): Artery aorta, artery coronary, artery tibial, heart atrial appendage, heart left ventricle.
3. Digestive / Gastrointestinal (9 sites): Colon sigmoid, colon transverse, esophagus gastroesophageal junction, esophagus mucosa, esophagus muscularis, liver, pancreas, stomach, small intestine terminal ileum.
4. Endocrine (3 sites): Adrenal gland, pituitary, thyroid.
5. Hemic / Immune (2 sites): Spleen, whole blood.
6. Musculoskeletal (1 site): Muscle skeletal.
7. Reproductive (9 sites): Breast mammary tissue, cervix ectocervix, cervix endocervix, fallopian tube, ovary, prostate, testis, uterus, vagina.
8. Respiratory (1 site): Lung.
9. Adipose / Integumentary & Other (11 sites): Adipose subcutaneous, adipose visceral, bladder, cells cultured fibroblasts, cells EBV-transformed lymphocytes, kidney cortex, kidney medulla, minor salivary gland, nerve tibial, skin not sun exposed, skin sun exposed.

#### 4.4 Dashboard Visual Specifications (`dashboard.html`)
1. Styling Architecture: Self-contained inline CSS stylesheet with light and dark theme variables (`--bg-main`, `--bg-card`, `--text-main`, `--accent`, `--viewport-bg`), requiring zero external network requests.
2. Client-Side Rendering: Single-page HTML application using standard JavaScript to render interactive SVG charts and a real-time 2D spring-mass physics constellation network.
3. Interactive Modules:
   - Header Bar: Gene symbol, GENCODE identifier, chromosomal coordinates, gene type badge, Tau classification badge, and light/dark theme toggle.
   - KPI Summary Grid: Top expressing tissue, peak median TPM, Yanai Tau index, active tissue count, significant cis-eQTL count.
   - Tab 1 (Expression Atlas): 54-tissue horizontal bar chart with linear vs `log2(TPM+1)` scale toggle and sorting by value, organ system, or alphabetical order.
   - Tab 2 (Organ Constellation): Interactive 2D spring-mass physics simulation clustering 54 tissues around 9 anatomical organ hubs with drag interaction and organ filtering.
   - Tab 3 (Organ System Breakdown): Summary cards displaying aggregate median TPM and constituent tissues for each of the 9 organ systems.
   - Tab 4 (eQTL Regulatory Landscape): Volcano plot graphing Normalized Effect Size (NES slope) against `-log10(p-value)` with lead tissue variants highlighted.
   - Tab 5 (Data Explorer & Export): Searchable data table supporting expression and eQTL views with client-side CSV export.
   - Footer: Academic citation (Science 2020) and non-clinical research disclaimer.

---

### 5. Non-Functional Requirements

#### 5.1 Performance & Latency
- API Rate Limiting: Minimum 1.0 second delay between consecutive HTTP queries to `gtexportal.org/api/v2` to prevent HTTP 429 throttling.
- Mock Pipeline Execution: Total run time under 1.5 seconds for complete end-to-end pipeline in `--mock` mode.
- Dashboard Load Time: Renders under 200 ms in standard web browsers when opened from `./output/dashboard.html`.

#### 5.2 Security & Data Privacy
- Synthetic Test Fixtures: All automated tests and sample datasets operate on synthetic data containing zero human subject identifiers.
- Open Access Summary Data: GTEx summary-level statistics (median expression, eQTL summary statistics) are non-identifiable public datasets.
- Non-Clinical Disclaimer: Displayed in both terminal and HTML outputs stating that data originates from post-mortem adult donors and is restricted to scientific research use.
- Relative Path Portability: All CLI scripts, documentation examples, and generated reports reference paths relative to the project root directory.

---

### 6. Error Handling & Edge Cases Matrix

| Scenario / Trigger | Input Condition | System Behavior | Exit Code | Output Artifact |
| :--- | :--- | :--- | :--- | :--- |
| Unrecognized Gene Symbol | `--gene UNKNOWN_XYZ` | Logs resolution failure and exits cleanly. | 1 | None |
| Missing Expression Data | Gene resolved, empty records from API | Logs warning that no median expression records exist. | 1 | Terminal error message |
| Zero Non-Zero Tissues | All 54 tissues have 0.0 TPM | Calculates `Tau = 0.0`, `dynamic ratio = 0.0`, marks gene as unexpressed. | 0 | `./output/dashboard.html` |
| Single Non-Zero Tissue | 1 tissue > 0, 53 tissues = 0 | Calculates `Tau = 1.0`, marks gene as strictly tissue-specific. | 0 | `./output/dashboard.html` |
| No Significant eQTLs Found | Gene with 0 cis-eQTL records | Populates expression atlas normally; renders empty state in eQTL tab. | 0 | `./output/dashboard.html` |
| Region Window Exceeds 8 Mb | `--region chr1:1000-9500000` | Fails fast with validation error detailing maximum 8 Mb span constraint. | 2 | Terminal error message |
| Corrupted / Malformed JSON | Corrupted fixture or truncated response | Catches `json.JSONDecodeError` and outputs diagnostic message. | 1 | Error logged to stderr |
| Offline / Network Unreachable | Network error without `--mock` | Catches connection error and suggests running with `--mock` flag. | 1 | Descriptive network error message |
| Missing Workspace License File | Absence of `.licenses/` record | Displays terms notice, creates `.licenses/gtex_databasee_visualize_LICENSE.txt`, and proceeds. | 0 | `.licenses/gtex_databasee_visualize_LICENSE.txt` |
