# Dashboard Schema Specification

This document defines the schema of the self-contained JSON data island embedded in dashboard.html within <script id="gtex-dashboard-data" type="application/json">.

## Schema Structure

```json
{
  "metadata": {
    "gene_symbol": "string (e.g. TNF)",
    "gencode_id": "string (e.g. ENSG00000232810.2)",
    "gene_name": "string (e.g. tumor necrosis factor)",
    "gene_type": "string (e.g. protein_coding)",
    "chromosome": "string (e.g. chr6)",
    "start": "integer",
    "end": "integer",
    "strand": "string (+ or -)",
    "dataset": "string (e.g. gtex_v10)",
    "gencode_version": "string (e.g. v39)",
    "generated_at": "ISO 8601 UTC timestamp"
  },
  "metrics": {
    "tau_index": "float between 0.0 and 1.0",
    "specificity_category": "Highly Tissue-Specific | Moderately Selective | Ubiquitous / Broadly Expressed",
    "dynamic_ratio": "float",
    "max_tpm": "float",
    "top_tissue": "string (tissue display name)",
    "active_tissue_count": "integer (tissues with median TPM > 0.1)",
    "total_tissues": 54,
    "total_eqtls": "integer"
  },
  "expression": [
    {
      "tissue_id": "string (canonical GTEx tissue ID)",
      "tissue_name": "string (display label)",
      "organ_system": "string (one of 9 organ systems)",
      "color": "hex color string",
      "median_tpm": "float",
      "log2_tpm": "float (log2(median_tpm + 1))",
      "rank": "integer (1 to 54)"
    }
  ],
  "organ_systems": [
    {
      "name": "string (organ system name)",
      "median_tpm": "float",
      "tissue_count": "integer",
      "tissues": ["array of tissue display names"]
    }
  ],
  "eqtls": [
    {
      "variant_id": "string (e.g. chr6_31575565_C_T_b38)",
      "rs_id": "string (e.g. rs1800629)",
      "chromosome": "string",
      "position": "integer",
      "tissue_id": "string",
      "tissue_name": "string",
      "p_value": "float",
      "neg_log10_p_value": "float",
      "nes": "float (normalized effect size)",
      "effect_direction": "positive | negative",
      "tss_distance": "integer",
      "is_lead": "boolean"
    }
  ],
  "citation": {
    "text": "The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318-1330 (2020). doi:10.1126/science.aaz1776",
    "disclaimer": "GTEx expression baselines and eQTL regulatory associations are derived from post-mortem adult human donor tissues, represent baseline normal expression, and are intended strictly for scientific research purposes rather than clinical diagnostic or medical decision-making."
  }
}
```
