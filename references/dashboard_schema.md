# Dashboard Schema Specification

This document defines the schema of the self-contained JSON data island embedded in dashboard.html within <script id="gtex-dashboard-data" type="application/json">.

## Schema Structure

```json
{
  "system_theme": "light | dark (host OS appearance fallback)",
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
    "generated_at": "ISO 8601 UTC timestamp",
    "system_theme": "light | dark"
  },
  "metrics": {
    "tau_index": "float between 0.0 and 1.0",
    "specificity_category": "Highly Tissue-Specific | Moderately Selective | Ubiquitous / Broadly Expressed",
    "dynamic_ratio": "float",
    "max_tpm": "float",
    "top_tissue": "string (tissue display name)",
    "active_tissue_count": "integer (tissues with median TPM >= 0.1)",
    "total_tissues": "integer (54 for full atlas, or queried subset size)",
    "total_eqtls": "integer",
    "lead_eqtl_count": "integer",
    "top_lead_variant": "string (rsID or None)"
  },
  "validation": {
    "license_guard": "VERIFIED",
    "schema_version": "string (e.g. gtex_v10_v39)",
    "rate_limit_qps": "float (1.0)",
    "tau_status": "CRITICAL_SPECIFIC | WARNING_SELECTIVE | NOMINAL_UBIQUITOUS",
    "eqtl_threshold_p": "float (1e-5)",
    "eqtl_status": "SIGNIFICANT_LOCI | NOMINAL_BASELINE"
  },
  "expression": [
    {
      "tissue_id": "string (canonical GTEx tissue ID)",
      "tissue_name": "string (display label)",
      "organ_system": "string (one of 9 organ systems or Other)",
      "uberon_id": "string (e.g. UBERON:0000178)",
      "color": "hex semantic palette color string",
      "ontology_color": "hex ontology color string",
      "semantic_role": "peak | elevated | intermediate | nominal | baseline",
      "semantic_color": "hex semantic role color string",
      "median_tpm": "float",
      "log2_tpm": "float (log2(median_tpm + 1))",
      "rank": "integer (1 to total_tissues)"
    }
  ],
  "organ_systems": [
    {
      "name": "string (organ system name)",
      "median_tpm": "float",
      "mean_tpm": "float",
      "max_tpm": "float",
      "min_tpm": "float",
      "tissue_count": "integer",
      "tissues": ["array of tissue display names"],
      "color": "hex semantic palette color string"
    }
  ],
  "eqtls": [
    {
      "variant_id": "string (e.g. chr6_31575565_C_T_b38)",
      "rs_id": "string (e.g. rs1800629)",
      "gene_symbol": "string",
      "gencode_id": "string",
      "chromosome": "string",
      "position": "integer",
      "ref_allele": "string",
      "alt_allele": "string",
      "tissue_id": "string",
      "tissue_name": "string",
      "tissue_color": "hex semantic palette color string",
      "organ_system": "string",
      "p_value": "float",
      "neg_log10_p_value": "float (capped at 300.0)",
      "nes": "float (normalized effect size)",
      "effect_direction": "positive | negative | neutral",
      "tss_distance": "integer",
      "maf": "float",
      "is_lead": "boolean"
    }
  ],
  "citation": {
    "text": "The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 369, 1318-1330 (2020). doi:10.1126/science.aaz1776",
    "disclaimer": "GTEx expression baselines and eQTL regulatory associations are derived from post-mortem adult human donor tissues, represent baseline normal expression, and are intended strictly for scientific research purposes rather than clinical diagnostic or medical decision-making."
  }
}
```
