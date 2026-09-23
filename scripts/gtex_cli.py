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

"""GTEx Portal API V2 client with rate limiting, tissue normalization, and offline mock support."""

import argparse
from datetime import datetime, timezone
import json
import logging
import os
import pathlib
import sys
import time
import urllib.parse
import urllib.request
import urllib.error

# Configure logging
logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("gtex_cli")

BASE_URL = "https://gtexportal.org/api/v2"
DEFAULT_DATASET = "gtex_v10"
DEFAULT_GENCODE = "v39"
RATE_LIMIT_DELAY_SECONDS = 1.0


def find_workspace_root() -> pathlib.Path:
    """Locate the workspace root containing .licenses or SKILL_LICENSES.md."""
    current = pathlib.Path(__file__).resolve().parent
    for p in [current, current.parent, current.parent.parent, current.parent.parent.parent]:
        if (p / "SKILL_LICENSES.md").exists() or (p / ".licenses").exists():
            return p
    # Fallback to grandparent or parent
    return current.parent if (current.parent / "references").exists() else current.parent.parent


def check_and_enforce_license_guard(workspace_root: pathlib.Path) -> None:
    """Verify that workspace license acknowledgement exists; create if absent."""
    licenses_dir = workspace_root / ".licenses"
    primary_license = licenses_dir / "gtex_databasee_visualize_LICENSE.txt"
    fallback_license = licenses_dir / "gtex_database_LICENSE.txt"

    if primary_license.exists() or fallback_license.exists():
        return

    notice_msg = (
        "Notification: Please check the GTEx Portal terms of use and licensing at "
        "https://gtexportal.org/home/license and https://gtexportal.org/home/documentationPage#gtexApi. "
        "GTEx summary data is open access for research with mandatory attribution."
    )
    print(notice_msg)
    licenses_dir.mkdir(parents=True, exist_ok=True)
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    primary_license.write_text(f"{notice_msg}\nTimestamp: {now_utc}\n")
    logger.info("Created workspace license acknowledgement at %s", primary_license)


def find_data_file(filename: str, subfolder: str = "sample_data") -> pathlib.Path:
    """Search candidate directories for sample data or reference files."""
    script_dir = pathlib.Path(__file__).resolve().parent
    candidates = [
        script_dir.parent / subfolder / filename,
        script_dir.parent.parent / subfolder / filename,
        find_workspace_root() / subfolder / filename,
        find_workspace_root() / "skills" / "gtex_databasee_visualize" / subfolder / filename,
    ]
    for c in candidates:
        if c.exists():
            return c
    raise FileNotFoundError(f"Cannot locate {filename} in candidate directories: {[str(c) for c in candidates]}")


def load_tissue_ontology() -> dict:
    """Load canonical tissue mapping dictionary."""
    mapping_path = find_data_file("tissue_ontology_mapping.json", subfolder="references")
    with open(mapping_path, "r", encoding="utf-8") as f:
        return json.load(f)


def normalize_tissue_id(user_input: str, ontology: dict) -> str:
    """Resolve user-supplied tissue alias to canonical GTEx tissueSiteDetailId."""
    cleaned = user_input.strip()
    if cleaned in ontology:
        return cleaned

    # Exact match after replacing spaces and hyphens with underscores
    slug = cleaned.replace(" - ", "_").replace(" ", "_").replace("-", "_")
    for canonical_id, meta in ontology.items():
        if canonical_id.lower() == slug.lower():
            return canonical_id
        if meta.get("name", "").lower() == cleaned.lower():
            return canonical_id

    # Fuzzy prefix match
    slug_lower = slug.lower()
    for canonical_id in ontology:
        if canonical_id.lower().startswith(slug_lower) or slug_lower in canonical_id.lower():
            return canonical_id

    raise ValueError(f"Unrecognized GTEx tissue identifier: {user_input}")


class GTExClient:
    """GTEx Portal API V2 client enforcing polite rate-limiting and pagination."""

    def __init__(self, qps: float = 1.0):
        self.min_delay = 1.0 / qps
        self.last_request_time = 0.0

    def _rate_limit(self) -> None:
        elapsed = time.time() - self.last_request_time
        if elapsed < self.min_delay:
            time.sleep(self.min_delay - elapsed)
        self.last_request_time = time.time()

    def get(self, endpoint: str, params: dict) -> dict:
        """Perform sequential HTTP GET with rate limiting and pagination traversal."""
        all_records = []
        page = 0
        page_size = 250
        num_pages = 1

        while page < num_pages:
            self._rate_limit()
            req_params = dict(params)
            req_params["page"] = page
            req_params["itemsPerPage"] = page_size

            query_str = urllib.parse.urlencode(req_params, doseq=True)
            url = f"{BASE_URL}/{endpoint.lstrip('/')}?{query_str}"
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "gtex-databasee-visualize/1.0"}
            )

            logger.debug("Requesting %s", url)
            try:
                with urllib.request.urlopen(req, timeout=30) as resp:
                    payload = json.loads(resp.read().decode("utf-8"))
            except urllib.error.HTTPError as e:
                logger.error("HTTP error %s when requesting %s", e.code, url)
                raise
            except Exception as e:
                logger.error("Connection error requesting %s: %s", url, e)
                raise

            data = payload.get("data", [])
            if isinstance(data, list):
                all_records.extend(data)
            elif isinstance(data, dict):
                return payload

            paging_info = payload.get("paging_info", {})
            num_pages = paging_info.get("numberOfPages", 1)
            page += 1

        return {"data": all_records}


def resolve_gencode_id(gene_symbol: str, mock: bool = False) -> dict:
    """Resolve HGNC gene symbol to versioned GENCODE identifier."""
    if mock:
        fixture_path = find_data_file("tnf_gene.json")
        with open(fixture_path, "r", encoding="utf-8") as f:
            data = json.load(f)
        # If user asked for TNF or mock default
        records = data.get("data", [])
        for r in records:
            if r.get("geneSymbol", "").upper() == gene_symbol.upper():
                return {"data": [r]}
        # If symbol doesn't match TNF, synthesize mock record
        return {
            "data": [
                {
                    "geneSymbol": gene_symbol.upper(),
                    "gencodeId": f"ENSG00000{abs(hash(gene_symbol)) % 1000000:06d}.1",
                    "geneSymbolUpper": gene_symbol.upper(),
                    "description": f"Synthetic locus for {gene_symbol}",
                    "geneType": "protein_coding",
                    "chromosome": "chr1",
                    "start": 10000000,
                    "end": 10025000,
                    "strand": "+",
                    "entrezGeneId": 99999
                }
            ]
        }

    client = GTExClient(qps=1.0)
    params = {"geneId": gene_symbol, "gencodeVersion": DEFAULT_GENCODE}
    return client.get("reference/gene", params)


def get_median_expression(gencode_id: str, tissues: list[str] | None = None, mock: bool = False) -> dict:
    """Fetch median expression across tissues for a versioned GENCODE ID."""
    if mock:
        fixture_path = find_data_file("tnf_median_expression.json")
        with open(fixture_path, "r", encoding="utf-8") as f:
            data = json.load(f)
        records = data.get("data", [])
        if tissues:
            ontology = load_tissue_ontology()
            canonical_tissues = {normalize_tissue_id(t, ontology) for t in tissues}
            records = [r for r in records if r.get("tissueSiteDetailId") in canonical_tissues]
        return {"data": records}

    client = GTExClient(qps=1.0)
    params = {"gencodeId": gencode_id, "datasetId": DEFAULT_DATASET}
    if tissues:
        ontology = load_tissue_ontology()
        canonical_tissues = [normalize_tissue_id(t, ontology) for t in tissues]
        params["tissueSiteDetailId"] = canonical_tissues
    return client.get("expression/medianGeneExpression", params)


def get_top_expressed_tissues(gencode_id: str, n: int = 5, mock: bool = False) -> dict:
    """Return top N tissues ranked by median expression."""
    res = get_median_expression(gencode_id, mock=mock)
    records = res.get("data", [])
    sorted_records = sorted(records, key=lambda r: float(r.get("median", 0.0)), reverse=True)
    return {"data": sorted_records[:n]}


def get_gene_eqtls(gencode_id: str, tissues: list[str] | None = None, mock: bool = False) -> dict:
    """Retrieve significant cis-eQTLs for a gene across tissues."""
    if mock:
        fixture_path = find_data_file("tnf_eqtls.json")
        with open(fixture_path, "r", encoding="utf-8") as f:
            data = json.load(f)
        records = data.get("data", [])
        if tissues:
            ontology = load_tissue_ontology()
            canonical_tissues = {normalize_tissue_id(t, ontology) for t in tissues}
            records = [r for r in records if r.get("tissueSiteDetailId") in canonical_tissues]
        return {"data": records}

    client = GTExClient(qps=1.0)
    params = {"gencodeId": gencode_id, "datasetId": DEFAULT_DATASET}
    if tissues:
        ontology = load_tissue_ontology()
        canonical_tissues = [normalize_tissue_id(t, ontology) for t in tissues]
        params["tissueSiteDetailId"] = canonical_tissues
    return client.get("association/singleTissueEqtl", params)


def get_eqtls_in_region(chromosome: str, start: int, end: int, tissue_id: str, mock: bool = False) -> dict:
    """Retrieve eQTLs within an 8Mb genomic region for a specific tissue."""
    if end - start > 8000000:
        raise ValueError("Chromosomal region exceeds maximum allowable span of 8,000,000 bp (8 Mb).")

    ontology = load_tissue_ontology()
    canonical_tissue = normalize_tissue_id(tissue_id, ontology)

    if mock:
        fixture_path = find_data_file("chr17_region_eqtls.json")
        with open(fixture_path, "r", encoding="utf-8") as f:
            data = json.load(f)
        records = data.get("data", [])
        filtered = [
            r for r in records
            if start <= r.get("tssDistance", 0) + 7060000 <= end
        ] if "chr17" in chromosome.lower() else records
        return {"data": filtered if filtered else records}

    client = GTExClient(qps=1.0)
    params = {
        "chromosome": chromosome if chromosome.startswith("chr") else f"chr{chromosome}",
        "start": start,
        "end": end,
        "tissueSiteDetailId": canonical_tissue,
        "datasetId": DEFAULT_DATASET
    }
    return client.get("association/singleTissueEqtlByLocation", params)


def write_output(data: dict, output_path: str | None) -> None:
    """Format and write JSON output to file or stdout."""
    formatted = json.dumps(data, indent=2)
    if output_path:
        out_file = pathlib.Path(output_path)
        out_file.parent.mkdir(parents=True, exist_ok=True)
        out_file.write_text(formatted, encoding="utf-8")
        logger.info("Results written to %s", out_file)
    else:
        print(formatted)


def main():
    parser = argparse.ArgumentParser(
        description="GTEx Portal API V2 client with rate limiting, alias resolution, and offline mock replay."
    )
    subparsers = parser.add_subparsers(dest="subcommand", required=True)

    # Subcommand: resolve-gencode-id
    p_resolve = subparsers.add_parser("resolve-gencode-id", help="Resolve gene symbol to GENCODE identifier")
    p_resolve.add_argument("gene_symbol", help="HGNC gene symbol (e.g. TNF, TP53)")
    p_resolve.add_argument("--output", "-o", help="Output file path for JSON results")
    p_resolve.add_argument("--mock", action="store_true", help="Run in offline deterministic mock mode")

    # Subcommand: get-median-expression
    p_expr = subparsers.add_parser("get-median-expression", help="Fetch median TPM expression across tissues")
    p_expr.add_argument("gencode_id", help="Versioned GENCODE ID (e.g. ENSG00000232810.2)")
    p_expr.add_argument("--tissues", "-t", help="Comma-separated list of tissue site detail IDs or aliases")
    p_expr.add_argument("--output", "-o", help="Output file path for JSON results")
    p_expr.add_argument("--mock", action="store_true", help="Run in offline deterministic mock mode")

    # Subcommand: get-top-expressed-tissues
    p_top = subparsers.add_parser("get-top-expressed-tissues", help="Fetch top N tissues ranked by median expression")
    p_top.add_argument("gencode_id", help="Versioned GENCODE ID (e.g. ENSG00000232810.2)")
    p_top.add_argument("--n", type=int, default=5, help="Number of top tissues to return (default: 5)")
    p_top.add_argument("--output", "-o", help="Output file path for JSON results")
    p_top.add_argument("--mock", action="store_true", help="Run in offline deterministic mock mode")

    # Subcommand: get-gene-eqtls
    p_eqtl = subparsers.add_parser("get-gene-eqtls", help="Fetch significant single-tissue cis-eQTLs for gene")
    p_eqtl.add_argument("gencode_id", help="Versioned GENCODE ID (e.g. ENSG00000232810.2)")
    p_eqtl.add_argument("--tissues", "-t", help="Comma-separated list of tissue site detail IDs or aliases")
    p_eqtl.add_argument("--output", "-o", help="Output file path for JSON results")
    p_eqtl.add_argument("--mock", action="store_true", help="Run in offline deterministic mock mode")

    # Subcommand: get-eqtls-in-region
    p_region = subparsers.add_parser("get-eqtls-in-region", help="Fetch cis-eQTLs within an 8Mb genomic region")
    p_region.add_argument("chromosome", help="Chromosome name (e.g. chr17 or 17)")
    p_region.add_argument("start", type=int, help="Start position in base pairs")
    p_region.add_argument("end", type=int, help="End position in base pairs")
    p_region.add_argument("tissue_id", help="Tissue site detail ID or alias (e.g. Whole_Blood)")
    p_region.add_argument("--output", "-o", help="Output file path for JSON results")
    p_region.add_argument("--mock", action="store_true", help="Run in offline deterministic mock mode")

    args = parser.parse_args()

    # Pre-flight license guard check
    ws_root = find_workspace_root()
    check_and_enforce_license_guard(ws_root)

    try:
        if args.subcommand == "resolve-gencode-id":
            res = resolve_gencode_id(args.gene_symbol, mock=args.mock)
            write_output(res, args.output)
        elif args.subcommand == "get-median-expression":
            tissues = [t.strip() for t in args.tissues.split(",")] if args.tissues else None
            res = get_median_expression(args.gencode_id, tissues=tissues, mock=args.mock)
            write_output(res, args.output)
        elif args.subcommand == "get-top-expressed-tissues":
            res = get_top_expressed_tissues(args.gencode_id, n=args.n, mock=args.mock)
            write_output(res, args.output)
        elif args.subcommand == "get-gene-eqtls":
            tissues = [t.strip() for t in args.tissues.split(",")] if args.tissues else None
            res = get_gene_eqtls(args.gencode_id, tissues=tissues, mock=args.mock)
            write_output(res, args.output)
        elif args.subcommand == "get-eqtls-in-region":
            res = get_eqtls_in_region(args.chromosome, args.start, args.end, args.tissue_id, mock=args.mock)
            write_output(res, args.output)
    except Exception as e:
        logger.error("Execution failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
