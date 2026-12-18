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
import hashlib
import json
import logging
import math
import os
import pathlib
import re
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s")
logger = logging.getLogger("gtex_cli")

BASE_URL = "https://gtexportal.org/api/v2"
DEFAULT_DATASET = "gtex_v10"
DEFAULT_GENCODE = "v39"
DEFAULT_QPS = 1.0
MAX_PAGINATION_PAGES = 100
MAX_REGION_SPAN_BP = 8_000_000
_CHROM_SUFFIX_RE = re.compile(r"([0-9]+|X|Y|M|MT)", re.IGNORECASE)


class RegionValidationError(ValueError):
    """Raised when a genomic region query violates coordinate or span constraints."""


def find_workspace_root() -> pathlib.Path:
    """Locate the workspace root containing .licenses or SKILL_LICENSES.md."""
    current = pathlib.Path(__file__).resolve().parent
    for candidate in (current, *current.parents[:3]):
        if (candidate / "SKILL_LICENSES.md").exists() or (candidate / ".licenses").exists():
            return candidate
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
    print(notice_msg, file=sys.stderr)
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    try:
        licenses_dir.mkdir(parents=True, exist_ok=True)
        primary_license.write_text(f"{notice_msg}\nTimestamp: {now_utc}\n", encoding="utf-8")
        logger.info("Created workspace license acknowledgement at %s", primary_license)
    except OSError as exc:
        logger.warning("Unable to persist workspace license acknowledgement at %s: %s", primary_license, exc)


def find_data_file(filename: str, subfolder: str = "sample_data") -> pathlib.Path:
    """Search candidate directories for sample data or reference files."""
    script_dir = pathlib.Path(__file__).resolve().parent
    local_candidates = (
        script_dir.parent / subfolder / filename,
        script_dir.parent.parent / subfolder / filename,
    )
    for candidate in local_candidates:
        if candidate.exists():
            return candidate

    ws_root = find_workspace_root()
    ws_candidates = (
        ws_root / subfolder / filename,
        ws_root / "skills" / "gtex_databasee_visualize" / subfolder / filename,
    )
    for candidate in ws_candidates:
        if candidate.exists():
            return candidate

    all_candidates = [*local_candidates, *ws_candidates]
    raise FileNotFoundError(
        f"Cannot locate {filename} in candidate directories: {[str(c) for c in all_candidates]}"
    )


def load_tissue_ontology() -> dict:
    """Load canonical tissue mapping dictionary."""
    mapping_path = find_data_file("tissue_ontology_mapping.json", subfolder="references")
    with open(mapping_path, "r", encoding="utf-8-sig") as f:
        return json.load(f)


def _load_fixture_records(filename: str) -> list[dict]:
    """Load the 'data' record list from a mock JSON fixture."""
    fixture_path = find_data_file(filename)
    with open(fixture_path, "r", encoding="utf-8-sig") as f:
        return json.load(f).get("data", [])


def parse_finite_float(
    raw,
    label: str,
    *,
    default: float = 0.0,
    min_value: float | None = None,
) -> float:
    """Parse a finite float from untrusted input, rejecting booleans and out-of-range values."""
    if isinstance(raw, bool):
        raise ValueError(f"Invalid {label}: {raw!r}")
    if raw is None:
        val = default
    else:
        try:
            val = float(raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid {label}: {raw!r}") from exc
    if not math.isfinite(val) or (min_value is not None and val < min_value):
        raise ValueError(f"Invalid {label}: {raw!r}")
    return val


def parse_int(raw, label: str, *, default: int = 0) -> int:
    """Parse an integer from untrusted input, rejecting booleans and non-finite/non-integral values."""
    if isinstance(raw, bool):
        raise ValueError(f"Invalid {label}: {raw!r}")
    if raw is None:
        return default
    if isinstance(raw, int):
        return raw
    if isinstance(raw, float):
        if not math.isfinite(raw) or not raw.is_integer():
            raise ValueError(f"Invalid {label}: {raw!r}")
        return int(raw)
    if isinstance(raw, str):
        text = raw.strip()
        try:
            return int(text)
        except ValueError as exc:
            raise ValueError(f"Invalid {label}: {raw!r}") from exc
    raise ValueError(f"Invalid {label}: {raw!r}")


def validate_gencode_id(gencode_id: str) -> str:
    """Validate and strip a non-empty GENCODE identifier."""
    if not isinstance(gencode_id, str) or not gencode_id.strip():
        raise ValueError("GENCODE ID cannot be empty.")
    return gencode_id.strip()


def validate_path_arg(raw_path: str, label: str) -> pathlib.Path:
    """Validate an explicit non-empty filesystem path argument."""
    if not isinstance(raw_path, str) or not raw_path.strip():
        raise ValueError(f"{label} cannot be empty.")
    return pathlib.Path(raw_path.strip()).expanduser()


def write_text_atomic(path: pathlib.Path, content: str) -> None:
    """Atomically write UTF-8 text via a same-directory temp file and os.replace."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    tmp_path = pathlib.Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(content)
        os.replace(tmp_path, path)
    except Exception:
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise


def parse_tissue_csv(raw: str | None) -> list[str] | None:
    """Split a comma-separated tissue CLI argument into stripped tokens."""
    if raw is None:
        return None
    return [token.strip() for token in raw.split(",")]


def normalize_tissue_id(user_input: str, ontology: dict) -> str:
    """Resolve user-supplied tissue alias to canonical GTEx tissueSiteDetailId."""
    if not isinstance(user_input, str) or not user_input.strip():
        raise ValueError("Tissue identifier cannot be empty.")

    cleaned = user_input.strip()
    if cleaned in ontology:
        return cleaned

    cleaned_lower = cleaned.lower()
    slug_lower = cleaned.replace(" - ", "_").replace(" ", "_").replace("-", "_").lower()
    for canonical_id, meta in ontology.items():
        cid_lower = canonical_id.lower()
        if cid_lower == cleaned_lower or cid_lower.replace("-", "_") == slug_lower:
            return canonical_id
        if meta.get("name", "").lower() == cleaned_lower:
            return canonical_id

    # Unambiguous prefix match only (reject ambiguous short substrings)
    matches = [
        cid for cid in ontology
        if cid.lower().startswith(slug_lower) or cid.lower().replace("-", "_").startswith(slug_lower)
    ]
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        raise ValueError(f"Ambiguous GTEx tissue identifier '{user_input}'; matches: {matches}")

    raise ValueError(f"Unrecognized GTEx tissue identifier: {user_input}")


def normalize_chromosome(chromosome: str) -> str:
    """Normalize chromosome names (e.g. 'CHR17', '17', 'x') to canonical 'chr17'/'chrX'."""
    chrom = chromosome.strip() if isinstance(chromosome, str) else ""
    if not chrom:
        raise RegionValidationError("Chromosome identifier cannot be empty.")
    suffix = chrom[3:] if chrom.lower().startswith("chr") else chrom
    if not _CHROM_SUFFIX_RE.fullmatch(suffix):
        raise RegionValidationError(f"Invalid chromosome identifier: {chromosome!r}")
    return f"chr{suffix.upper()}"


def validate_genomic_region(chromosome: str, start: int, end: int) -> tuple[str, int, int]:
    """Validate and normalize a chromosomal interval against GTEx 8 Mb span constraints."""
    norm_chrom = normalize_chromosome(chromosome)
    if (
        isinstance(start, bool)
        or isinstance(end, bool)
        or not isinstance(start, int)
        or not isinstance(end, int)
        or start < 0
        or start >= end
    ):
        raise RegionValidationError(
            f"Invalid genomic interval: start ({start}) must be an integer >= 0 and < end ({end})."
        )
    if end - start > MAX_REGION_SPAN_BP:
        raise RegionValidationError(
            f"Chromosomal region exceeds maximum allowable span of {MAX_REGION_SPAN_BP:,} bp (8 Mb)."
        )
    return norm_chrom, start, end


def _parse_num_pages(paging_info) -> int:
    """Extract a bounded page count from GTEx paging_info."""
    if not isinstance(paging_info, dict):
        return 1
    pages = parse_int(paging_info.get("numberOfPages", 1), "GTEx API paging_info.numberOfPages", default=1)
    if pages > MAX_PAGINATION_PAGES:
        logger.warning(
            "GTEx API reported %d pages; capping pagination at %d pages.",
            pages,
            MAX_PAGINATION_PAGES,
        )
    return max(1, min(pages, MAX_PAGINATION_PAGES))


class GTExClient:
    """GTEx Portal API V2 client enforcing polite rate-limiting and pagination."""

    def __init__(self, qps: float = DEFAULT_QPS):
        if isinstance(qps, bool) or not isinstance(qps, (int, float)) or not math.isfinite(qps) or qps <= 0:
            raise ValueError(f"qps must be a positive finite number, got {qps!r}")
        self.min_delay = 1.0 / qps
        self.last_request_time: float | None = None

    def _rate_limit(self) -> None:
        if self.last_request_time is not None:
            elapsed = time.monotonic() - self.last_request_time
            if elapsed < self.min_delay:
                time.sleep(self.min_delay - elapsed)
        self.last_request_time = time.monotonic()

    def _fetch_page(self, endpoint: str, params: dict, page: int, page_size: int) -> dict:
        self._rate_limit()
        req_params = {**params, "page": page, "itemsPerPage": page_size}
        query_str = urllib.parse.urlencode(req_params, doseq=True)
        url = f"{BASE_URL}/{endpoint.lstrip('/')}?{query_str}"
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "gtex-databasee-visualize/1.0"},
        )

        logger.debug("Requesting %s", url)
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                payload = json.loads(resp.read().decode("utf-8-sig"))
        except urllib.error.HTTPError as e:
            logger.error("HTTP error %s when requesting %s", e.code, url)
            raise
        except Exception as e:
            logger.error(
                "Connection error requesting %s: %s. Re-run with --mock for deterministic offline execution.",
                url,
                e,
            )
            raise

        if not isinstance(payload, dict):
            raise ValueError(f"Unexpected non-object GTEx API payload: {type(payload).__name__}")
        return payload

    def get(self, endpoint: str, params: dict) -> dict:
        """Perform sequential HTTP GET with rate limiting and pagination traversal."""
        all_records = []
        page = 0
        page_size = 250
        num_pages = 1

        while page < num_pages:
            payload = self._fetch_page(endpoint, params, page, page_size)
            data = payload.get("data", [])
            if isinstance(data, list):
                all_records.extend(data)
            elif isinstance(data, dict) and page == 0:
                return payload
            elif data is not None:
                raise ValueError(f"Unexpected GTEx API 'data' field type: {type(data).__name__}")

            num_pages = _parse_num_pages(payload.get("paging_info"))
            page += 1

        return {"data": all_records}


_DEFAULT_CLIENT = GTExClient(qps=DEFAULT_QPS)


def resolve_gencode_id(gene_symbol: str, mock: bool = False) -> dict:
    """Resolve HGNC gene symbol to versioned GENCODE identifier."""
    if not isinstance(gene_symbol, str) or not gene_symbol.strip():
        raise ValueError("Gene symbol cannot be empty.")
    gene_symbol = gene_symbol.strip()
    if mock:
        target_upper = gene_symbol.upper()
        for record in _load_fixture_records("tnf_gene.json"):
            if record.get("geneSymbol", "").upper() == target_upper:
                return {"data": [record]}
        # Deterministic synthetic mock record across PYTHONHASHSEED values
        digest = hashlib.sha256(target_upper.encode("utf-8")).hexdigest()
        synth_num = int(digest[:8], 16) % 1000000
        return {
            "data": [
                {
                    "geneSymbol": target_upper,
                    "gencodeId": f"ENSG00000{synth_num:06d}.1",
                    "geneSymbolUpper": target_upper,
                    "description": f"Synthetic locus for {gene_symbol}",
                    "geneType": "protein_coding",
                    "chromosome": "chr1",
                    "start": 10000000,
                    "end": 10025000,
                    "strand": "+",
                    "entrezGeneId": 99999,
                }
            ]
        }

    params = {"geneId": gene_symbol, "gencodeVersion": DEFAULT_GENCODE}
    return _DEFAULT_CLIENT.get("reference/gene", params)


def normalize_tissue_list(tissues: list[str], ontology: dict) -> list[str]:
    """Validate and normalize a non-empty list of tissue aliases."""
    if not tissues:
        raise ValueError("Tissue filter cannot be empty.")
    return list(dict.fromkeys(normalize_tissue_id(t, ontology) for t in tissues))


def _resolve_optional_tissues(
    tissues: list[str] | None,
    ontology: dict | None = None,
) -> list[str] | None:
    if tissues is None:
        return None
    resolved_ontology = load_tissue_ontology() if ontology is None else ontology
    return normalize_tissue_list(tissues, resolved_ontology)


def get_median_expression(
    gencode_id: str,
    tissues: list[str] | None = None,
    mock: bool = False,
    ontology: dict | None = None,
) -> dict:
    """Fetch median expression across tissues for a versioned GENCODE ID."""
    clean_gencode_id = validate_gencode_id(gencode_id)
    canonical_tissues = _resolve_optional_tissues(tissues, ontology)

    if mock:
        records = _load_fixture_records("tnf_median_expression.json")
        if canonical_tissues is not None:
            allowed = set(canonical_tissues)
            records = [r for r in records if r.get("tissueSiteDetailId") in allowed]
            return {"data": records, "requested_tissues": canonical_tissues}
        return {"data": records}

    params = {"gencodeId": clean_gencode_id, "datasetId": DEFAULT_DATASET}
    if canonical_tissues is not None:
        params["tissueSiteDetailId"] = canonical_tissues
    result = _DEFAULT_CLIENT.get("expression/medianGeneExpression", params)
    if canonical_tissues is not None:
        result["requested_tissues"] = canonical_tissues
    return result


def get_top_expressed_tissues(gencode_id: str, n: int = 5, mock: bool = False) -> dict:
    """Return top N tissues ranked by median expression."""
    clean_gencode_id = validate_gencode_id(gencode_id)
    if isinstance(n, bool) or not isinstance(n, int) or n <= 0:
        raise ValueError(f"n must be a positive integer, got {n!r}")
    res = get_median_expression(clean_gencode_id, mock=mock)
    records = res.get("data", [])

    def _median_key(rec: dict) -> float:
        if not isinstance(rec, dict):
            raise ValueError(f"Expected dict expression record, got {type(rec).__name__}")
        return parse_finite_float(rec.get("median"), "median TPM in record", min_value=0.0)

    sorted_records = sorted(records, key=_median_key, reverse=True)
    return {"data": sorted_records[:n]}


def get_gene_eqtls(
    gencode_id: str,
    tissues: list[str] | None = None,
    mock: bool = False,
    ontology: dict | None = None,
) -> dict:
    """Retrieve significant cis-eQTLs for a gene across tissues."""
    clean_gencode_id = validate_gencode_id(gencode_id)
    canonical_tissues = _resolve_optional_tissues(tissues, ontology)

    if mock:
        records = _load_fixture_records("tnf_eqtls.json")
        if canonical_tissues is not None:
            allowed = set(canonical_tissues)
            records = [r for r in records if r.get("tissueSiteDetailId") in allowed]
        return {"data": records}

    params = {"gencodeId": clean_gencode_id, "datasetId": DEFAULT_DATASET}
    if canonical_tissues is not None:
        params["tissueSiteDetailId"] = canonical_tissues
    return _DEFAULT_CLIENT.get("association/singleTissueEqtl", params)


def _record_matches_region(
    record: dict,
    canonical_tissue: str,
    norm_chrom_lower: str,
    start: int,
    end: int,
) -> bool:
    if record.get("tissueSiteDetailId") != canonical_tissue:
        return False
    variant_id = str(record.get("variantId") or "")
    parts = variant_id.split("_")
    if len(parts) < 2 or parts[0].lower() != norm_chrom_lower:
        return False
    try:
        pos = int(parts[1])
    except ValueError:
        return False
    return start <= pos <= end


def get_eqtls_in_region(
    chromosome: str,
    start: int,
    end: int,
    tissue_id: str,
    mock: bool = False,
    ontology: dict | None = None,
) -> dict:
    """Retrieve eQTLs within an 8Mb genomic region for a specific tissue."""
    norm_chrom, start, end = validate_genomic_region(chromosome, start, end)
    resolved_ontology = load_tissue_ontology() if ontology is None else ontology
    canonical_tissue = normalize_tissue_id(tissue_id, resolved_ontology)

    if mock:
        norm_chrom_lower = norm_chrom.lower()
        records = _load_fixture_records("chr17_region_eqtls.json")
        filtered = [
            rec for rec in records
            if _record_matches_region(rec, canonical_tissue, norm_chrom_lower, start, end)
        ]
        return {"data": filtered}

    params = {
        "chromosome": norm_chrom,
        "start": start,
        "end": end,
        "tissueSiteDetailId": canonical_tissue,
        "datasetId": DEFAULT_DATASET,
    }
    return _DEFAULT_CLIENT.get("association/singleTissueEqtlByLocation", params)


def write_output(data: dict, output_path: str | None) -> None:
    """Format and write JSON output to file or stdout."""
    formatted = json.dumps(data, indent=2, allow_nan=False)
    if output_path is not None:
        out_file = validate_path_arg(output_path, "--output")
        write_text_atomic(out_file, formatted)
        logger.info("Results written to %s", out_file)
    else:
        print(formatted)


def main():
    parser = argparse.ArgumentParser(
        description="GTEx Portal API V2 client with rate limiting, alias resolution, and offline mock replay."
    )
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--output", "-o", help="Output file path for JSON results")
    common.add_argument("--mock", action="store_true", help="Run in offline deterministic mock mode")

    subparsers = parser.add_subparsers(dest="subcommand", required=True)

    p_resolve = subparsers.add_parser(
        "resolve-gencode-id", parents=[common], help="Resolve gene symbol to GENCODE identifier"
    )
    p_resolve.add_argument("gene_symbol", help="HGNC gene symbol (e.g. TNF, TP53)")

    p_expr = subparsers.add_parser(
        "get-median-expression", parents=[common], help="Fetch median TPM expression across tissues"
    )
    p_expr.add_argument("gencode_id", help="Versioned GENCODE ID (e.g. ENSG00000232810.2)")
    p_expr.add_argument("--tissues", "-t", help="Comma-separated list of tissue site detail IDs or aliases")

    p_top = subparsers.add_parser(
        "get-top-expressed-tissues", parents=[common], help="Fetch top N tissues ranked by median expression"
    )
    p_top.add_argument("gencode_id", help="Versioned GENCODE ID (e.g. ENSG00000232810.2)")
    p_top.add_argument("--n", type=int, default=5, help="Number of top tissues to return (default: 5)")

    p_eqtl = subparsers.add_parser(
        "get-gene-eqtls", parents=[common], help="Fetch significant single-tissue cis-eQTLs for gene"
    )
    p_eqtl.add_argument("gencode_id", help="Versioned GENCODE ID (e.g. ENSG00000232810.2)")
    p_eqtl.add_argument("--tissues", "-t", help="Comma-separated list of tissue site detail IDs or aliases")

    p_region = subparsers.add_parser(
        "get-eqtls-in-region", parents=[common], help="Fetch cis-eQTLs within an 8Mb genomic region"
    )
    p_region.add_argument("chromosome", help="Chromosome name (e.g. chr17 or 17)")
    p_region.add_argument("start", type=int, help="Start position in base pairs")
    p_region.add_argument("end", type=int, help="End position in base pairs")
    p_region.add_argument("tissue_id", help="Tissue site detail ID or alias (e.g. Whole_Blood)")

    args = parser.parse_args()

    try:
        ws_root = find_workspace_root()
        check_and_enforce_license_guard(ws_root)

        if args.subcommand == "resolve-gencode-id":
            result = resolve_gencode_id(args.gene_symbol, mock=args.mock)
        elif args.subcommand == "get-median-expression":
            result = get_median_expression(
                args.gencode_id, tissues=parse_tissue_csv(args.tissues), mock=args.mock
            )
        elif args.subcommand == "get-top-expressed-tissues":
            result = get_top_expressed_tissues(args.gencode_id, n=args.n, mock=args.mock)
        elif args.subcommand == "get-gene-eqtls":
            result = get_gene_eqtls(
                args.gencode_id, tissues=parse_tissue_csv(args.tissues), mock=args.mock
            )
        elif args.subcommand == "get-eqtls-in-region":
            result = get_eqtls_in_region(
                args.chromosome, args.start, args.end, args.tissue_id, mock=args.mock
            )
        else:
            raise ValueError(f"Unsupported subcommand: {args.subcommand}")

        write_output(result, args.output)
    except RegionValidationError as e:
        logger.error("Validation failed: %s", e)
        sys.exit(2)
    except Exception as e:
        logger.error("Execution failed: %s", e)
        sys.exit(1)


if __name__ == "__main__":
    main()
