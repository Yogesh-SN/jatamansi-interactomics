"""COCONUT retrieval.

Verified access mechanisms (2026-12-17, from the live OpenAPI spec at
https://coconut.naturalproducts.net/vendor/rest/openapi.json):

* ``POST /api/search`` with ``{"type": "tags", "tagType": "organisms",
  "query": "<scientific name>"}`` works WITHOUT authentication and returns
  paginated molecules associated with that organism, including
  ``identifier`` (e.g. CNP0213216.3), ``name``, ``standard_inchi_key``,
  ``standard_inchi`` and ``synonyms``. This is what the API mode uses.
* ``POST /api/molecules/search`` and ``/api/organisms/search`` return
  HTTP 401 without a Sanctum token, so they are not used.
* Bulk datasets (coconut_csv / coconut_csv_lite ZIPs, CC0) are published on
  the Download page. ``import_coconut_file`` supports those (or any COCONUT
  CSV export) for offline/bulk use; the per-plant API mode avoids
  downloading ~200 MB for a single plant.

Molecular formula is not a field in the API response; it is parsed from the
``standard_inchi`` string (the token after ``InChI=1S/``), which is exact.
"""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Optional

from common import logger, request_with_retries
from compound_normalization import (
    clean_identifier,
    normalize_name_key,
    parse_formula_from_inchi,
)
from impatt_retrieval import _map_columns, _read_table  # shared table/alias helpers

# Extra aliases layered on top of the generic mapping in impatt_retrieval.
_COCO_ALIASES = {
    "source_id": ["identifier", "coconutid", "cnpid"],
    "inchi": ["standardinchi", "inchi", "standard_inchi"],
    "plant_name": ["organismnames", "organismname", "organismsourcedorganisms", "sourceorganisms", "organism"],
    "inchikey": ["standardinchikey", "inchikey"],
}


def _coconut_columns(headers: list) -> dict:
    mapping = _map_columns(headers)
    squashed = {"".join(c for c in str(h).lower() if c.isalnum()): h for h in headers}
    for field, aliases in _COCO_ALIASES.items():
        if field in mapping:
            continue
        for alias in aliases:
            if alias in squashed:
                mapping[field] = squashed[alias]
                break
    return mapping


def _record_from_api_item(item: dict, plant_name: str) -> dict:
    synonyms = item.get("synonyms") or {}
    if isinstance(synonyms, dict):
        syn_list = [str(v) for v in synonyms.values() if v]
    elif isinstance(synonyms, list):
        syn_list = [str(v) for v in synonyms if v]
    else:
        syn_list = []
    inchi = item.get("standard_inchi") or ""
    return {
        "source": "COCONUT",
        "source_id": clean_identifier(item.get("identifier")),
        # NOTE: COCONUT returns name=None for many variant records. Keep the
        # record anyway (identity via InChIKey/identifier); display-name
        # fallbacks (synonym/IUPAC) are applied at integration time.
        "compound_name": clean_identifier(item.get("name")),
        "iupac_name": clean_identifier(item.get("iupac_name")),
        "formula": parse_formula_from_inchi(inchi),
        "inchikey": clean_identifier(item.get("standard_inchi_key")),
        "pubchem_id": "",
        "plant_name": plant_name,
        "synonyms": syn_list[:50],
    }


def search_coconut_by_organism(
    base_url: str,
    organism_name: str,
    plant_name: str,
    page_size: int = 100,
    delay_seconds: float = 0.30,
    max_retries: int = 3,
) -> list:
    """All COCONUT molecules tagged with ``organism_name`` (paginated)."""
    url = f"{base_url.rstrip('/')}/api/search"
    records, page = [], 1
    while True:
        payload = {
            "type": "tags",
            "tagType": "organisms",
            "query": organism_name,
            "limit": page_size,
            "page": page,
        }
        resp = request_with_retries(
            "POST", url, json=payload, delay_seconds=delay_seconds,
            max_retries=max_retries, timeout=60,
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "phytochemical-database-pipeline/1.0",
            },
        )
        if resp.status_code != 200:
            logger.warning(
                "COCONUT /api/search for %r page %d -> HTTP %s: %s",
                organism_name, page, resp.status_code, resp.text[:300],
            )
            break
        body = resp.json()
        inner = body.get("data") or {}
        items = inner.get("data") or []
        for item in items:
            records.append(_record_from_api_item(item, plant_name))
        total = inner.get("total")
        last_page = inner.get("last_page") or page
        logger.info(
            "COCONUT %r page %d/%s: +%d records (total=%s)",
            organism_name, page, last_page, len(items), total,
        )
        if page >= last_page or not items:
            break
        page += 1
    return records


def import_coconut_file(path: Path, plant_name: str, plant_names: list) -> list:
    """Import a COCONUT CSV (bulk download or export), filtering by organism
    when the file has an organism column. Without an organism column the
    file is assumed pre-filtered by the user and a warning is logged."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"COCONUT import file not found: {path}")
    headers, rows = _read_table(path)
    mapping = _coconut_columns(headers)
    logger.info("COCONUT import %s: %d rows, columns=%s", path.name, len(rows), mapping)
    if "compound_name" not in mapping:
        raise ValueError(
            f"No recognizable compound-name column in {path}. Headers: {headers}"
        )
    wanted = {normalize_name_key(n) for n in plant_names}
    has_organism_col = "plant_name" in mapping
    if not has_organism_col:
        logger.warning(
            "COCONUT file %s has no organism column; importing all %d rows "
            "as %r (assumed pre-filtered). Prefer the API mode for "
            "plant-specific retrieval.", path.name, len(rows), plant_name,
        )
    records, seen = [], set()
    for row in rows:
        if has_organism_col:
            cell = clean_identifier(row.get(mapping["plant_name"], ""))
            cell_names = {normalize_name_key(p) for p in cell.replace(";", "|").replace(",", "|").split("|")}
            if not (cell_names & wanted):
                continue
        name = clean_identifier(row.get(mapping["compound_name"]))
        source_id = clean_identifier(row.get(mapping["source_id"], "")) if "source_id" in mapping else ""
        if not name and not source_id and not ("inchikey" in mapping and clean_identifier(row.get(mapping["inchikey"], ""))):
            continue  # literally nothing to identify this row by
        inchi = clean_identifier(row.get(mapping["inchi"], "")) if "inchi" in mapping else ""
        formula = clean_identifier(row.get(mapping["formula"], "")) if "formula" in mapping else ""
        if not formula and inchi:
            formula = parse_formula_from_inchi(inchi)
        dedupe_key = (normalize_name_key(name), source_id)
        if dedupe_key in seen:
            continue
        seen.add(dedupe_key)
        records.append({
            "source": "COCONUT",
            "source_id": source_id,
            "compound_name": name,
            "formula": formula,
            "inchikey": clean_identifier(row.get(mapping["inchikey"], "")) if "inchikey" in mapping else "",
            "pubchem_id": clean_identifier(row.get(mapping["pubchem_id"], "")) if "pubchem_id" in mapping else "",
            "plant_name": plant_name,
            "synonyms": [],
        })
    logger.info("COCONUT import %s: kept %d records for %r", path.name, len(records), plant_name)
    return records


def retrieve_coconut(
    plant_name: str,
    plant_names: list,
    base_url: str,
    page_size: int = 100,
    delay_seconds: float = 0.30,
    max_retries: int = 3,
    local_file: Optional[Path] = None,
) -> list:
    """API mode by default (per plant + synonyms, deduped); file mode if a
    local COCONUT CSV was supplied with --coconut-file."""
    if local_file:
        return import_coconut_file(Path(local_file), plant_name, plant_names)
    merged, seen = [], set()
    for name in plant_names:
        try:
            found = search_coconut_by_organism(
                base_url, name, plant_name,
                page_size=page_size, delay_seconds=delay_seconds,
                max_retries=max_retries,
            )
        except Exception as exc:
            logger.warning("COCONUT API search failed for %r (%s); continuing", name, exc)
            continue
        for rec in found:
            key = rec["source_id"] or normalize_name_key(rec["compound_name"])
            if key in seen:
                continue
            seen.add(key)
            merged.append(rec)
    logger.info("COCONUT: %d unique records for %r (names tried: %s)", len(merged), plant_name, plant_names)
    return merged
