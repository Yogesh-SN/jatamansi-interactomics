"""IMPPAT retrieval / import (IMPPAT 3.0, https://cb.imsc.res.in/imppat).

Access reality check (verified 2026-12-17):

* The old domains (imppat.res.in / cb.imppat.res.in) are dead (NXDOMAIN),
  which initially made IMPPAT look unreachable. The current official site is
  https://cb.imsc.res.in/imppat (IMPPAT 3.0, released 2026-09-30; see the
  authors' repo asamallab/IMPPAT2 and ACS Omega 2023 for 2.0). The site's
  Download page (https://cb.imsc.res.in/imppat/download) publishes official
  bulk TSV datasets, including the three this module joins:
    - Plant_Information_IMPPAT.tsv                    (4,154 plants)
    - Chemical_Information_IMPPAT_Phytochemicals.tsv  (18,314 compounds)
    - IMPPAT_Phytochemical_Plant_Association.tsv      (~196k associations)
  ``download_impatt_bulk_tables`` fetches them into data/raw/impatt/
  (reused when already present; --impatt-local-only disables downloading).
  License on the site: CC BY-NC-ND 4.0 — these files are inputs, not
  redistributed by this project.

* Retrieval priority in ``retrieve_impatt``:
    1. --impatt-file: a user-supplied single-table CSV/Excel export
       (flexible column aliases, plant-filtered) — see import_impatt_file.
    2. Official bulk TSVs (local copies in data/raw/impatt/, downloaded
       once if missing and downloads are allowed) — 3-table join.
    3. Otherwise [] with a warning (never fabricated records).
  Pass ``assume_plant_if_missing=True`` (CLI: --impatt-assume-plant) only
  for single-table files with no plant column that you know are already
  restricted to the requested plant.

Bulk schemas (IMPPAT 3.0):
  Plant:       Plant_identifier | Indian_Medicinal_plant |
               Synonymous names (pipe-separated) | ...
  Chemical:    IMPPAT_Phytochemical_identifier | Phytochemical name_standardised |
               Synonymous chemical names (pipe-separated) | Pubchem_CID
               ("CID_5280343" -> prefix stripped) | Canonical_SMILES | InChI |
               InChIKey   (no formula column: derived from InChI)
  Association: Plant_identifier | Indian_Medicinal_plant | Plant_part |
               IMPPAT_Phytochemical_identifier | Reference_identifier

Unified record format used across the pipeline:
    {source, source_id, compound_name, formula, inchikey, pubchem_id,
     plant_name, synonyms: [...], plant_part (bulk mode only)}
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

# folder name in the spec is "impatt" (single t); database name is IMPPAT.
IMPPAT_BASE_URL = "https://cb.imsc.res.in/imppat"
IMPPAT_LIVE_URL = IMPPAT_BASE_URL  # backwards-compatible alias
RAW_DIR = Path(__file__).resolve().parent.parent / "data" / "raw" / "impatt"

PLANT_TSV = "Plant_Information_IMPPAT.tsv"
CHEMICAL_TSV = "Chemical_Information_IMPPAT_Phytochemicals.tsv"
ASSOCIATION_TSV = "IMPPAT_Phytochemical_Plant_Association.tsv"
BULK_FILES = (PLANT_TSV, CHEMICAL_TSV, ASSOCIATION_TSV)

_ALIASES = {
    "plant_name": [
        "plantname", "plant", "scientificname", "scientificnameoftheplant",
        "botanicalname", "species", "plantnames", "sourceplant",
    ],
    "compound_name": [
        "compounname", "compoundname", "moleculename", "chemicalname",
        "phytochemical", "phytochemicalname", "name", "compound",
    ],
    "source_id": [
        "impattid", "imppatid", "imppatcompoundid", "impattcompoundid",
        "compoundid", "compoundcode", "impid", "cidimpatt", "imppat_id",
    ],
    "formula": ["molecularformula", "formula", "molformula", "empiricalformula"],
    "inchikey": ["inchikey", "standardinchikey", "inchi key", "standardinchikey"],
    "pubchem_id": ["pubchemcid", "pubchem_id", "pubchemid", "cid", "pubchemcompoundid"],
}


def _header_key(header: str) -> str:
    return "".join(ch for ch in str(header).lower() if ch.isalnum())


def _map_columns(headers: list) -> dict:
    """Map unified field -> actual header, using alias headers (squashed)."""
    squashed = {_header_key(h): h for h in headers if h is not None}
    mapping = {}
    for field, aliases in _ALIASES.items():
        # prefer fully-squashed alias match; fall back to substring for 'name'
        for alias in aliases:
            akey = _header_key(alias)
            if akey in squashed:
                mapping[field] = squashed[akey]
                break
    return mapping


def _read_table(path: Path) -> tuple:
    """Return (headers, rows-as-dicts) for CSV or XLSX."""
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xls"}:
        try:
            import openpyxl
        except ImportError as exc:
            raise RuntimeError(
                "Excel import needs openpyxl: pip install openpyxl "
                f"(failed reading {path})"
            ) from exc
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        ws = wb.active
        rows = list(ws.iter_rows(values_only=True))
        if not rows:
            return [], []
        headers = ["" if h is None else str(h) for h in rows[0]]
        dicts = [
            dict(zip(headers, ["" if v is None else v for v in row]))
            for row in rows[1:]
        ]
        return headers, dicts
    with open(path, newline="", encoding="utf-8-sig") as fh:
        # IMPPAT exports may be TSV in the wild; sniff delimiters conservatively.
        sample = fh.read(4096)
        fh.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t") if sample.strip() else csv.excel
            delimiter = dialect.delimiter
        except csv.Error:
            delimiter = ","
        reader = csv.DictReader(fh, delimiter=delimiter)
        headers = reader.fieldnames or []
        return headers, [dict(r) for r in reader]


def import_impatt_file(
    path: Path,
    plant_name: str,
    plant_names: list,
    assume_plant_if_missing: bool = False,
) -> list:
    """Import an IMPPAT CSV/Excel export, keeping only rows for this plant.

    A row is kept when its plant column (if the file has one) matches the
    requested plant or a configured synonym (case-insensitive). If the file
    has no plant column, rows are only accepted with assume_plant_if_missing.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"IMPPAT import file not found: {path}")
    headers, rows = _read_table(path)
    mapping = _map_columns(headers)
    logger.info("IMPPAT import %s: %d rows, detected columns=%s", path.name, len(rows), mapping)
    if "compound_name" not in mapping:
        raise ValueError(
            f"No recognizable compound-name column in {path}. "
            f"Detected headers: {headers}. Rename your export columns to one "
            "of the supported aliases (see impatt_retrieval._ALIASES)."
        )
    wanted = {normalize_name_key(n) for n in plant_names}
    has_plant_col = "plant_name" in mapping
    if not has_plant_col and not assume_plant_if_missing:
        raise ValueError(
            f"{path.name} has no plant-name column and its rows cannot be "
            "safely attributed to a plant. Re-export with the plant column, "
            "or pass --impatt-assume-plant if this file is already restricted "
            f"to {plant_name!r}."
        )
    if not has_plant_col:
        logger.warning(
            "IMPPAT file %s has no plant column; accepting all %d rows as %r "
            "because --impatt-assume-plant was given.",
            path.name, len(rows), plant_name,
        )
    records, seen = [], set()
    for row in rows:
        if has_plant_col:
            row_plant = clean_identifier(row.get(mapping["plant_name"]))
            if normalize_name_key(row_plant) not in wanted:
                continue
        name = clean_identifier(row.get(mapping["compound_name"]))
        if not name:
            continue
        source_id = clean_identifier(row.get(mapping.get("source_id", ""), "")) if mapping.get("source_id") else ""
        dedupe_key = (normalize_name_key(name), source_id)
        if dedupe_key in seen:
            continue
        seen.add(dedupe_key)
        records.append({
            "source": "IMPPAT",
            "source_id": source_id,
            "compound_name": name,
            "formula": clean_identifier(row.get(mapping["formula"], "")) if "formula" in mapping else "",
            "inchikey": clean_identifier(row.get(mapping["inchikey"], "")) if "inchikey" in mapping else "",
            "pubchem_id": clean_identifier(row.get(mapping["pubchem_id"], "")) if "pubchem_id" in mapping else "",
            "plant_name": plant_name,
            "synonyms": [],
        })
    logger.info("IMPPAT import %s: kept %d records for %r", path.name, len(records), plant_name)
    return records


def _is_valid_tsv(path: Path) -> bool:
    """A downloaded TSV must exist, be non-trivial, and not be an HTML error
    page (a wrong URL previously saved a 404 page with a .tsv name)."""
    if not path.exists() or path.stat().st_size < 1000:
        return False
    with open(path, "rb") as fh:
        head = fh.read(512).lstrip().lower()
    return not head.startswith(b"<!doctype") and not head.startswith(b"<html")


def download_impatt_bulk_tables(
    raw_dir: Path = RAW_DIR,
    base_url: str = IMPPAT_BASE_URL,
    force: bool = False,
) -> bool:
    """Download the three official bulk TSVs from the IMPPAT download page
    into raw_dir (skipping files already present and valid). Returns True
    when all three tables are available locally afterwards."""
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    ok = True
    for fname in BULK_FILES:
        dest = raw_dir / fname
        if not force and _is_valid_tsv(dest):
            logger.info("IMPPAT bulk table present: %s (%.1f MB)", dest, dest.stat().st_size / 1e6)
            continue
        url = f"{base_url.rstrip('/')}/images/Batch_Download/{fname}"
        logger.info("Downloading IMPPAT bulk table: %s", url)
        try:
            resp = request_with_retries(
                "GET", url, delay_seconds=0, max_retries=3, timeout=300,
                headers={"User-Agent": "phytochemical-database-pipeline/1.0"},
            )
            if resp.status_code != 200 or not resp.content:
                logger.warning("IMPPAT download HTTP %s for %s", resp.status_code, fname)
                ok = False
                continue
            dest.write_bytes(resp.content)
            if not _is_valid_tsv(dest):
                logger.warning("Downloaded %s does not look like a TSV; discarding", fname)
                dest.unlink(missing_ok=True)
                ok = False
        except Exception as exc:
            logger.warning("IMPPAT download failed for %s (%s: %s)", fname, type(exc).__name__, exc)
            ok = False
    return ok


def _read_tsv(path: Path) -> list:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _clean_pubchem_cid(value: str) -> str:
    """IMPPAT stores PubChem IDs as 'CID_5280343'; keep only the number."""
    text = clean_identifier(value)
    if text.upper().startswith("CID_"):
        text = text[4:]
    return text if text.isdigit() else ""


def import_impatt_bulk_tables(
    raw_dir: Path,
    plant_name: str,
    plant_names: list,
) -> list:
    """Join the three official IMPPAT bulk TSVs for one plant.

    Plants match on the scientific name or any pipe-separated synonym in
    Plant_Information. Compounds come from the plant–phytochemical
    association table joined to Chemical_Information by PHYID. Formula is
    derived from the compound's InChI; PubChem CID prefix is stripped.
    """
    raw_dir = Path(raw_dir)
    plants = _read_tsv(raw_dir / PLANT_TSV)
    wanted = {normalize_name_key(n) for n in plant_names}
    plant_ids = {}
    for row in plants:
        names = [row.get("Indian_Medicinal_plant", "")]
        names += [s.strip() for s in (row.get("Synonymous names") or "").split("|")]
        if any(normalize_name_key(n) in wanted for n in names if n):
            plant_ids[row["Plant_identifier"]] = row.get("Indian_Medicinal_plant", plant_name)
    if not plant_ids:
        logger.warning(
            "IMPPAT bulk tables: no plant matching %s found among %d plants; "
            "check the scientific name/synonyms (--synonyms).",
            plant_names, len(plants),
        )
        return []
    logger.info("IMPPAT bulk: matched plant(s) %s", plant_ids)

    chem_by_id = {}
    for row in _read_tsv(raw_dir / CHEMICAL_TSV):
        chem_by_id[row["IMPPAT_Phytochemical_identifier"]] = row

    records, seen = [], set()
    for row in _read_tsv(raw_dir / ASSOCIATION_TSV):
        if row.get("Plant_identifier") not in plant_ids:
            continue
        phyid = row.get("IMPPAT_Phytochemical_identifier", "")
        chem = chem_by_id.get(phyid)
        if chem is None:
            logger.warning("IMPPAT association references unknown phytochemical %s; skipped", phyid)
            continue
        # One record per phytochemical (plant-part variants share the PHYID;
        # keep the first part seen and note it for provenance).
        if phyid in seen:
            continue
        seen.add(phyid)
        synonyms = [
            s.strip() for s in (chem.get("Synonymous chemical names") or "").split("|") if s.strip()
        ]
        records.append({
            "source": "IMPPAT",
            "source_id": phyid,
            "compound_name": clean_identifier(chem.get("Phytochemical name_standardised")),
            "formula": parse_formula_from_inchi(chem.get("InChI") or ""),
            "inchikey": clean_identifier(chem.get("InChIKey")),
            "pubchem_id": _clean_pubchem_cid(chem.get("Pubchem_CID") or ""),
            "plant_name": plant_name,
            "synonyms": synonyms[:50],
            "plant_part": clean_identifier(row.get("Plant_part")),
        })
    logger.info("IMPPAT bulk: %d unique phytochemicals for %r", len(records), plant_name)
    return records


def retrieve_impatt(
    plant_name: str,
    plant_names: list,
    impatt_file: Optional[Path] = None,
    assume_plant_if_missing: bool = False,
    allow_download: bool = True,
    base_url: str = IMPPAT_BASE_URL,
    raw_dir: Path = RAW_DIR,
) -> list:
    """Retrieve IMPPAT records (priority: --impatt-file single-table export,
    then official bulk TSVs local/downloaded, then a user export CSV/XLSX
    dropped in data/raw/impatt/)."""
    if impatt_file:
        return import_impatt_file(
            Path(impatt_file), plant_name, plant_names,
            assume_plant_if_missing=assume_plant_if_missing,
        )
    raw_dir = Path(raw_dir)
    bulk_present = all(_is_valid_tsv(raw_dir / f) for f in BULK_FILES)
    if not bulk_present and allow_download:
        bulk_present = download_impatt_bulk_tables(raw_dir, base_url=base_url)
    if bulk_present:
        return import_impatt_bulk_tables(raw_dir, plant_name, plant_names)
    if not allow_download:
        logger.warning(
            "IMPPAT bulk tables not present in %s and downloads disabled "
            "(--impatt-local-only); continuing with no IMPPAT records.", raw_dir,
        )
        return []
    # Last resort: a user export dropped into data/raw/impatt/.
    candidates = sorted(raw_dir.glob("*.csv")) + sorted(raw_dir.glob("*.xlsx"))
    if candidates:
        logger.info("Using IMPPAT export found in %s: %s (first match)", raw_dir, candidates[0].name)
        return import_impatt_file(
            candidates[0], plant_name, plant_names,
            assume_plant_if_missing=assume_plant_if_missing,
        )
    logger.warning(
        "IMPPAT bulk tables unavailable (download from %s/images/Batch_Download/ "
        "or https://cb.imsc.res.in/imppat/download failed); continuing with "
        "no IMPPAT records (nothing will be fabricated).", base_url,
    )
    return []
