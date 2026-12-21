"""Retrieve BIMP (Bioactivity of Indian Medicinal Plants) compounds for a plant.

Source: https://scfbio.iitd.ac.in/bimp/Plant/<Plant+Name> (SCFBio, IIT Delhi).

The plant page lazy-loads two compound tables via
``/bimp/sections/<section>.php?plant=<TaxID>``:
  * ``products`` -- "Natural Products" (NPASS / LOTUS sources)
  * ``imppat``   -- "IMPPAT Compounds"
Each table lists BIMP ID, Compound Name, Data Source and a Reference
(DOI for IMPPAT rows; source-DB link for NPASS/LOTUS rows). The same BIMP
ID can appear in several rows (different source organisms) and in both
tables, so rows are consolidated to one record per BIMP ID.

For every distinct BIMP ID the compound "Identifiers" section
(``/bimp/sections/identifiers.php?compound=<BIMP ID>``) is fetched for
isomeric/canonical SMILES, InChI, InChIKey and external links (PubChem
CID). Results are checkpoint-cached in ``data/processed/cache_bimp.json``
(keyed by BIMP ID) so re-runs are cheap.

Outputs:
  * data/raw/bimp/<section>.html            (raw table HTML, as fetched)
  * data/raw/bimp/bimp_plant_compound_rows.csv (every listed row, with Section)
  * data/processed/<plant_slug>/bimp_records.json (one record per BIMP ID)

Usage (from phytochemical_database/):
    python3 src/bimp_retrieval.py [--plant-id 179860] [--limit N] [--refresh]
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import OrderedDict
from html.parser import HTMLParser
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import (  # noqa: E402
    JsonCache,
    plant_dir,
    plant_slug,
    request_with_retries,
    save_json,
    setup_logging,
)
import logging  # noqa: E402

logger = logging.getLogger("phytochemical_pipeline")

BIMP_BASE = "https://scfbio.iitd.ac.in/bimp"
RAW_DIR = Path(__file__).resolve().parent.parent / "data" / "raw" / "bimp"
CACHE_PATH = Path(__file__).resolve().parent.parent / "data" / "processed" / "cache_bimp.json"
SECTIONS = ("products", "imppat")
USER_AGENT = "phytochemical-database-pipeline/1.0 (BIMP retrieval)"


class TableParser(HTMLParser):
    """Extract the first table's rows as (cell_text, [hrefs]) per cell."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.in_table = False
        self.done = False
        self.in_row = False
        self.in_cell = False
        self.rows: list = []
        self._row: list = []
        self._cell: list = []
        self._hrefs: list = []

    def handle_starttag(self, tag, attrs):
        if self.done:
            return
        if tag == "table" and not self.in_table:
            self.in_table = True
        elif self.in_table and tag == "tr":
            self.in_row = True
            self._row = []
        elif self.in_row and tag in ("td", "th"):
            self.in_cell = True
            self._cell = []
            self._hrefs = []
        elif self.in_cell and tag == "a":
            href = dict(attrs).get("href")
            if href:
                self._hrefs.append(href)

    def handle_data(self, data):
        if self.in_cell:
            self._cell.append(data)

    def handle_endtag(self, tag):
        if self.done:
            return
        if tag == "table" and self.in_table:
            self.in_table = False
            self.done = True
        elif self.in_table and tag == "tr" and self.in_row:
            self.rows.append(self._row)
            self.in_row = False
        elif self.in_row and tag in ("td", "th") and self.in_cell:
            text = re.sub(r"\s+", " ", "".join(self._cell)).strip()
            self._row.append((text, list(self._hrefs)))
            self.in_cell = False


def fetch_text(url: str, delay: float = 0.15) -> str:
    resp = request_with_retries(
        "GET", url, delay_seconds=delay, max_retries=3, timeout=60,
        headers={"User-Agent": USER_AGENT},
    )
    if resp.status_code != 200:
        raise RuntimeError(f"GET {url} -> HTTP {resp.status_code}")
    return resp.text


def parse_section_table(html: str, section: str) -> list[dict]:
    parser = TableParser()
    parser.feed(html)
    if not parser.rows:
        raise RuntimeError(f"{section}: no table rows parsed")
    header = [c[0] for c in parser.rows[0]]
    expected = ["BIMP ID", "Compound Name", "Data Source", "Reference According to Source DB"]
    if header != expected:
        raise RuntimeError(f"{section}: unexpected table header {header}")
    rows = []
    for cells in parser.rows[1:]:
        if len(cells) != 4:
            continue
        rows.append({
            "section": section,
            "bimp_id": cells[0][0],
            "compound_name": cells[1][0],
            "data_source": cells[2][0],
            "data_source_url": cells[2][1][0] if cells[2][1] else "",
            "reference_text": cells[3][0],
            "reference_url": cells[3][1][0] if cells[3][1] else "",
        })
    return rows


def parse_identifiers(html: str) -> dict:
    """Parse an identifiers-section fragment into structured fields."""
    text = re.sub(r"<script.*?</script>", " ", html, flags=re.S | re.I)
    text = re.sub(r"<style.*?</style>", " ", text, flags=re.S | re.I)
    text = re.sub(r"<[^>]+>", "\n", text)
    lines = [re.sub(r"\s+", " ", ln).strip() for ln in text.splitlines()]
    lines = [ln for ln in lines if ln]
    fields = {}
    labels = {"Isomeric SMILES": "isomeric_smiles", "Canonical SMILES": "canonical_smiles",
              "InChI": "inchi", "InChI Key": "inchikey"}
    for i, ln in enumerate(lines[:-1]):
        if ln in labels:
            fields[labels[ln]] = lines[i + 1]
    m = re.search(r"pubchem\.ncbi\.nlm\.nih\.gov/compound/(\d+)", html)
    fields["pubchem_id"] = m.group(1) if m else ""
    m = re.search(r"comptox\.epa\.gov/dashboard/chemical/details/([\w-]+)", html)
    fields["comptox_id"] = m.group(1) if m else ""
    m = re.search(r"chemspider\.com/Chemical-Structure\.(\d+)", html)
    fields["chemspider_id"] = m.group(1) if m else ""
    m = re.search(r"wikidata\.org/wiki/(Q\d+)", html)
    fields["wikidata_id"] = m.group(1) if m else ""
    for key in ("isomeric_smiles", "canonical_smiles", "inchi", "inchikey"):
        fields.setdefault(key, "")
    fields["inchikey"] = fields["inchikey"].upper().strip()
    return fields


def formula_from_inchi(inchi: str) -> str:
    m = re.match(r"InChI=\d+S?/([^/]+)/", inchi or "")
    return m.group(1) if m else ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--plant", default="Nardostachys jatamansi")
    ap.add_argument("--plant-id", default="179860", help="BIMP TaxID (from the plant page)")
    ap.add_argument("--limit", type=int, default=None, help="only first N BIMP IDs (testing)")
    ap.add_argument("--refresh", action="store_true", help="ignore cache and re-fetch identifiers")
    ap.add_argument("--delay", type=float, default=0.15)
    args = ap.parse_args()

    setup_logging()
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cache = JsonCache(CACHE_PATH)
    if args.refresh:
        cache.data = {}

    # --- plant tables (one row per listed occurrence) ---
    all_rows: list[dict] = []
    for section in SECTIONS:
        url = f"{BIMP_BASE}/sections/{section}.php?plant={args.plant_id}"
        html_text = fetch_text(url, delay=0.0)
        (RAW_DIR / f"{section}.html").write_text(html_text, encoding="utf-8")
        rows = parse_section_table(html_text, section)
        logger.info("BIMP section %s: %d rows", section, len(rows))
        all_rows.extend(rows)

    rows_csv = RAW_DIR / "bimp_plant_compound_rows.csv"
    with rows_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    logger.info("Wrote %s (%d rows)", rows_csv, len(all_rows))

    # --- consolidate to one record per BIMP ID ---
    records: OrderedDict[str, dict] = OrderedDict()
    for r in all_rows:
        rec = records.get(r["bimp_id"])
        if rec is None:
            rec = records[r["bimp_id"]] = {
                "bimp_id": r["bimp_id"],
                "compound_names": [],
                "data_sources": [],
                "dois": [],
                "reference_urls": [],
                "sections": [],
                "listed_rows": 0,
            }
        rec["listed_rows"] += 1
        if r["compound_name"] and r["compound_name"] not in rec["compound_names"]:
            rec["compound_names"].append(r["compound_name"])
        if r["data_source"] and r["data_source"] not in rec["data_sources"]:
            rec["data_sources"].append(r["data_source"])
        if r["section"] not in rec["sections"]:
            rec["sections"].append(r["section"])
        m = re.search(r"(10\.\d{4,9}/[^\s]+)", r["reference_text"])
        if m and m.group(1) not in rec["dois"]:
            rec["dois"].append(m.group(1))
        if r["reference_url"] and r["reference_url"] not in rec["reference_urls"]:
            rec["reference_urls"].append(r["reference_url"])
    if args.limit:
        records = OrderedDict(list(records.items())[: args.limit])
    logger.info("Distinct BIMP IDs: %d", len(records))

    # --- identifiers per BIMP ID (cached) ---
    missing = []
    for i, bimp_id in enumerate(records):
        if bimp_id not in cache:
            try:
                html_text = fetch_text(
                    f"{BIMP_BASE}/sections/identifiers.php?compound={bimp_id}", delay=args.delay)
                entry = parse_identifiers(html_text)
                entry["status"] = "ok" if entry["inchikey"] else "no_inchikey"
            except Exception as exc:  # keep going; checkpoint records failures too
                logger.warning("identifiers fetch failed for %s: %s", bimp_id, exc)
                entry = {"status": f"fetch_failed: {exc}", "isomeric_smiles": "",
                         "canonical_smiles": "", "inchi": "", "inchikey": "",
                         "pubchem_id": "", "comptox_id": "", "chemspider_id": "", "wikidata_id": ""}
            cache.set(bimp_id, entry)
        if i % 50 == 0:
            logger.info("identifiers %d/%d", i, len(records))
        entry = cache.get(bimp_id) or {}
        if not entry.get("inchikey"):
            missing.append((bimp_id, entry.get("status", "?")))

    out_records = []
    for bimp_id, rec in records.items():
        entry = cache.get(bimp_id) or {}
        out_records.append({
            **rec,
            "plant_name": args.plant,
            "formula": formula_from_inchi(entry.get("inchi", "")),
            "inchi": entry.get("inchi", ""),
            "inchikey": entry.get("inchikey", ""),
            "isomeric_smiles": entry.get("isomeric_smiles", ""),
            "canonical_smiles": entry.get("canonical_smiles", ""),
            "pubchem_id": entry.get("pubchem_id", ""),
            "comptox_id": entry.get("comptox_id", ""),
            "chemspider_id": entry.get("chemspider_id", ""),
            "wikidata_id": entry.get("wikidata_id", ""),
            "identifier_status": entry.get("status", "?"),
        })

    out_path = plant_dir(args.plant) / "bimp_records.json"
    save_json(out_path, out_records)
    logger.info("Wrote %s (%d records)", out_path, len(out_records))
    logger.info("Records without InChIKey: %d %s", len(missing), missing[:20])
    print(f"Done: {len(all_rows)} listed rows -> {len(out_records)} distinct BIMP IDs")
    print(f"Without InChIKey: {len(missing)} {missing[:20]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
