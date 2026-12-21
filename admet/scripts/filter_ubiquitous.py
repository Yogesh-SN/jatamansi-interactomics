#!/usr/bin/env python3
"""Exclude Dr. Duke "ubiquitous" chemicals from the Tier A ADMET shortlist.

Creates NEW files (refuses to overwrite existing outputs unless --force):
  * filtered Tier A shortlist (same columns/order as the input)
  * excluded-compounds list with the reason each compound was removed

Matching against Dr. Duke's Ubiquitous Chemicals list
(https://phytochem.nal.usda.gov/ubiquitous-chemicals) is done two ways, so
synonym/stereoisomer naming differences do not slip through:
  1. exact match on normalized compound name, and
  2. InChIKey connectivity block (first 14 chars) match, where each Duke
     name is resolved to PubChem CID(s)/InChIKey(s) via PUG REST (name
     variants tried: as listed, hyphens -> spaces, parenthetical removed).

Ether (diethyl ether, PubChem CID 3283) is NOT on Duke's ubiquitous list:
its Duke chemical page (https://phytochem.nal.usda.gov/chemical-ether,
checked 2026-12-19) flags "Ubiquitous: No". It is nevertheless excluded
here as an explicit user-requested additional exclusion (named example of
a generic ubiquitous chemical to remove), and is recorded as such in the
excluded-compounds file -- it is not reported as a Duke-list hit.
Glucose, by contrast, is a Duke ubiquitous hit (its page flags
"Ubiquitous: Yes").

The resolved Duke list is cached in admet/data/ so re-runs are cheap;
use --refresh-duke to re-fetch and re-resolve it.

Run with the system python3 (standard library only):
    python3 admet/scripts/filter_ubiquitous.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ADMET_DIR = Path(__file__).resolve().parent.parent
DEFAULT_INPUT = ADMET_DIR / "output" / "admet_ai_shortlist_tierA.csv"
DEFAULT_DUKE_CACHE = ADMET_DIR / "data" / "dr_duke_ubiquitous_chemicals.csv"
DEFAULT_FILTERED = ADMET_DIR / "output" / "admet_ai_shortlist_tierA_no_ubiquitous.csv"
DEFAULT_EXCLUDED = ADMET_DIR / "output" / "admet_ai_shortlist_tierA_excluded_ubiquitous.csv"
DUKE_LIST_URL = "https://phytochem.nal.usda.gov/ubiquitous-chemicals"
DUKE_BASE = "https://phytochem.nal.usda.gov"
USER_AGENT = "interactomics-admet/filter_ubiquitous (python-urllib)"
REQUEST_DELAY_S = 0.25

# Explicit user-requested exclusions beyond the Duke ubiquitous list:
# PubChem CID -> (label, Duke chemical page, note). Ether's Duke page
# flags Ubiquitous=No, so this is recorded as user-requested, not Duke.
USER_REQUESTED = {
    3283: (
        "ether (diethyl ether)",
        "https://phytochem.nal.usda.gov/chemical-ether",
        "Duke ETHER page flags Ubiquitous=No (checked 2026-12-19); "
        "excluded per explicit user instruction (named example of a "
        "generic ubiquitous chemical), not as a Duke ubiquitous-list hit.",
    ),
}

CACHE_FIELDS = ["Chemical_Name", "Duke_URL", "PubChem_CIDs", "InChIKeys", "Resolution_Status"]


def fetch_url(url: str, retries: int = 3) -> bytes:
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=60) as resp:
                return resp.read()
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"failed to fetch {url}: {last_exc}") from last_exc


def fetch_duke_list(url: str) -> list[tuple[str, str]]:
    """Return sorted [(chemical name, Duke URL), ...] from the list page."""
    html = fetch_url(url).decode("utf-8", errors="ignore")
    pairs = re.findall(r'href="(/chemical-[^"]+)"[^>]*>([^<]+)</a>', html)
    by_slug: dict[str, str] = {}
    for href, name in pairs:
        by_slug[href] = name.strip()
    chemicals = sorted(
        ((name, DUKE_BASE + href) for href, name in by_slug.items()),
        key=lambda x: x[0].lower(),
    )
    if len(chemicals) < 100:
        raise RuntimeError(f"Duke list looks incomplete: only {len(chemicals)} chemicals parsed")
    if not any(name.upper() == "GLUCOSE" for name, _ in chemicals):
        raise RuntimeError("GLUCOSE not found in parsed Duke list; refusing to proceed")
    return chemicals


def pubchem_by_name(name: str) -> list[dict]:
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        + urllib.parse.quote(name, safe="")
        + "/property/InChIKey/JSON"
    )
    data = json.loads(fetch_url(url).decode("utf-8"))
    return data["PropertyTable"]["Properties"]


def name_variants(name: str) -> list[str]:
    variants = [name, name.replace("-", " ")]
    no_paren = re.sub(r"\(.*?\)", "", name).strip()
    variants += [no_paren, no_paren.replace("-", " ")]
    seen: list[str] = []
    for v in variants:
        v = re.sub(r"\s+", " ", v).strip()
        if v and v not in seen:
            seen.append(v)
    return seen


def resolve_duke_chemicals(chemicals: list[tuple[str, str]]) -> list[dict]:
    rows = []
    for name, duke_url in chemicals:
        cids: list[str] = []
        inchikeys: list[str] = []
        status = "unresolved"
        last_err = ""
        for variant in name_variants(name):
            try:
                props = pubchem_by_name(variant)
            except Exception as exc:  # 404 = name not in PubChem under this variant
                last_err = str(exc)
                continue
            if props:
                cids = sorted({str(p["CID"]) for p in props if p.get("CID") is not None})
                inchikeys = sorted({p["InChIKey"] for p in props if p.get("InChIKey")})
                status = "resolved"
                break
            time.sleep(REQUEST_DELAY_S)
        rows.append(
            {
                "Chemical_Name": name,
                "Duke_URL": duke_url,
                "PubChem_CIDs": ";".join(cids),
                "InChIKeys": ";".join(inchikeys),
                "Resolution_Status": status if status == "resolved" else f"unresolved ({last_err[:60]})",
            }
        )
        time.sleep(REQUEST_DELAY_S)
    return rows


def load_or_resolve_duke(cache_path: Path, duke_url: str, refresh: bool) -> list[dict]:
    if cache_path.exists() and not refresh:
        with cache_path.open(newline="", encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        if rows and all(c in rows[0] for c in CACHE_FIELDS):
            print(f"duke cache: reusing {cache_path} ({len(rows)} chemicals)")
            return rows
        print(f"duke cache: {cache_path} unusable, re-resolving")
    chemicals = fetch_duke_list(duke_url)
    print(f"duke list: fetched {len(chemicals)} chemicals from {duke_url}")
    rows = resolve_duke_chemicals(chemicals)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache_path.with_suffix(".csv.tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=CACHE_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(cache_path)
    n_res = sum(r["Resolution_Status"] == "resolved" for r in rows)
    print(f"duke cache: wrote {cache_path} ({len(rows)} chemicals, {n_res} resolved to PubChem)")
    return rows


def normalize_name(text: str) -> str:
    text = (text or "").lower().replace("-", " ").replace("_", " ")
    text = re.sub(r"[^a-z0-9 ]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def connectivity(inchikey: str) -> str:
    return (inchikey or "").split("-")[0].strip()


def md5_of(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--duke-url", default=DUKE_LIST_URL)
    ap.add_argument("--duke-cache", type=Path, default=DEFAULT_DUKE_CACHE)
    ap.add_argument("--refresh-duke", action="store_true", help="re-fetch/re-resolve the Duke list")
    ap.add_argument("--output-filtered", type=Path, default=DEFAULT_FILTERED)
    ap.add_argument("--output-excluded", type=Path, default=DEFAULT_EXCLUDED)
    ap.add_argument("--force", action="store_true", help="allow overwriting existing outputs")
    args = ap.parse_args()

    for out in (args.output_filtered, args.output_excluded):
        if out.exists() and not args.force:
            print(f"ERROR: output already exists (refusing to overwrite): {out}", file=sys.stderr)
            print("Use --force only if overwriting is intended.", file=sys.stderr)
            return 2

    input_md5_before = md5_of(args.input)
    with args.input.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)
    print(f"input: {args.input} ({len(rows)} rows, md5 {input_md5_before})")

    duke_rows = load_or_resolve_duke(args.duke_cache, args.duke_url, args.refresh_duke)

    # normalized name -> Duke entry; connectivity block -> Duke entries
    by_norm_name: dict[str, dict] = {}
    by_connectivity: dict[str, list[dict]] = {}
    for d in duke_rows:
        by_norm_name.setdefault(normalize_name(d["Chemical_Name"]), d)
        for ik in [s for s in d["InChIKeys"].split(";") if s]:
            by_connectivity.setdefault(connectivity(ik), []).append(d)

    excluded: list[dict] = []
    kept: list[dict] = []
    for row in rows:
        reasons: list[str] = []
        duke_name_hits: list[str] = []
        duke_urls: list[str] = []
        match_types: list[str] = []
        notes: list[str] = []

        duke_hit = by_norm_name.get(normalize_name(row.get("Compound_Name", "")))
        if duke_hit:
            match_types.append("exact_normalized_name")
            duke_name_hits.append(duke_hit["Chemical_Name"])
            duke_urls.append(duke_hit["Duke_URL"])

        conn_hits = by_connectivity.get(connectivity(row.get("InChi Key", "")), [])
        if conn_hits:
            match_types.append("inchikey_connectivity")
            for h in conn_hits:
                if h["Chemical_Name"] not in duke_name_hits:
                    duke_name_hits.append(h["Chemical_Name"])
                if h["Duke_URL"] not in duke_urls:
                    duke_urls.append(h["Duke_URL"])

        if duke_name_hits:
            reasons.append("Dr. Duke ubiquitous list")
            notes.append(
                "Duke chemical page(s) flag Ubiquitous=Yes "
                "(ubiquitous-list membership; checked 2026-12-19)."
            )

        cid_text = (row.get("PubChem ID") or "").strip()
        try:
            cid = int(float(cid_text)) if cid_text else None
        except ValueError:
            cid = None
        if cid in USER_REQUESTED:
            label, duke_page, note = USER_REQUESTED[cid]
            reasons.append("user-requested additional exclusion")
            match_types.append("user_requested_pubchem_cid")
            if label not in duke_name_hits:
                duke_name_hits.append(label)
            if duke_page not in duke_urls:
                duke_urls.append(duke_page)
            notes.append(note)

        if reasons:
            excluded.append(
                {
                    "Compound_Name": row.get("Compound_Name", ""),
                    "PubChem ID": row.get("PubChem ID", ""),
                    "InChi Key": row.get("InChi Key", ""),
                    "Canonical_SMILES": row.get("Canonical_SMILES", ""),
                    "Exclusion_Basis": "; ".join(sorted(set(reasons))),
                    "Duke_Chemical_Name": "; ".join(duke_name_hits),
                    "Duke_URL": "; ".join(duke_urls),
                    "Match_Types": "; ".join(sorted(set(match_types))),
                    "Notes": " ".join(notes),
                }
            )
        else:
            kept.append(row)

    excluded_fields = [
        "Compound_Name", "PubChem ID", "InChi Key", "Canonical_SMILES",
        "Exclusion_Basis", "Duke_Chemical_Name", "Duke_URL", "Match_Types", "Notes",
    ]
    for path, data, fields in (
        (args.output_filtered, kept, fieldnames),
        (args.output_excluded, excluded, excluded_fields),
    ):
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(data)
        print(f"wrote {path} ({len(data)} rows)")

    # verification: partition is exact, input untouched, kept is a true subset
    kept_names = [r["Compound_Name"] for r in kept]
    excluded_names = [r["Compound_Name"] for r in excluded]
    assert len(kept) + len(excluded) == len(rows), "row accounting failed"
    assert len(set(kept_names) & set(excluded_names)) == 0, "kept/excluded overlap"
    assert md5_of(args.input) == input_md5_before, "input file changed!"
    print(f"tierA {len(rows)} -> kept {len(kept)}, excluded {len(excluded)}: {excluded_names}")
    print(f"input md5 unchanged ({input_md5_before})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
