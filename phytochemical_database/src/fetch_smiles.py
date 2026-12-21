"""Append a SMILES column to a phytochemical CSV, resolved by InChIKey.

Primary source: PubChem PUG REST, batched by InChIKey
(POST /compound/inchikey/property/ConnectivitySMILES,IsomericSMILES,InChIKey/JSON).
A record is accepted only when the returned InChIKey exactly matches the
queried key; if one key maps to several CIDs, the CID already present in
the CSV (PubChem ID column) is preferred, otherwise the row is left blank
and reported ambiguous. The isomeric SMILES (PubChem's "SMILES" field) is
preferred, falling back to ConnectivitySMILES.

Fallbacks (only for PubChem misses):
  1. PubChem by the CID already in the CSV, accepting only an exact
     returned-InChIKey match.
  2. ChEMBL search, accepting only a record whose standard_inchi_key
     exactly matches (fuzzy search hits are otherwise rejected).

Results are cached in a JSON checkpoint (keyed by InChIKey) so re-runs are
cheap/resumable. Output is written to a temp file, verified against the
input (same rows/columns except SMILES), and only then moved into place.

Usage (from phytochemical_database/):
    python3 src/fetch_smiles.py [--input path/to/deduplicated.csv]
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import (  # noqa: E402
    OUTPUT_DIR,
    PROCESSED_DIR,
    JsonCache,
    load_settings,
    logger,
    request_with_retries,
    setup_logging,
)

DEFAULT_INPUT = OUTPUT_DIR / "phytochemical_database_nardostachys_jatamansi_deduplicated.csv"
DEFAULT_CACHE = PROCESSED_DIR / "cache_smiles.json"
PUBCHEM_BASE_FALLBACK = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CHEMBL_SEARCH_URL = "https://www.ebi.ac.uk/chembl/api/data/molecule/search.json"


def _pick_smiles(props: dict) -> tuple[str, str]:
    """Return (smiles, kind); isomeric preferred over connectivity."""
    for field, kind in (("SMILES", "isomeric"), ("IsomericSMILES", "isomeric"),
                        ("ConnectivitySMILES", "connectivity"), ("CanonicalSMILES", "connectivity")):
        val = (props.get(field) or "").strip()
        if val:
            return val, kind
    return "", ""


def _pubchem_batch(base: str, inchikeys: list, cfg: dict) -> dict:
    """POST a chunk of InChIKeys; return {returned_inchikey_upper: [props, ...]}."""
    url = f"{base.rstrip('/')}/compound/inchikey/property/ConnectivitySMILES,IsomericSMILES,InChIKey/JSON"
    resp = request_with_retries(
        "POST", url,
        delay_seconds=float(cfg.get("delay_seconds", 0.25)),
        max_retries=int(cfg.get("max_retries", 3)),
        timeout=60,
        headers={"User-Agent": cfg.get("user_agent", "phytochemical-database-pipeline/1.0"),
                 "Accept": "application/json"},
        data={"inchikey": ",".join(inchikeys)},
    )
    if resp.status_code != 200:
        raise RuntimeError(f"PubChem batch failed: HTTP {resp.status_code}: {resp.text[:200]}")
    props = (resp.json().get("PropertyTable") or {}).get("Properties") or []
    by_key: dict[str, list] = {}
    for p in props:
        k = (p.get("InChIKey") or "").strip().upper()
        if k:
            by_key.setdefault(k, []).append(p)
    return by_key


def _pubchem_by_cid(base: str, cid: str, cfg: dict) -> dict:
    url = f"{base.rstrip('/')}/compound/cid/{cid}/property/ConnectivitySMILES,IsomericSMILES,InChIKey/JSON"
    resp = request_with_retries(
        "GET", url,
        delay_seconds=float(cfg.get("delay_seconds", 0.25)),
        max_retries=int(cfg.get("max_retries", 3)),
        timeout=60,
        headers={"User-Agent": cfg.get("user_agent", "phytochemical-database-pipeline/1.0"),
                 "Accept": "application/json"},
    )
    if resp.status_code != 200:
        return {}
    props = (resp.json().get("PropertyTable") or {}).get("Properties") or []
    return props[0] if props else {}


def _chembl_exact(inchikey: str, cfg: dict) -> tuple[str, str]:
    """Best-effort ChEMBL lookup; returns (smiles, chembl_id) or ("", "").

    ChEMBL's text search is fuzzy, so only a record whose
    molecule_structures.standard_inchi_key exactly equals the query is
    accepted. Any error / no exact record -> miss.
    """
    try:
        resp = request_with_retries(
            "GET", CHEMBL_SEARCH_URL,
            delay_seconds=float(cfg.get("delay_seconds", 0.25)),
            max_retries=1,
            timeout=30,
            headers={"User-Agent": cfg.get("user_agent", "phytochemical-database-pipeline/1.0"),
                     "Accept": "application/json"},
            params={"q": inchikey, "limit": 100},
        )
        if resp.status_code != 200:
            return "", ""
        for mol in resp.json().get("molecules") or []:
            struct = mol.get("molecule_structures") or {}
            if (struct.get("standard_inchi_key") or "").strip().upper() == inchikey.upper():
                smiles = (struct.get("canonical_smiles") or "").strip()
                if smiles:
                    return smiles, mol.get("molecule_chembl_id") or ""
    except Exception as exc:  # fallback must never abort the run
        logger.warning("ChEMBL fallback failed for %s (%s)", inchikey, exc)
    return "", ""


def fetch_smiles(rows: list, cache: JsonCache, cfg: dict, base: str, chunk_size: int) -> dict:
    """Resolve SMILES for every row; returns {inchikey_upper: cache_entry}."""
    # expected CID per key (from the CSV), for disambiguation/fallback
    expected_cid: dict[str, str] = {}
    for r in rows:
        k = (r.get("InChi Key") or "").strip().upper()
        cid = (r.get("PubChem ID") or "").strip()
        if k and cid and k not in expected_cid:
            expected_cid[k] = cid

    keys = []
    seen = set()
    for r in rows:
        k = (r.get("InChi Key") or "").strip().upper()
        if k and k not in seen:
            seen.add(k)
            keys.append(k)

    missing = [k for k in keys if k not in cache]
    for i in range(0, len(missing), chunk_size):
        chunk = missing[i:i + chunk_size]
        try:
            by_key = _pubchem_batch(base, chunk, cfg)
        except Exception as exc:
            logger.warning("PubChem batch chunk %d-%d failed (%s); keys left unresolved this run",
                           i, i + len(chunk), exc)
            continue
        for k in chunk:
            cands = by_key.get(k) or []
            if not cands:
                cache.set(k, {"status": "not_found", "smiles": "", "source": "pubchem_inchikey",
                              "note": "InChIKey not returned by PubChem batch lookup."})
                continue
            chosen, note = None, ""
            if len(cands) == 1:
                chosen = cands[0]
            else:
                want = expected_cid.get(k, "")
                exact = [c for c in cands if str(c.get("CID") or "") == want]
                if len(exact) == 1:
                    chosen = exact[0]
                    note = f"InChIKey maps to {len(cands)} CIDs; preferred the CSV PubChem ID {want}."
                else:
                    cache.set(k, {"status": "ambiguous", "smiles": "", "source": "pubchem_inchikey",
                                  "candidates": [str(c.get("CID") or "") for c in cands],
                                  "note": f"InChIKey maps to multiple CIDs and none matches the CSV PubChem ID ({want or 'none'})."})
                    continue
            smiles, kind = _pick_smiles(chosen)
            cache.set(k, {"status": "matched" if smiles else "not_found", "smiles": smiles,
                          "kind": kind, "source": "pubchem_inchikey",
                          "cid": str(chosen.get("CID") or ""), "note": note})
        logger.info("PubChem batch %d-%d done (%d cached)", i, i + len(chunk), len(cache.data))

    # ---- fallbacks for anything not matched ----
    for k in keys:
        entry = cache.get(k) or {}
        if entry.get("status") == "matched" and entry.get("smiles"):
            continue
        # 1) PubChem by existing CID (validate returned InChIKey exactly)
        cid = expected_cid.get(k, "")
        if cid:
            try:
                props = _pubchem_by_cid(base, cid, cfg)
            except Exception as exc:
                logger.warning("PubChem CID fallback failed for %s/CID %s (%s)", k, cid, exc)
                props = {}
            if props and (props.get("InChIKey") or "").strip().upper() == k:
                smiles, kind = _pick_smiles(props)
                if smiles:
                    cache.set(k, {"status": "matched", "smiles": smiles, "kind": kind,
                                  "source": "pubchem_cid", "cid": cid,
                                  "note": "Resolved by existing PubChem CID; returned InChIKey verified."})
                    continue
        # 2) ChEMBL best-effort, exact key match only
        smiles, chembl_id = _chembl_exact(k, cfg)
        if smiles:
            cache.set(k, {"status": "matched", "smiles": smiles, "kind": "chembl_canonical",
                          "source": "chembl", "chembl_id": chembl_id,
                          "note": "Resolved via ChEMBL exact standard_inchi_key match."})
        elif k not in cache:
            cache.set(k, {"status": "not_found", "smiles": "", "source": "none",
                          "note": "No PubChem or ChEMBL exact match."})
    return {k: cache.get(k) for k in keys}


def main() -> int:
    ap = argparse.ArgumentParser(description="Append a SMILES column (by InChIKey) to a phytochemical CSV.")
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="input CSV (modified in place by default)")
    ap.add_argument("--output", type=Path, default=None, help="output CSV (default: replace --input after verification)")
    ap.add_argument("--cache", type=Path, default=DEFAULT_CACHE, help="JSON checkpoint cache")
    ap.add_argument("--chunk-size", type=int, default=100, help="InChIKeys per PubChem batch request")
    ap.add_argument("--limit", type=int, default=None, help="only process the first N rows (testing)")
    args = ap.parse_args()

    setup_logging()
    settings = load_settings()
    pubchem_cfg = settings.get("pubchem") or {}
    base = pubchem_cfg.get("base_url") or PUBCHEM_BASE_FALLBACK

    with args.input.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)
    if "InChi Key" not in fieldnames:
        raise SystemExit(f"{args.input}: no 'InChi Key' column (found {fieldnames})")
    if args.limit:
        rows = rows[:args.limit]
    out_fields = [c for c in fieldnames if c != "SMILES"] + ["SMILES"]

    cache = JsonCache(args.cache)
    results = fetch_smiles(rows, cache, pubchem_cfg, base, max(1, args.chunk_size))

    out_rows = []
    for r in rows:
        k = (r.get("InChi Key") or "").strip().upper()
        entry = results.get(k) or {}
        nr = {c: r.get(c, "") for c in fieldnames if c != "SMILES"}
        nr["SMILES"] = entry.get("smiles", "") if entry.get("status") == "matched" else ""
        out_rows.append(nr)

    # write temp, verify, then replace
    out_path = args.output or args.input
    tmp_path = out_path.with_name(out_path.name + ".tmp.csv")
    with tmp_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=out_fields)
        w.writeheader()
        w.writerows(out_rows)

    # verification: re-read temp and compare to input on all original columns
    with tmp_path.open(newline="", encoding="utf-8") as f:
        check = list(csv.DictReader(f))
    assert len(check) == len(rows), f"row count changed: {len(rows)} -> {len(check)}"
    for orig, new in zip(rows, check):
        for c in fieldnames:
            if c == "SMILES":
                continue
            assert (orig.get(c, "") or "") == (new.get(c, "") or ""), f"column {c} changed for {orig.get('InChi Key')}"
    keys_ok = all(
        (r.get("InChi Key") or "").strip()
        for r, o in zip(check, out_rows)
        if o["SMILES"]
    )
    assert keys_ok, "a SMILES was assigned to a row without an InChIKey"

    tmp_path.replace(out_path)

    from collections import Counter
    src_counts = Counter()
    kind_counts = Counter()
    missing = []
    for r in rows:
        k = (r.get("InChi Key") or "").strip().upper()
        e = results.get(k) or {}
        if e.get("status") == "matched" and e.get("smiles"):
            src_counts[e.get("source", "?")] += 1
            kind_counts[e.get("kind", "?")] += 1
        else:
            missing.append((r.get("Molecule Name", ""), k, e.get("status", "unresolved")))
    logger.info("Wrote %s (%d rows)", out_path, len(out_rows))
    logger.info("SMILES by source: %s", dict(src_counts))
    logger.info("SMILES by kind: %s", dict(kind_counts))
    logger.info("Missing SMILES: %d", len(missing))
    for name, k, st in missing:
        logger.info("  MISSING [%s] %s (%s)", st, name, k)
    print(f"Done: {len(out_rows)} rows -> {out_path}")
    print(f"Filled by source: {dict(src_counts)} | by kind: {dict(kind_counts)} | missing: {len(missing)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
