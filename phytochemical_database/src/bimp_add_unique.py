"""Append BIMP-unique compounds to the deduplicated phytochemical CSV.

Reads the consolidated BIMP records produced by bimp_retrieval.py
(``data/processed/<plant_slug>/bimp_records.json``) and appends, as new
rows, only those BIMP compounds not already present in the deduplicated
phytochemical CSV. A BIMP compound counts as a duplicate of an existing
row when ANY of the following match (constitution-level deduplication,
agreed 2026-12-20):
  * InChIKey connectivity block (first block, before the first '-'),
  * full InChIKey,
  * PubChem CID, or
  * normalized compound name (lowercase, non-alphanumeric -> space,
    collapse spaces) for any name listed for that BIMP ID.
The same criteria are applied among the new rows themselves (first wins).
Records lacking an InChIKey or any SMILES are not added (consistent with
the earlier removal of blank-InChIKey rows) and are logged in the audit.

A ``BIMP ID`` column is appended (last column); pre-existing rows get a
blank value. Original rows/columns are verified byte-for-byte (per cell)
against the input before the file is replaced, via a temp file.

Every BIMP ID's disposition is written to
``data/processed/<plant_slug>/bimp_deduplication_audit.csv``.

Usage (from phytochemical_database/):
    python3 src/bimp_add_unique.py
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import OUTPUT_DIR, load_json, logger, plant_dir, setup_logging  # noqa: E402


def robust_name(text: str) -> str:
    text = re.sub(r"[^a-z0-9]+", " ", (text or "").lower())
    return re.sub(r"\s+", " ", text).strip()


def connectivity(inchikey: str) -> str:
    return (inchikey or "").strip().split("-")[0].upper()


def match_reasons(rec: dict, idx: dict) -> tuple[list[str], list[str]]:
    """Return (reasons, matched existing molecule names) for a BIMP record."""
    reasons, matched = [], []
    key = (rec.get("inchikey") or "").upper()
    if key and key in idx["by_key"]:
        reasons.append("exact_inchikey")
        matched += [idx["by_key"][key]]
    conn = connectivity(key)
    if conn and conn in idx["by_conn"]:
        if "exact_inchikey" not in reasons:
            reasons.append("inchikey_connectivity")
        matched += idx["by_conn"][conn]
    cid = (rec.get("pubchem_id") or "").strip()
    if cid and cid in idx["by_cid"]:
        reasons.append("pubchem_cid")
        matched += [idx["by_cid"][cid]]
    for name in rec.get("compound_names") or []:
        rn = robust_name(name)
        if rn and rn in idx["by_rname"]:
            reasons.append("normalized_name")
            matched += idx["by_rname"][rn]
            break
    seen, uniq = set(), []
    for m in matched:
        if m not in seen:
            seen.add(m)
            uniq.append(m)
    return sorted(set(reasons)), uniq


def build_index(rows: list[dict]) -> dict:
    idx = {"by_key": {}, "by_conn": {}, "by_cid": {}, "by_rname": {}}
    for r in rows:
        key = (r.get("InChi Key") or "").upper()
        if key:
            idx["by_key"].setdefault(key, r.get("Molecule Name", ""))
            idx["by_conn"].setdefault(connectivity(key), []).append(r.get("Molecule Name", ""))
        cid = (r.get("PubChem ID") or "").strip()
        if cid:
            idx["by_cid"].setdefault(cid, r.get("Molecule Name", ""))
        rn = robust_name(r.get("Molecule Name", ""))
        if rn:
            idx["by_rname"].setdefault(rn, []).append(r.get("Molecule Name", ""))
    return idx


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--plant", default="Nardostachys jatamansi")
    ap.add_argument("--input", type=Path, default=OUTPUT_DIR /
                    "phytochemical_database_nardostachys_jatamansi_deduplicated.csv")
    ap.add_argument("--records", type=Path, default=None,
                    help="default: data/processed/<plant_slug>/bimp_records.json")
    args = ap.parse_args()

    setup_logging()
    records_path = args.records or (plant_dir(args.plant) / "bimp_records.json")
    bimp_records = load_json(records_path)
    if not bimp_records:
        raise SystemExit(f"{records_path}: no BIMP records (run bimp_retrieval.py first)")

    with args.input.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)
    if "BIMP ID" in fieldnames:
        raise SystemExit(f"{args.input}: 'BIMP ID' column already present -- "
                         "BIMP rows already added; refusing to add twice.")
    needed = ["Plant Name", "Molecule Name", "Formula", "InChi Key", "PubChem ID", "SMILES"]
    missing_cols = [c for c in needed if c not in fieldnames]
    if missing_cols:
        raise SystemExit(f"{args.input}: missing columns {missing_cols} (found {fieldnames})")
    logger.info("Existing rows: %d; BIMP records: %d", len(rows), len(bimp_records))

    idx = build_index(rows)
    new_rows, audit = [], []
    accepted_idx = {"by_key": {}, "by_conn": {}, "by_cid": {}, "by_rname": {}}
    for rec in bimp_records:
        smiles = (rec.get("isomeric_smiles") or rec.get("canonical_smiles") or "").strip()
        base = {
            "BIMP_ID": rec["bimp_id"],
            "Compound_Names_BIMP": " | ".join(rec.get("compound_names") or []),
            "InChIKey": rec.get("inchikey", ""),
            "PubChem_ID": rec.get("pubchem_id", ""),
            "Sections": ";".join(rec.get("sections") or []),
            "Data_Sources": "; ".join(rec.get("data_sources") or []),
        }
        if not rec.get("inchikey") or not smiles:
            audit.append({**base, "Disposition": "excluded_missing_structure",
                          "Match_Reasons": "", "Matched_Existing_Molecule_Names": "",
                          "Notes": "No InChIKey or SMILES in BIMP identifiers section."})
            continue
        reasons, matched = match_reasons(rec, idx)
        if reasons:
            audit.append({**base, "Disposition": "excluded_duplicate_existing",
                          "Match_Reasons": ";".join(reasons),
                          "Matched_Existing_Molecule_Names": " | ".join(matched),
                          "Notes": ""})
            continue
        reasons2, matched2 = match_reasons(rec, accepted_idx)
        if reasons2:
            audit.append({**base, "Disposition": "excluded_duplicate_new",
                          "Match_Reasons": ";".join(reasons2),
                          "Matched_Existing_Molecule_Names": " | ".join(matched2),
                          "Notes": "Duplicates another BIMP record added in this run (first wins)."})
            continue
        new_row = {
            "Plant Name": rec.get("plant_name") or args.plant,
            "Molecule Name": (rec.get("compound_names") or [""])[0],
            "Formula": rec.get("formula", ""),
            "InChi Key": (rec.get("inchikey") or "").upper(),
            "IMPPAT ID": "",   # BIMP rows are not IMPPAT-sourced; left blank (see audit)
            "COCONUT ID": "",  # not a COCONUT record; identified by BIMP ID instead
            "PubChem ID": rec.get("pubchem_id", ""),
            "Application": "",  # BIMP plant tables give no application
            "DOI": "; ".join(rec.get("dois") or []),
            "SMILES": smiles,
        }
        new_rows.append(new_row)
        for k, v in (("by_key", new_row["InChi Key"]),):
            accepted_idx[k].setdefault(v, new_row["Molecule Name"])
        if new_row["InChi Key"]:
            accepted_idx["by_conn"].setdefault(
                connectivity(new_row["InChi Key"]), []).append(new_row["Molecule Name"])
        if new_row["PubChem ID"]:
            accepted_idx["by_cid"].setdefault(new_row["PubChem ID"], new_row["Molecule Name"])
        rn = robust_name(new_row["Molecule Name"])
        if rn:
            accepted_idx["by_rname"].setdefault(rn, []).append(new_row["Molecule Name"])
        audit.append({**base, "Disposition": "added_new", "Match_Reasons": "",
                      "Matched_Existing_Molecule_Names": "", "Notes": ""})

    out_fields = fieldnames + ["BIMP ID"]
    out_rows = []
    for r in rows:
        nr = {c: r.get(c, "") for c in fieldnames}
        nr["BIMP ID"] = ""
        out_rows.append(nr)
    for nr, rec in zip(new_rows, [a for a in audit if a["Disposition"] == "added_new"]):
        row = dict(nr)
        row["BIMP ID"] = rec["BIMP_ID"]
        out_rows.append(row)

    # --- write temp, verify, replace ---
    tmp_path = args.input.with_name(args.input.name + ".tmp.csv")
    with tmp_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=out_fields)
        w.writeheader()
        w.writerows(out_rows)

    with tmp_path.open(newline="", encoding="utf-8") as fh:
        check = list(csv.DictReader(fh))
    assert len(check) == len(rows) + len(new_rows), \
        f"row count: {len(rows)} + {len(new_rows)} != {len(check)}"
    for orig, got in zip(rows, check):
        for c in fieldnames:
            assert (orig.get(c, "") or "") == (got.get(c, "") or ""), \
                f"original column {c} changed for {orig.get('InChi Key')}"
    assert all(r["BIMP ID"] == "" for r in check[:len(rows)]), "old rows must have blank BIMP ID"
    assert all(r["BIMP ID"] for r in check[len(rows):]), "new rows must have BIMP ID"
    keys = [(r["InChi Key"] or "").upper() for r in check]
    assert len(set(keys)) == len(keys), "duplicate InChIKey after merge"
    assert all(keys), "blank InChIKey after merge"
    # Constitution/name uniqueness is required for the NEW rows only: the
    # pre-existing 300 rows legitimately contain stereo/connectivity
    # variants of each other, which this step must not disturb.
    old_conns = {connectivity(k) for k in keys[:len(rows)]}
    old_names = {robust_name(r["Molecule Name"]) for r in check[:len(rows)]}
    new_conns = [connectivity(k) for k in keys[len(rows):]]
    new_names = [robust_name(r["Molecule Name"]) for r in check[len(rows):]]
    assert len(set(new_conns)) == len(new_conns), "duplicate connectivity among new rows"
    assert not (set(new_conns) & old_conns), "new row shares connectivity with existing row"
    assert len(set(new_names)) == len(new_names), "duplicate normalized name among new rows"
    assert not (set(new_names) & old_names), "new row shares normalized name with existing row"
    assert all((r["SMILES"] or "").strip() for r in check[len(rows):]), \
        "new row without SMILES"

    tmp_path.replace(args.input)

    audit_path = plant_dir(args.plant) / "bimp_deduplication_audit.csv"
    with audit_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(audit[0].keys()))
        w.writeheader()
        w.writerows(audit)

    from collections import Counter
    counts = Counter(a["Disposition"] for a in audit)
    logger.info("Wrote %s (%d rows: %d existing + %d new)", args.input, len(out_rows), len(rows), len(new_rows))
    logger.info("Audit %s: %s", audit_path, dict(counts))
    for r in out_rows[len(rows):]:
        logger.info("  NEW %s %s (%s)", r["BIMP ID"], r["Molecule Name"], r["InChi Key"])
    print(f"Done: {len(rows)} existing + {len(new_rows)} new BIMP rows = {len(out_rows)} -> {args.input}")
    print(f"Dispositions: {dict(counts)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
