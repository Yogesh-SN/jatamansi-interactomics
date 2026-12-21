#!/usr/bin/env python3
"""Merge BIMP-new ADMET predictions into the combined raw-merged table.

Concatenates the original 300-compound merged predictions with the
BIMP-addition predictions (admet_ai_bimp_new_raw_merged_11.csv), filling
the BIMP ID column (absent in the original input) with blanks for the
original rows. The original files are not modified; the combined output
is a new file (admet_ai_raw_merged_311.csv by default). Refuses to
overwrite an existing output unless --force.

Run with the admet/.venv interpreter:
    admet/.venv/bin/python admet/scripts/merge_admet_bimp.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ADMET_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = ADMET_DIR / "output"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--old-merged", type=Path, default=OUT_DIR / "admet_ai_raw_merged_300.csv")
    ap.add_argument("--new-merged", type=Path, default=OUT_DIR / "admet_ai_bimp_new_raw_merged_11.csv")
    ap.add_argument("--output", type=Path, default=OUT_DIR / "admet_ai_raw_merged_311.csv")
    ap.add_argument("--force", action="store_true", help="allow overwriting existing output")
    args = ap.parse_args()

    if args.output.exists() and not args.force:
        print(f"ERROR: output already exists (refusing to overwrite): {args.output}", file=sys.stderr)
        print("Use --force only if overwriting is intended.", file=sys.stderr)
        return 2

    old = pd.read_csv(args.old_merged, dtype=str, keep_default_na=False)
    new = pd.read_csv(args.new_merged, dtype=str, keep_default_na=False)
    print(f"old merged: {len(old)} rows, {len(old.columns)} cols")
    print(f"new merged: {len(new)} rows, {len(new.columns)} cols")
    if "BIMP ID" not in new.columns:
        raise SystemExit(f"{args.new_merged}: no 'BIMP ID' column")

    combined = pd.concat([old.reindex(columns=new.columns, fill_value=""), new],
                         ignore_index=True)
    assert len(combined) == len(old) + len(new), "row accounting failed"
    # old rows unchanged on every column they originally had
    for col in old.columns:
        assert (combined[col].iloc[:len(old)].values == old[col].values).all(), \
            f"old column {col} changed during merge"
    assert (combined["BIMP ID"].iloc[:len(old)] == "").all(), "old rows must have blank BIMP ID"
    assert (combined["BIMP ID"].iloc[len(old):] != "").all(), "new rows must have BIMP ID"
    keys = combined["InChi Key"].astype(str).str.strip().str.upper()
    assert keys.nunique() == len(combined), "duplicate InChIKey in combined table"

    args.output.parent.mkdir(parents=True, exist_ok=True)
    combined.to_csv(args.output, index=False)
    print(f"wrote {args.output} ({len(combined)} rows, {len(combined.columns)} cols)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
