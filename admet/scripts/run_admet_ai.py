#!/usr/bin/env python3
"""Run ADMET-AI on the deduplicated phytochemical SMILES.

Reads the deduplicated CSV produced by the phytochemical pipeline,
predicts ADMET endpoints with ADMET-AI (admet_ai.ADMETModel), saves the
raw prediction table unmodified, and a merged table (identifiers + raw
predictions + RDKit canonical SMILES).

Environment: use the isolated venv in admet/.venv (Python 3.12):
    admet/.venv/bin/python admet/scripts/run_admet_ai.py
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit import RDLogger

ADMET_DIR = Path(__file__).resolve().parent.parent
ROOT = ADMET_DIR.parent
DEFAULT_INPUT = ROOT / "phytochemical_database" / "data" / "output" / \
    "phytochemical_database_nardostachys_jatamansi_deduplicated.csv"
DEFAULT_RAW = ADMET_DIR / "data" / "admet_ai_raw_predictions.csv"
DEFAULT_MERGED = ADMET_DIR / "output" / "admet_ai_raw_merged_300.csv"


def canonical_smiles(smi: str) -> str:
    mol = Chem.MolFromSmiles(smi or "")
    return Chem.MolToSmiles(mol, canonical=True) if mol is not None else ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--output-raw", type=Path, default=DEFAULT_RAW)
    ap.add_argument("--output-merged", type=Path, default=DEFAULT_MERGED)
    ap.add_argument("--limit", type=int, default=None, help="only first N rows (testing)")
    args = ap.parse_args()

    RDLogger.DisableLog("rdApp.*")

    df_in = pd.read_csv(args.input)
    if "SMILES" not in df_in.columns:
        raise SystemExit(f"{args.input}: no SMILES column (columns: {list(df_in.columns)})")
    if args.limit:
        df_in = df_in.head(args.limit).copy()
    smiles_list = df_in["SMILES"].astype(str).str.strip().tolist()

    invalid = []
    canon = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            invalid.append(smi)
            canon.append("")
        else:
            canon.append(Chem.MolToSmiles(mol, canonical=True))
    if invalid:
        print(f"WARNING: {len(invalid)} invalid SMILES (will be passed to ADMET-AI as-is): {invalid[:5]}")

    from admet_ai import ADMETModel

    model = ADMETModel()
    pred = model.predict(smiles_list)
    if not isinstance(pred, pd.DataFrame):
        raise SystemExit("ADMETModel.predict did not return a DataFrame")
    pred = pred.reset_index(drop=True)
    if len(pred) != len(df_in):
        raise SystemExit(f"prediction rows ({len(pred)}) != input rows ({len(df_in)})")

    args.output_raw.parent.mkdir(parents=True, exist_ok=True)
    pred.to_csv(args.output_raw, index=False)
    print(f"Wrote raw predictions: {args.output_raw} shape={pred.shape}")

    merged = df_in.copy()
    merged["Compound_Name"] = merged["Molecule Name"]
    merged["Original_SMILES"] = smiles_list
    merged["Canonical_SMILES"] = canon
    merged = pd.concat([merged.reset_index(drop=True), pred], axis=1)

    args.output_merged.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.output_merged, index=False)
    print(f"Wrote merged: {args.output_merged} shape={merged.shape}")
    print(f"Columns ({len(merged.columns)}): {list(merged.columns)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
