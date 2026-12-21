#!/usr/bin/env python3
"""Tier/rank ADMET-AI predictions and write curated outputs + summary.

Filtering model (see analysis_summary.md for the full rationale):
  * Hard veto (from Tier A/B): probability >= veto_threshold (default 0.5)
    for AMES, hERG, DILI (hepatotoxicity), ClinTox or Carcinogens_Lagunin.
  * Composite score: mean direction-corrected DrugBank percentile over
    absorption/distribution/metabolism endpoints (see SCORED below).
    For lower-is-better endpoints the favorable percentile is 100 - p.
  * Tier A: no veto and composite >= 50.
    Tier B: no veto and composite >= 25.
    Tier C: vetoed, or composite < 25.
  * Skin sensitisation, CYP inhibition counts, nuclear-receptor /
    stress-response flags and structural alerts are reported as cautions,
    not vetoes (context/route dependent).

Run after run_admet_ai.py, with the admet/.venv interpreter.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors

ADMET_DIR = Path(__file__).resolve().parent.parent
DEFAULT_MERGED = ADMET_DIR / "output" / "admet_ai_raw_merged_300.csv"
OUT_DIR = ADMET_DIR / "output"

# --- curated column groups (ADMET-AI column names) -------------------------
PHYSCHEM_ADMET = ["molecular_weight", "logP", "hydrogen_bond_acceptors",
                  "hydrogen_bond_donors", "Lipinski", "QED", "stereo_centers", "tpsa"]
ALERTS = ["PAINS_alert", "BRENK_alert", "NIH_alert"]
ABSORPTION = ["HIA_Hou", "Caco2_Wang", "PAMPA_NCATS", "Pgp_Broccatelli",
              "Bioavailability_Ma", "Solubility_AqSolDB"]
DISTRIBUTION = ["BBB_Martins", "PPBR_AZ", "VDss_Lombardo"]
CYP_INHIB = ["CYP1A2_Veith", "CYP2C9_Veith", "CYP2C19_Veith", "CYP2D6_Veith", "CYP3A4_Veith"]
CYP_SUBSTRATE = ["CYP2C9_Substrate_CarbonMangels", "CYP2D6_Substrate_CarbonMangels",
                 "CYP3A4_Substrate_CarbonMangels"]  # CYP1A2/2C19 substrate: not in ADMET-AI
EXCRETION = ["Clearance_Hepatocyte_AZ", "Clearance_Microsome_AZ", "Half_Life_Obach"]
TOXICITY = ["hERG", "AMES", "DILI", "ClinTox", "Carcinogens_Lagunin", "LD50_Zhu", "Skin_Reaction"]
NR = ["NR-AR", "NR-AR-LBD", "NR-AhR", "NR-Aromatase", "NR-ER", "NR-ER-LBD", "NR-PPAR-gamma"]
SR = ["SR-ARE", "SR-ATAD5", "SR-HSE", "SR-MMP", "SR-p53"]
VETO_ENDPOINTS = ["AMES", "hERG", "DILI", "ClinTox", "Carcinogens_Lagunin"]

# direction: +1 higher percentile = more favorable; -1 inverted (100 - p)
SCORED = {
    "HIA_Hou": +1, "Bioavailability_Ma": +1, "Solubility_AqSolDB": +1,
    "Caco2_Wang": +1, "PAMPA_NCATS": +1,
    "Pgp_Broccatelli": -1, "PPBR_AZ": -1,
    "CYP1A2_Veith": -1, "CYP2C9_Veith": -1, "CYP2C19_Veith": -1,
    "CYP2D6_Veith": -1, "CYP3A4_Veith": -1,
}

PCT = "_drugbank_approved_percentile"


def rdkit_descriptors(smi: str) -> dict:
    mol = Chem.MolFromSmiles(smi or "")
    if mol is None:
        return {k: "" for k in ("RDKit_RotatableBonds", "RDKit_AromaticRings", "RDKit_FractionCSP3")}
    return {
        "RDKit_RotatableBonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
        "RDKit_AromaticRings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "RDKit_FractionCSP3": round(Lipinski.FractionCSP3(mol), 4),
    }


def favorable_percentile(df: pd.DataFrame, endpoint: str, direction: int) -> pd.Series:
    p = pd.to_numeric(df[f"{endpoint}{PCT}"], errors="coerce")
    return p if direction > 0 else 100.0 - p


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", type=Path, default=DEFAULT_MERGED)
    ap.add_argument("--veto-threshold", type=float, default=0.5)
    ap.add_argument("--summary-name", default="analysis_summary.md",
                    help="summary filename under output/ (use a new name for combined runs "
                         "so the original 300-compound summary is preserved)")
    args = ap.parse_args()
    RDLogger.DisableLog("rdApp.*")

    df = pd.read_csv(args.input)
    n = len(df)
    print(f"input merged rows: {n}")

    # --- RDKit descriptors not provided by ADMET-AI physchem block ---
    rd = pd.DataFrame([rdkit_descriptors(s) for s in df["Original_SMILES"]])
    df = pd.concat([df.reset_index(drop=True), rd], axis=1)
    if "Plant_Name" not in df.columns and "Plant Name" in df.columns:
        df["Plant_Name"] = df["Plant Name"]

    # --- composite favorable percentile ---
    fav = pd.concat(
        [favorable_percentile(df, ep, d).rename(ep) for ep, d in SCORED.items()], axis=1)
    composite = fav.mean(axis=1, skipna=True)
    df["Composite_Favorable_Percentile"] = composite.round(2)

    # --- vetoes / tiers / cautions ---
    veto_reasons, cautions = [], []
    for _, row in df.iterrows():
        reasons = [f"{ep}>={args.veto_threshold:g} ({row[ep]:.3f})"
                   for ep in VETO_ENDPOINTS if pd.notna(row.get(ep)) and row[ep] >= args.veto_threshold]
        veto_reasons.append("; ".join(reasons))
        flags = []
        if pd.notna(row.get("Skin_Reaction")) and row["Skin_Reaction"] >= 0.5:
            flags.append(f"Skin_Reaction>=0.5 ({row['Skin_Reaction']:.3f})")
        cyp_high = sum(1 for ep in CYP_INHIB if pd.notna(row.get(ep)) and row[ep] >= 0.5)
        if cyp_high:
            flags.append(f"CYP_inhib>=0.5 x{cyp_high}")
        nr_sr_high = sum(1 for ep in NR + SR if pd.notna(row.get(ep)) and row[ep] >= 0.5)
        if nr_sr_high:
            flags.append(f"NR/SR>=0.5 x{nr_sr_high}")
        alerts = sum(int(row[a]) for a in ALERTS if pd.notna(row.get(a)))
        if alerts:
            flags.append(f"structural_alerts={alerts}")
        cautions.append("; ".join(flags))
    df["Veto_Reasons"] = veto_reasons
    df["Caution_Flags"] = cautions

    def tier(comp, veto):
        if veto:
            return "C"
        if pd.isna(comp):
            return "C"
        if comp >= 50:
            return "A"
        if comp >= 25:
            return "B"
        return "C"

    df["Tier"] = [tier(c, bool(v)) for c, v in zip(df["Composite_Favorable_Percentile"], veto_reasons)]
    df["Rank_by_Composite"] = df["Composite_Favorable_Percentile"].rank(ascending=False, method="min").astype("Int64")

    # --- curated column order ---
    pct_cols = [c for c in df.columns if c.endswith(PCT)]
    id_cols = ["Compound_Name", "Plant_Name", "PubChem ID", "Original_SMILES", "Canonical_SMILES",
               "InChi Key", "Formula", "IMPPAT ID", "COCONUT ID", "Application", "DOI"]
    if "BIMP ID" in df.columns:  # BIMP-addition rows carry a BIMP ID; originals are blank
        id_cols.append("BIMP ID")
    groups = {
        "Physicochemical (ADMET-AI)": PHYSCHEM_ADMET,
        "Structural alerts": ALERTS,
        "Physicochemical (RDKit, computed)": ["RDKit_RotatableBonds", "RDKit_AromaticRings", "RDKit_FractionCSP3"],
        "Absorption": ABSORPTION + ["Lipophilicity_AstraZeneca"],  # logD: absorption-relevant extra
        "Distribution": DISTRIBUTION,
        "Metabolism CYP inhibition": CYP_INHIB,
        "Metabolism CYP substrate": CYP_SUBSTRATE,
        "Excretion": EXCRETION,
        "Toxicity": TOXICITY,
        "Nuclear receptor (additional toxicity)": NR,
        "Stress response (additional toxicity)": SR,
    }
    missing_id = [c for c in id_cols if c not in df.columns]
    assert not missing_id, f"missing identification columns: {missing_id}"
    curated_cols = id_cols + [c for cols in groups.values() for c in cols if c in df.columns]
    for c in curated_cols + pct_cols + ["Composite_Favorable_Percentile", "Tier", "Rank_by_Composite",
                                        "Veto_Reasons", "Caution_Flags"]:
        if c not in df.columns and c not in curated_cols + pct_cols:
            curated_cols.append(c) if c in ("Composite_Favorable_Percentile", "Tier", "Rank_by_Composite", "Veto_Reasons", "Caution_Flags") else None
    score_cols = ["Composite_Favorable_Percentile", "Tier", "Rank_by_Composite", "Veto_Reasons", "Caution_Flags"]
    ordered = curated_cols + pct_cols + score_cols
    ordered = [c for c in dict.fromkeys(ordered) if c in df.columns]
    curated = df[ordered].sort_values(["Tier", "Composite_Favorable_Percentile"],
                                      ascending=[True, False]).reset_index(drop=True)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # Legacy 300-compound filenames are preserved exactly; other inputs get
    # count-suffixed names so combined runs never overwrite the _300 files.
    curated_path = OUT_DIR / f"admet_ai_curated_ranked_{n}.csv"
    curated.to_csv(curated_path, index=False)
    shortlist = curated[curated["Tier"] == "A"]
    shortlist_name = "admet_ai_shortlist_tierA.csv" if n == 300 else f"admet_ai_shortlist_tierA_{n}.csv"
    shortlist_path = OUT_DIR / shortlist_name
    shortlist.to_csv(shortlist_path, index=False)
    print(f"wrote {curated_path} ({len(curated)} rows)")
    print(f"wrote {shortlist_path} ({len(shortlist)} Tier A rows)")
    print("tier counts:", df["Tier"].value_counts().sort_index().to_dict())

    summary_path = OUT_DIR / args.summary_name
    write_summary(df, curated, args.veto_threshold, summary_path,
                  merged_name=args.input.name, shortlist_name=shortlist_name)
    print(f"wrote {summary_path}")
    return 0


def _fmt(x) -> str:
    return "" if pd.isna(x) else f"{x:.3f}" if isinstance(x, float) else str(x)


def write_summary(df: pd.DataFrame, curated: pd.DataFrame, veto_thr: float, path: Path,
                  merged_name: str = "admet_ai_raw_merged_300.csv",
                  shortlist_name: str = "admet_ai_shortlist_tierA.csv") -> None:
    n = len(df)
    tier_counts = df["Tier"].value_counts().sort_index()
    L = []
    L.append(f"# ADMET-AI analysis summary — *Nardostachys jatamansi* bioactives ({n} SMILES)\n")
    if "BIMP ID" in df.columns:
        bimp_ids = df["BIMP ID"]
        n_bimp = int((bimp_ids.notna() & (bimp_ids.astype(str).str.strip() != "")).sum())
        L.append(f"- Of these, {n_bimp} are BIMP additions (BIMP ID column filled); "
                 "the remainder are the original 300-compound set. BIMP-only raw "
                 "predictions: `admet_ai_bimp_new_raw_predictions.csv` / "
                 "`admet_ai_bimp_new_raw_merged_11.csv`.\n")
    L.append("## Scope and inputs\n")
    L.append(f"- Input: {n} deduplicated compounds with isomeric SMILES from "
             f"`phytochemical_database/data/output/phytochemical_database_nardostachys_jatamansi_deduplicated.csv`, "
             "predicted with ADMET-AI 2.0.1 (`admet_ai.ADMETModel`, CPU).\n")
    L.append(f"- Full unmodified predictions: `{merged_name}` (identifiers + all 52 raw endpoints + 52 DrugBank percentiles). "
             "This summary and the shortlist are derived from it; re-running the analysis with different thresholds does not require re-prediction.\n")
    L.append("- **How to read the numbers:** most ADMET-AI outputs are model probabilities/scores (0–1), not measurements. "
             "DrugBank percentiles re-express each score against the distribution in approved DrugBank drugs (0–100): "
             "a percentile of 80 means the compound's score is higher than 80% of DrugBank entries for that endpoint. "
             "Whether \"higher\" is good depends on the endpoint (table below) — that is why the composite uses direction-corrected (\"favorable\") percentiles.\n")

    L.append("## Endpoint mapping and availability\n")
    L.append("| Requested | ADMET-AI source | Status |")
    L.append("|---|---|---|")
    L.append("| Identification: Compound Name, Plant Name, PubChem ID, Original SMILES, Canonical SMILES | CSV identifiers; Canonical SMILES computed with RDKit | Available |")
    L.append("| Physicochemical: all 8 RDKit descriptors | ADMET-AI physchem: molecular_weight, logP, HBA, HBD, Lipinski, QED, stereo_centers, TPSA; plus computed RDKit_RotatableBonds / RDKit_AromaticRings / RDKit_FractionCSP3 | Available (ADMET-AI does not emit rotatable bonds/aromatic rings/FractionCSP3, so those three were computed with RDKit) |")
    L.append("| Absorption: HIA, Caco-2, PAMPA, P-gp substrate, P-gp inhibitor, F20, F30, Solubility | HIA_Hou, Caco2_Wang, PAMPA_NCATS, Pgp_Broccatelli, Bioavailability_Ma, Solubility_AqSolDB | Partial: `Pgp_Broccatelli` is P-gp **inhibition** only (no substrate model); `Bioavailability_Ma` is a single oral-bioavailability score (no separate F20/F30) |")
    L.append("| Distribution: BBB, PPB, VDss | BBB_Martins, PPBR_AZ, VDss_Lombardo | Available |")
    L.append("| Metabolism: CYP1A2/2C9/2C19/2D6/3A4 inhibition + substrate | Veith inhibition (all 5); CarbonMangels substrate (2C9, 2D6, 3A4) | Partial: no CYP1A2 or CYP2C19 substrate models in ADMET-AI |")
    L.append("| Excretion: Human Clearance, Human Half-life | Clearance_Hepatocyte_AZ, Clearance_Microsome_AZ (extra), Half_Life_Obach | Available as in-vitro clearance proxies (µL/min/10^6 cells and µL/min/mg), not directly human CL (mL/min/kg) |")
    L.append("| Toxicity: hERG, AMES, Hepatotoxicity, ClinTox, Carcinogenicity, LD50, Skin Sensitisation | hERG, AMES, DILI, ClinTox, Carcinogens_Lagunin, LD50_Zhu, Skin_Reaction | Available (`DILI` = hepatotoxicity; `LD50_Zhu` is log(1/(mol/kg)), so **higher = more toxic**) |")
    L.append("| Additional toxicity: nuclear receptor + stress response | NR-AR/-AR-LBD/-AhR/-Aromatase/-ER/-ER-LBD/-PPAR-gamma; SR-ARE/-ATAD5/-HSE/-MMP/-p53 | Available |")
    L.append("| DrugBank percentile for every endpoint | `<endpoint>_drugbank_approved_percentile` (52 columns) | Available |")
    L.append("")

    L.append("## Endpoint directions used for scoring\n")
    L.append("| Endpoint | Units (ADMET-AI) | Higher raw score means | In composite? |")
    L.append("|---|---|---|---|")
    rows = [
        ("HIA_Hou", "-", "better absorption", "yes (+)"),
        ("Bioavailability_Ma", "-", "better oral bioavailability", "yes (+)"),
        ("Solubility_AqSolDB", "log(mol/L)", "more soluble", "yes (+)"),
        ("Caco2_Wang", "log(10^-6 cm/s)", "more permeable", "yes (+)"),
        ("PAMPA_NCATS", "-", "more permeable", "yes (+)"),
        ("Pgp_Broccatelli", "-", "stronger P-gp inhibition (efflux/interaction risk)", "yes (−, inverted)"),
        ("PPBR_AZ", "% bound", "less free drug", "yes (−, inverted)"),
        ("CYP* Veith (×5)", "probability", "stronger CYP inhibition (interaction risk)", "yes (−, inverted)"),
        ("BBB_Martins", "probability", "more brain penetration", "no — indication-dependent (neutral)"),
        ("VDss_Lombardo", "L/kg", "wider distribution", "no — neutral"),
        ("Clearance_* / Half_Life_Obach", "µL/min/…; hr", "faster clearance / longer half-life", "no — descriptive"),
        ("CYP substrate (×3)", "probability", "more likely cleared by that CYP", "no — descriptive"),
        ("AMES/hERG/DILI/ClinTox/Carcinogens", "probability", "more toxic", "veto, see below"),
        ("LD50_Zhu", "log(1/(mol/kg))", "**more** toxic (lower lethal dose)", "no — descriptive (inverse scale)"),
        ("Skin_Reaction, NR-*, SR-*", "probability", "more reactive / active", "no — cautions"),
    ]
    for r in rows:
        L.append(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} |")
    L.append("")

    L.append("## Filtering funnel\n")
    L.append(f"- Starting compounds: **{n}**\n")
    for ep in VETO_ENDPOINTS:
        cnt = int((pd.to_numeric(df[ep], errors='coerce') >= veto_thr).sum())
        L.append(f"- Flagged `{ep}` ≥ {veto_thr:g}: {cnt}\n")
    vetoed = int(df["Veto_Reasons"].astype(str).str.strip().ne("").sum())
    L.append(f"- Vetoed from Tier A/B (any of the above): **{vetoed}**\n")
    for t in ("A", "B", "C"):
        L.append(f"- Tier {t}: **{int(tier_counts.get(t, 0))}**\n")
    L.append(f"- Tier A shortlist file: `{shortlist_name}` ({int(tier_counts.get('A', 0))} compounds)\n")
    L.append("\nSensitivity of the veto count to the probability threshold:\n")
    L.append("| Veto threshold | Compounds vetoed |")
    L.append("|---|---|")
    for thr in (0.3, 0.5, 0.7):
        cnt = int(((df[VETO_ENDPOINTS] >= thr).any(axis=1)).sum())
        L.append(f"| ≥ {thr} | {cnt} |")
    L.append("")

    L.append("## Distribution summaries (key endpoints)\n")
    L.append("| Endpoint | Raw median | Raw IQR | Raw min–max | Median DrugBank percentile |")
    L.append("|---|---|---|---|---|")
    key_eps = ["HIA_Hou", "Bioavailability_Ma", "Solubility_AqSolDB", "Caco2_Wang", "PAMPA_NCATS",
               "Pgp_Broccatelli", "BBB_Martins", "PPBR_AZ", "VDss_Lombardo", "Half_Life_Obach",
               "AMES", "hERG", "DILI", "ClinTox", "Carcinogens_Lagunin", "LD50_Zhu",
               "molecular_weight", "logP", "tpsa", "QED"]
    for ep in key_eps:
        if ep not in df.columns:
            continue
        s = pd.to_numeric(df[ep], errors="coerce")
        p = pd.to_numeric(df.get(f"{ep}{PCT}"), errors="coerce") if f"{ep}{PCT}" in df.columns else pd.Series(dtype=float)
        L.append(f"| {ep} | {_fmt(s.median())} | {_fmt(s.quantile(0.25))}–{_fmt(s.quantile(0.75))} | "
                 f"{_fmt(s.min())}–{_fmt(s.max())} | {_fmt(p.median()) if len(p) else '—'} |")
    L.append("")

    L.append("## Top Tier A compounds by composite favorable percentile\n")
    L.append("| Rank | Compound | PubChem ID | Composite | AMES | hERG | DILI | ClinTox | Carcinogens |")
    L.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    top = curated[curated["Tier"] == "A"].head(20)
    if len(top) == 0:
        L.append("| — | (no Tier A compounds at current thresholds) | | | | | | | |")
    for _, r in top.iterrows():
        L.append(f"| {r['Rank_by_Composite']} | {r['Compound_Name']} | {r['PubChem ID']} | {_fmt(r['Composite_Favorable_Percentile'])} | "
                 f"{_fmt(r['AMES'])} | {_fmt(r['hERG'])} | {_fmt(r['DILI'])} | {_fmt(r['ClinTox'])} | {_fmt(r['Carcinogens_Lagunin'])} |")
    L.append("")
    L.append("## Caveats\n")
    L.append("- Probabilities are ADMET-AI model scores trained on public assay data; they rank compounds, they do not measure toxicity/ADME. "
             "Treat Tier A as \"priority for target prediction\", not as safe/effective.\n")
    L.append("- The 0.5 veto and 50/25 composite cutoffs are transparent starting defaults; the ranked file retains every compound with its scores, "
             "so thresholds can be tightened/relaxed (and the sensitivity table above shows the effect) without re-running predictions.\n")
    L.append("- `PPBR_AZ` is scored lower-is-better (more free drug); `LD50_Zhu` is on an inverse log scale (higher = more toxic) and is reported descriptively.\n")
    n_undef = int(df["InChi Key"].astype(str).str.upper().str.endswith("-UHFFFAOYSA-N").sum()) \
        if "InChi Key" in df.columns else 0
    L.append("- Stereochemistry is preserved in the input SMILES and in Canonical SMILES (RDKit `isomericSmiles=True` by default); "
             f"{n_undef} compounds had undefined stereo in their source InChIKey (`-UHFFFAOYSA-N`) and remain so.\n")
    path.write_text("\n".join(L), encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
