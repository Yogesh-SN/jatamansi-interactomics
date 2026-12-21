# ADMET-AI analysis summary — *Nardostachys jatamansi* bioactives (311 SMILES)

- Of these, 11 are BIMP additions (BIMP ID column filled); the remainder are the original 300-compound set. BIMP-only raw predictions: `admet_ai_bimp_new_raw_predictions.csv` / `admet_ai_bimp_new_raw_merged_11.csv`.

## Scope and inputs

- Input: 311 deduplicated compounds with isomeric SMILES from `phytochemical_database/data/output/phytochemical_database_nardostachys_jatamansi_deduplicated.csv`, predicted with ADMET-AI 2.0.1 (`admet_ai.ADMETModel`, CPU).

- Full unmodified predictions: `admet_ai_raw_merged_311.csv` (identifiers + all 52 raw endpoints + 52 DrugBank percentiles). This summary and the shortlist are derived from it; re-running the analysis with different thresholds does not require re-prediction.

- **How to read the numbers:** most ADMET-AI outputs are model probabilities/scores (0–1), not measurements. DrugBank percentiles re-express each score against the distribution in approved DrugBank drugs (0–100): a percentile of 80 means the compound's score is higher than 80% of DrugBank entries for that endpoint. Whether "higher" is good depends on the endpoint (table below) — that is why the composite uses direction-corrected ("favorable") percentiles.

## Endpoint mapping and availability

| Requested | ADMET-AI source | Status |
|---|---|---|
| Identification: Compound Name, Plant Name, PubChem ID, Original SMILES, Canonical SMILES | CSV identifiers; Canonical SMILES computed with RDKit | Available |
| Physicochemical: all 8 RDKit descriptors | ADMET-AI physchem: molecular_weight, logP, HBA, HBD, Lipinski, QED, stereo_centers, TPSA; plus computed RDKit_RotatableBonds / RDKit_AromaticRings / RDKit_FractionCSP3 | Available (ADMET-AI does not emit rotatable bonds/aromatic rings/FractionCSP3, so those three were computed with RDKit) |
| Absorption: HIA, Caco-2, PAMPA, P-gp substrate, P-gp inhibitor, F20, F30, Solubility | HIA_Hou, Caco2_Wang, PAMPA_NCATS, Pgp_Broccatelli, Bioavailability_Ma, Solubility_AqSolDB | Partial: `Pgp_Broccatelli` is P-gp **inhibition** only (no substrate model); `Bioavailability_Ma` is a single oral-bioavailability score (no separate F20/F30) |
| Distribution: BBB, PPB, VDss | BBB_Martins, PPBR_AZ, VDss_Lombardo | Available |
| Metabolism: CYP1A2/2C9/2C19/2D6/3A4 inhibition + substrate | Veith inhibition (all 5); CarbonMangels substrate (2C9, 2D6, 3A4) | Partial: no CYP1A2 or CYP2C19 substrate models in ADMET-AI |
| Excretion: Human Clearance, Human Half-life | Clearance_Hepatocyte_AZ, Clearance_Microsome_AZ (extra), Half_Life_Obach | Available as in-vitro clearance proxies (µL/min/10^6 cells and µL/min/mg), not directly human CL (mL/min/kg) |
| Toxicity: hERG, AMES, Hepatotoxicity, ClinTox, Carcinogenicity, LD50, Skin Sensitisation | hERG, AMES, DILI, ClinTox, Carcinogens_Lagunin, LD50_Zhu, Skin_Reaction | Available (`DILI` = hepatotoxicity; `LD50_Zhu` is log(1/(mol/kg)), so **higher = more toxic**) |
| Additional toxicity: nuclear receptor + stress response | NR-AR/-AR-LBD/-AhR/-Aromatase/-ER/-ER-LBD/-PPAR-gamma; SR-ARE/-ATAD5/-HSE/-MMP/-p53 | Available |
| DrugBank percentile for every endpoint | `<endpoint>_drugbank_approved_percentile` (52 columns) | Available |

## Endpoint directions used for scoring

| Endpoint | Units (ADMET-AI) | Higher raw score means | In composite? |
|---|---|---|---|
| HIA_Hou | - | better absorption | yes (+) |
| Bioavailability_Ma | - | better oral bioavailability | yes (+) |
| Solubility_AqSolDB | log(mol/L) | more soluble | yes (+) |
| Caco2_Wang | log(10^-6 cm/s) | more permeable | yes (+) |
| PAMPA_NCATS | - | more permeable | yes (+) |
| Pgp_Broccatelli | - | stronger P-gp inhibition (efflux/interaction risk) | yes (−, inverted) |
| PPBR_AZ | % bound | less free drug | yes (−, inverted) |
| CYP* Veith (×5) | probability | stronger CYP inhibition (interaction risk) | yes (−, inverted) |
| BBB_Martins | probability | more brain penetration | no — indication-dependent (neutral) |
| VDss_Lombardo | L/kg | wider distribution | no — neutral |
| Clearance_* / Half_Life_Obach | µL/min/…; hr | faster clearance / longer half-life | no — descriptive |
| CYP substrate (×3) | probability | more likely cleared by that CYP | no — descriptive |
| AMES/hERG/DILI/ClinTox/Carcinogens | probability | more toxic | veto, see below |
| LD50_Zhu | log(1/(mol/kg)) | **more** toxic (lower lethal dose) | no — descriptive (inverse scale) |
| Skin_Reaction, NR-*, SR-* | probability | more reactive / active | no — cautions |

## Filtering funnel

- Starting compounds: **311**

- Flagged `AMES` ≥ 0.5: 68

- Flagged `hERG` ≥ 0.5: 114

- Flagged `DILI` ≥ 0.5: 59

- Flagged `ClinTox` ≥ 0.5: 0

- Flagged `Carcinogens_Lagunin` ≥ 0.5: 0

- Vetoed from Tier A/B (any of the above): **181**

- Tier A: **75**

- Tier B: **55**

- Tier C: **181**

- Tier A shortlist file: `admet_ai_shortlist_tierA_311.csv` (75 compounds)


Sensitivity of the veto count to the probability threshold:

| Veto threshold | Compounds vetoed |
|---|---|
| ≥ 0.3 | 288 |
| ≥ 0.5 | 181 |
| ≥ 0.7 | 78 |

## Distribution summaries (key endpoints)

| Endpoint | Raw median | Raw IQR | Raw min–max | Median DrugBank percentile |
|---|---|---|---|---|
| HIA_Hou | 1.000 | 0.999–1.000 | 0.027–1.000 | 84.112 |
| Bioavailability_Ma | 0.766 | 0.672–0.835 | 0.134–0.964 | 43.796 |
| Solubility_AqSolDB | -3.964 | -5.528–-2.855 | -8.103–0.540 | 33.216 |
| Caco2_Wang | -4.505 | -4.685–-4.333 | -6.931–-3.708 | 81.511 |
| PAMPA_NCATS | 0.974 | 0.876–0.990 | 0.005–0.996 | 89.596 |
| Pgp_Broccatelli | 0.172 | 0.083–0.272 | 0.000–0.952 | 59.930 |
| BBB_Martins | 0.956 | 0.768–0.986 | 0.034–0.998 | 80.035 |
| PPBR_AZ | 84.471 | 70.921–95.970 | 5.838–112.190 | 60.633 |
| VDss_Lombardo | 3.498 | 1.185–5.644 | -3.910–23.121 | 65.764 |
| Half_Life_Obach | 17.201 | 9.031–26.864 | -26.885–181.423 | 53.286 |
| AMES | 0.196 | 0.093–0.467 | 0.000–0.962 | 46.186 |
| hERG | 0.426 | 0.249–0.573 | 0.001–0.946 | 58.699 |
| DILI | 0.170 | 0.085–0.361 | 0.018–0.957 | 30.615 |
| ClinTox | 0.069 | 0.035–0.117 | 0.000–0.497 | 40.176 |
| Carcinogens_Lagunin | 0.045 | 0.032–0.079 | 0.003–0.485 | 15.431 |
| LD50_Zhu | 1.837 | 1.520–2.496 | 0.809–3.926 | 15.571 |
| molecular_weight | 222.372 | 204.357–335.486 | 44.078–700.775 | 21.336 |
| logP | 3.386 | 2.051–4.415 | -5.569–16.954 | 67.170 |
| tpsa | 37.300 | 0.000–66.760 | 0.000–269.430 | 19.684 |
| QED | 0.553 | 0.453–0.665 | 0.047–0.911 | 54.025 |

## Top Tier A compounds by composite favorable percentile

| Rank | Compound | PubChem ID | Composite | AMES | hERG | DILI | ClinTox | Carcinogens |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | ether | 3283 | 84.680 | 0.113 | 0.023 | 0.196 | 0.012 | 0.148 |
| 2 | Valeric acid | 7991 | 79.400 | 0.021 | 0.009 | 0.218 | 0.038 | 0.290 |
| 3 | Propionic acid | 1032 | 78.320 | 0.027 | 0.007 | 0.180 | 0.045 | 0.371 |
| 4 | Isovaleric acid | 10430 | 78.050 | 0.019 | 0.011 | 0.191 | 0.043 | 0.341 |
| 5 | (2S)-4-methyl-2H-pyrrole-2,5-diol | 5325835 | 75.190 | 0.329 | 0.026 | 0.216 | 0.075 | 0.297 |
| 6 | carbon monosulfide | 108054 | 75.090 | 0.446 | 0.023 | 0.228 | 0.020 | 0.244 |
| 9 | (4~{a}~{S},6~{S},7~{S},7~{a}~{S})-6-hydroxy-7-(hydroxymethyl)-4-methylene-5,6,7,7~{a}-tetrahydro-4~{a}~{H}-cyclopenta[c]pyran-1-one | 131136413 | 71.360 | 0.433 | 0.080 | 0.154 | 0.111 | 0.071 |
| 10 | Angelic acid | 643915 | 71.140 | 0.072 | 0.017 | 0.175 | 0.088 | 0.391 |
| 11 | gamma-Terpineol | 11467 | 70.710 | 0.033 | 0.151 | 0.081 | 0.024 | 0.105 |
| 12 | Eucalyptol | 2758 | 69.240 | 0.042 | 0.175 | 0.102 | 0.011 | 0.056 |
| 14 | NPC86083 | 23616479 | 68.980 | 0.003 | 0.005 | 0.207 | 0.036 | 0.242 |
| 16 | 4-Carvomenthenol | 11230 | 68.500 | 0.081 | 0.152 | 0.121 | 0.023 | 0.081 |
| 21 | Narchinol C | 56835096 | 67.360 | 0.474 | 0.106 | 0.170 | 0.082 | 0.030 |
| 22 | Narchinol B | 56835095 | 67.350 | 0.496 | 0.124 | 0.172 | 0.087 | 0.035 |
| 32 | glucose | 5793 | 64.820 | 0.345 | 0.040 | 0.039 | 0.021 | 0.045 |
| 34 | alpha-Terpineol | 17100 | 64.460 | 0.036 | 0.201 | 0.092 | 0.016 | 0.089 |
| 40 | (1~{a}~{S},3~{S},7~{S},7~{a}~{S},7~{b}~{R})-3-hydroxy-1,1,7,7~{a}-tetramethyl-1~{a},2,3,6,7,7~{b}-hexahydrocyclopropa[a]naphthalen-5-one | 162999784 | 63.460 | 0.337 | 0.307 | 0.155 | 0.096 | 0.029 |
| 41 | (1~{S},2~{R},3~{R},9~{S},12~{S})-12-hydroxy-2,3,11,11-tetramethyl-10-oxatricyclo[7.2.1.0^{2,7}]dodec-6-en-8-one | 14164972 | 63.120 | 0.465 | 0.220 | 0.482 | 0.046 | 0.042 |
| 42 | Epoxyconiferyl Alcohol | 57403796 | 62.830 | 0.470 | 0.094 | 0.445 | 0.087 | 0.156 |
| 45 | Tetrahydronardosinon | 12313520 | 61.840 | 0.269 | 0.289 | 0.256 | 0.055 | 0.043 |

## Caveats

- Probabilities are ADMET-AI model scores trained on public assay data; they rank compounds, they do not measure toxicity/ADME. Treat Tier A as "priority for target prediction", not as safe/effective.

- The 0.5 veto and 50/25 composite cutoffs are transparent starting defaults; the ranked file retains every compound with its scores, so thresholds can be tightened/relaxed (and the sensitivity table above shows the effect) without re-running predictions.

- `PPBR_AZ` is scored lower-is-better (more free drug); `LD50_Zhu` is on an inverse log scale (higher = more toxic) and is reported descriptively.

- Stereochemistry is preserved in the input SMILES and in Canonical SMILES (RDKit `isomericSmiles=True` by default); 93 compounds had undefined stereo in their source InChIKey (`-UHFFFAOYSA-N`) and remain so.
