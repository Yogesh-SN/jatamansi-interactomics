# Jatamansi Interactomics

**Network-pharmacology study of *Nardostachys jatamansi* bioactives for epilepsy
and related neuroprotective activity.**

This repository holds the in-silico pipeline for one medicinal plant,
*Nardostachys jatamansi* (jatamansi). The workflow builds a consolidated
phytochemical database for the plant, prioritises compounds by predicted
ADMET properties, and — in the stages still to come — predicts compound
targets, intersects them with epilepsy/neuroprotection-associated disease
genes, builds interaction networks, and finally **docks the prioritised
bioactives against the prioritised targets**. Molecular docking of the
selected compounds against epilepsy-relevant targets is the ultimate goal
of the project; everything upstream exists to choose the right compounds
and the right targets for it.

> Status as of 2026-12-21: compound collection, deduplication, SMILES
> assignment and ADMET prioritisation are complete. Disease-gene,
> target-prediction, network and docking stages are **planned, not yet
> started** — there are no target, network or docking results in this
> repository yet, and nothing here is evidence of efficacy.

## Workflow and status

| # | Stage | Directory | Status |
|---|-------|-----------|--------|
| 1 | Phytochemical database build (IMPPAT + COCONUT + PubMed literature, PubChem resolution) | `phytochemical_database/` | ✅ Complete |
| 2 | Deduplication and SMILES assignment | `phytochemical_database/` | ✅ Complete |
| 3 | BIMP compound retrieval and additions | `phytochemical_database/` | ✅ Complete |
| 4 | ADMET prediction (ADMET-AI), tiering and ranking | `admet/` | ✅ Complete |
| 5 | Disease-gene collection for epilepsy / neuroprotection | — | ⬜ Planned (`disease_genes`) |
| 6 | Compound target prediction for prioritised compounds | — | ⬜ Planned |
| 7 | PPI network (STRING), enrichment, Cytoscape network analysis | — | ⬜ Planned (`network_string`, `cytoscape`) |
| 8 | Molecular docking of prioritised bioactives × prioritised targets | — | ⬜ **Ultimate goal** |

## What has been done so far

### 1. Phytochemical database for *Nardostachys jatamansi* (`phytochemical_database/`)

A reusable pipeline (`main.py`, stages in `src/`) integrates three sources
and resolves compounds through PubChem PUG REST:

- **IMPPAT 3.0** bulk TSVs — plant → association → chemical join.
- **COCONUT** live API search by organism tag.
- **PubMed** (NCBI E-utilities) — plant-name phrase search over abstracts,
  with optional LLM/heuristic extraction of compound–application
  associations (evidence sentences must occur verbatim in the abstract).

For *N. jatamansi* this yielded 100 IMPPAT records, 241 COCONUT records,
191 PubMed articles processed (178 with abstracts; 45 compound–application
associations extracted from 20 articles), and an initial consolidated
table of 335 rows from 314 unique compounds (310 with InChIKey and PubChem
CID). Ambiguous PubChem lookups are left blank and listed for manual
review rather than guessed.

### 2. Deduplication and SMILES assignment

The 335-row table was deduplicated in steps (activity log entries 003,
005, 006): by InChIKey (→ 319), then by normalised molecule name (→ 303),
then rows without an InChIKey were dropped (→ 300). Isomeric SMILES were
then appended for all 300 compounds via PubChem (entry 007).

### 3. BIMP additions

Compounds for *N. jatamansi* were retrieved from **BIMP** (Bioactivity of
Indian Medicinal Plants, SCFBio IIT Delhi): 293 consolidated records
(entry 010). At constitution level (InChIKey connectivity block, full
InChIKey, PubChem CID or normalised name), 11 were new and were appended
(entry 011).

**Final compound set: 311 compounds**, all with SMILES, in
`phytochemical_database/data/output/phytochemical_database_nardostachys_jatamansi_deduplicated.csv`
(columns: Plant Name, Molecule Name, Formula, InChI Key, IMPPAT ID,
COCONUT ID, PubChem ID, Application, DOI, SMILES, BIMP ID).

### 4. ADMET prediction and prioritisation (`admet/`)

All 311 SMILES were run through **ADMET-AI 2.0.1** (52 raw endpoints plus
52 DrugBank percentiles; RDKit descriptors including rotatable bonds,
aromatic rings and fraction CSP3 computed alongside). Rationale, endpoint
mapping and caveats are documented in
[`admet/output/analysis_summary.md`](admet/output/analysis_summary.md);
the essentials:

- **Hard veto:** probability ≥ 0.5 for AMES, hERG, DILI, ClinTox or
  Carcinogens removes a compound from Tier A/B (181 of 311 vetoed).
- **Composite score:** mean direction-corrected ("favourable") DrugBank
  percentile across absorption/distribution/metabolism endpoints.
  Tier A = no veto and composite ≥ 50 (**75 compounds**); Tier B = no
  veto and composite ≥ 25 (55); Tier C = vetoed or composite < 25 (181).
- **Ubiquitous-chemical filter:** Dr. Duke's ubiquitous chemicals list was
  matched by normalised name and InChIKey connectivity block; removing
  those from Tier A gives the current candidate pool of **73 compounds**
  (`admet/output/admet_ai_shortlist_tierA_no_ubiquitous_311.csv`), i.e.
  the pool intended to feed target prediction.

Key outputs in `admet/output/`: `admet_ai_raw_merged_311.csv` (full,
unmodified predictions — re-ranking never needs re-prediction),
`admet_ai_curated_ranked_311.csv`,
`admet_ai_shortlist_tierA_311.csv`,
`admet_ai_shortlist_tierA_no_ubiquitous_311.csv`, and
`analysis_summary.md`.

**Caveats.** ADMET-AI outputs are model probabilities/scores, not
measurements: Tier A means "priority for target prediction", not
"safe or effective". Thresholds (0.5 veto, 50/25 composite) are
transparent starting defaults and can be re-cut from the ranked file.
93 compounds had undefined stereochemistry in their source InChIKey and
remain so.

## Repository layout

```
interactomics/
├── README.md                  # this file
├── activity_log.csv           # append-only provenance log (one row per task/step)
├── log_activity.py            # logging helper; also auto-commits + pushes (see below)
├── general_instructions.txt   # mandatory working rules for agents in this directory
├── opencode.jsonc             # OpenCode permissions (git/log allowlist, force-push denied)
├── phytochemical_database/    # stage 1–3: database build, dedup, SMILES, BIMP
│   ├── main.py                #   pipeline CLI (--plant, --stage, ...)
│   ├── src/                   #   per-source retrieval, extraction, PubChem, export
│   ├── config/settings.yaml
│   └── data/{raw,processed,output}/
└── admet/                     # stage 4: ADMET prediction, tiering, shortlists
    ├── scripts/               #   run_admet_ai.py, analyze_admet.py,
    │                          #   filter_ubiquitous.py, merge_admet_bimp.py
    ├── data/                  #   inputs and raw predictions
    └── output/                #   merged/ranked tables, shortlists, summary
```

Virtual environments (`.venv/`, `admet/.venv/`), `.env` files, Python
caches, log directories and regenerable download/API caches
(IMPPAT bulk TSVs, `cache_*.json`) are gitignored — recreate environments
from the two `requirements.txt` files and copy
`phytochemical_database/.env.example` to `.env` (keys live only there,
never in git).

## How to run (existing stages)

```bash
# Phytochemical pipeline (from phytochemical_database/, using ../.venv)
pip install -r requirements.txt
cp .env.example .env                      # optional LLM / NCBI keys
python main.py --plant "Nardostachys jatamansi"

# ADMET (uses the isolated admet/.venv, Python 3.12)
admet/.venv/bin/python admet/scripts/run_admet_ai.py
admet/.venv/bin/python admet/scripts/analyze_admet.py
```

See `phytochemical_database/README.md` for per-stage options
(`--stage impatt|coconut|pubmed|extract|pubchem|integrate`) and matching
rules, and `admet/output/analysis_summary.md` before changing any
ADMET thresholds.

## Activity logging and Git workflow

Every task/substantial step must be logged **before** it is reported done,
using the helper:

```bash
python3 log_activity.py --stage <stage> --task "<short name>" \
    --description "<what was done / key parameters>" \
    --inputs "<in1; in2>" --outputs "<out1; out2>" --rows <count or NA> \
    --status completed --verification "<how it was checked>"
```

- `activity_log.csv` is append-only; corrections are new rows, never edits.
- The helper then **auto-commits and pushes** to
  `Yogesh-SN/jatamansi-interactomics`: it stages only `activity_log.csv`
  plus the files listed in `--inputs`/`--outputs` (never `git add -A`),
  commits as `log NNN: <stage> - <task>`, and pushes. Use `--no-push`
  for a local-only commit or `--no-commit` to skip git. List complete
  input/output paths so everything the task changed is committed.
- Details and the stage vocabulary are in `general_instructions.txt`.

## Roadmap to the ultimate goal

1. **Disease genes** — collect epilepsy-associated (and
   neuroprotection-related) genes from curated sources; define the exact
   gene set and evidence thresholds.
2. **Target prediction** — predict targets for the prioritised compounds
   (current pool: the 73 Tier A, non-ubiquitous compounds).
3. **Intersection & networks** — compound targets ∩ disease genes;
   STRING PPI network, GO/KEGG enrichment, and a Cytoscape
   compound–target–disease network to nominate hub/priority targets.
4. **Docking (ultimate goal)** — dock the prioritised *N. jatamansi*
   bioactives against the prioritised targets, with standard controls
   (e.g. co-crystal ligand re-docking) once the protocol is fixed.
   Docking software/protocol have not been chosen yet.
5. Downstream validation (e.g. dynamics or experiments) is beyond the
   current scope unless added later.

## Data and licence notes

Source data keep their original licences (e.g. IMPPAT bulk data are
CC BY-NC-ND 4.0); check each source before redistributing derived tables
beyond this private repository. This is a research work-in-progress —
treat all compound rankings as hypotheses to be tested downstream, not
as results.

Remote: <https://github.com/Yogesh-SN/jatamansi-interactomics>
