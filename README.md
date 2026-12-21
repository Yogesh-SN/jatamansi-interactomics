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

> Status as of 2026-12-22: compound collection, deduplication, SMILES
> assignment and ADMET prioritisation are complete, and the disease-keyword
> ontology harvest (stage 5, first step) is done. GEO/Open Targets
> disease-gene analysis, target-prediction, network and docking stages are
> **planned, not yet started** — there are no target, network or docking
> results in this repository yet, and nothing here is evidence of efficacy.

## Workflow and status

| # | Stage | Directory | Status |
|---|-------|-----------|--------|
| 1 | Phytochemical database build (IMPPAT + COCONUT + PubMed literature, PubChem resolution) | `phytochemical_database/` | ✅ Complete |
| 2 | Deduplication and SMILES assignment | `phytochemical_database/` | ✅ Complete |
| 3 | BIMP compound retrieval and additions | `phytochemical_database/` | ✅ Complete |
| 4 | ADMET prediction (ADMET-AI), tiering and ranking | `admet/` | ✅ Complete |
| 5 | Disease-gene / disease-target identification (ontology keyword harvest → GEO differential expression + Open Targets, STRING network, hub-gene prioritisation) | `disease_genes/` | 🔄 In progress — Mondo-spine ontology harvest complete (2026-12-22); GEO/Open Targets steps planned (`network_string`, `cytoscape`) — see [draft pipeline](#planned-pipeline-disease-associated-target-identification--prioritisation-draft) below |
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

### 5. Disease keyword ontology harvest (`disease_genes/`)

Epilepsy/seizure keywords were harvested with **Mondo as the spine** (HP
for seizure phenotypes, Disease Ontology synonyms via DOID xrefs, EFO/MeSH/
ICD-10/UMLS IDs from Mondo xrefs): exact-match seed resolution (epilepsy,
temporal lobe epilepsy, seizure-stage terms, five epilepsy syndromes,
hippocampal sclerosis, three etiologies), Mondo/HP descendant expansion,
ID-based crosswalks only. Script `disease_genes/scripts/harvest_ontologies.py`
(stdlib only); method, schema and caveats in
[`disease_genes/README.md`](disease_genes/README.md).

Output `disease_genes/data/output/disease_keywords.csv`: **2,654 keyword
rows over 711 concepts** (core_disease 355, HP phenotype 347, etiology 3,
pathology 1, seizure_stage 1, manual 4; tiers: 1_core 3 concepts —
epilepsy, temporal lobe epilepsy, hippocampal sclerosis — 2_seizure_stage
352, 3_reserve 356). Notable resolutions: mesial temporal lobe epilepsy and
drug-resistant epilepsy have no distinct Mondo node (curated alias rows);
seizure/status-epilepticus/febrile-seizure terms are covered via HP.
**Caveats:** tiers are provisional pending GEO/PubMed feasibility scoring;
only 10 concepts carry an EFO xref (resolve EFO IDs for shortlisted
diseases separately before Open Targets queries); MeSH entry terms not yet
harvested. Accompanying QA files: `ontology_harvest_candidates.csv`,
`ontology_harvest_review_queue.csv` (7 rows), `ontology_harvest_summary.md`.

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
├── admet/                     # stage 4: ADMET prediction, tiering, shortlists
│   ├── scripts/               #   run_admet_ai.py, analyze_admet.py,
│   │                          #   filter_ubiquitous.py, merge_admet_bimp.py
│   ├── data/                  #   inputs and raw predictions
│   └── output/                #   merged/ranked tables, shortlists, summary
└── disease_genes/             # stage 5: Mondo-spine disease keyword harvest
    ├── scripts/harvest_ontologies.py
    ├── data/{raw/ontologies (gitignored),output}/
    └── README.md              #   method, schema, caveats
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

# Disease keyword ontology harvest (stdlib only; OBO downloads cached in
# disease_genes/data/raw/ontologies/, add --refresh to re-download)
python3 disease_genes/scripts/harvest_ontologies.py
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

## Planned pipeline: disease-associated target identification & prioritisation (DRAFT)

> **Draft pipeline — step 1 implemented, rest planned.** Step 1 (below)
> was implemented on 2026-12-22 as the Mondo-spine ontology harvest in
> `disease_genes/` (see "Disease keyword ontology harvest" above); steps
> 2–7 are still design proposals. Thresholds and choices in steps 2–7 are
> starting proposals to be revisited during implementation, not decisions
> already applied to data. Intended homes: `disease_genes/` (GEO + Open
> Targets retrieval and integration), `network_string/` (STRING networks)
> and `cytoscape/` (visualisation/validation).

**Objective:** identify and prioritise potential therapeutic targets
associated with neurological disorders — particularly epilepsy and
neuroprotection-related conditions — by combining differential gene
expression (GEO), curated disease–target associations (Open Targets) and
protein–protein interaction (PPI) network analysis (STRING). The resulting
prioritised target list is then intersected with predicted targets of the
prioritised *N. jatamansi* compounds (stage 6) to nominate targets for
docking (stage 8); it is not, on its own, evidence of efficacy.

### 1. Disease and keyword identification

Build a structured keyword set per disease instead of relying only on
broad terms such as *epilepsy*. **Implemented (2026-12-22):** harvest from
ontologies with **Mondo as the spine** — exact-match seeds expanded over
Mondo descendants and the HP seizure subtree, IDs crosswalked from Mondo
xrefs (EFO/DOID/MeSH/ICD-10/UMLS/OMIM/ORDO), Disease Ontology synonyms via
DOID xref — producing `disease_genes/data/output/disease_keywords.csv`
(2,654 rows / 711 concepts; see [`disease_genes/README.md`](disease_genes/README.md)).
Still to add in a curated pass: PubMed/MeSH entry terms, UMLS (optional,
licence-gated), ClinicalTrials.gov/review-derived terms, and the
experimental-model and molecular-mechanism keyword groups below, which are
deliberately **not** part of the ontology harvest. Maintain keywords
categorised by disease, phenotype, experimental model and molecular
mechanism, e.g. for epilepsy:

| Category | Keywords |
|---|---|
| Disease | Epilepsy, temporal lobe epilepsy, drug-resistant epilepsy |
| Phenotypes | Spontaneous recurrent seizures, seizure susceptibility |
| Pathological features | Hippocampal sclerosis, neuronal hyperexcitability |
| Molecular mechanisms | Neuroinflammation, oxidative stress, excitotoxicity |
| Experimental models | Pilocarpine-induced epilepsy, kainic acid-induced seizures |

### 2. Disease-associated studies and genes

#### 2.1 GEO — differential expression

- Search GEO with the disease-specific keywords; retrieve relevant Series
  (GSE) datasets and screen them for biological relevance/suitability.
- Record metadata per study: accession, organism, tissue/brain region,
  experimental model, disease vs control conditions, sample size, and data
  type (microarray / RNA-seq).
- Analyse in R/Bioconductor (not GEO2R): `GEOquery` for retrieval,
  `limma` for microarray, `DESeq2` for RNA-seq. **Analyse each study
  independently** before integrating results — do not merge datasets with
  different experimental designs.
- Proposed filtering: **adjusted p-value (FDR) < 0.005 and
  |log2FC| ≥ 1**; retain both up- and down-regulated genes.
- Keep *all* significant genes in the master table (with identifiers,
  expression values and direction); rank by adjusted p-value and |log2FC|,
  and take the **top 50–100** per study for initial network construction.

#### 2.2 Open Targets — disease–target associations

- Find the disease (name / EFO identifier) and query associated targets via
  the Open Targets GraphQL API: gene identifiers/symbols, overall
  association score, and per-evidence-category scores.
- Rank by overall association score and take the **top 50–100** for further
  analysis. Do **not** apply GEO expression thresholds to these scores —
  they are a different evidence type; retain the evidence categories
  alongside the overall score.

### 3. Gene integration and consolidation

Combine the per-study GEO lists with the Open Targets list: standardise
identifiers (Ensembl Gene IDs, mapped to HGNC symbols and UniProt
accessions where needed), remove duplicates while retaining original
evidence sources, and flag genes recurring across independent studies.
Proposed consolidated table:

| Gene ID | Gene Symbol | GEO Studies | log2FC | Adjusted p-value | Open Targets Score |
|---|---|---|---|---|---|
| ENSG… | Gene A | GSE001, GSE002 | 1.8 | 0.001 | 0.72 |
| ENSG… | Gene B | GSE002 | −1.4 | 0.003 | 0.45 |

*(illustrative only)* Prioritise by cross-study recurrence, differential
expression significance and disease-association evidence.

### 4. PPI network construction (STRING, via API)

- Submit the consolidated genes to STRING programmatically:
  gene→protein mapping, network construction, expansion by a configurable
  number of additional interacting nodes (**initially 10–20**), and export.
- Confidence threshold: **0.700 initially**, with sensitivity analysis at
  0.400 (medium) and 0.900 (highest).
- Export edges as TSV (protein A/B, STRING identifiers, interaction score,
  evidence channels where available) plus a node table distinguishing
  *seed nodes* (original disease-associated genes) from *expanded nodes*
  (STRING-derived additions).
- Caveat: STRING functional associations are not necessarily direct
  physical protein–protein interactions.

### 5. Network consolidation and duplicate removal

As study-specific gene lists accumulate, consolidate rather than analysing
redundant overlapping networks:

| Network | Description |
|---|---|
| Study-specific | One network per GEO study |
| Disease-level consensus | Genes supported by multiple studies and/or Open Targets |
| Mechanism-specific (optional) | Subnetworks, e.g. neuroinflammation, oxidative stress |

Standardise protein identifiers before merging; remove duplicate nodes;
treat A–B and B–A as the same edge (undirected); preserve supporting
studies and the number of independent studies behind each gene/edge. The
consolidated disease-level network feeds hub-gene analysis.

### 6. Hub-gene identification and topology

- **cytoHubba** (Cytoscape): initially **MCC** (Maximal Clique Centrality)
  and **DMNC** (Density of Maximum Neighborhood Component); Degree and
  Betweenness as supporting measures.
- **Automated Python alternative:** `NetworkX` (+ `Pandas`, optionally
  `python-igraph`) implementing MCC/DMNC, to be validated against
  cytoHubba outputs; emit ranked tables per algorithm.
- **Consensus:** take the top-ranked genes from each method and prioritise
  their intersection — do not rely on a single ranking algorithm.

### 7. Final target prioritisation

Rank candidate targets by combined evidence: (1) GEO differential-expression
significance, (2) recurrence across independent GEO datasets, (3) Open
Targets disease association, (4) MCC rank, (5) DMNC rank, (6) supporting
centrality measures. The number of final targets is set by strength and
consistency of evidence, **not** an arbitrary fixed count (e.g. five).

### Condensed workflow

1. Disease/keyword identification — Mondo-spine ontology harvest done (`disease_genes/`); MeSH entry terms, model/mechanism passes pending
2. GEO study retrieval and metadata screening
3. Differential expression in R (`GEOquery`/`limma`/`DESeq2`; FDR < 0.005, |log2FC| ≥ 1, per study)
4. Open Targets associated-target retrieval (GraphQL API)
5. Gene integration: identifier mapping, deduplication, cross-study recurrence
6. STRING PPI construction/expansion (API; configurable added nodes and confidence)
7. Network consolidation (study-specific → disease-level consensus; duplicate removal)
8. Hub-gene identification (cytoHubba / Python; MCC, DMNC, centrality consensus)
9. Final target prioritisation from combined evidence

Proposed implementation split: **Python** for automation, API integration,
data management and network analysis; **R** for GEO differential expression;
**Cytoscape** for visualisation and validation of the Python results.

## Roadmap to the ultimate goal

1. **Disease genes / target prioritisation** — disease keywords harvested
   (`disease_genes/data/output/disease_keywords.csv`); next: GEO/PubMed
   feasibility scoring of harvested concepts, then implement the rest of
   the draft pipeline above (GEO + Open Targets → consolidated genes →
   STRING consensus network → MCC/DMNC consensus hubs); define the exact
   gene set and evidence thresholds as it is built.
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
