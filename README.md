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

> Status as of 2026-12-24: compound collection, deduplication, SMILES
> assignment and ADMET prioritisation are complete. The disease-gene
> stage (stage 5) has **started**: GEO screening (step 1) of the broad
> term "Epilepsy" is complete — 650 Series screened down to 36 bulk
> RNA-seq studies (7 human, 20 mouse, 7 rat, 1 zebrafish, 1 *Xenopus*)
> with audited raw integer counts (see `disease_genes/`). Per-study
> DESeq2 (step 2) is next.
> Target-prediction, network and docking stages are likewise
> **planned, not yet started** — there are no
> disease-gene, target, network or docking results in this repository
> yet, and nothing here is evidence of efficacy.

## Workflow and status

| # | Stage | Directory | Status |
|---|-------|-----------|--------|
| 1 | Phytochemical database build (IMPPAT + COCONUT + PubMed literature, PubChem resolution) | `phytochemical_database/` | ✅ Complete |
| 2 | Deduplication and SMILES assignment | `phytochemical_database/` | ✅ Complete |
| 3 | BIMP compound retrieval and additions | `phytochemical_database/` | ✅ Complete |
| 4 | ADMET prediction (ADMET-AI), tiering and ranking | `admet/` | ✅ Complete |
| 5 | Disease-gene / disease-target identification (GEO datasets — broad term "Epilepsy" — DESeq2 differential expression on raw counts, cross-study recurrence ranking, STRING network, hub-gene prioritisation) | `disease_genes/` (`network_string`, `cytoscape` planned) | 🔶 In progress — step 1 GEO screening complete: 650 GSE → 36 included primary studies (all single-organism species) with raw integer counts; DESeq2 step 2 next — see [draft pipeline](#planned-pipeline-disease-associated-target-identification--prioritisation-draft) below |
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

### 5. Disease genes — GEO, broad term "Epilepsy" (`disease_genes/`)

**Step 1 (screening) complete** (2026-12-23, multi-species re-run
2026-12-24; see `disease_genes/README.md`):
GEO Datasets searched with the single broad term "Epilepsy" (4,544 hits
all entry types; 650 Series). Automated metadata screens (organism,
assay, bulk vs single-cell, tissue class, epilepsy-vs-control heuristic)
plus manual adjudication of all human and animal queue series and a
file-level audit of candidate count matrices give **36 included
primary studies** — single-organism (human/mouse/rat/zebrafish/*Xenopus*),
bulk RNA-seq, brain/neural tissue, epilepsy-vs-control ≥3v3, with
downloadable raw integer counts. The 7 human studies are GSE128300,
GSE139914 (post-mortem BA38 subset), GSE168375 (immunopanned cortical
astrocytes), GSE186334 (guide-mapped fraction tables), GSE213488 (FCD
frontal grey matter), GSE272142, GSE310367 (per-sample count files);
the 29 animal studies (induced kainate/pilocarpine/PTZ/kindling models
and genetic Scn1a/Scn1b/Scn2a/Kcnq2/Tsc1/Wwox models, etc.) are listed
in `disease_genes/reports/step1_summary.md`. Notably rejected at audit:
GSE256068 (log-like floats despite a "raw_data" filename) and GSE190451
(TPM-like floats). Remaining studies sit in labelled reserve lists
(single-cell 73, model-system 64, peripheral 26, mixed-organism 24, …).
Steps 2–4 of the draft pipeline below (per-study DESeq2 → recurrence
ranking → STRING) are next. DESeq2 remains per-study (never pooled
across species/studies), with ortholog mapping to human downstream.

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
└── disease_genes/             # stage 5: GEO disease-gene analysis, broad term "Epilepsy" (step-1 screening complete)
    ├── scripts/               # geo_step1_screening.py (search/fetch-soft/screen/audit-counts/finalize)
    ├── data/{raw,processed}/  # search snapshot, screening/master/reserve tables, count audit
    └── reports/               # step1_summary.md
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

# Disease genes (stage 5), step 1 GEO screening (see disease_genes/README.md):
.venv/bin/python disease_genes/scripts/geo_step1_screening.py search
.venv/bin/python disease_genes/scripts/geo_step1_screening.py fetch-soft
.venv/bin/python disease_genes/scripts/geo_step1_screening.py screen
# (then manual adjudication in disease_genes/data/processed/manual_review.csv)
.venv/bin/python disease_genes/scripts/geo_step1_screening.py audit-counts
.venv/bin/python disease_genes/scripts/geo_step1_screening.py finalize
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

> **Draft pipeline — step 1 implemented (2026-12-23), steps 2–7 still
> planned.** Step 1 (GEO search + screening, section 2.1) is implemented
> in `disease_genes/` with the funnel 650 GSE → 36 included studies (7 human + 29 animal)
> (see `disease_genes/README.md`); steps below remain design proposals.
> Intended homes: `disease_genes/` (GEO retrieval, DESeq2 analysis
> and cross-study integration), `network_string/` (STRING networks) and
> `cytoscape/` (visualisation/validation).

**Objective:** identify and prioritise potential therapeutic targets
associated with epilepsy by combining per-study differential gene
expression from GEO RNA-seq datasets (raw counts reanalysed with
DESeq2), cross-study recurrence of the top genes, and protein–protein
interaction (PPI) network analysis (STRING/Cytoscape). The resulting
prioritised target list is then intersected with predicted targets of the
prioritised *N. jatamansi* compounds (stage 6) to nominate targets for
docking (stage 8); it is not, on its own, evidence of efficacy.

### 1. Disease dataset retrieval — GEO, broad term "Epilepsy"

Search **GEO Datasets with the single broad term "Epilepsy"** — no
ontology-derived or curated keyword expansion. Retrieve the
resulting Series (GSE) datasets and screen them for biological
relevance/suitability from their metadata (step 2.1 below) before
analysing any of them. The experimental model, tissue and other study
details are taken from each dataset's own GEO metadata, not from
keyword categories.

### 2. GEO studies and differential expression (raw counts → DESeq2)

#### 2.1 Screening the GEO results down to analysable studies

A GEO Datasets search for "Epilepsy" returns thousands of entries
(Series/samples), most of which cannot be used for this analysis.
Screen them in stages, recording the count kept/lost at each stage:

1. Keep Series (GSE) level records relevant to epilepsy expression —
   drop non-expression assays (methylation, ChIP/ATAC, SNP/genotyping,
   proteomics) and entries with no epilepsy-vs-control contrast.
2. Keep **RNA-seq studies whose raw integer count matrix (genes ×
   samples) is available** in the study (supplementary files via
   GEOquery/SRA), so each study can be normalised and analysed with
   DESeq2 from scratch. Studies offering only TPM/FPKM/normalised
   values, microarray studies, and studies where only FASTQs exist in
   SRA (requiring read alignment/quantification) are excluded at this
   stage — DESeq2 must not be run on TPM/FPKM/normalised data.
3. Record metadata per study: accession, organism, tissue/brain
   region, experimental model, disease vs control definitions, sample
   size per group, and available covariates (batch, sex, age, pairing).
   Human and animal-model brain studies are kept in one included set
   (step 1 complete: 36 studies); DESeq2 is still run per study — never
   pooled across species/studies — with ortholog mapping to human
   genes downstream in the recurrence step.

#### 2.2 Per-study DESeq2 analysis (each study independently)

- Analyse in R/Bioconductor (not GEO2R): `GEOquery` for retrieval and
  `DESeq2` for differential expression. **Analyse each study
  independently** — do not merge raw counts across studies with
  different designs, tissues or protocols.
- Per study: build the count matrix (raw integers, Ensembl IDs) and
  design formula (e.g. `~ batch + condition` where covariates exist);
  DESeq2's median-of-ratios size factors normalise each study on its
  own. Check library sizes/PCA and flag outliers before testing.
- Use `baseMean` (mean normalised count) as the expression level: this
  is the "highly expressed" quantity, used both as a low-count filter
  and as a ranking term. Report shrunken log2 fold changes
  (`lfcShrink`, e.g. apeglm) for ranking — unshrunken fold changes
  inflate low-count genes.
- Proposed significance/expression criteria (to be fixed at
  implementation): `padj (BH FDR) < 0.05` and `|log2FC| ≥ 1`, retaining
  up- and down-regulated genes separately. Keep *all* tested genes per
  study in a master table (gene ID/symbol, baseMean, log2FC, padj,
  direction); rank candidates by padj and |shrunken log2FC| among
  adequately expressed genes.

### 3. Gene integration: cross-study recurrence and ranking

Standardise identifiers across studies (Ensembl Gene IDs → HGNC
symbols, UniProt where needed for STRING), then find genes recurring
across independent studies. Note the arithmetic: intersecting a
literal top-5-per-study shortlist across many studies will usually be
empty, so take a larger per-study candidate set (e.g. the significant,
adequately expressed genes, or the top 50–100 per study) and rank the
recurring genes by, in order:

1. **Recurrence** — number of independent studies in which the gene is
   a candidate;
2. **Direction consistency** — up- or down-regulated in the same
   direction in (nearly) all supporting studies (count recurrence
   within each direction separately; do not mix signs);
3. **Effect size** — median |shrunken log2FC| across supporting studies;
4. **Significance** — median padj (or median −log10 padj);
5. **Expression level** — median baseMean.

Proposed consolidated table:

| Gene ID | Gene Symbol | Studies supporting (n) | Direction | Median log2FC | Median padj | Median baseMean | Rank |
|---|---|---|---|---|---|---|---|
| ENSG… | Gene A | GSE001, GSE002, GSE003 (3) | up | 1.8 | 0.001 | 1,240 | 1 |
| ENSG… | Gene B | GSE002, GSE004 (2) | down | −1.4 | 0.003 | 860 | 2 |

*(illustrative only)* The top-ranked recurring genes (a handful to a
few dozen, set by the evidence) become the seed nodes for the single
disease-level PPI network in step 4.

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
| Disease-level consensus | Genes recurring across multiple GEO studies (step 3 ranking) |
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

Rank candidate targets by combined evidence: (1) recurrence across
independent GEO datasets (with consistent direction), (2) median
effect size (|shrunken log2FC|) and significance across supporting
studies, (3) expression level (baseMean), (4) MCC rank, (5) DMNC rank,
(6) supporting centrality measures. The number of final targets is set
by strength and consistency of evidence, **not** an arbitrary fixed
count (e.g. five).

### Condensed workflow

1. GEO study retrieval and metadata screening — search GEO Datasets with the broad term "Epilepsy"; keep RNA-seq studies with available raw counts (`disease_genes/`) ✅ implemented: 650 GSE → 36 included (7 human + 29 animal)
2. Per-study differential expression in R (`GEOquery`/`DESeq2` on raw counts; own-study normalisation; padj + |log2FC| + baseMean)
3. Gene integration: identifier mapping, deduplication, cross-study recurrence ranking (direction-consistent)
4. STRING PPI construction/expansion (API; configurable added nodes and confidence)
5. Network consolidation (study-specific → disease-level consensus; duplicate removal)
6. Hub-gene identification (cytoHubba / Python; MCC, DMNC, centrality consensus)
7. Final target prioritisation from combined evidence

Proposed implementation split: **Python** for automation, API integration,
data management and network analysis; **R** for GEO differential expression;
**Cytoscape** for visualisation and validation of the Python results.

## Roadmap to the ultimate goal

1. **Disease genes / target prioritisation** — GEO screening done
   (650 GSE → 36 included primary studies in `disease_genes/`); next:
   implement the rest of the draft pipeline above (per-study DESeq2 on
   raw counts → cross-study recurrence ranking → STRING consensus
   network → MCC/DMNC consensus hubs); define the exact gene set and
   evidence thresholds as it is built.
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
