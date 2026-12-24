# Disease genes — GEO Step 1 screening (Epilepsy)

Step 1 of the planned disease-target pipeline (see root `README.md`):
search GEO Datasets with the broad term **"Epilepsy"**, then keep only
studies that can be reanalysed with DESeq2 from raw counts —

> **single organism (human, mouse, rat, Drosophila, zebrafish or other
> model; mixed-organism series excluded) + bulk RNA-seq expression +
> brain/neural tissue + epilepsy-vs-control contrast (≥3 vs ≥3 in the
> analytic subset; animal controls are vehicle/WT/sham/naive) +
> downloadable raw integer counts.**

Microarray, methylation/ChIP/other assays, TPM/FPKM/normalised-only,
single-cell, cell-model/organoid, peripheral/whole-organism-tissue and
FASTQ-only-in-SRA studies are excluded at this stage (most are kept in
labelled reserve lists, not deleted). Species is recorded per study;
DESeq2 is always per-study, with ortholog mapping to human downstream.

## Result (snapshot 2026-12-23; multi-species re-run 2026-12-24)

- Broad search `Epilepsy[All Fields]` (all entry types): **4,544 hits**
- Series-level search `Epilepsy[All Fields] AND gse[Entry Type]`: **650 GSE**
- Funnel: 650 → eligible single-organism 626 → HTS-expression 325 → bulk
  (no single-cell) 248 → brain tissue / non-model 158 → contrast ≥3v3 54
  → **raw integer counts 36** (7 human, 20 mouse, 7 rat, 1 zebrafish,
  1 *Xenopus*; no Drosophila study passed — the picrotoxin-seizure study
  GSE263560 is n=2/group). Full per-study table: `reports/step1_summary.md`.
- The original human-only run gave 7 studies (650 → 294 human-only → …
  → 7); those 7 human studies are unchanged and are a subset of the 36.

### Included human primary studies (7 of the 36)

| GSE | Analytic subset (case vs control) | Count source (audited) |
|---|---|---|
| GSE128300 | FCD + HS-epilepsy resected brain, 20 vs 8 non-epilepsy | `*_RNAstrandedRev_simp_2019.mx.txt.gz` (ENSG integers) |
| GSE139914 | Post-mortem BA38 only, 8 vs 12 (resected "healthy" = epilepsy-surgery tissue, excluded by subset) | `*_Within_Subject_RawCounts.txt.gz` (HTSeq symbol counts) |
| GSE168375 | Immunopanned cortical astrocytes, 31 vs 12 (peritumor unlabelled) | per-sample `*.counts.txt.gz` in `*_RAW.tar` |
| GSE186334 | mTLE cortex/hippocampus fractions, 46 vs 22; per-contrast guide-mapped tables — Step 2 must pick one table | `*_Cx_cyt_CTLvsW0_countTable_edgeR.txt.gz` + `guide_*` |
| GSE213488 | FCD II frontal-lobe **grey matter**, 13 vs 4 autopsy controls | `*_grey_matter_count.csv.gz` |
| GSE272142 | MTLE dentate gyrus, 6 vs 6 | `*_genes.rawcount.anno.xlsx` |
| GSE310367 | Rasmussen encephalitis + non-RE epilepsy brain, 35 vs 14 autopsy controls | per-sample `*.counts.rev.txt.gz` in `*_RAW.tar` |

Two human contrast-passing studies failed the count audit and are reserves:
GSE190451 (float/TPM-like values, integer fraction 0.06) and the large
GSE256068 (log-like floats incl. negatives despite a file named
`raw_data.csv.gz`, integer fraction 0.0). GSE140393 looks bulk by
metadata but its RAW.tar holds 10x single-cell triplets — excluded as
single-cell. Other instructive traps caught manually: GSE128301
(SuperSeries duplicate of GSE128300), GSE252323 ("control" tissue is
hippocampal-sclerosis epileptic tissue), GSE80338 (epilepsy tissue is
the *control* source vs GBM).

The 29 animal studies (20 mouse, 7 rat, 1 zebrafish, 1 *Xenopus*) cover
induced models (kainate/pilocarpine/PTZ/kindling/electroshock/post-TBI)
and genetic epilepsy models (Scn1a/Scn1b/Scn2a/Kcnq2/Tsc1/Wwox/Kcna1/
ALDH7A1/Cdkl5-pathway etc.), each with a manually adjudicated analytic
subset (see `manual_review.csv` notes and `reports/step1_summary.md`).
Of 45 animal candidates taken to audit, 16 failed on count format
(TPM/FPKM/normalised-only supp files, e.g. GSE248371, GSE158681;
DE-result tables, e.g. GSE271985; .rds-only GSE330624; unparseable .xls
GSE277743). Audit fixes that rescued 5 studies: RAW.tar per-sample files
named `*.tab.gz` (GSE112627 htseq-count, GSE133554 STAR ReadsPerGene,
GSE164306), featureCounts `#` comment preamble (GSE138370), and raw
`Read_Count` columns beside normalised columns in one matrix
(GSE246519 — Step 2 must load only the Read_Count columns).

Full per-GSE decisions/reasons: `data/processed/geo_epilepsy_screening.csv`
(650 rows, reconciles: 36 included + 614 excluded). See
`reports/step1_summary.md`.

## How to run

Uses the repo venv (same `requests`/`openpyxl` as the root requirements):

```bash
.venv/bin/python disease_genes/scripts/geo_step1_screening.py search        # E-utilities snapshot -> data/raw/geo_search_<date>.json + geo_esummary.csv
.venv/bin/python disease_genes/scripts/geo_step1_screening.py fetch-soft    # family SOFT for single-organism HTS candidates (cached in data/raw/geo_soft/, gitignored) -> geo_soft_index.csv
.venv/bin/python disease_genes/scripts/geo_step1_screening.py screen        # automated screens -> geo_screening_automated.csv + manual_review_queue.csv
# manual adjudication: edit data/processed/manual_review.csv (schema = manual_review_queue.csv)
.venv/bin/python disease_genes/scripts/geo_step1_screening.py audit-counts  # sniff actual count files -> count_audit.csv
.venv/bin/python disease_genes/scripts/geo_step1_screening.py finalize      # merge -> screening/included/reserve/funnel/sample metadata + reports/step1_summary.md
```

## Key outputs

| File | Contents |
|---|---|
| `data/raw/geo_search_2026-12-23.json` | Immutable E-utilities snapshot (3.2 MB) |
| `data/processed/geo_epilepsy_screening.csv` | Master table, one row per GSE, final decision + reason |
| `data/processed/geo_included_primary.csv` | The 36 Step-2 input studies (with audit/manual fields; organism in `taxon_esummary`) |
| `data/processed/sample_metadata_included.csv` | Per-sample group labels for the 36 studies (analytic subsets applied; rows labelled `other` are outside the analytic subset) |
| `data/processed/count_audit.csv` | Evidence per audited candidate (54: integer fraction, chosen file, …) |
| `data/processed/screening_funnel.csv` | Stage counts |
| `data/processed/geo_reserve_*.csv` | Single-cell (73), model-system (64), peripheral (26), mixed-organism (24), non-integer-only (18), insufficient-n (12); `geo_reserve_fastq_only.csv` is empty — no contrast-passing candidate was FASTQ-only |
| `data/processed/manual_review.csv` | Manual adjudications (193 rows: human candidates/exclusions + all 144 animal queue series incl. 45 audit candidates) |

## Caveats

- Automated sample labels are heuristic; every human bulk-RNA-seq series
  (111) was also manually reviewed against its design/characteristics,
  and in the multi-species run every animal queue series (144) was
  manually adjudicated (epilepsy model vs vehicle/WT/sham/naive, brain
  tissue, ≥3v3 analytic subset) before count audit. Genetic-model
  inclusion required an epilepsy-framed model (induced seizure or
  established epilepsy gene/syndrome); generic knockout-vs-WT brain
  studies without an epilepsy contrast were excluded.
- Whole-organism animal samples (whole zebrafish/fly/larvae) fail the
  brain-tissue gate even when the genotype is an epilepsy model (e.g.
  GSE294284 cdkl5 zebrafish, 10 vs 10 whole fish) — only brain/head/
  neural-tissue samples pass. Mixed-organism series (24) are excluded
  even when a subset might be separable.
- The count audit sniffs the first ~600 rows of each candidate file;
  Step 2 must re-verify integers over the full matrix when loading.
- Sample-ID mapping quirks are recorded per study in `manual_review.csv`
  notes (e.g. GSE128300 `KK#-MRNA` columns, GSE213488 `s#` codes,
  GSE186334 guide files) — read them before Step 2 coding.
- Re-running `search` on a later date creates a new snapshot; the
  screening stages always use the latest snapshot.
