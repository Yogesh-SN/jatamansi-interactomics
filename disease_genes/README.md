# Disease genes — GEO Step 1 screening (Epilepsy)

Step 1 of the planned disease-target pipeline (see root `README.md`):
search GEO Datasets with the broad term **"Epilepsy"**, then keep only
studies that can be reanalysed with DESeq2 from raw counts —

> **human + bulk RNA-seq expression + epilepsy-vs-control contrast
> (≥3 vs ≥3 in the analytic subset) + downloadable raw integer counts.**

Microarray, methylation/ChIP/other assays, TPM/FPKM/normalised-only,
single-cell, animal-only, cell-model/organoid, peripheral-tissue and
FASTQ-only-in-SRA studies are excluded at this stage (most are kept in
labelled reserve lists, not deleted).

## Result (snapshot 2026-12-23)

- Broad search `Epilepsy[All Fields]` (all entry types): **4,544 hits**
- Series-level search `Epilepsy[All Fields] AND gse[Entry Type]`: **650 GSE**
- Funnel: 650 → human-only 294 → HTS-expression 155 → bulk (no single-cell) 101
  → brain tissue / non-model 41 → contrast ≥3v3 9 → **raw integer counts 7**

### Included primary studies (7)

| GSE | Analytic subset (case vs control) | Count source (audited) |
|---|---|---|
| GSE128300 | FCD + HS-epilepsy resected brain, 20 vs 8 non-epilepsy | `*_RNAstrandedRev_simp_2019.mx.txt.gz` (ENSG integers) |
| GSE139914 | Post-mortem BA38 only, 8 vs 12 (resected "healthy" = epilepsy-surgery tissue, excluded by subset) | `*_Within_Subject_RawCounts.txt.gz` (HTSeq symbol counts) |
| GSE168375 | Immunopanned cortical astrocytes, 31 vs 12 (peritumor unlabelled) | per-sample `*.counts.txt.gz` in `*_RAW.tar` |
| GSE186334 | mTLE cortex/hippocampus fractions, 46 vs 22; per-contrast guide-mapped tables — Step 2 must pick one table | `*_Cx_cyt_CTLvsW0_countTable_edgeR.txt.gz` + `guide_*` |
| GSE213488 | FCD II frontal-lobe **grey matter**, 13 vs 4 autopsy controls | `*_grey_matter_count.csv.gz` |
| GSE272142 | MTLE dentate gyrus, 6 vs 6 | `*_genes.rawcount.anno.xlsx` |
| GSE310367 | Rasmussen encephalitis + non-RE epilepsy brain, 35 vs 14 autopsy controls | per-sample `*.counts.rev.txt.gz` in `*_RAW.tar` |

Two contrast-passing studies failed the count audit and are reserves:
GSE190451 (float/TPM-like values, integer fraction 0.06) and the large
GSE256068 (log-like floats incl. negatives despite a file named
`raw_data.csv.gz`, integer fraction 0.0). GSE140393 looks bulk by
metadata but its RAW.tar holds 10x single-cell triplets — excluded as
single-cell. Other instructive traps caught manually: GSE128301
(SuperSeries duplicate of GSE128300), GSE252323 ("control" tissue is
hippocampal-sclerosis epileptic tissue), GSE80338 (epilepsy tissue is
the *control* source vs GBM).

Full per-GSE decisions/reasons: `data/processed/geo_epilepsy_screening.csv`
(650 rows, reconciles: 7 included + 643 excluded). See
`reports/step1_summary.md`.

## How to run

Uses the repo venv (same `requests`/`openpyxl` as the root requirements):

```bash
.venv/bin/python disease_genes/scripts/geo_step1_screening.py search        # E-utilities snapshot -> data/raw/geo_search_<date>.json + geo_esummary.csv
.venv/bin/python disease_genes/scripts/geo_step1_screening.py fetch-soft    # family SOFT for human HTS candidates (cached in data/raw/geo_soft/, gitignored) -> geo_soft_index.csv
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
| `data/processed/geo_included_primary.csv` | The 7 Step-2 input studies (with audit/manual fields) |
| `data/processed/sample_metadata_included.csv` | Per-sample group labels for the 7 studies (analytic subsets applied) |
| `data/processed/count_audit.csv` | Evidence per audited candidate (integer fraction, chosen file, …) |
| `data/processed/screening_funnel.csv` | Stage counts |
| `data/processed/geo_reserve_*.csv` | Single-cell (54), animal (356), model-system (45), peripheral (15), insufficient-n (3), non-integer-only (2); `geo_reserve_fastq_only.csv` is empty — no contrast-passing candidate was FASTQ-only |
| `data/processed/manual_review.csv` | Human adjudications (9 audit candidates, ~40 specific exclusions) |

## Caveats

- Automated sample labels are heuristic; every human bulk-RNA-seq series
  (111) was also manually reviewed against its design/characteristics.
- The count audit sniffs the first ~600 rows of each candidate file;
  Step 2 must re-verify integers over the full matrix when loading.
- Sample-ID mapping quirks are recorded per study in `manual_review.csv`
  notes (e.g. GSE128300 `KK#-MRNA` columns, GSE213488 `s#` codes,
  GSE186334 guide files) — read them before Step 2 coding.
- Re-running `search` on a later date creates a new snapshot; the
  screening stages always use the latest snapshot.
