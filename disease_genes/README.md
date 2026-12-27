# Disease genes — GEO epilepsy RNA-seq (stage 5)

Stage 5 of the *Nardostachys jatamansi* interactomics workflow identifies
epilepsy-associated human genes from independent public RNA-seq studies.
Work is split into the GEO screening step (Step 1, complete), per-study
differential expression with stable-ID/ortholog mapping (Step 2, complete),
and cross-study recurrence / network prioritisation (RRA, STRING and
cytoHubba — planned, not yet run).

## Current status

| Step | Scope | Status |
|---|---|---|
| 1 | GEO "Epilepsy" screening: 650 Series → 36 included primary studies with audited raw integer counts | ✅ Complete |
| 2 | Per-study count preparation, stable-ID/human-ortholog mapping, independent DESeq2, top-5 up/down extraction, volcano plots | ✅ Complete — 35/35 analysable studies (GSE329414 excluded) |
| 3 | Direction-separated RRA across studies, 5–10 core seed genes total | ⬜ Planned |
| 4 | STRING human `9606` seed-only network at `required_score=0.700`, first-shell expansion | ⬜ Planned |
| 5 | cytoHubba-style MCC/DMNC (plus Degree/Betweenness support) on expanded network | ⬜ Planned |

Snapshots: screening 2026-12-23/24; Step 2 prepared and analysed 2026-12-27
(R DESeq2 run elapsed ≈ 1259 s, peak RSS ≈ 1.8 GB).

## Included studies and analytic subsets

Step 1 started from the broad GEO Datasets query `Epilepsy[All Fields]`
(650 Series) and retained single-organism, bulk RNA-seq, brain/neural-tissue
studies with an epilepsy-vs-control contrast of ≥3 vs ≥3 and downloadable
raw integer counts: **36 primary studies** (7 human, 20 mouse, 7 rat,
1 zebrafish, 1 *Xenopus laevis*). Full screening funnel, excluded reasons,
audit evidence and Step 1 caveats are in
[`reports/step1_summary.md`](reports/step1_summary.md) and
`data/processed/geo_epilepsy_screening.csv`.

For Step 2, **35 of the 36** studies were analysable. **GSE329414 was
excluded** because its submitted count file is byte-identical to GSE328106
and maps to GSE328106 library/sample names rather than GSE329414 GSMs, with
no alternative processed count file. The exclusion is recorded in
`data/processed/stage2/excluded_studies.csv`.

Total analytic sample set after per-study subsetting: **500 samples**
(284 case / 216 control across 35 studies). The included organisms and design
classes are:

- Mouse: 19 studies; human: 7; rat: 7; zebrafish: 1; *Xenopus laevis*: 1.
- `~ condition`: 26 studies; `~ sex + condition`: 3; `~ time + condition`: 3;
  `~ tag + strain + condition`: 1; `~ condition + batch`: 1;
  `~ hemisphere + condition`: 1.

## Repository layout for Stage 5

```
disease_genes/
├── README.md                       # this file
├── requirements.txt                # Python dependencies for Step 1 scripts
├── scripts/
│   ├── geo_step1_screening.py      # Step 1 GEO search/screen/audit/finalize
│   ├── prepare_counts.py           # Step 2: 35 per-study count loaders + manifests
│   ├── fetch_gene_assembly.py      # Ensembl primary-assembly metadata fetch
│   ├── stage2_refs.py              # reference caches + ID/ortholog helpers
│   ├── build_id_maps.py            # Step 2: stable-ID + human ortholog mapping
│   └── run_deseq2.R                # Step 2: DESeq2, top-5, collision log, volcano plots
├── data/
│   ├── raw/                        # GEO search snapshot; raw downloads/references removed after processing
│   └── processed/
│       ├── geo_*.csv, manual_review.csv, count_audit.csv, sample_metadata_included.csv
│       └── stage2/                 # Step 2 inputs, mappings and result tables
└── reports/
    └── step1_summary.md            # Step 1 screening report
```

Raw GEO downloads and reference caches live under `data/raw/` and are large,
regenerable local reference inputs. Step 2 analysis tables are under
`data/processed/stage2/`.

## Step 2 workflow

### 1. Per-study count matrices and design manifest

`scripts/prepare_counts.py` contains one explicit loader per study and writes
prepared raw integer matrices (genes × selected analytic samples) under
`data/processed/stage2/counts/<GSE>.tsv.gz`. Each matrix has an
`original_gene_id` column plus raw integer counts. No counts are pooled or
normalised across studies, and no study outside the audited analytic subset
is mixed in.

Per-sample metadata are in `stage2/sample_manifest.csv` with columns
`accession, gsm, sample_id, source_column, group, condition, tag, strain,
batch, time, hemisphere, sex, subject, mapping_note`. The column order of
each count matrix matches the corresponding manifest rows.

The adjudicated design and sample sizes for each study are recorded in
`stage2/design_manifest.csv` (columns `accession, organism, design_class,
design_formula, n_case, n_control, rationale, caveats`) and summarised in
`stage2/deseq2_qc.csv`. All design matrices were checked for full rank
before DESeq2 fitting.

### 2. Stable-ID conversion and human one-to-one ortholog mapping

`scripts/stage2_refs.py` loads cached Ensembl release 116 gene tables,
BioMart one-to-one homolog tables and study-specific bridges. Human, mouse,
rat and zebrafish symbol/Entrez ambiguity checks use **primary-assembly**
chromosome/scaffold gene maps (`*_assembly.tsv`, fetched by
`fetch_gene_assembly.py`) to avoid false ambiguity from patch/haplotype
duplicates. Stable Ensembl IDs are the mapping backbone; symbols are used
only for ID conversion/fallback and are never the primary ortholog key.

Reliability rules:

- **Human**: current stable Ensembl ID maps to itself (`ortholog_type=self`).
  Non-Ensembl human source IDs are converted to current stable Ensembl IDs
  using primary-assembly symbol/Entrez maps where unambiguous.
- **Mouse / rat / zebrafish**: current species stable Ensembl ID required;
  human ortholog requires BioMart `ortholog_one2one` and reliable
  one-to-one confidence (confidence `1`). One-to-one entries with
  confidence `0` are retained as non-reliable annotations only.
- **Xenopus laevis** (GSE312492): Ensembl release 116 has no *X. laevis*
  gene set; row IDs are Xenbase `*.L`/`*.S` symbols. Mapping uses Xenbase
  XL10.1 human orthologs (Entrez-first, then unique symbol fallback) and is
  flagged accordingly.
- **Rat legacy IDs**: GSE50079 transcript IDs are mapped via the Rnor3.4
  release-69 GTF, retaining stable rat genes where possible and using a
  documented old-symbol→current-symbol bridge for retired IDs. GSE75120 and
  GSE75402 RefSeq/`UNMAPPED` identifiers are mapped via rat RefSeq tables plus
  UCSC `rn5`/`rn6` `refGene` symbol bridges; multiple accessions collapsing
  to the same current rat gene are summed by count and documented.
- **Zebrafish Lawson IDs** (GSE275235): `LL...` identifiers are converted via
  the Lawson v4.3 gene-information table to Ensembl zebrafish IDs where
  available; LL IDs without an Ensembl link or without a confident human
  one-to-one ortholog remain unmapped.
- **Ambiguity/unmappable IDs**: conversion ambiguities and failures are
  recorded in `stage2/id_mapping_issues.csv`; per-study summaries and
  full row-level mappings are in `stage2/id_mapping_summary.csv` and
  `stage2/maps/<GSE>.tsv.gz` (the combined `id_map_all.tsv.gz` convenience
  table is regenerable from `build_id_maps.py` and is kept local/untracked).

Across the 35 prepared studies there are **1,480,052** prepared gene rows.
After mapping, genes with a reliable human ortholog enter the cross-species
recurrence pool; genes without a reliable ortholog remain in their per-study
top-5 table (with blank human fields) and full DESeq2 table but do **not**
enter cross-species scoring.

### 3. Independent per-study DESeq2

`scripts/run_deseq2.R` fits each study separately from its prepared counts
and justified design formula (never pooled counts or cross-study
normalisation). For each study:

1. Build `DESeqDataSetFromMatrix` with `condition` releveled to `control`
   (case = `case`, control = `control`) and the study-specific formula from
   `design_manifest.csv`.
2. Run `DESeq()` with default median-of-ratios size factors.
3. Extract the epilepsy-vs-control contrast with
   `results(contrast = c("condition", "case", "control"), alpha = 0.005)`.
4. Shrink fold changes with `lfcShrink(type = "apeglm", res = res_mle)`
   using the study's `condition_case_vs_control` coefficient.
5. Apply the fixed expression filter **`baseMean >= 10`**.
6. Retain genes with **BH `padj < 0.005`** and
   **`|shrunken log2FC| >= 1`** (`padj` is the BH-adjusted value returned
   from the `alpha = 0.005` MLE results; `lfcShrink` with `res=` preserves
   those p-values/padj while shrinking LFCs).
7. Classify direction as `up` (`log2FC_shrunk > 0`) or `down`
   (`log2FC_shrunk < 0`); selected genes are assigned `top5_raw_rank`
   1–5 separately per direction.
8. Rank within each direction by decreasing `|log2FC_shrunk|`, tie-break by
   increasing `padj`, then decreasing `baseMean`, then `original_gene_id`.
9. Select the top 5 up + top 5 down per study; if fewer than 5 pass, keep
   only those that pass. Thresholds are **never relaxed**.
10. For genes with a reliable human symbol, resolve within-study,
    within-direction symbol collisions by keeping the stronger-ranked gene
    and recording the dropped gene in `stage2/ortholog_collisions.csv`.
    (No collisions occurred in the current 35-study run.)

Thresholds are fixed at `baseMean >= 10`, `padj < 0.005`, and shrunken
`|log2FC| >= 1`.

### 4. Top-5 table columns

Each `stage2/top5_all/<GSE>_top5_all.csv` and the combined
`stage2/top5_genes_all.csv` use exactly these columns. The current
`stage2/top5_genes_all.csv` contains all **277** selected rows (including
entries without a reliable human ortholog); the filtered downstream table
`stage2/top5_genes_human_symbol.csv` contains the **164** rows that have a
reliable human ortholog plus a human symbol.

| Column | Meaning |
|---|---|
| `GSE` | GEO Series accession |
| `organism` | Source organism |
| `original_gene_id` | Original ID from the prepared count matrix |
| `human_ortholog` | Reliable human Ensembl stable ID (blank if none) |
| `symbol` | Human HGNC/Ensembl symbol (blank if no reliable ortholog/symbol) |
| `direction` | `up` or `down` (case vs control) |
| `rank` | Direction-specific selected rank |
| `log2FC_shrunk` | apeglm shrunken log2 fold change |
| `log2FC_MLE` | Unshrunken DESeq2 MLE log2 fold change |
| `padj` | BH-adjusted p-value from the MLE contrast at alpha = 0.005 |
| `baseMean` | Mean normalised count across samples |
| `n_case` / `n_control` | Analytic sample sizes for that study |
| `model_class` | Design class from `design_manifest.csv` |

Full per-study DESeq2 tables are written to
`stage2/deseq2/<GSE>_full_results.tsv.gz`, retaining every tested gene with
stable ID, ortholog metadata, baseMean, MLE and shrunken LFC/SE, p-value/padj,
filter flags (`pass_expression_filter`, `pass_padj`, `pass_lfc`), direction,
top-5 raw rank, and selection/collision flags.

### 5. Volcano plots

For every study, `run_deseq2.R` writes
`stage2/volcano/<GSE>_volcano.pdf` and `.png`:

- x = `log2FC_shrunk` (case vs control)
- y = `-log10(padj)` (non-missing padj values)
- dashed threshold lines at `log2FC = -1`, `log2FC = +1` and
  `padj = 0.005` (`-log10(padj) ≈ 2.301`)
- red = up passing thresholds, blue = down passing thresholds, grey = other
- selected top-5 genes are labelled with human symbol, or original gene ID
  if no reliable human symbol exists.

Plots are diagnostic visualisations; the tables are authoritative.

## Step 2 key results

- **35/35** full DESeq2 result tables produced.
- **35/35** per-study top-5 tables and **35 PDF + 35 PNG** volcano plots.
- Combined `stage2/top5_genes_all.csv`: **277 rows** from **32 contributing
  studies** — **142 up**, **135 down**.
- Filtered `stage2/top5_genes_human_symbol.csv`: **164 rows** with a reliable
  human ortholog and human symbol (for cross-study RRA); one additional
  reliable-ortholog row (`GSE128300` `ENSG00000236494`) lacks a human symbol
  and remains only in the full 277-row table.
- **3 studies contributed no top genes** under strict thresholds:
  GSE112627, GSE75120, GSE75402.
- **165/277** top-gene rows have a reliable human ortholog; **112/277** lack
  one and are excluded from cross-species scoring (retained in full and
  top-5 tables with blank human fields).
- Among mapped top genes: **149 unique human symbols**; **13 symbols recur
  in ≥2 studies** (including CARTPT in both up and down directions, which
  must be flagged/filtered as mixed-direction in Step 3).
- **0 collisions** between different original IDs mapping to the same human
  symbol within the same study and direction (`ortholog_collisions.csv`
  currently has header only).
- Top-gene coverage per study and threshold counts are in
  `stage2/deseq2_qc.csv`; cases where fewer than 10 genes passed are listed
  below.

### Per-study analysis summary

| GSE | Organism | Design | Case | Control | Input genes | padj<0.005 (expr-pass) | Selected up/down |
|---|---|---|---:|---:|---:|---:|---:|
| GSE112627 | Mus musculus | `~ tag + strain + condition` | 14 | 11 | 24,421 | 1 | 0/0 |
| GSE128300 | Homo sapiens | `~ condition` | 20 | 8 | 63,677 | 243 | 5/5 |
| GSE128573 | Mus musculus | `~ condition` | 4 | 4 | 23,159 | 7 | 2/2 |
| GSE133554 | Mus musculus | `~ condition` | 6 | 5 | 55,450 | 1,214 | 5/5 |
| GSE138100 | Mus musculus | `~ condition` | 3 | 3 | 53,379 | 267 | 5/5 |
| GSE138370 | Mus musculus | `~ condition` | 3 | 3 | 54,838 | 805 | 5/5 |
| GSE139914 | Homo sapiens | `~ condition` | 8 | 12 | 19,776 | 508 | 5/5 |
| GSE143555 | Rattus norvegicus | `~ condition` | 3 | 3 | 32,667 | 135 | 5/5 |
| GSE153976 | Mus musculus | `~ condition` | 3 | 3 | 53,379 | 216 | 5/5 |
| GSE164306 | Mus musculus | `~ condition` | 4 | 4 | 55,385 | 2,338 | 5/5 |
| GSE168375 | Homo sapiens | `~ condition + batch` | 31 | 12 | 58,307 | 18 | 3/2 |
| GSE169481 | Mus musculus | `~ sex + condition` | 4 | 5 | 23,669 | 11 | 0/2 |
| GSE173311 | Mus musculus | `~ condition` | 3 | 3 | 53,470 | 25 | 5/3 |
| GSE173885 | Rattus norvegicus | `~ condition` | 3 | 4 | 32,895 | 67 | 5/5 |
| GSE186334 | Homo sapiens | `~ condition` | 6 | 6 | 63,111 | 74 | 5/5 |
| GSE198756 | Rattus norvegicus | `~ condition` | 8 | 8 | 32,586 | 796 | 5/5 |
| GSE213393 | Mus musculus | `~ time + condition` | 12 | 12 | 55,357 | 9,114 | 5/5 |
| GSE213488 | Homo sapiens | `~ condition` | 13 | 4 | 58,399 | 90 | 5/5 |
| GSE215425 | Mus musculus | `~ sex + condition` | 5 | 5 | 55,010 | 51 | 5/4 |
| GSE223740 | Mus musculus | `~ hemisphere + condition` | 9 | 10 | 21,975 | 35 | 1/0 |
| GSE241219 | Mus musculus | `~ time + condition` | 15 | 9 | 18,647 | 5,652 | 5/5 |
| GSE246519 | Mus musculus | `~ condition` | 3 | 3 | 45,777 | 1,395 | 5/5 |
| GSE264537 | Mus musculus | `~ condition` | 4 | 4 | 49,315 | 32 | 5/1 |
| GSE272142 | Homo sapiens | `~ condition` | 6 | 6 | 83,076 | 82 | 5/5 |
| GSE275235 | Danio rerio | `~ condition` | 3 | 3 | 27,253 | 6,136 | 5/5 |
| GSE287823 | Rattus norvegicus | `~ condition` | 4 | 4 | 17,455 | 882 | 5/5 |
| GSE299376 | Mus musculus | `~ condition` | 4 | 3 | 43,346 | 1,046 | 5/5 |
| GSE310367 | Homo sapiens | `~ condition` | 35 | 14 | 60,591 | 1,522 | 5/5 |
| GSE312492 | Xenopus laevis | `~ condition` | 5 | 5 | 26,807 | 5,235 | 5/5 |
| GSE319769 | Mus musculus | `~ time + condition` | 18 | 18 | 56,416 | 9,735 | 5/5 |
| GSE328106 | Mus musculus | `~ condition` | 7 | 4 | 24,411 | 4 | 2/1 |
| GSE349370 | Mus musculus | `~ sex + condition` | 5 | 5 | 40,177 | 77 | 4/5 |
| GSE50079 | Rattus norvegicus | `~ condition` | 3 | 3 | 31,786 | 239 | 5/5 |
| GSE75120 | Rattus norvegicus | `~ condition` | 5 | 5 | 32,043 | 0 | 0/0 |
| GSE75402 | Rattus norvegicus | `~ condition` | 5 | 5 | 32,042 | 0 | 0/0 |

`Selected up/down` is after the fixed thresholds and within-direction symbol
collision rule; `padj<0.005 (expr-pass)` counts genes with `padj < 0.005`
among those passing `baseMean >= 10` (before the LFC threshold).

## Step 2 outputs (under `data/processed/stage2/`)

| Path | Contents |
|---|---|
| `counts/<GSE>.tsv.gz` | 35 prepared raw-count matrices (original_gene_id + selected analytic samples) |
| `annotations/<GSE>.tsv.gz` | source annotation tables for studies whose source IDs needed symbol/Entrez metadata (5 studies) |
| `sample_manifest.csv` | 500 analytic sample rows: GSM, sample ID, source column, group/condition and design covariates |
| `design_manifest.csv` | 35 rows: organism, design class/formula, n_case/n_control, rationale, caveats |
| `prepare_qc.csv` | row/sample/group counts and loader QC per study |
| `excluded_studies.csv` | GSE329414 exclusion evidence |
| `maps/<GSE>.tsv.gz` | per-study row-level stable-ID and human ortholog mapping |
| `id_mapping_issues.csv` | conversion/ortholog issue counts with example IDs |
| `deseq2/<GSE>_full_results.tsv.gz` | full DESeq2 results for all tested genes per study (large local output, gitignored) |
| `top5_all/<GSE>_top5_all.csv` | per-study selected top-5 up + top-5 down table (all 277 entries across studies) |
| `top5_genes_all.csv` | combined 277-row top-gene table across studies |
| `top5_genes_human_symbol.csv` | filtered combined 164-row table with reliable human ortholog + human symbol |
| `deseq2_qc.csv` | per-study sample sizes, design, pass counts, selected counts, mapping counts |
| `ortholog_collisions.csv` | any same-study/same-direction human-symbol collisions dropped |
| `volcano/<GSE>_volcano.{pdf,png}` | per-study volcano plots (kept local, gitignored) |

Large local Step-2 outputs (`annotations/`, `counts/`, `maps/`, `deseq2/`,
`volcano/` and regenerable `id_map_all.tsv.gz`) are intentionally gitignored;
the committed outputs are scripts plus compact tables/manifests/summaries.
Raw GEO and reference caches under `data/raw/` were removed after Step 2
completion and can be re-downloaded/regenerated when rerunning the pipeline.

## Study-specific caveats to carry forward

- **GSE329414**: excluded before analysis; byte-identical/misassigned count
  file to GSE328106, documented in `excluded_studies.csv`.
- **GSE112627**: P24 129-sample labels follow internal tar filenames
  (`129KO` cases, `129WT` controls), not the swapped GEO titles/characteristics;
  DESeq2 corroborates lower *Scn1a* in the KO-labelled files. No gene passes
  `padj < 0.005` and `|shrunken log2FC| >= 1`.
- **GSE223740**: hemisphere samples create pseudoreplication that DESeq2
  cannot model as random effects; a hemisphere covariate is included and the
  design is flagged in `design_manifest.csv`. Only 1 gene passes thresholds.
- **GSE186334**: uses only the `Cx_cyt_CTLvsW0` integer table (6 controls vs
  6 mTLE non-HS cases), superseding the broader Step 1 46-vs-22 description;
  duplicate `CTL`/`W0` column labels assigned by guide-file order.
- **GSE169481**: analytic subset is 4 HT cases vs 5 WT controls (2 KO
  excluded); duplicate `1-Mar`/`2-Mar` rows were summed within matrix before
  intersection merge (23,669 shared genes).
- **GSE264537**: analytic subset is 4 KO.SD vs 4 WT.SD; GSMs are mapped
  positionally by within-genotype matrix column order (documented in
  `sample_manifest.csv`).
- **GSE139914**: `~ condition` only because batch is fully confounded (case
  batch 2 vs control batch 1); design caveat documented.
- **GSE168375 / GSE349370 / GSE169481**: `~ condition + batch` or
  `~ sex + condition` designs; all full rank, with unbalanced sex/batch
  distributions recorded in the manifest.
- **GSE75120 / GSE75402**: 17,771 rows map to 16,872 current rat genes;
  14,272/14,271 rows remain unconverted (14,247/14,246 unmapped RefSeq rows
  plus 25 ambiguity rows, ≈44.5% of submitted rows). Those rows remain in the
  DESeq2 input/full result tables without a human ortholog and do not enter
  cross-species scoring. Neither study has a gene passing the strict
  threshold combination.
- **Mapping gaps**: 112/277 selected top rows lack a reliable human ortholog,
  including all 10 top rows in GSE198756 and all 10 in GSE275235 (retired rat
  Ensembl IDs or zebrafish LL/Ensembl genes without a current one-to-one
  human ortholog). These remain in per-study outputs for transparency.
- **Design drop-outs with fewer than 10 selected genes** are expected under
  the fixed thresholds (see per-study table above); thresholds were not
  relaxed.

## How to reproduce Step 2

From the repository root (use the repo virtual environment for Python and
system `Rscript` with DESeq2/apeglm/ggplot2 installed):

```bash
# 1. Prepare 35 per-study count matrices + manifests + annotations
.venv/bin/python disease_genes/scripts/prepare_counts.py

# 2. Fetch primary-assembly metadata used for symbol/Entrez disambiguation
.venv/bin/python disease_genes/scripts/fetch_gene_assembly.py

# 3. Build stable-ID + human ortholog maps for all prepared studies
.venv/bin/python disease_genes/scripts/build_id_maps.py

# 4. Run independent DESeq2, write full results, top-5 tables and volcano plots
Rscript disease_genes/scripts/run_deseq2.R
```

`run_deseq2.R` optionally accepts one or more accessions to rerun only those
studies (for example `Rscript disease_genes/scripts/run_deseq2.R GSE138100`);
with no arguments it runs all 35 studies in `design_manifest.csv` and
collates `top5_genes_all.csv`, `top5_genes_human_symbol.csv`,
`deseq2_qc.csv` and `ortholog_collisions.csv`.
Step 2 Python scripts require `pandas` (and `requests`/`openpyxl` for GEO
metadata helpers); Step 2 R packages are `DESeq2`, `apeglm` and `ggplot2`.

## Next steps (not yet implemented)

1. **Direction-separated RRA**: aggregate ranked top-5 up and top-5 down
   human-symbol lists separately across studies using RRA (Kolde et al.
   2012, *Bioinformatics* 28:573–580), retaining study counts as descriptive
   support; flag/filter mixed-direction genes (currently CARTPT).
2. **Core seeds**: select **5–10 core seed genes total** (not per direction)
   from the union of up/down RRA results; carry direction and supporting
   studies.
3. **STRING expansion**: query human `9606` at `required_score=0.700`
   seed-only, then add first-shell neighbours (target ~10–20 nodes, no second
   shell); keep seed vs expanded flags and export edges/nodes.
4. **cytoHubba prioritisation**: compute MCC and DMNC as primary rankings
   plus Degree and Betweenness as supporting measures on the expanded
   network; report both all-node and seed-only views.

## Activity logging

Every substantial stage step is recorded in `../activity_log.csv` using
`../log_activity.py` (helper auto-commits/pushes only the listed files).
