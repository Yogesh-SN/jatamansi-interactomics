# Direction-separated Robust Rank Aggregation (Stage 5, Step 3)

This directory contains the direction-separated Robust Rank Aggregation (RRA)
results for the disease-gene stage. Up-regulated and down-regulated lists were
aggregated **separately**; counts or ranks were never pooled across directions
or across studies.

## Inputs

Split from `../../stage2/top5_genes_human_symbol.csv` (164 reliable-human-
ortholog rows with a non-blank human symbol):

| Input | Rows | Studies | Unique symbols |
|---|---:|---:|---:|
| `../../stage2/top5_genes_human_symbol_up.csv` | 91 | 27 | 81 |
| `../../stage2/top5_genes_human_symbol_down.csv` | 73 | 29 | 69 |

- `../../stage2/deseq2_qc.csv` provides the per-study partial-list universe
  size `N` (`n_passing_expression_baseMean10`, genes passing `baseMean >= 10`).
- Symbols are unique within every study and direction; recurrence of the same
  symbol across different studies is expected and is what RRA aggregates.
- No symbols are blank or have whitespace/case inconsistencies. Each symbol
  maps to a single human Ensembl ortholog across all its rows.

## Method

- **Package:** official CRAN implementation
  `RobustRankAggreg` **1.2.1** (`rankMatrix()` and `aggregateRanks()`).
- **Script:** `disease_genes/scripts/run_rra.R` (`../../../../scripts/run_rra.R`
  relative to this directory).
- For each study and direction, symbols were ordered by their original
  within-study direction-specific top-5 rank. Because only symbols with a
  reliable human ortholog and symbol enter the RRA input, ranks were compacted
  to positions `1..k` within each study's mapped list.
- For each study list `i`, the rank universe was set to
  `N_i = n_passing_expression_baseMean10`. Genes not present in a partial list
  were assigned normalized rank `1` by
  `RobustRankAggreg::rankMatrix(glist, N = N_vec)`, as implemented by the
  package.
- `aggregateRanks(rmat = rmat, method = "RRA")` was run once for the up lists
  and once for the down lists with equal study weights, producing the
  package's corrected RRA p-value (`rra_score`, lower is stronger).
- Results are ordered by increasing `rra_score`, then decreasing `n_studies`,
  then symbol; `rra_rank` is the resulting deterministic rank.
- Symbols occurring in both directions are flagged (`mixed_direction`), and
  their opposite-direction source entries are retained.

## Results summary

| Direction | Studies | Input rows | Unique symbols | Recurrent (`K >= 2`) | `rra_score < 0.05` | `rra_score < 0.005` |
|---|---:|---:|---:|---:|---:|---:|
| Up | 27 | 91 | 81 | 8 | 26 | 8 |
| Down | 29 | 73 | 69 | 4 | 18 | 4 |

### Top RRA hits

**Up**

| Rank | Symbol | RRA score (p) | Studies |
|---:|---|---:|---:|
| 1 | CD5L | 1.10e-10 | 4 |
| 2 | TRH | 1.08e-05 | 2 |
| 3 | CPLX4 | 5.61e-05 | 2 |
| 4 | MMP9 | 2.24e-04 | 2 |
| 5 | IL1RN | 2.26e-04 | 2 |
| 6 | ESR1 | 2.43e-04 | 2 |
| 7 | SOCS3 | 2.69e-04 | 2 |
| 8 | SLC6A5 | 4.70e-04 | 2 |

**Down**

| Rank | Symbol | RRA score (p) | Studies |
|---:|---|---:|---:|
| 1 | OGN | 1.34e-05 | 2 |
| 2 | ALOX12B | 2.87e-04 | 2 |
| 3 | TTR | 8.02e-04 | 2 |
| 4 | ADAMTS9 | 1.19e-03 | 2 |

### Mixed-direction gene

**CARTPT** is the only symbol appearing in both directions:

- up in `GSE213393` (rank 4)
- down in `GSE186334` (rank 3)

It is flagged in `rra_up.csv` and `rra_down.csv` and listed with full source
metadata in `rra_mixed_direction.csv`. It should not be used as a
direction-specific core seed without explicit mixed-direction handling.

## Output files

| File | Rows | Contents |
|---|---:|---|
| `rra_up.csv` | 81 | RRA results for up-regulated symbols |
| `rra_down.csv` | 69 | RRA results for down-regulated symbols |
| `rra_mixed_direction.csv` | 2 | Input top-5 rows for symbols present in both directions |
| `rra_summary.csv` | 2 | Run summary per direction |
| `README.md` | - | This file |

### Columns in `rra_up.csv` / `rra_down.csv`

| Column | Meaning |
|---|---|
| `symbol` | Human gene symbol |
| `direction` | `up` or `down` |
| `rra_rank` | Deterministic rank within the direction (ascending `rra_score`) |
| `rra_score` | Corrected RRA p-value from `RobustRankAggreg` |
| `n_studies` | Number of studies with this symbol in the direction's input list |
| `studies` | Semicolon-separated study accessions supporting the symbol |
| `study_ranks` | Original within-study ranks formatted as `GSE:rank` |
| `mixed_direction` | `TRUE` if the symbol is also present in the opposite direction |
| `opposite_direction_sources` | Opposite-direction studies/ranks, if any |

`rra_mixed_direction.csv` retains the 14 columns of the Stage-2 human-symbol
top-5 table (GSE, organism, original gene ID, human ortholog, symbol,
direction, rank, shrunken/MLE log2 fold changes, padj, baseMean, sample sizes
and model class).

`rra_summary.csv` contains `direction`, `n_studies`, `n_input_rows`,
`n_unique_symbols`, `n_recurrent_k2`, `n_rra_score_lt_0_05`,
`n_rra_score_lt_0_005`, `n_mixed_direction`, `rra_package_version` and
`universe_N_source`.

## Caveats

- Each input list is a **partial top-5 list** after strict DESeq2 thresholds
  and reliable-human-ortholog filtering, not a genome-wide ranking. RRA
  p-values depend strongly on the specified universe `N`; here `N` is the
  study's expressed-gene universe (`baseMean >= 10`), matching the eligibility
  filter used before top-5 selection.
- Short lists (many studies contribute 1–3 mapped symbols) make single-study
  symbols receive relatively modest RRA scores; recurrent, top-ranked symbols
  dominate the top of the ranking.
- RRA scores are the official package output and were not recomputed with a
  different `N` or `topCutoff`. No seed shortlist has been finalized in this
  directory; core-seed selection is a downstream step.

## Reproduce

From the repository root, with R and `RobustRankAggreg` installed:

```bash
Rscript -e 'install.packages("RobustRankAggreg", repos="https://cloud.r-project.org")'  # once
Rscript disease_genes/scripts/run_rra.R up
Rscript disease_genes/scripts/run_rra.R down
```

Alternatively `Rscript disease_genes/scripts/run_rra.R all` runs both directions
separately and writes/updates the same files.
