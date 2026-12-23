# GEO Step 1 screening summary — Epilepsy

- Snapshot: 2026-12-23T17:23:16.450141+05:30 | query: `Epilepsy[All Fields] AND gse[Entry Type]`
- Broad `Epilepsy[All Fields]` (all entry types): 4544 hits
- Series (GSE) retrieved: 650
- **INCLUDE_PRIMARY: 7 studies**

## Funnel

| Stage | n remaining | n removed |
|---|---|---|
| S0_geo_search_all_entry_types | 4544 |  |
| S1_series_gse_epilepsy | 650 |  |
| human_only | 294 | 356 |
| hts_expression_assay | 155 | 139 |
| bulk_rnaseq_no_singlecell_final | 101 | 54 |
| brain_tissue_model_ok | 41 | 60 |
| contrast_ge3v3_ok | 9 | 32 |
| raw_integer_counts_ok | 7 | 2 |

## Included primary studies

| GSE | Title | Case/control (analytic subset) | Count source | Stratum |
|---|---|---|---|---|
| GSE128300 | Transcriptomes distinguish human FCD subtypes | 20 vs 8 | GSE128300_RNAstrandedRev_simp_2019.mx.txt.gz (PASS) | resected_brain_tissue_homogenate |
| GSE139914 | The genomic underpinnings of oscillatory biomarkers supporting success | 8 vs 12 | GSE139914_Within_Subject_RawCounts.txt.gz (PASS) | postmortem_BA38_subset_only |
| GSE168375 | Human Astrocytes Exhibit Tumor Microenvironment, Age- and Sex-Related  | 31 vs 12 | GSE168375_RAW.tar::GSM5137502_BC1_2.counts.txt.gz (PASS_PER_SAMPLE_FILES) | immunopanned_cortical_astrocytes |
| GSE186334 | Compartment-specific total RNA profile of Hippocampal and Cortical cel | 46 vs 22 | GSE186334_Cx_cyt_CTLvsW0_countTable_edgeR.txt.gz (PASS_GUIDE_MAPPED) | fractionated_nuclear_cytoplasmic_cortex_hippocampus |
| GSE213488 | Transcriptome analyses of the cortex and white matter of focal cortica | 13 vs 4 | GSE213488_grey_matter_count.csv.gz (PASS) | frontal_lobe_grey_matter |
| GSE272142 | Genome‑wideBrain DNAMethylationandGeneExpression Patterns Unravel Epig | 6 vs 6 | GSE272142_genes.rawcount.anno.xlsx (PASS) | dentate_gyrus_tissue |
| GSE310367 | Brain Molecular Mechanisms in Rasmussen Encephalitis | 35 vs 14 | GSE310367_RAW.tar::GSM9294683_RE001.counts.rev.txt.gz (PASS_PER_SAMPLE_FILES) | frozen_brain_tissue |

## Exclusion reasons (all 650 GSE)

| Reason | n |
|---|---|
| EXCL_NON_HUMAN | 336 |
| EXCL_MICROARRAY | 58 |
| EXCL_SINGLE_CELL | 54 |
| EXCL_MODEL_SYSTEM | 45 |
| EXCL_METHYLATION_ASSAY | 31 |
| EXCL_MIXED_ORGANISM | 20 |
| EXCL_GENOTYPING_ASSAY | 17 |
| EXCL_NON_EXPRESSION_ASSAY | 15 |
| EXCL_NON_BRAIN_TISSUE | 15 |
| EXCL_NO_CONTRAST | 11 |
| EXCL_NO_CONTROL | 11 |
| EXCL_NONCODING_RNA_ONLY | 10 |
| EXCL_CHIP_BINDING_ASSAY | 6 |
| EXCL_CONTRAST_FETAL_VS_ADULT | 4 |
| EXCL_INSUFFICIENT_N | 3 |
| EXCL_RTPCR_ONLY | 2 |
| EXCL_NONINTEGER_OR_NORMALIZED_ONLY | 2 |
| EXCL_SUPERSERIES_DUPLICATE | 1 |
| EXCL_CONTRAST_CONTROL_IS_EPILEPTIC_HS | 1 |
| EXCL_CONTRAST_EPILEPSY_AS_CONTROL_SOURCE | 1 |

Reconciliation: 7 included + 643 excluded = 650 (expected 650).

## Caveats

- Automated labels are heuristic; borderline series were manually adjudicated in `manual_review.csv`.
- Count audit sniffs up to ~600 rows of each candidate file; full-file integer checks are done in Step 2 when matrices are loaded.
- Per-sample count files (tar) and guide-mapped tables are flagged in `audit_reason`/`analytic_stratum` for Step 2 handling.
- Reserve lists (`geo_reserve_*.csv`) retain FASTQ-only, single-cell, animal, model-system, peripheral and normalised-only studies with reason codes.
