# GEO Step 1 screening summary — Epilepsy

- Snapshot: 2026-12-23T17:23:16.450141+05:30 | query: `Epilepsy[All Fields] AND gse[Entry Type]`
- Broad `Epilepsy[All Fields]` (all entry types): 4544 hits
- Series (GSE) retrieved: 650
- **INCLUDE_PRIMARY: 36 studies**

## Funnel

| Stage | n remaining | n removed |
|---|---|---|
| S0_geo_search_all_entry_types | 4544 |  |
| S1_series_gse_epilepsy | 650 |  |
| eligible_single_organism | 626 | 24 |
| hts_expression_assay | 325 | 301 |
| bulk_rnaseq_no_singlecell_final | 248 | 77 |
| brain_tissue_model_ok | 158 | 90 |
| contrast_ge3v3_ok | 54 | 104 |
| raw_integer_counts_ok | 36 | 18 |

## Included primary studies

| GSE | Organism | Title | Case/control (analytic subset) | Count source | Stratum |
|---|---|---|---|---|---|
| GSE112627 | Mus musculus | RNA-seq analysis of Scn1+/- Dravet mice on susceptible and resistant s | 14 vs 11 | GSE112627_RAW.tar::GSM3074527_htseq-count_on_data_P24_F1KOSz_1.tab.gz (PASS_PER_SAMPLE_FILES) | Scn1a_Dravet_hippocampus_P14P24 |
| GSE128300 | Homo sapiens | Transcriptomes distinguish human FCD subtypes | 20 vs 8 | GSE128300_RNAstrandedRev_simp_2019.mx.txt.gz (PASS) | resected_brain_tissue_homogenate |
| GSE128573 | Mus musculus | Differential gene expression in postnatal day 10 Scn1b+/+ vs. Scn1b -/ | 4 vs 4 | GSE128573_htseq_rawCounts.txt.gz (PASS) | Scn1b_KO_cortical_layer6_P10 |
| GSE133554 | Mus musculus | CRISPRa-mediated Kcna1 upregulation decreases neuronal excitability an | 6 vs 5 | GSE133554_RAW.tar::GSM3911845_episgLacz4ReadsPerGene.out.tab.gz (PASS_PER_SAMPLE_FILES) | KA_TLE_hippocampus_sgLacZ_only |
| GSE138100 | Mus musculus | Neuronal and glial DNA methylation and gene expression changes in earl | 3 vs 3 | GSE138100_counts_gencode.M16.txt.gz (PASS) | KA_hippocampus_NeuNpos_24h |
| GSE138370 | Mus musculus | Changes in calcium homeostasis and gene expression implicated in epile | 3 vs 3 | GSE138370_feature_counts.txt.gz (PASS) | Orai1_Tg_hippocampus |
| GSE139914 | Homo sapiens | The genomic underpinnings of oscillatory biomarkers supporting success | 8 vs 12 | GSE139914_Within_Subject_RawCounts.txt.gz (PASS) | postmortem_BA38_subset_only |
| GSE143555 | Rattus norvegicus | RNA sequencing of laser captured hippocampal deep and superficial CA1  | 3 vs 3 | GSE143555_RAW.tar::GSM4261775_C4_12608counts.txt.gz (PASS_PER_SAMPLE_FILES) | KA_rat_hippocampal_CA1_deep |
| GSE153976 | Mus musculus | Differential glia activation in early epileptogenesis - insights from  | 3 vs 3 | GSE153976_counts_gencode.M16_LEFT.txt.gz (PASS) | KA_hippocampus_contralateral_NeuNpos_24h |
| GSE164306 | Mus musculus | Timecourse of epileptogenesis in an TSC1 inducible mouse model | 4 vs 4 | GSE164306_RAW.tar::GSM5006079_16013-03.txt.gz (PASS_PER_SAMPLE_FILES) | Tsc1_inducibleKO_hippocampus_Day8 |
| GSE168375 | Homo sapiens | Human Astrocytes Exhibit Tumor Microenvironment, Age- and Sex-Related  | 31 vs 12 | GSE168375_RAW.tar::GSM5137502_BC1_2.counts.txt.gz (PASS_PER_SAMPLE_FILES) | immunopanned_cortical_astrocytes |
| GSE169481 | Mus musculus | Deletion of a non-canonical regulatory sequence causes loss of Scn1a e | 4 vs 5 | GSE169481_Scn1a_GENE_MATRIX_1.txt.gz (PASS) | Scn1a_hetKO_adult_hippocampus |
| GSE173311 | Mus musculus | Translatome analysis of brain endothelial cells in the acute epileptic | 3 vs 3 | GSE173311_Raw_counts_matrix.txt.gz (PASS) | PTZ_cortex_brain_endothelial |
| GSE173885 | Rattus norvegicus | Transcriptome of the audiogenic rat strain and identification of possi | 3 vs 4 | GSE173885_RAW.tar::GSM5282351_KM1.counts.txt.gz (PASS_PER_SAMPLE_FILES) | audiogenic_rat_corpora_quadrigemina |
| GSE186334 | Homo sapiens | Compartment-specific total RNA profile of Hippocampal and Cortical cel | 46 vs 22 | GSE186334_Cx_cyt_CTLvsW0_countTable_edgeR.txt.gz (PASS_GUIDE_MAPPED) | fractionated_nuclear_cytoplasmic_cortex_hippocampus |
| GSE198756 | Rattus norvegicus | Integrative genomics reveals pathogenic mediator of valproate-induced  | 8 vs 8 | GSE198756_Processed.Data.Matrix.csv.gz (PASS) | GAERS_vs_NEC_brain_nonVPA |
| GSE213393 | Mus musculus | RNA sequencing of the mouse dentate gyrus in temporal lobe epilepsy | 12 vs 12 | GSE213393_geneCounts.tsv.gz (PASS) | KA_dentategyrus_ipsi_D3D7D14 |
| GSE213488 | Homo sapiens | Transcriptome analyses of the cortex and white matter of focal cortica | 13 vs 4 | GSE213488_grey_matter_count.csv.gz (PASS) | frontal_lobe_grey_matter |
| GSE215425 | Mus musculus | WWOX P47T loss-of-function mutation induces epilepsy, progressive neur | 5 vs 5 | GSE215425_processed_data.csv.gz (PASS) | Wwox_P47T_hippocampus |
| GSE223740 | Mus musculus | Atypical Neurogenesis, Astrogliosis, and Excessive Hilar Interneuron L | 9 vs 10 | GSE223740_Con_HA_count.csv.gz (PASS) | postTBI_epilepsy_hippocampal_astrocytes |
| GSE241219 | Mus musculus | Highly dynamic inflammatory and excitability transcriptional profiles  | 15 vs 9 | GSE241219_exprMatrix.tsv.gz (PASS) | pilocarpine_SE_hippocampal_CA1_timecourse |
| GSE246519 | Mus musculus | Seizure-induced LIN28A disrupts pattern separation via aberrant hippoc | 3 vs 3 | GSE246519_Expression_Profile.mm10.gene_final.txt.gz (PASS) | pilocarpine_SE_hippocampus_WTgenotype |
| GSE264537 | Mus musculus | A ketogenic diet mitigates the hippocampal astrogliosis in the Epilept | 4 vs 4 | GSE264537_raw_counts.csv.gz (PASS) | Kcna1KO_brain_standardDiet |
| GSE272142 | Homo sapiens | Genome‑wideBrain DNAMethylationandGeneExpression Patterns Unravel Epig | 6 vs 6 | GSE272142_genes.rawcount.anno.xlsx (PASS) | dentate_gyrus_tissue |
| GSE275235 | Danio rerio | Epileptic phenotypes in slc13a5 loss-of-function zebrafish are rescued | 3 vs 3 | GSE275235_Raw_gene_counts.txt.gz (PASS) | slc13a5_doubleKO_zebrafish_heads |
| GSE287823 | Rattus norvegicus | Commonalities in gene expression and methylation changes across two ra | 4 vs 4 | GSE287823_subread_counts.csv.gz (PASS) | rat_kindling_hippocampus_classV |
| GSE299376 | Mus musculus | Regulation of neurogenesis and neuronal migration by Rrm2 and Timp3 fo | 4 vs 3 | GSE299376_Genecounts.csv.gz (PASS) | pilo_seizure_hippocampus_GFPcontrolArm |
| GSE310367 | Homo sapiens | Brain Molecular Mechanisms in Rasmussen Encephalitis | 35 vs 14 | GSE310367_RAW.tar::GSM9294683_RE001.counts.rev.txt.gz (PASS_PER_SAMPLE_FILES) | frozen_brain_tissue |
| GSE312492 | Xenopus laevis | Comparative analysis of DEE model brain transcriptomes | 5 vs 5 | GSE312492_readcountmatrix.csv.gz (PASS) | Xenopus_DEE_eef1a2_tadpole_brain |
| GSE319769 | Mus musculus | Transcriptomic profiling of the intra-amygdala kainate mouse model acr | 18 vs 18 | GSE319769_raw_counts_All_Samples.txt.gz (PASS) | intraamygdala_KA_hippocampus_D3D7D14 |
| GSE328106 | Mus musculus | Astrocyte redox imbalance underlies prelimbic neuronal hypoactivity an | 7 vs 4 | GSE328106_count_table.csv.gz (PASS) | astrocyte_ALDH7A1cKO_cortex_noSFN |
| GSE329414 | Mus musculus | Astrocyte redox imbalance underlies prelimbic neuronal hypoactivity an | 3 vs 4 | GSE329414_count_table.csv.gz (PASS) | ALDH7A1KO_cortex_homogenate |
| GSE349370 | Mus musculus | Gene therapies alleviate absence epilepsy associated with Scn2a defici | 5 vs 5 | GSE349370_Sunny_Matrix.txt.gz (PASS) | Scn2a_deficient_brain_DBA2 |
| GSE50079 | Rattus norvegicus | Deep sequencing reveals increased DNA methylation in chronic rat epile | 3 vs 3 | GSE50079_EpimRNACount.txt.gz (PASS) | rat_pilocarpine_epilepsy_hippocampus_standardDiet |
| GSE75120 | Rattus norvegicus | Etiology matters - Comparing Genomic DNA Methylation Patterns in Three | 5 vs 5 | GSE75120_MRNA_TBI_count_matrix.txt.gz (PASS) | rat_TBI_hippocampus |
| GSE75402 | Rattus norvegicus | Etiology matters - Comparing Genomic DNA Methylation Patterns in Three | 5 vs 5 | GSE75402_MRNA_aSE_count_matrix.txt.gz (PASS) | rat_amygdala_kindling_hippocampus |

## Exclusion reasons (all 650 GSE)

| Reason | n |
|---|---|
| EXCL_MICROARRAY | 168 |
| EXCL_SINGLE_CELL | 73 |
| EXCL_NO_CONTRAST | 69 |
| EXCL_MODEL_SYSTEM | 64 |
| EXCL_METHYLATION_ASSAY | 40 |
| EXCL_NON_EXPRESSION_ASSAY | 32 |
| EXCL_NON_BRAIN_TISSUE | 26 |
| EXCL_MIXED_ORGANISM | 24 |
| EXCL_CHIP_BINDING_ASSAY | 21 |
| EXCL_NONCODING_RNA_ONLY | 20 |
| EXCL_NONINTEGER_OR_NORMALIZED_ONLY | 18 |
| EXCL_GENOTYPING_ASSAY | 17 |
| EXCL_INSUFFICIENT_N | 12 |
| EXCL_NO_CONTROL | 11 |
| EXCL_SUPERSERIES_DUPLICATE | 6 |
| EXCL_CONTRAST_FETAL_VS_ADULT | 4 |
| EXCL_NO_BULK_RNASEQ_SAMPLES | 4 |
| EXCL_RTPCR_ONLY | 3 |
| EXCL_CONTRAST_CONTROL_IS_EPILEPTIC_HS | 1 |
| EXCL_CONTRAST_EPILEPSY_AS_CONTROL_SOURCE | 1 |

Reconciliation: 36 included + 614 excluded = 650 (expected 650).

## Caveats

- Automated labels are heuristic; borderline series were manually adjudicated in `manual_review.csv`.
- Count audit sniffs up to ~600 rows of each candidate file; full-file integer checks are done in Step 2 when matrices are loaded.
- Per-sample count files (tar) and guide-mapped tables are flagged in `audit_reason`/`analytic_stratum` for Step 2 handling.
- Reserve lists (`geo_reserve_*.csv`) retain FASTQ-only, single-cell, mixed-organism, model-system, peripheral and normalised-only studies with reason codes. Included studies span species (see Organism column); DESeq2 is always per-study, with ortholog mapping to human downstream.
