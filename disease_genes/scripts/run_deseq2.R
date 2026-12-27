#!/usr/bin/env Rscript
# Independent per-study DESeq2 analysis for disease-gene stage 2.
#
# Reads the prepared per-study count matrices and sample/design manifests from
# disease_genes/data/processed/stage2, fits the justified design independently
# for each study, contrasts case vs control (epilepsy vs control) with
# alpha = 0.005, performs apeglm LFC shrinkage, applies the baseMean >= 10
# expression filter, BH padj < 0.005 and |shrunken log2FC| >= 1 thresholds,
# ranks up and down separately by shrunken |log2FC| (ties: padj, then
# baseMean), and writes:
#   deseq2/<GSE>_full_results.tsv.gz
#   top5_all/<GSE>_top5_all.csv
#   top5_genes_all.csv (collated across all available studies)
#   top5_genes_human_symbol.csv (164 reliable-ortholog rows with human symbol)
#   deseq2_qc.csv
#   ortholog_collisions.csv
#   volcano/<GSE>_volcano.pdf and .png

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
get_script_dir <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  f <- ca[grep("^--file=", ca)]
  if (length(f) > 0) return(dirname(normalizePath(sub("^--file=", "", f[1]))))
  getwd()
}
script_dir <- get_script_dir()
base_dir <- normalizePath(file.path(script_dir, "..", ".."))
stage2_dir <- file.path(base_dir, "disease_genes", "data", "processed", "stage2")
deseq2_dir <- file.path(stage2_dir, "deseq2")
top5_dir <- file.path(stage2_dir, "top5_all")
volcano_dir <- file.path(stage2_dir, "volcano")
dir.create(deseq2_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(top5_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(volcano_dir, showWarnings = FALSE, recursive = TRUE)

design_manifest <- read.csv(file.path(stage2_dir, "design_manifest.csv"),
                            stringsAsFactors = FALSE, check.names = FALSE)
sample_manifest <- read.csv(file.path(stage2_dir, "sample_manifest.csv"),
                            stringsAsFactors = FALSE, check.names = FALSE)

study_list <- if (length(args) > 0) args else design_manifest$accession
bad_studies <- setdiff(study_list, design_manifest$accession)
if (length(bad_studies) > 0) stop("Unknown study accession(s): ", paste(bad_studies, collapse = ", "))

TOP_COLS <- c("GSE", "organism", "original_gene_id", "human_ortholog", "symbol",
              "direction", "rank", "log2FC_shrunk", "log2FC_MLE", "padj",
              "baseMean", "n_case", "n_control", "model_class")

qc_rows <- list()
error_rows <- list()
collision_rows <- list()

for (gse in study_list) {
  cat("\n[DESeq2]", gse, "\n")
  drow <- design_manifest[design_manifest$accession == gse, , drop = FALSE]
  if (nrow(drow) != 1) stop(gse, ": design manifest row count != 1")
  s <- sample_manifest[sample_manifest$accession == gse, , drop = FALSE]
  if (nrow(s) == 0) stop(gse, ": no sample manifest rows")

  fml <- as.formula(drow$design_formula)
  vars <- all.vars(fml)
  if ("condition" %in% vars) {
    s$condition <- factor(s$condition, levels = c("control", "case"))
    if (any(is.na(s$condition))) stop(gse, ": missing/invalid condition")
  }
  for (v in setdiff(vars, "condition")) {
    if (!(v %in% colnames(s))) stop(gse, ": design covariate missing from sample manifest: ", v)
    vals <- s[[v]]
    if (any(is.na(vals) | vals == "")) stop(gse, ": blank values in design covariate: ", v)
    s[[v]] <- factor(vals)
    if (nlevels(s[[v]]) < 2) stop(gse, ": covariate has <2 levels: ", v)
  }
  if (!("condition" %in% vars)) stop(gse, ": design formula has no condition term")

  # Verify full-rank design after factor conversion.
  mm <- model.matrix(fml, data = s)
  if (qr(mm)$rank != ncol(mm)) stop(gse, ": design matrix is rank deficient")

  ct <- read.delim(gzfile(file.path(stage2_dir, "counts", paste0(gse, ".tsv.gz"))),
                   check.names = FALSE, stringsAsFactors = FALSE)
  ids <- as.character(ct[[1]])
  if (length(ids) == 0 || any(is.na(ids)) || any(ids == "") || anyDuplicated(ids)) {
    stop(gse, ": invalid/duplicate prepared gene IDs")
  }
  if (!("original_gene_id" %in% colnames(ct))) stop(gse, ": original_gene_id column missing")
  mat <- as.matrix(ct[, -1, drop = FALSE])
  storage.mode(mat) <- "double"
  if (!identical(colnames(mat), s$sample_id)) {
    # allow manifest order to be authoritative and align safely
    if (!setequal(colnames(mat), s$sample_id)) stop(gse, ": count columns do not match sample manifest")
    s <- s[match(colnames(mat), s$sample_id), , drop = FALSE]
  }
  if (any(is.na(mat)) || any(mat < 0) || any(abs(mat - round(mat)) > 1e-8)) {
    stop(gse, ": counts are not valid non-negative integers")
  }
  if (max(mat) <= .Machine$integer.max) storage.mode(mat) <- "integer"
  rownames(mat) <- ids
  rownames(s) <- s$sample_id

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = s, design = fml)
  dds <- DESeq(dds, quiet = TRUE)
  res_mle <- results(dds, contrast = c("condition", "case", "control"), alpha = 0.005)
  rn <- resultsNames(dds)
  coef <- rn[grep("^condition_", rn)]
  if (length(coef) != 1) stop(gse, ": could not identify unique condition coefficient: ", paste(rn, collapse = ","))
  res_shr <- lfcShrink(dds, coef = coef, res = res_mle, type = "apeglm", quiet = TRUE)
  if (!identical(rownames(res_mle), rownames(res_shr))) stop(gse, ": MLE/shrunken result rownames differ")

  mp_path <- file.path(stage2_dir, "maps", paste0(gse, ".tsv.gz"))
  mp <- read.delim(gzfile(mp_path), stringsAsFactors = FALSE, check.names = FALSE,
                   colClasses = "character", na.strings = "NA", quote = "")
  if (nrow(mp) != length(ids) || !identical(mp$original_gene_id, ids)) {
    m <- match(ids, mp$original_gene_id)
    if (any(is.na(m))) stop(gse, ": gene IDs missing from mapping table")
    mp <- mp[m, , drop = FALSE]
  }

  n_case <- sum(s$condition == "case")
  n_control <- sum(s$condition == "control")
  model_class <- drow$design_class
  human_ortholog <- mp$human_ortholog
  symbol <- mp$human_symbol
  reliable_types <- c("self", "ortholog_one2one", "xenbase_human_ortholog")
  ortholog_reliable <- nzchar(human_ortholog) & (mp$ortholog_type %in% reliable_types)

  baseMean <- res_mle$baseMean
  padj <- res_mle$padj
  lfc_mle <- res_mle$log2FoldChange
  lfc_shr <- res_shr$log2FoldChange
  pass_expr <- !is.na(baseMean) & baseMean >= 10
  pass_padj <- !is.na(padj) & padj < 0.005
  pass_lfc <- !is.na(lfc_shr) & abs(lfc_shr) >= 1
  pass_all <- pass_expr & pass_padj & pass_lfc
  direction <- ifelse(pass_all & lfc_shr > 0, "up",
                      ifelse(pass_all & lfc_shr < 0, "down", "not_significant"))

  full <- data.frame(
    original_gene_id = ids,
    species_stable_id = mp$species_stable_id,
    conversion_status = mp$conversion_status,
    human_ortholog = human_ortholog,
    symbol = symbol,
    ortholog_type = mp$ortholog_type,
    ortholog_confidence = mp$ortholog_confidence,
    ortholog_method = mp$ortholog_method,
    ortholog_note = mp$ortholog_note,
    ortholog_reliable = ortholog_reliable,
    baseMean = baseMean,
    log2FC_MLE = lfc_mle,
    lfcSE_MLE = res_mle$lfcSE,
    stat_MLE = res_mle$stat,
    pvalue_MLE = res_mle$pvalue,
    padj = padj,
    log2FC_shrunk = lfc_shr,
    lfcSE_shrunk = res_shr$lfcSE,
    pass_expression_filter = pass_expr,
    pass_padj = pass_padj,
    pass_lfc = pass_lfc,
    direction = direction,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  full$top5_raw_rank <- NA_integer_
  full$selected_top5 <- FALSE
  full$collision_dropped <- FALSE

  selected_idx <- integer(0)
  selected_dir <- character(0)
  selected_rank <- integer(0)
  for (dir in c("up", "down")) {
    idx <- which(full$direction == dir)
    if (length(idx) == 0) next
    ord <- order(-abs(full$log2FC_shrunk[idx]), full$padj[idx],
                 -full$baseMean[idx], full$original_gene_id[idx])
    take <- idx[ord][seq_len(min(5L, length(idx)))]
    ranks <- seq_along(take)
    full$top5_raw_rank[take] <- ranks
    selected_idx <- c(selected_idx, take)
    selected_dir <- c(selected_dir, rep(dir, length(take)))
    selected_rank <- c(selected_rank, ranks)
  }

  top_df <- full[selected_idx, , drop = FALSE]
  if (nrow(top_df) > 0) {
    top_df$direction <- selected_dir
    top_df$rank <- selected_rank
    top_df$n_case <- n_case
    top_df$n_control <- n_control
    top_df$model_class <- model_class
  } else {
    top_df <- data.frame(
      original_gene_id = character(0), species_stable_id = character(0),
      conversion_status = character(0), human_ortholog = character(0),
      symbol = character(0), ortholog_type = character(0),
      ortholog_confidence = character(0), ortholog_method = character(0),
      ortholog_note = character(0), ortholog_reliable = logical(0),
      baseMean = numeric(0), log2FC_MLE = numeric(0), lfcSE_MLE = numeric(0),
      stat_MLE = numeric(0), pvalue_MLE = numeric(0), padj = numeric(0),
      log2FC_shrunk = numeric(0), lfcSE_shrunk = numeric(0),
      pass_expression_filter = logical(0), pass_padj = logical(0),
      pass_lfc = logical(0), direction = character(0),
      top5_raw_rank = integer(0), selected_top5 = logical(0),
      collision_dropped = logical(0), rank = integer(0),
      n_case = integer(0), n_control = integer(0), model_class = character(0),
      stringsAsFactors = FALSE
    )
  }

  # Collision handling: within a study and direction, keep the stronger-ranked
  # original gene for each human symbol (nonblank). Genes without a reliable
  # human ortholog stay in the top table and are not deduplicated.
  if (nrow(top_df) > 0) {
    keep_flags <- rep(TRUE, nrow(top_df))
    for (dir in c("up", "down")) {
      di <- which(top_df$direction == dir)
      if (length(di) == 0) next
      di <- di[order(top_df$rank[di])]
      seen <- list()
      for (i in di) {
        key <- top_df$symbol[i]
        if (is.na(key) || key == "") next
        if (!is.null(seen[[key]])) {
          keep_flags[i] <- FALSE
          k <- seen[[key]]
          collision_rows[[length(collision_rows) + 1]] <- data.frame(
            GSE = gse, direction = dir, human_symbol = key,
            kept_original_gene_id = top_df$original_gene_id[k],
            kept_rank = top_df$rank[k],
            dropped_original_gene_id = top_df$original_gene_id[i],
            dropped_rank = top_df$rank[i],
            stringsAsFactors = FALSE
          )
        } else {
          seen[[key]] <- i
        }
      }
    }
    # Mark full-table flags: raw top5 and final selected.
    full$selected_top5[match(top_df$original_gene_id[keep_flags], full$original_gene_id)] <- TRUE
    if (any(!keep_flags)) {
      full$collision_dropped[match(top_df$original_gene_id[!keep_flags], full$original_gene_id)] <- TRUE
    }
    top_df <- top_df[keep_flags, , drop = FALSE]
  }

  # Write full result table.
  full_out <- full
  full_out$n_case <- n_case
  full_out$n_control <- n_control
  full_out$model_class <- model_class
  full_path <- file.path(deseq2_dir, paste0(gse, "_full_results.tsv.gz"))
  con <- gzfile(full_path, "wt")
  write.table(full_out, con, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
  close(con)

  # Write top-5 table (exact required columns, mapped symbol; blanks for missing).
  ntop <- nrow(top_df)
  top_out <- data.frame(
    GSE = rep(gse, ntop),
    organism = rep(drow$organism, ntop),
    original_gene_id = if (ntop > 0) top_df$original_gene_id else character(0),
    human_ortholog = if (ntop > 0) ifelse(top_df$ortholog_reliable, top_df$human_ortholog, "") else character(0),
    symbol = if (ntop > 0) ifelse(top_df$ortholog_reliable, top_df$symbol, "") else character(0),
    direction = if (ntop > 0) top_df$direction else character(0),
    rank = if (ntop > 0) top_df$rank else integer(0),
    log2FC_shrunk = if (ntop > 0) top_df$log2FC_shrunk else numeric(0),
    log2FC_MLE = if (ntop > 0) top_df$log2FC_MLE else numeric(0),
    padj = if (ntop > 0) top_df$padj else numeric(0),
    baseMean = if (ntop > 0) top_df$baseMean else numeric(0),
    n_case = rep(n_case, ntop),
    n_control = rep(n_control, ntop),
    model_class = rep(model_class, ntop),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  top_out <- top_out[, TOP_COLS, drop = FALSE]
  top_out <- top_out[order(match(top_out$direction, c("up", "down")), top_out$rank), , drop = FALSE]
  write.csv(top_out, file.path(top5_dir, paste0(gse, "_top5_all.csv")),
            row.names = FALSE, na = "")

  # Volcano plot.
  plot_df <- full[!is.na(full$padj) & !is.na(full$log2FC_shrunk), , drop = FALSE]
  plot_df$y <- -log10(pmax(plot_df$padj, .Machine$double.xmin))
  plot_df$threshold_class <- ifelse(
    plot_df$padj < 0.005 & abs(plot_df$log2FC_shrunk) >= 1,
    ifelse(plot_df$log2FC_shrunk > 0, "Up (threshold)", "Down (threshold)"),
    "Not significant"
  )
  plot_df$threshold_class <- factor(plot_df$threshold_class,
    levels = c("Up (threshold)", "Down (threshold)", "Not significant"))
  label_df <- top_out
  label_df <- label_df[!is.na(label_df$log2FC_shrunk), , drop = FALSE]
  if (nrow(label_df) > 0) {
    label_df$y <- -log10(pmax(label_df$padj, .Machine$double.xmin))
    label_df$label <- ifelse(!is.na(label_df$symbol) & label_df$symbol != "",
                             label_df$symbol, label_df$original_gene_id)
  }
  p <- ggplot(plot_df, aes(x = log2FC_shrunk, y = y, colour = threshold_class)) +
    geom_point(size = 0.7, alpha = 0.55) +
    scale_colour_manual(values = c("Up (threshold)" = "#d62728",
                                   "Down (threshold)" = "#1f77b4",
                                   "Not significant" = "grey70"),
                        drop = FALSE) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.35, colour = "black") +
    geom_hline(yintercept = -log10(0.005), linetype = "dashed", linewidth = 0.35, colour = "black") +
    labs(x = "Shrunken log2 fold change (case vs control)",
         y = "-log10(BH-adjusted p-value)",
         colour = NULL,
         title = sprintf("%s volcano plot", gse),
         subtitle = sprintf("%s; %d case vs %d control; design: %s",
                            drow$organism, n_case, n_control, drow$design_formula)) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold"),
          panel.grid.minor = element_blank())
  if (nrow(label_df) > 0) {
    p <- p + geom_text(data = label_df,
                       aes(x = log2FC_shrunk, y = y, label = label),
                       inherit.aes = FALSE, size = 2.5, vjust = -0.6,
                       check_overlap = TRUE, colour = "black")
  }
  ggsave(file.path(volcano_dir, paste0(gse, "_volcano.pdf")), p, width = 7.5, height = 6)
  ggsave(file.path(volcano_dir, paste0(gse, "_volcano.png")), p, width = 7.5, height = 6, dpi = 150)

  qc_rows[[length(qc_rows) + 1]] <- data.frame(
    accession = gse, organism = drow$organism,
    design_formula = drow$design_formula, design_class = model_class,
    n_case = n_case, n_control = n_control,
    n_genes_input = length(ids),
    n_passing_expression_baseMean10 = sum(pass_expr, na.rm = TRUE),
    n_passing_padj = sum(pass_padj & pass_expr, na.rm = TRUE),
    n_passing_lfc = sum(pass_lfc & pass_padj & pass_expr, na.rm = TRUE),
    n_up_selected_raw = sum(top_df$direction == "up") + sum(full$collision_dropped & full$direction == "up"),
    n_down_selected_raw = sum(top_df$direction == "down") + sum(full$collision_dropped & full$direction == "down"),
    n_collisions = sum(full$collision_dropped),
    n_top_rows_final = nrow(top_df),
    n_top_with_human_ortholog = sum(nzchar(top_out$human_ortholog)),
    n_genes_with_reliable_ortholog = sum(ortholog_reliable),
    coef_condition = coef,
    stringsAsFactors = FALSE
  )
  cat(sprintf("  genes=%d pass_expr=%d sig_padj=%d final_top=%d (up=%d down=%d) reliable_orth=%d\n",
              length(ids), sum(pass_expr, na.rm = TRUE),
              sum(pass_padj & pass_expr, na.rm = TRUE), nrow(top_df),
              sum(top_df$direction == "up"), sum(top_df$direction == "down"),
              sum(ortholog_reliable)))
}

# Collate all available per-study top5 files.
top_files <- list.files(top5_dir, pattern = "_top5_all\\.csv$", full.names = TRUE)
if (length(top_files) > 0) {
  parts <- lapply(top_files, function(f) read.csv(f, stringsAsFactors = FALSE,
                                                  check.names = FALSE, colClasses = c(original_gene_id = "character")))
  collated <- do.call(rbind, parts)
  collated <- collated[, TOP_COLS, drop = FALSE]
  write.csv(collated, file.path(stage2_dir, "top5_genes_all.csv"), row.names = FALSE, na = "")
  mapped <- collated[!is.na(collated$human_ortholog) & nzchar(collated$human_ortholog) &
                       !is.na(collated$symbol) & nzchar(collated$symbol), , drop = FALSE]
  write.csv(mapped, file.path(stage2_dir, "top5_genes_human_symbol.csv"), row.names = FALSE, na = "")
}
if (length(qc_rows) > 0) {
  qc_df <- do.call(rbind, qc_rows)
  qc_path <- file.path(stage2_dir, "deseq2_qc.csv")
  # merge with existing QC rows for other studies when running subset
  if (length(args) > 0 && file.exists(qc_path)) {
    old <- read.csv(qc_path, stringsAsFactors = FALSE, check.names = FALSE)
    old <- old[!(old$accession %in% qc_df$accession), , drop = FALSE]
    qc_df <- rbind(old, qc_df)
  }
  qc_df <- qc_df[order(qc_df$accession), , drop = FALSE]
  write.csv(qc_df, qc_path, row.names = FALSE, na = "")
}
if (length(collision_rows) > 0) {
  coll <- do.call(rbind, collision_rows)
  coll_path <- file.path(stage2_dir, "ortholog_collisions.csv")
  if (file.exists(coll_path)) {
    oldc <- read.csv(coll_path, stringsAsFactors = FALSE, check.names = FALSE)
    oldc <- oldc[!(oldc$GSE %in% unique(coll$GSE)), , drop = FALSE]
    coll <- rbind(oldc, coll)
  }
  coll <- coll[order(coll$GSE, coll$direction, coll$dropped_rank), , drop = FALSE]
  write.csv(coll, coll_path, row.names = FALSE, na = "")
} else if (length(args) == 0) {
  # write empty header file when full run has no collisions
  write.csv(data.frame(GSE = character(0), direction = character(0),
                       human_symbol = character(0),
                       kept_original_gene_id = character(0),
                       kept_rank = integer(0),
                       dropped_original_gene_id = character(0),
                       dropped_rank = integer(0)),
            file.path(stage2_dir, "ortholog_collisions.csv"), row.names = FALSE)
}

cat("\nDONE\n")
