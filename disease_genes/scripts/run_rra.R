#!/usr/bin/env Rscript
# Direction-separated Robust Rank Aggregation (RRA) for Stage 5 (disease genes).
#
# Official implementation: CRAN package RobustRankAggreg (Kolde et al. 2012,
# Bioinformatics 28:573-580). Up and down lists are aggregated separately;
# they are never pooled.
#
# Inputs:
#   disease_genes/data/processed/stage2/top5_genes_human_symbol_up.csv
#   disease_genes/data/processed/stage2/top5_genes_human_symbol_down.csv
#   disease_genes/data/processed/stage2/deseq2_qc.csv
#
# Per-study ranked lists are the human symbols in each direction ordered by
# the original within-study direction-specific rank (mapped symbols only,
# compact re-ranking after removal of entries without a reliable human
# ortholog/symbol). The partial-list universe N for each study is the number
# of genes passing the DESeq2 expression filter (`baseMean >= 10`), i.e.
# `n_passing_expression_baseMean10` from deseq2_qc.csv. Missing genes in a
# partial list are handled by RobustRankAggreg::rankMatrix as normalized
# rank 1 (the omitted tail), as implemented by the package.
#
# Usage:
#   Rscript disease_genes/scripts/run_rra.R up
#   Rscript disease_genes/scripts/run_rra.R down
#   Rscript disease_genes/scripts/run_rra.R all
#
# Outputs under disease_genes/data/processed/stage3/rra/:
#   rra_up.csv, rra_down.csv   - RRA results per direction
#   rra_mixed_direction.csv    - input entries for symbols present in both directions
#   rra_summary.csv            - run summary per direction

if (!requireNamespace("RobustRankAggreg", quietly = TRUE)) {
  stop("Package 'RobustRankAggreg' is not installed. Install it with: ",
       "install.packages('RobustRankAggreg', repos='https://cloud.r-project.org')")
}
suppressPackageStartupMessages(library(RobustRankAggreg))

args <- commandArgs(trailingOnly = TRUE)
direction_arg <- if (length(args) == 0) "all" else args[1]
if (!(direction_arg %in% c("up", "down", "all"))) {
  stop("Usage: Rscript run_rra.R [up|down|all]")
}

get_script_dir <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  f <- ca[grep("^--file=", ca)]
  if (length(f) > 0) return(dirname(normalizePath(sub("^--file=", "", f[1]))))
  getwd()
}

t0 <- proc.time()
script_dir <- get_script_dir()
base_dir <- normalizePath(file.path(script_dir, "..", ".."))
stage2_dir <- file.path(base_dir, "disease_genes", "data", "processed", "stage2")
rra_dir <- file.path(base_dir, "disease_genes", "data", "processed", "stage3", "rra")
dir.create(rra_dir, showWarnings = FALSE, recursive = TRUE)

read_direction_input <- function(direction) {
  fname <- file.path(stage2_dir,
                     paste0("top5_genes_human_symbol_", direction, ".csv"))
  if (!file.exists(fname)) stop("Missing input file: ", fname)
  d <- read.csv(fname, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("GSE", "organism", "original_gene_id", "human_ortholog",
                "symbol", "direction", "rank", "log2FC_shrunk", "log2FC_MLE",
                "padj", "baseMean", "n_case", "n_control", "model_class")
  missing_cols <- setdiff(required, colnames(d))
  if (length(missing_cols) > 0) {
    stop(fname, ": missing columns: ", paste(missing_cols, collapse = ", "))
  }
  for (cc in c("GSE", "organism", "original_gene_id", "human_ortholog",
               "symbol", "direction", "model_class")) {
    d[[cc]] <- as.character(d[[cc]])
  }
  d$symbol <- trimws(d$symbol)
  d$rank <- suppressWarnings(as.integer(d$rank))
  if (nrow(d) == 0) stop(fname, ": no rows")
  if (any(is.na(d$rank))) stop(fname, ": missing/non-integer rank values")
  if (any(d$direction != direction)) {
    stop(fname, ": contains rows whose direction is not '", direction, "'")
  }
  if (any(is.na(d$human_ortholog) | trimws(d$human_ortholog) == "")) {
    stop(fname, ": blank human_ortholog values")
  }
  if (any(is.na(d$symbol) | d$symbol == "")) {
    stop(fname, ": blank symbol values")
  }
  # Within a study and direction, symbols must be unique for RRA lists.
  if (anyDuplicated(paste(d$GSE, d$symbol, sep = "\t"))) {
    stop(fname, ": duplicate symbol within the same study/direction")
  }
  d <- d[order(d$GSE, d$rank, d$symbol), , drop = FALSE]
  rownames(d) <- NULL
  d
}

qc <- read.csv(file.path(stage2_dir, "deseq2_qc.csv"),
               stringsAsFactors = FALSE, check.names = FALSE)
if (!("n_passing_expression_baseMean10" %in% colnames(qc))) {
  stop("deseq2_qc.csv is missing n_passing_expression_baseMean10")
}
universe_n <- setNames(as.numeric(qc$n_passing_expression_baseMean10),
                       as.character(qc$accession))

# Load both direction files so mixed-direction genes can be flagged in every run.
up_input <- read_direction_input("up")
down_input <- read_direction_input("down")
up_symbols <- unique(up_input$symbol)
down_symbols <- unique(down_input$symbol)
mixed_symbols <- sort(intersect(up_symbols, down_symbols))

write_mixed_direction <- function() {
  mixed_df <- rbind(
    up_input[up_input$symbol %in% mixed_symbols, , drop = FALSE],
    down_input[down_input$symbol %in% mixed_symbols, , drop = FALSE]
  )
  write.csv(mixed_df, file.path(rra_dir, "rra_mixed_direction.csv"),
            row.names = FALSE, na = "")
}

run_rra_direction <- function(direction) {
  x <- if (direction == "up") up_input else down_input
  other <- if (direction == "up") down_input else up_input
  studies <- sort(unique(x$GSE))

  glist <- vector("list", length(studies))
  names(glist) <- studies
  N_vec <- numeric(length(studies))
  names(N_vec) <- studies
  for (i in seq_along(studies)) {
    g <- studies[i]
    sx <- x[x$GSE == g, , drop = FALSE]
    sx <- sx[order(sx$rank, sx$symbol), , drop = FALSE]
    glist[[g]] <- sx$symbol
    if (!(g %in% names(universe_n)) || is.na(universe_n[[g]])) {
      stop("Missing expression-filter universe N for study: ", g)
    }
    N_vec[i] <- universe_n[[g]]
    if (N_vec[i] < length(glist[[g]])) {
      stop(g, ": universe N (", N_vec[i], ") < list length (",
           length(glist[[g]]), ")")
    }
  }

  # Build the normalized-rank matrix with per-study universe sizes. Passing
  # the matrix directly avoids aggregateRanks()'s scalar-only NA check on N.
  rmat <- rankMatrix(glist = glist, N = N_vec)
  agg <- aggregateRanks(rmat = rmat, method = "RRA")
  symbols <- as.character(agg$Name)
  scores <- as.numeric(agg$Score)

  membership <- do.call(rbind, lapply(studies, function(g) {
    sx <- x[x$GSE == g, , drop = FALSE]
    sx <- sx[order(sx$rank, sx$symbol), , drop = FALSE]
    data.frame(
      symbol = sx$symbol,
      study = g,
      original_rank = sx$rank,
      stringsAsFactors = FALSE
    )
  }))

  n_studies <- integer(length(symbols))
  study_names <- character(length(symbols))
  study_ranks <- character(length(symbols))
  opposite_sources <- character(length(symbols))
  for (i in seq_along(symbols)) {
    s <- symbols[i]
    mm <- membership[membership$symbol == s, , drop = FALSE]
    mm <- mm[order(mm$study), , drop = FALSE]
    n_studies[i] <- nrow(mm)
    study_names[i] <- paste(mm$study, collapse = ";")
    study_ranks[i] <- paste0(mm$study, ":", mm$original_rank, collapse = ";")
    om <- other[other$symbol == s, , drop = FALSE]
    opposite_sources[i] <- if (nrow(om) == 0) "" else
      paste0(om$GSE, ":", om$rank, collapse = ";")
  }

  res <- data.frame(
    symbol = symbols,
    direction = direction,
    rra_rank = NA_integer_,
    rra_score = scores,
    n_studies = n_studies,
    studies = study_names,
    study_ranks = study_ranks,
    mixed_direction = symbols %in% mixed_symbols,
    opposite_direction_sources = opposite_sources,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  ord <- order(res$rra_score, -res$n_studies, res$symbol)
  res <- res[ord, , drop = FALSE]
  res$rra_rank <- seq_len(nrow(res))
  rownames(res) <- NULL

  out_file <- file.path(rra_dir, paste0("rra_", direction, ".csv"))
  write.csv(res, out_file, row.names = FALSE, na = "")

  summary_row <- data.frame(
    direction = direction,
    n_studies = length(studies),
    n_input_rows = nrow(x),
    n_unique_symbols = nrow(res),
    n_recurrent_k2 = sum(res$n_studies >= 2),
    n_rra_score_lt_0_05 = sum(res$rra_score < 0.05),
    n_rra_score_lt_0_005 = sum(res$rra_score < 0.005),
    n_mixed_direction = sum(res$mixed_direction),
    rra_package_version = as.character(packageVersion("RobustRankAggreg")),
    universe_N_source = "n_passing_expression_baseMean10 (deseq2_qc.csv)",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  cat(sprintf("\n[%s] RRA complete: %d studies, %d input rows, %d unique symbols\n",
              direction, length(studies), nrow(x), nrow(res)))
  cat(sprintf("      recurrent K>=2: %d | RRA p<0.05: %d | RRA p<0.005: %d | mixed-direction: %d\n",
              summary_row$n_recurrent_k2,
              summary_row$n_rra_score_lt_0_05,
              summary_row$n_rra_score_lt_0_005,
              summary_row$n_mixed_direction))
  print(head(res[, c("rra_rank", "symbol", "rra_score", "n_studies",
                     "mixed_direction")], 15), row.names = FALSE)
  cat("Wrote:", out_file, "\n")
  summary_row
}

directions_to_run <- if (direction_arg == "all") c("up", "down") else direction_arg
summary_rows <- lapply(directions_to_run, run_rra_direction)
new_summary <- do.call(rbind, summary_rows)

summary_file <- file.path(rra_dir, "rra_summary.csv")
if (direction_arg != "all" && file.exists(summary_file)) {
  old_summary <- read.csv(summary_file, stringsAsFactors = FALSE,
                          check.names = FALSE)
  old_summary <- old_summary[old_summary$direction != direction_arg, ,
                             drop = FALSE]
  combined_summary <- rbind(old_summary, new_summary)
} else {
  combined_summary <- new_summary
}
combined_summary <- combined_summary[order(match(combined_summary$direction,
                                                 c("up", "down"))), ,
                                     drop = FALSE]
write.csv(combined_summary, summary_file, row.names = FALSE, na = "")
write_mixed_direction()

elapsed <- (proc.time() - t0)[["elapsed"]]
cat(sprintf("\nTotal elapsed: %.2f seconds\n", elapsed))
cat("Wrote:", file.path(rra_dir, "rra_mixed_direction.csv"), "\n")
cat("Wrote:", summary_file, "\n")
