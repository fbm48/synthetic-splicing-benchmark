#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Expected: OUTPUT_DIR")
root <- normalizePath(args[[1]], mustWork=TRUE)
if (!dir.exists(root)) stop("Output directory not found: ", root)

variants <- c("newton_from_newton", "bfgs_from_newton",
              "newton_from_bfgs", "bfgs_from_bfgs")
audit_paths <- file.path(root, variants, "audit.tsv")
completion <- tibble(Variant=variants, Finished=file.exists(audit_paths))
write_tsv(completion, file.path(root, "completion.tsv"))
cat("\n=== COMPLETION ===\n"); print(completion, n=Inf)

if (!all(completion$Finished)) {
  stop("Incomplete: not all four tasks produced an audit.")
}
metadata <- bind_rows(lapply(file.path(root, variants, "metadata.tsv"), function(f)
  read_tsv(f, show_col_types=FALSE)))
if (!identical(metadata$Variant, variants) ||
    anyNA(metadata[c("Dataset", "Input", "MD5")]) ||
    n_distinct(metadata$Dataset) != 1L || n_distinct(metadata$Input) != 1L ||
    n_distinct(metadata$MD5) != 1L) {
  stop("Expected four variants with the same dataset and input checksum")
}
audit <- bind_rows(lapply(audit_paths, function(f) read_tsv(f, show_col_types=FALSE)))
if (!identical(audit$Variant, variants) ||
    !identical(audit$Dataset, metadata$Dataset)) stop("Audits do not match the four variants")
write_tsv(audit, file.path(root, "combined_audit.tsv"))
cat("\n=== COMBINED AUDIT ===\n"); print(audit, width=Inf, n=Inf)

ok <- audit %>% filter(Status == "CANDIDATE_OK")
prob_cols <- c("cat_none", "cat_verylow", "cat_low", "cat_mid", "cat_high",
               "p0", "p002", "p010", "p030")
comparisons <- list()
if (nrow(ok) >= 2L) {
  pairs <- combn(ok$Variant, 2, simplify=FALSE)
  for (pair in pairs) {
    p1 <- read_tsv(file.path(root, pair[1], "probabilities.tsv"), show_col_types=FALSE)
    p2 <- read_tsv(file.path(root, pair[2], "probabilities.tsv"), show_col_types=FALSE)
    if (!isTRUE(all.equal(p1$score_real, p2$score_real, tolerance=1e-12)))
      stop("Probability grids differ: ", paste(pair, collapse=" vs "))
    delta <- abs(as.matrix(p1[prob_cols]) - as.matrix(p2[prob_cols]))
    weights <- pmax(p1$N_nearest_cell, p2$N_nearest_cell)
    supported <- weights > 0
    comparisons[[length(comparisons)+1L]] <- tibble(
      Variant_1=pair[1], Variant_2=pair[2],
      Mean_grid_MAE=mean(delta),
      Maximum_grid_difference=max(delta),
      Maximum_supported_difference=max(delta[supported,,drop=FALSE]),
      Mean_observation_weighted_MAE=sum(rowMeans(delta)*weights)/sum(weights),
      Agreement=sum(rowMeans(delta)*weights)/sum(weights) < 0.005 &&
        max(delta[supported,,drop=FALSE]) < 0.10
    )
  }
}
comparison <- if (length(comparisons)) bind_rows(comparisons) else tibble(
  Variant_1=character(), Variant_2=character(),
  Mean_grid_MAE=double(), Maximum_grid_difference=double(),
  Maximum_supported_difference=double(), Mean_observation_weighted_MAE=double(),
  Agreement=logical()
)
write_tsv(comparison, file.path(root, "pairwise_comparison.tsv"))
cat("\n=== PAIRWISE COMPARISON ===\n"); print(comparison, width=Inf, n=Inf)

decision <- character()
if (!nrow(ok)) {
  decision <- "NO VALID FIT: review the new-run audits before using a curve."
} else {
  agreeing <- comparison %>% filter(Agreement)
  reproducible <- character()
  if (nrow(agreeing)) {
    for (i in seq_len(nrow(agreeing))) {
      v <- c(agreeing$Variant_1[i], agreeing$Variant_2[i])
      starts <- ok$Start_source[match(v, ok$Variant)]
      opts <- ok$Optimizer[match(v, ok$Variant)]
      if (length(unique(starts)) > 1L || length(unique(opts)) > 1L)
        reproducible <- union(reproducible, v)
    }
  }
  eligible <- ok %>%
    filter(Variant %in% reproducible,
           is.finite(Maximum_absolute_gradient),
           Maximum_absolute_gradient < 0.01,
           is.finite(REML_score))
  if (nrow(eligible)) {
    chosen <- eligible %>% arrange(REML_score, Maximum_absolute_gradient) %>% slice(1)
    decision <- c(
      paste0("SELECT: ", chosen$Variant),
      "Reason: reproduced across starts and/or optimizers, gradient < 0.01;",
      "among eligible fits it has the best (lowest) recorded REML score."
    )
  } else {
    newton_ok <- ok %>%
      filter(grepl("^newton_", Variant), is.finite(Maximum_absolute_gradient),
             is.finite(REML_score)) %>%
      arrange(Maximum_absolute_gradient, REML_score)
    if (nrow(newton_ok)) {
      chosen <- newton_ok %>% slice(1)
      decision <- c(
        paste0("FALLBACK SELECT: ", chosen$Variant),
        "Reason: no cross-start solution satisfied the prespecified agreement rule;",
        "Newton candidate with the smallest gradient. Review before plotting."
      )
    } else {
      decision <- c(
        "NO SELECTED FIT: no new Newton candidate passed the fallback checks."
      )
    }
  }
}
writeLines(decision, file.path(root, "DECISION.txt"))
cat("\n=== DECISION ===\n", paste(decision, collapse="\n"), "\n", sep="")
cat("\nOutputs: ", root, "\n", sep="")

