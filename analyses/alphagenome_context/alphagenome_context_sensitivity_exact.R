#!/usr/bin/env Rscript

# Exact, fixed-direction context-sensitivity analysis for AlphaGenome RAW scores.
#
# Usage:
#   R_LIBS_USER="$PWD/R/library" Rscript \
#     alphagenome_context_sensitivity_exact.R \
#     results/alphagenome \
#     results/alphagenome/context_sensitivity_raw

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop(
    "Usage: alphagenome_context_sensitivity_exact.R ",
    "<alphagenome_results_root> <output_dir>"
  )
}

results_root <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("PRROC", quietly = TRUE)) {
  stop("PRROC is unavailable. Set R_LIBS_USER to the project-local R library.")
}

contexts <- c(16384L, 131072L, 524288L, 1048576L)
sites <- c("DONOR", "ACCEPTOR")
expected_rows <- c(DONOR = 147014L, ACCEPTOR = 229387L)
expected_genes <- 3125L
fixed_thresholds <- c(0.02, 0.05, 0.10, 0.50)
threshold_grid <- seq(0, 1, by = 0.01)
tolerance <- 1e-12

input_path <- function(context, site) {
  stem <- tolower(site)
  file.path(
    results_root, as.character(context), "position_pr_auc",
    sprintf("%s_aligned_context_%d.tsv.gz", stem, context)
  )
}

official_path <- function(context) {
  file.path(
    results_root, as.character(context), "position_pr_auc",
    sprintf("pr_auc_context_%d.tsv", context)
  )
}

read_aligned <- function(path, site) {
  if (!file.exists(path)) stop("Missing aligned input: ", path)
  x <- read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("Gene", "Experimental_Position", "Pos", "Splicing", "Raw", "Usage_A")
  if (!identical(names(x), required)) {
    stop("Unexpected columns in ", path, ": ", paste(names(x), collapse = ","))
  }
  if (nrow(x) != expected_rows[[site]]) {
    stop("Unexpected row count in ", path, ": ", nrow(x))
  }
  if (length(unique(x$Gene)) != expected_genes) {
    stop("Unexpected construct count in ", path)
  }
  if (anyDuplicated(x[c("Gene", "Experimental_Position")])) {
    stop("Duplicate aligned keys in ", path)
  }
  numeric_columns <- c("Experimental_Position", "Pos", "Splicing", "Raw", "Usage_A")
  if (any(!is.finite(as.matrix(x[numeric_columns])))) {
    stop("Missing or non-finite values in ", path)
  }
  if (any(x$Experimental_Position != x$Pos + 1L)) {
    stop("Coordinate mapping failure in ", path)
  }
  if (any(x$Splicing < 0 | x$Splicing > 1)) {
    stop("Experimental splice-site usage outside [0,1] in ", path)
  }
  x <- x[order(x$Gene, x$Experimental_Position), ]
  rownames(x) <- NULL
  x
}

same_reference <- function(x, reference, site, context) {
  key_columns <- c("Gene", "Experimental_Position", "Pos")
  if (!identical(x[key_columns], reference[key_columns])) {
    stop("Candidate-position keys differ across contexts for ", site, " ", context)
  }
  difference <- max(abs(x$Splicing - reference$Splicing))
  if (!is.finite(difference) || difference > tolerance) {
    stop(
      "Experimental usage differs across contexts for ", site, " ", context,
      "; maximum difference=", format(difference, digits = 17)
    )
  }
  difference
}

compress_scores <- function(scores) {
  if (!length(scores)) return(list(scores = numeric(0), weights = numeric(0)))
  runs <- rle(sort(scores, decreasing = TRUE))
  list(scores = runs$values, weights = as.numeric(runs$lengths))
}

compute_pr_auc <- function(labels, scores) {
  n_positive <- sum(labels)
  n_negative <- sum(!labels)
  if (
    n_positive < 2L || n_negative < 2L ||
    length(unique(scores)) < 2L
  ) return(NA_real_)

  positive <- compress_scores(scores[labels])
  negative <- compress_scores(scores[!labels])
  value <- PRROC::pr.curve(
    scores.class0 = positive$scores,
    scores.class1 = negative$scores,
    weights.class0 = positive$weights,
    weights.class1 = negative$weights,
    curve = FALSE,
    max.compute = FALSE,
    min.compute = FALSE,
    rand.compute = FALSE,
    dg.compute = FALSE
  )$auc.integral
  unname(value)
}

# Mann-Whitney/rank definition. Average ranks give the standard half-credit for
# tied positive-negative scores. Scores are never reversed.
compute_roc_auc <- function(labels, scores) {
  n_positive <- sum(labels)
  n_negative <- sum(!labels)
  if (
    n_positive == 0L || n_negative == 0L ||
    length(unique(scores)) < 2L
  ) return(NA_real_)
  ranks <- rank(scores, ties.method = "average")
  (sum(ranks[labels]) - n_positive * (n_positive + 1) / 2) /
    (n_positive * n_negative)
}

safe_pearson <- function(x, y) {
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) return(NA_real_)
  suppressWarnings(cor(x, y, method = "pearson"))
}

metric_row <- function(x, site, context, threshold, include_roc = FALSE) {
  labels <- x$Splicing > threshold
  n_positive <- sum(labels)
  n_negative <- sum(!labels)
  prevalence <- n_positive / length(labels)
  pr_auc <- compute_pr_auc(labels, x$Raw)
  data.frame(
    site_type = site,
    context_nt = context,
    threshold = threshold,
    positive_rule = paste0("Splicing > ", format(threshold, scientific = FALSE)),
    n_positions = length(labels),
    n_positive = n_positive,
    n_negative = n_negative,
    prevalence = prevalence,
    pearson_score_vs_usage = if (include_roc) safe_pearson(x$Raw, x$Splicing) else NA_real_,
    roc_auc = if (include_roc) compute_roc_auc(labels, x$Raw) else NA_real_,
    pr_auc = pr_auc,
    pr_auc_lift_over_prevalence = if (prevalence > 0) pr_auc / prevalence else NA_real_,
    score_direction = "higher_score_is_positive",
    score_reversed = FALSE,
    repeated_scores_compressed = TRUE,
    stringsAsFactors = FALSE
  )
}

validate_prroc_optimization <- function(x) {
  labels <- x$Splicing > 0.02
  positive_scores <- head(x$Raw[labels], 50L)
  negative_scores <- head(x$Raw[!labels], 50L)
  if (length(positive_scores) < 2L || length(negative_scores) < 2L) {
    stop("Cannot construct deterministic PRROC validation subset")
  }
  legacy <- PRROC::pr.curve(
    scores.class0 = positive_scores,
    scores.class1 = negative_scores,
    curve = TRUE,
    dg.compute = TRUE
  )$auc.integral
  labels_subset <- c(rep(TRUE, length(positive_scores)), rep(FALSE, length(negative_scores)))
  scores_subset <- c(positive_scores, negative_scores)
  compressed <- compute_pr_auc(labels_subset, scores_subset)
  difference <- abs(unname(legacy) - compressed)
  if (!is.finite(difference) || difference > tolerance) {
    stop("Compressed PR-AUC does not reproduce legacy PRROC calculation")
  }
  c(legacy = unname(legacy), compressed = compressed, difference = difference)
}

continuous_rows <- list()
fixed_rows <- list()
audit_rows <- list()
continuous_index <- 0L
fixed_index <- 0L
audit_index <- 0L
reference_by_site <- list()

for (site in sites) {
  for (context in contexts) {
    path <- input_path(context, site)
    cat(sprintf("READ site=%s context=%d path=%s\n", site, context, path))
    flush.console()
    x <- read_aligned(path, site)

    if (is.null(reference_by_site[[site]])) {
      reference_by_site[[site]] <- x[c("Gene", "Experimental_Position", "Pos", "Splicing")]
      context_difference <- 0
    } else {
      context_difference <- same_reference(x, reference_by_site[[site]], site, context)
    }

    if (site == "DONOR") {
      check <- validate_prroc_optimization(x)
    } else {
      check <- c(legacy = NA_real_, compressed = NA_real_, difference = NA_real_)
    }

    for (threshold in threshold_grid) {
      continuous_index <- continuous_index + 1L
      continuous_rows[[continuous_index]] <- metric_row(
        x, site, context, threshold, include_roc = FALSE
      )
    }
    for (threshold in fixed_thresholds) {
      fixed_index <- fixed_index + 1L
      fixed_rows[[fixed_index]] <- metric_row(
        x, site, context, threshold, include_roc = TRUE
      )
    }

    audit_index <- audit_index + 1L
    audit_rows[[audit_index]] <- data.frame(
      site_type = site,
      context_nt = context,
      input_file = path,
      n_positions = nrow(x),
      n_constructs = length(unique(x$Gene)),
      duplicate_keys = 0L,
      coordinate_mapping = "Experimental_Position = Pos + 1",
      max_usage_difference_vs_first_context = context_difference,
      prroc_legacy_subset_auc = check[["legacy"]],
      prroc_compressed_subset_auc = check[["compressed"]],
      prroc_subset_difference = check[["difference"]],
      stringsAsFactors = FALSE
    )
    cat(sprintf("METRICS_COMPLETE site=%s context=%d\n", site, context))
    flush.console()
  }
}

continuous <- do.call(rbind, continuous_rows)
fixed <- do.call(rbind, fixed_rows)
audit <- do.call(rbind, audit_rows)

# Reproduce every overlapping official RAW PR-AUC value already generated.
reproduction_rows <- list()
reproduction_index <- 0L
for (context in contexts) {
  path <- official_path(context)
  if (!file.exists(path)) stop("Missing official PR-AUC result required for audit: ", path)
  official <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("Site_type", "Score_type", "Splicing_threshold", "PR_AUC_integral")
  if (!all(required %in% names(official))) {
    stop("Official PR-AUC table lacks required columns: ", path)
  }
  official <- official[official$Score_type == "Raw", ]
  if (nrow(official) != 8L) stop("Expected eight official RAW rows in ", path)
  for (i in seq_len(nrow(official))) {
    site <- toupper(official$Site_type[[i]])
    threshold <- official$Splicing_threshold[[i]]
    hit <- continuous[
      continuous$context_nt == context &
        continuous$site_type == site &
        abs(continuous$threshold - threshold) < tolerance,
    ]
    if (nrow(hit) != 1L) stop("Could not locate one new metric for official comparison")
    difference <- abs(hit$pr_auc[[1]] - official$PR_AUC_integral[[i]])
    if (!is.finite(difference) || difference > tolerance) {
      stop(
        "Official PR-AUC reproduction failure: context=", context,
        " site=", site, " threshold=", threshold,
        " difference=", format(difference, digits = 17)
      )
    }
    reproduction_index <- reproduction_index + 1L
    reproduction_rows[[reproduction_index]] <- data.frame(
      context_nt = context,
      site_type = site,
      threshold = threshold,
      official_pr_auc = official$PR_AUC_integral[[i]],
      recomputed_pr_auc = hit$pr_auc[[1]],
      absolute_difference = difference,
      status = "PASS",
      stringsAsFactors = FALSE
    )
  }
}
reproduction <- do.call(rbind, reproduction_rows)

write_tsv_atomic <- function(x, path) {
  temporary <- paste0(path, ".tmp")
  write.table(x, temporary, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  if (!file.rename(temporary, path)) stop("Could not atomically install ", path)
}

continuous_path <- file.path(output_dir, "AlphaGenome_context_PR_AUC_by_threshold_RAW.tsv")
fixed_path <- file.path(output_dir, "AlphaGenome_context_fixed_threshold_metrics_RAW.tsv")
audit_path <- file.path(output_dir, "AlphaGenome_context_analysis_audit_RAW.tsv")
reproduction_path <- file.path(output_dir, "AlphaGenome_context_official_reproduction_RAW.tsv")

write_tsv_atomic(continuous, continuous_path)
write_tsv_atomic(fixed, fixed_path)
write_tsv_atomic(audit, audit_path)
write_tsv_atomic(reproduction, reproduction_path)

cat(sprintf("PASS official_reproductions=%d max_difference=%.3g\n", nrow(reproduction), max(reproduction$absolute_difference)))
cat(sprintf("PASS continuous_metrics=%d fixed_metrics=%d\n", nrow(continuous), nrow(fixed)))
cat("Score direction fixed: higher AlphaGenome RAW score = positive; no reversal performed.\n")
cat("PRROC version:", as.character(utils::packageVersion("PRROC")), "\n")
cat("Wrote:", continuous_path, "\n")
cat("Wrote:", fixed_path, "\n")
cat("Wrote:", audit_path, "\n")
cat("Wrote:", reproduction_path, "\n")

