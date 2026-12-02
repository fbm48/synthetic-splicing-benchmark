#!/usr/bin/env Rscript

# Construct-clustered bootstrap for AlphaGenome context selection.
# The primary statistic is fixed in advance: the mean of eight fixed-direction
# RAW PR-AUC values (two site types x thresholds 0, 0.01, 0.02 and 0.05).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L || length(args) > 4L) {
  stop(
    "Usage: bootstrap_alphagenome_context_selection.R ",
    "<alphagenome_results_root> <output_dir> [replicates=2000] [seed=20260910]"
  )
}

results_root <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
replicates <- if (length(args) >= 3L) as.integer(args[[3]]) else 2000L
seed <- if (length(args) >= 4L) as.integer(args[[4]]) else 20260910L
if (is.na(replicates) || replicates < 100L) stop("replicates must be >= 100")
if (is.na(seed)) stop("seed must be an integer")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("PRROC", quietly = TRUE)) {
  stop("PRROC is unavailable. Set R_LIBS_USER to the project-local R library.")
}

contexts <- c(16384L, 131072L, 524288L, 1048576L)
sites <- c("DONOR", "ACCEPTOR")
thresholds <- c(0, 0.01, 0.02, 0.05)
expected_rows <- c(DONOR = 147014L, ACCEPTOR = 229387L)
expected_genes <- 3125L
tolerance <- 1e-12
checkpoint_every <- 100L

input_path <- function(context, site) {
  file.path(
    results_root, as.character(context), "position_pr_auc",
    sprintf("%s_aligned_context_%d.tsv.gz", tolower(site), context)
  )
}

official_path <- function(context) {
  file.path(
    results_root, as.character(context), "position_pr_auc",
    sprintf("pr_auc_context_%d.tsv", context)
  )
}

read_aligned <- function(path, site) {
  if (!file.exists(path)) stop("Missing input: ", path)
  x <- read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("Gene", "Experimental_Position", "Pos", "Splicing", "Raw", "Usage_A")
  if (!identical(names(x), required)) stop("Unexpected columns in ", path)
  if (nrow(x) != expected_rows[[site]]) stop("Unexpected row count in ", path)
  if (length(unique(x$Gene)) != expected_genes) stop("Unexpected construct count in ", path)
  if (anyDuplicated(x[c("Gene", "Experimental_Position")])) stop("Duplicate keys in ", path)
  if (any(!is.finite(as.matrix(x[c("Experimental_Position", "Pos", "Splicing", "Raw")]))) ) {
    stop("Non-finite required values in ", path)
  }
  if (any(x$Experimental_Position != x$Pos + 1L)) stop("Coordinate mismatch in ", path)
  if (any(x$Splicing < 0 | x$Splicing > 1)) stop("Splicing outside [0,1] in ", path)
  x <- x[order(x$Gene, x$Experimental_Position), c("Gene", "Experimental_Position", "Pos", "Splicing", "Raw")]
  rownames(x) <- NULL
  x
}

same_evaluation_universe <- function(x, reference, site, context) {
  keys <- c("Gene", "Experimental_Position", "Pos")
  if (!identical(x[keys], reference[keys])) {
    stop("Evaluation keys differ for ", site, " context ", context)
  }
  difference <- max(abs(x$Splicing - reference$Splicing))
  if (!is.finite(difference) || difference > tolerance) {
    stop("Experimental usage differs for ", site, " context ", context)
  }
}

prepare_scores <- function(x, gene_order) {
  score_levels <- sort(unique(x$Raw), decreasing = TRUE)
  score_bin <- match(x$Raw, score_levels)
  gene_index <- match(x$Gene, gene_order)
  if (anyNA(score_bin) || anyNA(gene_index)) stop("Internal index construction failure")
  # Five mutually exclusive usage classes induced by the four nested positive
  # definitions. Class 0 is negative at every threshold; class 4 is positive
  # at every threshold. This permits one weighted tabulation per context and
  # bootstrap replicate instead of rescanning all positions for each threshold.
  usage_class <-
    as.integer(x$Splicing > thresholds[[1]]) +
    as.integer(x$Splicing > thresholds[[2]]) +
    as.integer(x$Splicing > thresholds[[3]]) +
    as.integer(x$Splicing > thresholds[[4]])
  list(
    score_levels = score_levels,
    score_bin = score_bin,
    n_score_levels = length(score_levels),
    usage_class = usage_class,
    joint_bin = score_bin + usage_class * length(score_levels),
    gene_index = gene_index,
    splicing = x$Splicing,
    raw_scores = x$Raw
  )
}

pr_auc_from_score_weights <- function(score_levels, positive_weights, negative_weights) {
  positive_keep <- positive_weights > 0
  negative_keep <- negative_weights > 0
  n_positive <- sum(positive_weights)
  n_negative <- sum(negative_weights)
  if (
    n_positive < 2 || n_negative < 2 ||
    sum(positive_keep | negative_keep) < 2L
  ) return(NA_real_)

  unname(PRROC::pr.curve(
    scores.class0 = score_levels[positive_keep],
    scores.class1 = score_levels[negative_keep],
    weights.class0 = positive_weights[positive_keep],
    weights.class1 = negative_weights[negative_keep],
    curve = FALSE,
    max.compute = FALSE,
    min.compute = FALSE,
    rand.compute = FALSE,
    dg.compute = FALSE
  )$auc.integral)
}

weighted_pr_aucs <- function(prepared, observation_weights) {
  number_of_joint_bins <- prepared$n_score_levels * 5L
  # Base R tabulate() does not accept weights. rowsum() performs the required
  # exact grouped sum of construct multiplicities in compiled code.
  observed_sums <- rowsum(
    matrix(observation_weights, ncol = 1L),
    group = prepared$joint_bin,
    reorder = FALSE
  )
  joint_weights <- numeric(number_of_joint_bins)
  observed_bins <- as.integer(rownames(observed_sums))
  if (anyNA(observed_bins) || any(observed_bins < 1L | observed_bins > number_of_joint_bins)) {
    stop("Weighted score-bin aggregation failure")
  }
  joint_weights[observed_bins] <- observed_sums[, 1L]
  by_score_and_usage <- matrix(
    joint_weights,
    nrow = prepared$n_score_levels,
    ncol = 5L
  )
  values <- numeric(length(thresholds))
  for (threshold_index in seq_along(thresholds)) {
    negative_weights <- rowSums(
      by_score_and_usage[, seq_len(threshold_index), drop = FALSE]
    )
    positive_columns <- seq.int(threshold_index + 1L, 5L)
    positive_weights <- rowSums(
      by_score_and_usage[, positive_columns, drop = FALSE]
    )
    values[[threshold_index]] <- pr_auc_from_score_weights(
      prepared$score_levels, positive_weights, negative_weights
    )
  }
  names(values) <- as.character(thresholds)
  values
}

compress_unweighted <- function(scores) {
  runs <- rle(sort(scores, decreasing = TRUE))
  list(scores = runs$values, weights = as.numeric(runs$lengths))
}

unweighted_pr_auc <- function(labels, scores) {
  positive <- compress_unweighted(scores[labels])
  negative <- compress_unweighted(scores[!labels])
  unname(PRROC::pr.curve(
    scores.class0 = positive$scores,
    scores.class1 = negative$scores,
    weights.class0 = positive$weights,
    weights.class1 = negative$weights,
    curve = FALSE,
    max.compute = FALSE,
    min.compute = FALSE,
    rand.compute = FALSE,
    dg.compute = FALSE
  )$auc.integral)
}

write_atomic <- function(x, path) {
  temporary <- paste0(path, ".tmp")
  write.table(x, temporary, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  if (!file.rename(temporary, path)) stop("Could not atomically write ", path)
}

data_by_site <- setNames(vector("list", length(sites)), sites)
reference_by_site <- setNames(vector("list", length(sites)), sites)
gene_order <- NULL

for (site in sites) {
  data_by_site[[site]] <- setNames(vector("list", length(contexts)), as.character(contexts))
  for (context in contexts) {
    path <- input_path(context, site)
    cat(sprintf("READ site=%s context=%d\n", site, context))
    x <- read_aligned(path, site)
    current_genes <- sort(unique(x$Gene))
    if (is.null(gene_order)) gene_order <- current_genes
    if (!identical(current_genes, gene_order)) stop("Construct sets differ across inputs")
    if (is.null(reference_by_site[[site]])) {
      reference_by_site[[site]] <- x[c("Gene", "Experimental_Position", "Pos", "Splicing")]
    } else {
      same_evaluation_universe(x, reference_by_site[[site]], site, context)
    }
    data_by_site[[site]][[as.character(context)]] <- prepare_scores(x, gene_order)
  }
}
if (length(gene_order) != expected_genes) stop("Final construct count is not 3,125")

# Point estimates and exact reproduction of all 32 official component metrics.
point_components <- list()
point_index <- 0L
ones <- rep(1, expected_genes)
for (context in contexts) {
  official <- read.delim(official_path(context), check.names = FALSE, stringsAsFactors = FALSE)
  official <- official[official$Score_type == "Raw", ]
  if (nrow(official) != 8L) stop("Expected eight official RAW metrics for context ", context)
  for (site in sites) {
    prepared <- data_by_site[[site]][[as.character(context)]]
    observation_weights <- ones[prepared$gene_index]
    values <- weighted_pr_aucs(prepared, observation_weights)
    for (threshold_index in seq_along(thresholds)) {
      threshold <- thresholds[[threshold_index]]
      value <- values[[threshold_index]]
      hit <- official[
        toupper(official$Site_type) == site &
          abs(official$Splicing_threshold - threshold) < tolerance,
      ]
      if (nrow(hit) != 1L) stop("Official metric lookup failure")
      difference <- abs(value - hit$PR_AUC_integral[[1]])
      if (!is.finite(difference) || difference > tolerance) {
        stop("Point-estimate reproduction failure; difference=", difference)
      }
      point_index <- point_index + 1L
      point_components[[point_index]] <- data.frame(
        context_nt = context,
        site_type = site,
        threshold = threshold,
        pr_auc = value,
        official_pr_auc = hit$PR_AUC_integral[[1]],
        absolute_difference = difference,
        stringsAsFactors = FALSE
      )
    }
  }
}
point_components <- do.call(rbind, point_components)

point_context <- aggregate(pr_auc ~ context_nt, point_components, mean)
point_donor <- aggregate(
  pr_auc ~ context_nt,
  point_components[point_components$site_type == "DONOR", ], mean
)
point_acceptor <- aggregate(
  pr_auc ~ context_nt,
  point_components[point_components$site_type == "ACCEPTOR", ], mean
)
names(point_context)[2] <- "primary_mean_pr_auc"
names(point_donor)[2] <- "donor_mean_pr_auc"
names(point_acceptor)[2] <- "acceptor_mean_pr_auc"
point_estimates <- Reduce(
  function(x, y) merge(x, y, by = "context_nt", sort = FALSE),
  list(point_context, point_donor, point_acceptor)
)
point_estimates <- point_estimates[match(contexts, point_estimates$context_nt), ]

# Validate weighted cluster multiplicities against explicit row replication for
# a deterministic bootstrap sample.
set.seed(seed + 1L)
validation_counts <- tabulate(
  sample.int(expected_genes, expected_genes, replace = TRUE),
  nbins = expected_genes
)
validation_prepared <- data_by_site[["DONOR"]][[as.character(1048576L)]]
validation_row_weights <- validation_counts[validation_prepared$gene_index]
validation_labels <- validation_prepared$splicing > 0.02
weighted_validation <- weighted_pr_aucs(
  validation_prepared, validation_row_weights
)[[as.character(0.02)]]
expanded_scores <- rep(validation_prepared$raw_scores, validation_row_weights)
expanded_labels <- rep(validation_labels, validation_row_weights)
expanded_validation <- unweighted_pr_auc(expanded_labels, expanded_scores)
validation_difference <- abs(weighted_validation - expanded_validation)
if (!is.finite(validation_difference) || validation_difference > tolerance) {
  stop("Cluster-weight validation failed; difference=", validation_difference)
}

cat(sprintf(
  "PASS point_metrics=32 max_official_difference=%.3g cluster_weight_difference=%.3g\n",
  max(point_components$absolute_difference), validation_difference
))
cat(sprintf("BOOTSTRAP replicates=%d seed=%d clusters=%d\n", replicates, seed, expected_genes))
flush.console()

replicate_path <- file.path(output_dir, "AlphaGenome_context_cluster_bootstrap_replicates.tsv")
replicate_rows <- vector("list", replicates)
set.seed(seed)

for (bootstrap_index in seq_len(replicates)) {
  gene_counts <- tabulate(
    sample.int(expected_genes, expected_genes, replace = TRUE),
    nbins = expected_genes
  )
  component_values <- array(
    NA_real_,
    dim = c(length(contexts), length(sites), length(thresholds)),
    dimnames = list(as.character(contexts), sites, as.character(thresholds))
  )

  for (site in sites) {
    # Keys and their ordering are identical across contexts for a site, so the
    # same cluster multiplicities apply to every context comparison.
    first_prepared <- data_by_site[[site]][[as.character(contexts[[1]])]]
    observation_weights <- gene_counts[first_prepared$gene_index]
    for (context in contexts) {
      prepared <- data_by_site[[site]][[as.character(context)]]
      if (!identical(prepared$gene_index, first_prepared$gene_index)) {
        stop("Row ordering differs unexpectedly across contexts")
      }
      component_values[as.character(context), site, ] <-
        weighted_pr_aucs(prepared, observation_weights)
    }
  }

  if (anyNA(component_values) || any(!is.finite(component_values))) {
    stop("Invalid PR-AUC in bootstrap replicate ", bootstrap_index)
  }
  context_scores <- apply(component_values, 1L, mean)
  donor_scores <- apply(component_values[, "DONOR", , drop = FALSE], 1L, mean)
  acceptor_scores <- apply(component_values[, "ACCEPTOR", , drop = FALSE], 1L, mean)
  maximum <- max(context_scores)
  winner_indices <- which(abs(context_scores - maximum) <= tolerance)
  winner <- paste(names(context_scores)[winner_indices], collapse = ";")

  replicate_rows[[bootstrap_index]] <- data.frame(
    replicate = bootstrap_index,
    score_16384 = context_scores[["16384"]],
    score_131072 = context_scores[["131072"]],
    score_524288 = context_scores[["524288"]],
    score_1048576 = context_scores[["1048576"]],
    best_context = winner,
    unique_winner = length(winner_indices) == 1L,
    delta_1048576_minus_524288 =
      context_scores[["1048576"]] - context_scores[["524288"]],
    donor_delta_1048576_minus_524288 =
      donor_scores[["1048576"]] - donor_scores[["524288"]],
    acceptor_delta_1048576_minus_524288 =
      acceptor_scores[["1048576"]] - acceptor_scores[["524288"]],
    stringsAsFactors = FALSE
  )

  if (bootstrap_index %% checkpoint_every == 0L || bootstrap_index == replicates) {
    partial <- do.call(rbind, replicate_rows[seq_len(bootstrap_index)])
    write_atomic(partial, replicate_path)
    cat(sprintf("CHECKPOINT %d/%d\n", bootstrap_index, replicates))
    flush.console()
  }
}

bootstrap <- do.call(rbind, replicate_rows)

summarize_delta <- function(column, point_value, label) {
  values <- bootstrap[[column]]
  data.frame(
    statistic = label,
    point_estimate = point_value,
    bootstrap_mean = mean(values),
    bootstrap_bias = mean(values) - point_value,
    bootstrap_standard_error = sd(values),
    percentile_CI_2.5 = unname(quantile(values, 0.025, type = 7)),
    percentile_CI_97.5 = unname(quantile(values, 0.975, type = 7)),
    probability_delta_gt_0 = mean(values > 0),
    probability_delta_eq_0 = mean(values == 0),
    replicates = replicates,
    seed = seed,
    resampling_unit = "GFP_construct",
    ci_method = "cluster_bootstrap_percentile",
    stringsAsFactors = FALSE
  )
}

point_1m <- point_estimates[point_estimates$context_nt == 1048576L, ]
point_524k <- point_estimates[point_estimates$context_nt == 524288L, ]
bootstrap_summary <- rbind(
  summarize_delta(
    "delta_1048576_minus_524288",
    point_1m$primary_mean_pr_auc - point_524k$primary_mean_pr_auc,
    "Primary mean of 8 RAW PR-AUC: 1048576 - 524288"
  ),
  summarize_delta(
    "donor_delta_1048576_minus_524288",
    point_1m$donor_mean_pr_auc - point_524k$donor_mean_pr_auc,
    "Mean of 4 donor RAW PR-AUC: 1048576 - 524288"
  ),
  summarize_delta(
    "acceptor_delta_1048576_minus_524288",
    point_1m$acceptor_mean_pr_auc - point_524k$acceptor_mean_pr_auc,
    "Mean of 4 acceptor RAW PR-AUC: 1048576 - 524288"
  )
)

winner_counts <- as.data.frame(table(bootstrap$best_context), stringsAsFactors = FALSE)
names(winner_counts) <- c("best_context", "n_replicates")
winner_counts$frequency <- winner_counts$n_replicates / replicates
winner_counts$replicates <- replicates
winner_counts$seed <- seed
winner_counts <- winner_counts[order(-winner_counts$frequency, winner_counts$best_context), ]

write_atomic(
  point_components,
  file.path(output_dir, "AlphaGenome_context_primary_component_point_estimates.tsv")
)
write_atomic(
  point_estimates,
  file.path(output_dir, "AlphaGenome_context_primary_point_estimates.tsv")
)
write_atomic(
  bootstrap_summary,
  file.path(output_dir, "AlphaGenome_context_cluster_bootstrap_summary.tsv")
)
write_atomic(
  winner_counts,
  file.path(output_dir, "AlphaGenome_context_cluster_bootstrap_winner_frequency.tsv")
)

audit <- data.frame(
  replicates = replicates,
  seed = seed,
  n_construct_clusters = expected_genes,
  contexts = paste(contexts, collapse = ","),
  site_types = paste(sites, collapse = ","),
  thresholds = paste(thresholds, collapse = ","),
  positive_rule = "Splicing > threshold",
  score_type = "RAW_plus_strand",
  score_direction = "higher_score_is_positive",
  score_reversed = FALSE,
  primary_statistic = "unweighted_mean_of_8_PRROC_auc_integral_values",
  resampling = "paired_construct_cluster_bootstrap_with_replacement",
  ci_method = "percentile_95_percent",
  max_point_difference_vs_official = max(point_components$absolute_difference),
  weighted_vs_expanded_validation_difference = validation_difference,
  PRROC_version = as.character(utils::packageVersion("PRROC")),
  stringsAsFactors = FALSE
)
write_atomic(
  audit,
  file.path(output_dir, "AlphaGenome_context_cluster_bootstrap_audit.tsv")
)

print(point_estimates, row.names = FALSE)
print(bootstrap_summary, row.names = FALSE)
print(winner_counts, row.names = FALSE)
cat("PASS: construct-clustered context-selection bootstrap complete\n")
cat("Wrote:", output_dir, "\n")
