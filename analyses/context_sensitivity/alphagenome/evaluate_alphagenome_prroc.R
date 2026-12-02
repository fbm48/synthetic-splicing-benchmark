#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: evaluate_alphagenome_prroc.R <context> <donor.tsv.gz> <acceptor.tsv.gz> <output.tsv>")
}

context <- as.integer(args[[1]])
donor_path <- args[[2]]
acceptor_path <- args[[3]]
output_path <- args[[4]]

if (!requireNamespace("PRROC", quietly = TRUE)) {
  stop("PRROC is unavailable. Set R_LIBS_USER to the project-local R library.")
}

read_aligned <- function(path) {
  if (!file.exists(path)) stop("Missing aligned input: ", path)
  x <- read.delim(gzfile(path), check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("Gene", "Experimental_Position", "Pos", "Splicing", "Raw", "Usage_A")
  if (!identical(names(x), required)) {
    stop("Unexpected columns in ", path, ": ", paste(names(x), collapse = ","))
  }
  if (anyDuplicated(x[c("Gene", "Experimental_Position")])) stop("Duplicate aligned keys in ", path)
  if (any(!is.finite(as.matrix(x[c("Splicing", "Raw", "Usage_A")])))) stop("Non-finite values in ", path)
  if (any(x$Experimental_Position != x$Pos + 1L)) stop("Coordinate mapping failure in ", path)
  x
}

calculate_one <- function(x, site_type, score_name, threshold) {
  labels <- x$Splicing > threshold
  n_positive <- sum(labels)
  n_negative <- sum(!labels)
  prevalence <- n_positive / length(labels)
  scores <- x[[score_name]]
  positive <- compress_scores(scores[labels])
  negative <- compress_scores(scores[!labels])
  if (n_positive == 0L || n_negative == 0L || length(unique(scores)) < 2L) {
    auc <- NA_real_
  } else {
    pr <- PRROC::pr.curve(
      scores.class0 = positive$scores,
      scores.class1 = negative$scores,
      weights.class0 = positive$weights,
      weights.class1 = negative$weights,
      curve = FALSE,
      max.compute = FALSE,
      min.compute = FALSE,
      rand.compute = FALSE,
      dg.compute = FALSE
    )
    auc <- unname(pr$auc.integral)
  }
  data.frame(
    Context_nt = context,
    Site_type = site_type,
    Score_type = score_name,
    Splicing_threshold = threshold,
    Positive_rule = paste0("Splicing > ", format(threshold, scientific = FALSE)),
    N = length(labels),
    N_positive = n_positive,
    N_negative = n_negative,
    N_unique_positive_scores = length(positive$scores),
    N_unique_negative_scores = length(negative$scores),
    Prevalence = prevalence,
    PR_AUC_integral = auc,
    Lift_over_prevalence = auc / prevalence,
    Below_prevalence = ifelse(is.na(auc), NA, auc < prevalence),
    Score_reversed = FALSE,
    Repeated_scores_compressed = TRUE,
    PRROC_curve_computed = FALSE,
    PRROC_Davis_Goadrich_computed = FALSE,
    PRROC_version = as.character(utils::packageVersion("PRROC")),
    stringsAsFactors = FALSE
  )
}

compress_scores <- function(scores) {
  if (length(scores) == 0L) {
    return(list(scores = numeric(0), weights = numeric(0)))
  }
  runs <- rle(sort(scores, decreasing = TRUE))
  list(scores = runs$values, weights = as.numeric(runs$lengths))
}

validate_fast_mode <- function(x) {
  labels <- x$Splicing > 0.02
  positive_scores <- head(x$Raw[labels], 50L)
  negative_scores <- head(x$Raw[!labels], 50L)
  if (length(positive_scores) == 0L || length(negative_scores) == 0L) {
    stop("Cannot construct deterministic PRROC fast-mode validation subset")
  }
  legacy <- PRROC::pr.curve(
    scores.class0 = positive_scores,
    scores.class1 = negative_scores,
    curve = TRUE,
    dg.compute = TRUE
  )$auc.integral
  fast <- PRROC::pr.curve(
    scores.class0 = positive_scores,
    scores.class1 = negative_scores,
    curve = FALSE,
    max.compute = FALSE,
    min.compute = FALSE,
    rand.compute = FALSE,
    dg.compute = FALSE
  )$auc.integral
  compressed_positive <- compress_scores(positive_scores)
  compressed_negative <- compress_scores(negative_scores)
  compressed <- PRROC::pr.curve(
    scores.class0 = compressed_positive$scores,
    scores.class1 = compressed_negative$scores,
    weights.class0 = compressed_positive$weights,
    weights.class1 = compressed_negative$weights,
    curve = FALSE,
    max.compute = FALSE,
    min.compute = FALSE,
    rand.compute = FALSE,
    dg.compute = FALSE
  )$auc.integral
  difference_fast <- abs(unname(legacy) - unname(fast))
  difference_compressed <- abs(unname(legacy) - unname(compressed))
  cat(sprintf(
    paste0(
      "FAST_MODE_CHECK legacy_auc=%.17g fast_auc=%.17g compressed_auc=%.17g ",
      "fast_difference=%.3g compressed_difference=%.3g\n"
    ),
    legacy, fast, compressed, difference_fast, difference_compressed
  ))
  flush.console()
  if (
    !is.finite(difference_fast) || difference_fast > 1e-12 ||
    !is.finite(difference_compressed) || difference_compressed > 1e-12
  ) {
    stop("Fast/compressed PRROC mode does not reproduce legacy auc.integral")
  }
}

write_checkpoint <- function(rows, path) {
  checkpoint <- do.call(rbind, rows)
  temporary <- paste0(path, ".tmp")
  write.table(checkpoint, temporary, sep = "\t", quote = FALSE, row.names = FALSE)
  if (!file.rename(temporary, path)) stop("Could not atomically update ", path)
}

donor <- read_aligned(donor_path)
acceptor <- read_aligned(acceptor_path)
thresholds <- c(0, 0.01, 0.02, 0.05)
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
validate_fast_mode(donor)

result_rows <- list()
row_index <- 0L
for (site_type in c("donor", "acceptor")) {
  x <- if (site_type == "donor") donor else acceptor
  for (score_name in c("Raw", "Usage_A")) {
    for (threshold in thresholds) {
      cat(sprintf("START site=%s score=%s threshold=%g\n", site_type, score_name, threshold))
      flush.console()
      row_index <- row_index + 1L
      result_rows[[row_index]] <- calculate_one(x, site_type, score_name, threshold)
      write_checkpoint(result_rows, output_path)
      cat(sprintf(
        "DONE %d/16 site=%s score=%s threshold=%g PR_AUC=%.10g\n",
        row_index, site_type, score_name, threshold,
        result_rows[[row_index]]$PR_AUC_integral
      ))
      flush.console()
    }
  }
}

results <- do.call(rbind, result_rows)
print(results, row.names = FALSE)
cat("Wrote:", output_path, "\n")
