#!/usr/bin/env Rscript

# Final, deliberately limited cross-start check for Figure 4.
# Acceptor AlphaGenome (Usage), complete unweighted rows, multinomial GAM.
#
# Usage:
#   Rscript fit_AGU_crossstart.R DATASET INPUT_TSV OUTPUT_DIR VARIANT_ID

suppressPackageStartupMessages({
  library(mgcv)
  library(readr)
  library(dplyr)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Expected: DATASET INPUT_TSV OUTPUT_DIR VARIANT_ID")
dataset <- args[[1]]
if (!dataset %in% c("DoE", "GFP3125")) stop("DATASET must be DoE or GFP3125")
input_file <- normalizePath(args[[2]], mustWork = TRUE)
output_root <- args[[3]]
if (!args[[4]] %in% as.character(1:4)) stop("VARIANT_ID must be an integer from 1 to 4")
variant_id <- as.integer(args[[4]])

# The two vectors are historical GFP solutions used solely as optimizer starts.
# Every fit re-estimates smoothing parameters on the current input.
sp_newton <- c(729.379982107, 902.568624721, 555.967303437,
               0.000143397543987)
sp_bfgs <- c(1.83136824322e-06, 38.5770047296, 43498.0650257,
             2.16908369248e-05)

variant_table <- tibble::tribble(
  ~Variant_ID, ~Variant,              ~Optimizer_2, ~Start_source,
  1L,          "newton_from_newton", "newton",     "Historical GFP Newton seed",
  2L,          "bfgs_from_newton",   "bfgs",       "Historical GFP Newton seed",
  3L,          "newton_from_bfgs",   "newton",     "Historical GFP BFGS seed",
  4L,          "bfgs_from_bfgs",     "bfgs",       "Historical GFP BFGS seed"
)

if (is.na(variant_id) || !variant_id %in% variant_table$Variant_ID) {
  stop("VARIANT_ID must be an integer from 1 to 4")
}
spec <- variant_table[variant_table$Variant_ID == variant_id, ]
initial_sp <- if (spec$Start_source == "Historical GFP Newton seed") sp_newton else sp_bfgs

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
variant_dir <- file.path(output_root, spec$Variant)
if (dir.exists(variant_dir)) stop("Refusing to overwrite: ", variant_dir)
if (!dir.create(variant_dir)) stop("Cannot create: ", variant_dir)

writeLines(capture.output(sessionInfo()), file.path(variant_dir, "sessionInfo.txt"))
write_tsv(variant_table, file.path(variant_dir, "variant_definitions.tsv"))

df <- read_tsv(input_file, col_types = cols(.default = col_character()),
               na = c("", "NA", "NaN"), progress = FALSE, name_repair = "check_unique")
if (nrow(problems(df))) stop("TSV parsing problems detected")

required <- c("Sample", "Position", "Splicing", "Acceptor_AG",
              "Acceptor_Alphagenome-USAGE")
missing_columns <- setdiff(required, names(df))
if (length(missing_columns)) stop("Missing columns: ", paste(missing_columns, collapse=", "))
if (anyNA(df$Sample) || any(!nzchar(df$Sample)) || anyNA(df$Position)) stop("Missing Sample/Position keys")

strict_numeric <- function(x, name) {
  converted <- suppressWarnings(as.numeric(x))
  malformed <- !is.na(x) & is.na(converted)
  if (any(malformed)) stop("Non-numeric value in ", name, ": ", x[which(malformed)[1]])
  converted
}

usage <- strict_numeric(df$Splicing, "Splicing")
score <- strict_numeric(df$`Acceptor_Alphagenome-USAGE`,
                        "Acceptor_Alphagenome-USAGE")
position <- strict_numeric(df$Position, "Position")
if (any(!is.finite(position) | position != trunc(position) |
        position < 71 | position > 1027)) stop("Expected integer positions in 71..1027")
if (anyDuplicated(data.frame(Sample=df$Sample, Position=position)))
  stop("Duplicate Sample/Position keys")
if (anyNA(df$Acceptor_AG) || any(df$Acceptor_AG != "YES"))
  stop("Expected Acceptor_AG = YES throughout the input")
if (any(!is.finite(usage) | usage < 0 | usage > 1)) stop("Invalid Splicing values")
if (dataset == "GFP3125" && (nrow(df) != 229387L || n_distinct(df$Sample) != 3125L))
  stop("Unexpected GFP3125 Acceptor dimensions")

eligible <- is.finite(score)
dat <- tibble(Sample=df$Sample[eligible], Position=position[eligible],
              usage=usage[eligible], score_real=score[eligible])
if (n_distinct(dat$score_real) < 10L) stop("Fewer than 10 distinct finite scores")
if (any(dat$score_real < 0)) stop("Negative AlphaGenome Usage score")

dat$category <- as.integer(cut(
  dat$usage, breaks=c(-Inf, 0, 0.02, 0.10, 0.30, Inf),
  right=TRUE, labels=FALSE
)) - 1L
category_counts <- tabulate(dat$category + 1L, nbins=5L)
if (any(category_counts == 0L)) stop("At least one outcome category is absent")

dat$score_log <- log10(dat$score_real + 1e-3)
transformed_center <- mean(dat$score_log)
transformed_scale <- sd(dat$score_log)
if (!is.finite(transformed_scale) || transformed_scale == 0) stop("Invalid score SD")
dat$score_trans <- (dat$score_log - transformed_center) / transformed_scale

formula_list <- list(
  category ~ s(score_trans, k=10),
  ~ s(score_trans, k=10),
  ~ s(score_trans, k=10),
  ~ s(score_trans, k=10)
)
optimizer_value <- c("outer", spec$Optimizer_2)

metadata <- tibble(
  Dataset=dataset, Input=input_file, MD5=unname(tools::md5sum(input_file)),
  Variant_ID=spec$Variant_ID, Variant=spec$Variant,
  N_full_rows=nrow(dat), Unique_scores=n_distinct(dat$score_real),
  Data_representation="FULL_ROWS_UNWEIGHTED", K_basis=10L,
  Family="mgcv::multinom(K=4)", Method="REML",
  Optimizer=paste(optimizer_value, collapse=";"),
  Start_source=spec$Start_source,
  Initial_SP=paste(signif(initial_sp, 12), collapse=";"),
  Transformation="log10(x+0.001), then standardize",
  Transformed_center=transformed_center,
  Transformed_scale=transformed_scale
)
write_tsv(metadata, file.path(variant_dir, "metadata.tsv"))
write_tsv(tibble(Category=0:4, N=category_counts),
          file.path(variant_dir, "category_counts.tsv"))

warnings_seen <- character()
fit <- NULL
started <- proc.time()[[3]]
audit <- list(
  Dataset=dataset, Variant_ID=spec$Variant_ID, Variant=spec$Variant, Status="ERROR", Reason="",
  N=nrow(dat), Unique_scores=n_distinct(dat$score_real), K_basis=10L,
  Method="REML", Optimizer=paste(optimizer_value, collapse=";"),
  Start_source=spec$Start_source,
  Initial_SP=paste(signif(initial_sp, 12), collapse=";"), Warnings=""
)

tryCatch(withCallingHandlers({
  fit <- mgcv::gam(
    formula_list, family=mgcv::multinom(K=4), method="REML",
    optimizer=optimizer_value, data=dat,
    in.out=list(sp=initial_sp, scale=1),
    control=mgcv::gam.control(maxit=300)
  )
  audit$Elapsed_seconds <- proc.time()[[3]] - started
  audit$Converged <- if (is.null(fit$converged)) NA else isTRUE(fit$converged)
  audit$Outer_convergence <- if (is.null(fit$outer.info$conv)) NA_character_ else
    paste(fit$outer.info$conv, collapse="; ")
  audit$Maximum_absolute_gradient <- if (is.null(fit$outer.info$grad)) NA_real_ else
    max(abs(fit$outer.info$grad))
  audit$REML_score <- if (length(fit$gcv.ubre) == 1L) unname(fit$gcv.ubre) else NA_real_
  audit$Total_EDF <- sum(fit$edf)
  audit$Smoothing_parameters <- paste(signif(fit$sp, 12), collapse=";")
  audit$Coefficients_finite <- all(is.finite(coef(fit)))

  hessian <- fit$outer.info$hess
  audit$Minimum_outer_Hessian_eigenvalue <- if (is.null(hessian) || any(!is.finite(hessian))) {
    NA_real_
  } else {
    min(eigen((hessian + t(hessian))/2, symmetric=TRUE, only.values=TRUE)$values)
  }

  probability_grid <- tibble(score_real=seq(min(dat$score_real),
                                             max(dat$score_real), length.out=200L))
  probability_grid$score_log <- log10(probability_grid$score_real + 1e-3)
  probability_grid$score_trans <-
    (probability_grid$score_log - transformed_center) / transformed_scale
  probabilities <- as.matrix(predict(fit, newdata=probability_grid, type="response"))
  if (!identical(dim(probabilities), c(200L, 5L))) stop("Unexpected probability dimensions")
  if (any(!is.finite(probabilities))) stop("Non-finite probabilities")
  colnames(probabilities) <- c("cat_none", "cat_verylow", "cat_low", "cat_mid", "cat_high")
  audit$Max_sum_error <- max(abs(rowSums(probabilities) - 1))
  audit$Min_probability <- min(probabilities)
  audit$Max_probability <- max(probabilities)
  if (audit$Max_sum_error > 1e-8 || audit$Min_probability < -1e-8 ||
      audit$Max_probability > 1 + 1e-8) stop("Invalid category probabilities")

  probability_grid <- bind_cols(probability_grid, as_tibble(probabilities)) %>%
    mutate(p0=cat_verylow+cat_low+cat_mid+cat_high,
           p002=cat_low+cat_mid+cat_high,
           p010=cat_mid+cat_high, p030=cat_high)
  grid_midpoints <- (probability_grid$score_real[-1] +
                     head(probability_grid$score_real, -1))/2
  nearest_cell <- findInterval(dat$score_real, c(-Inf, grid_midpoints, Inf))
  probability_grid$N_nearest_cell <- tabulate(nearest_cell, nbins=200L)
  probability_grid$N_constructs_nearest_cell <- vapply(seq_len(200L), function(i)
    length(unique(dat$Sample[nearest_cell == i])), integer(1))
  probability_grid$Variant_ID <- spec$Variant_ID
  probability_grid$Variant <- spec$Variant

  probability_grid$Site <- "Acceptor"
  probability_grid$Predictor <- "Acceptor_Alphagenome-USAGE"
  write_tsv(probability_grid, file.path(variant_dir, "probabilities.tsv"))
  saveRDS(list(
    model=fit, dataset=dataset, site="Acceptor",
    predictor="Acceptor_Alphagenome-USAGE",
    score_range=range(dat$score_real), score_is_nonnegative=TRUE,
    transformation="log10(x+0.001), then standardize",
    raw_center=mean(dat$score_real), raw_scale=sd(dat$score_real),
    transformed_center=transformed_center, transformed_scale=transformed_scale,
    categories=c("No splicing", "0–0.02", "0.02–0.10", "0.10–0.30", ">0.30"),
    data_representation="FULL_ROWS_UNWEIGHTED"
  ), file.path(variant_dir, "Acceptor_Alphagenome-USAGE_model.rds"))
  write_tsv(tibble(Coefficient=names(coef(fit)), Estimate=as.numeric(coef(fit))),
            file.path(variant_dir, "coefficients.tsv"))
  writeLines(capture.output(summary(fit)), file.path(variant_dir, "model_summary.txt"))

  outer_ok <- identical(audit$Outer_convergence, "full convergence")
  inner_ok <- is.na(audit$Converged) || isTRUE(audit$Converged)
  numerical_ok <- isTRUE(audit$Coefficients_finite) &&
    audit$Max_sum_error <= 1e-8 && audit$Min_probability >= -1e-8 &&
    audit$Max_probability <= 1 + 1e-8
  audit$Status <- if (inner_ok && outer_ok && numerical_ok && !length(warnings_seen))
    "CANDIDATE_OK" else "REVIEW_REQUIRED"
  if (audit$Status != "CANDIDATE_OK")
    audit$Reason <- "Inspect warnings and convergence diagnostics"
}, warning=function(w) {
  warnings_seen <<- unique(c(warnings_seen, conditionMessage(w)))
  message("WARNING [", spec$Variant, "]: ", conditionMessage(w))
  invokeRestart("muffleWarning")
}), error=function(e) {
  audit$Elapsed_seconds <<- proc.time()[[3]] - started
  audit$Reason <<- conditionMessage(e)
})

audit$Warnings <- paste(warnings_seen, collapse=" | ")
audit_table <- as_tibble(audit)
write_tsv(audit_table, file.path(variant_dir, "audit.tsv"))
print(audit_table, width=Inf)
message("Outputs: ", variant_dir)

