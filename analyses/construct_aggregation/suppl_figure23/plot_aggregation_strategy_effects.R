#!/usr/bin/env Rscript
# Run from the folder containing the WIDE matrix.
# The strategy-level plot is Supplementary Figure 23A.

suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
    library(ggplot2)
})

input_file <- "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv"
outdir <- "AUC_score_type_dispersion_by_predictor_full_sweep"
threshold_grid <- (0:99) / 100

df <- read_tsv(
    input_file,
    col_types = cols(.default = col_character()),
    na = c("", "NA"),
    show_col_types = FALSE,
    name_repair = "check_unique"
)

if (nrow(problems(df))) stop("Input TSV parsing problems; inspect problems(df).")

# Validate the new matrix before reshaping. No scores are recalculated here.
if (!all(c("Sample", "Splicing") %in% names(df)))
    stop("The matrix must contain Sample and Splicing columns.")
if (anyNA(df$Sample) || any(trimws(df$Sample) == "") || anyDuplicated(df$Sample))
    stop("Expected one row per construct with a unique, non-missing Sample.")
score_cols <- setdiff(names(df), c("Sample", "Splicing"))
for (column in c("Splicing", score_cols)) {
    original <- df[[column]]
    parsed <- suppressWarnings(as.numeric(original))
    if (any(!is.na(original) & is.na(parsed)))
        stop("Non-numeric values in column: ", column)
    df[[column]] <- parsed
}
if (any(!is.finite(df$Splicing)) || any(df$Splicing < 0 | df$Splicing > 1))
    stop("Splicing must be a construct-level fraction between 0 and 1.")
if (any(!grepl(" \\| ", score_cols)))
    stop("Every score header must follow Predictor | Method.")
expected_methods <- c("MaxDonor", "MaxAcceptor", "SumAllDonors", "SumAllAcceptors",
                      "SumAllD&As", "SumBestD&A", "ArithmPaired", "GeomPaired")
expected_predictors <- c("NNSplice", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
    "GeneSplicer", "MaxEntScan", "OpenspliceAI", "PSSM", "SpliceAI", "Spliceator",
    "SpliceFinder", "SpliceTransformer", "Pangolin (Raw)", "Pangolin (Usage)")
expected_cols <- unlist(lapply(expected_predictors, function(p)
    paste(p, expected_methods, sep = " | ")), use.names = FALSE)
if (nrow(df) != 3125L || length(score_cols) != 104L || !setequal(score_cols, expected_cols))
    stop("Expected 3125 constructs and exactly 13 predictor outputs x 8 strategies. ",
         "Use the current Pangolin_same_as_rest master matrix without MaxScore.")

# The Mann–Whitney rank formula gives half credit to tied scores.
# Rank each score column once, then evaluate it against all threshold labels.
roc_sweep <- function(scores, splicing, thresholds) {
    positive <- outer(splicing, thresholds, ">")
    n_positive <- colSums(positive)
    n_negative <- nrow(scores) - n_positive
    valid <- n_positive > 0L & n_negative > 0L
    auc <- matrix(NA_real_, nrow = length(thresholds), ncol = ncol(scores))
    if (any(valid)) {
        score_ranks <- vapply(seq_len(ncol(scores)), function(i) {
            rank(scores[, i], ties.method = "average")
        }, numeric(nrow(scores)))
        positive_ranks <- crossprod(positive[, valid, drop = FALSE], score_ranks)
        auc[valid, ] <- (positive_ranks - n_positive[valid] * (n_positive[valid] + 1) / 2) /
            (n_positive[valid] * n_negative[valid])
    }
    data.frame(Threshold = rep(thresholds, times = ncol(scores)),
               Method = rep(colnames(scores), each = length(thresholds)),
               ROC_AUC = as.vector(auc), N_common_constructs = nrow(scores),
               N_positive = rep(n_positive, times = ncol(scores)),
               N_negative = rep(n_negative, times = ncol(scores)))
}

sweep <- bind_rows(lapply(expected_predictors, function(predictor) {
    cols <- paste(predictor, expected_methods, sep = " | ")
    scores <- as.matrix(df[cols])
    colnames(scores) <- expected_methods
    complete <- rowSums(!is.finite(scores)) == 0L
    roc_sweep(scores[complete, , drop = FALSE], df$Splicing[complete], threshold_grid) %>%
        mutate(Predictor = predictor, .before = 1)
}))
# Predictors need at least one evaluable threshold. All included predictors and
# strategies are then averaged over the same grid points with both classes.
eligible <- unique(sweep$Predictor[is.finite(sweep$ROC_AUC)])
if (!length(eligible)) stop("No predictor has an evaluable ROC-AUC on the threshold grid.")
common_thresholds <- sweep %>%
    filter(Predictor %in% eligible) %>%
    group_by(Threshold) %>%
    summarise(Valid_for_all = all(is.finite(ROC_AUC)), .groups = "drop") %>%
    filter(Valid_for_all) %>% pull(Threshold)
if (!length(common_thresholds)) stop("No thresholds have both classes for every eligible predictor.")
excluded <- setdiff(expected_predictors, eligible)
if (length(excluded)) warning("No evaluable thresholds for: ", paste(excluded, collapse = ", "))

sweep <- sweep %>% mutate(Used_in_mean = Predictor %in% eligible & Threshold %in% common_thresholds)
deltas <- sweep %>%
    filter(Used_in_mean) %>%
    group_by(Predictor, Method) %>%
    summarise(Mean_ROC_AUC = mean(ROC_AUC), N_thresholds = n(),
              N_common_constructs = first(N_common_constructs), .groups = "drop") %>%
    group_by(Predictor) %>%
    mutate(Predictor_mean_ROC_AUC = mean(Mean_ROC_AUC),
           Delta_ROC_AUC = Mean_ROC_AUC - Predictor_mean_ROC_AUC) %>%
    ungroup() %>%
    mutate(Method = recode(Method, "SumBestD&A" = "SumMaxD&A"))
dispersion <- deltas %>%
    group_by(Predictor) %>%
    summarise(Predictor_mean_ROC_AUC = first(Predictor_mean_ROC_AUC),
              N_common_constructs = first(N_common_constructs),
              Mean_absolute_delta = mean(abs(Delta_ROC_AUC)),
              SD_delta = sd(Delta_ROC_AUC),
              Delta_range = max(Delta_ROC_AUC) - min(Delta_ROC_AUC), .groups = "drop") %>%
    arrange(Mean_absolute_delta, Predictor)

method_colors <- c(
    "MaxDonor"        = "#1b9e77",
    "MaxAcceptor"     = "#66a61e",
    "SumMaxD&A"       = "#7570b3",
    "SumAllDonors"    = "#d95f02",
    "SumAllAcceptors" = "#e7298a",
    "SumAllD&As"      = "#a6761d",
    "GeomPaired"      = "#1f78b4",
    "ArithmPaired"     = "#e31a1c"
)

# Predictor colours from Plot_GFP6138_DONOR_ROC_AUC, with display names.
predictor_colors <- c(
    "AlphaGenome (Raw)" = "#0072B2",
    "AlphaGenome (Usage)" = "#009E73",
    "GeneSplicer" = "#AA4499",
    "MaxEntScan" = "#bc8a5f",
    "NNSplice" = "#F0E442",
    "OpenspliceAI" = "purple2",
    "Pangolin (Raw)" = "#222222",
    "Pangolin (Usage)" = "#117733",
    "PSSM" = "#CC79A7",
    "SpliceAI" = "#56B4E9",
    "Spliceator" = "#999999",
    "SpliceFinder" = "#D55E00",
    "SpliceTransformer" = "red")

strategy_summary <- deltas %>%
    group_by(Method) %>%
    summarise(Mean_delta = mean(Delta_ROC_AUC), N_predictors = n(),
              N_above_mean = sum(Delta_ROC_AUC > 0), .groups = "drop") %>%
    arrange(desc(Mean_delta), Method)
shared_xlim <- range(c(0, deltas$Delta_ROC_AUC))
threshold_label <- sprintf("Mean ROC-AUC across %d shared spliced-fraction thresholds",
                           length(common_thresholds))
delta_axis <- expression(Delta~"mean ROC-AUC")

panel_a_data <- deltas %>% mutate(Method = factor(Method, levels = rev(strategy_summary$Method)))
panel_a_means <- strategy_summary %>% mutate(Method = factor(Method, levels = levels(panel_a_data$Method)))
panel_a <- ggplot(panel_a_data, aes(x = Delta_ROC_AUC, y = Method)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_boxplot(orientation = "y", width = 0.45, outlier.shape = NA,
                 fill = "#E5EEF3", colour = "#506878") +
    geom_point(aes(fill = Predictor),
               position = position_jitter(width = 0, height = 0.10, seed = 42),
               shape = 21, size = 2.5, stroke = 0.3, colour = "#333333") +
    geom_point(data = panel_a_means, aes(x = Mean_delta, y = Method), inherit.aes = FALSE,
               shape = 23, size = 3.2, fill = "#E69F00", colour = "black") +
    scale_fill_manual(values = predictor_colors, breaks = names(predictor_colors),
                      labels = function(x) sub("OpenspliceAI", "OpenSpliceAI", x, fixed = TRUE),
                      name = "Predictor", guide = guide_legend(nrow = 3, byrow = TRUE)) +
    coord_cartesian(xlim = shared_xlim) +
    labs(title = "Aggregation strategy performance across predictors",
         subtitle = threshold_label, x = delta_axis, y = NULL,
         caption = "Each point is a predictor. Diamonds show mean deltas across predictors.") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(colour = "black"),
          legend.position = "bottom", plot.caption = element_text(hjust = 0))

plot_data <- deltas %>% mutate(Predictor = factor(Predictor, levels = rev(dispersion$Predictor)))
panel_b <- ggplot(plot_data, aes(x = Delta_ROC_AUC, y = Predictor)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_boxplot(orientation = "y", width = 0.45, outlier.shape = NA,
                 fill = "#E5EEF3", colour = "#506878") +
    geom_point(aes(fill = Method),
               position = position_jitter(width = 0, height = 0.10, seed = 42),
               shape = 21, size = 2.5, stroke = 0.3, colour = "#333333") +
    scale_fill_manual(values = method_colors, breaks = names(method_colors),
                      name = "Strategy", guide = guide_legend(nrow = 2, byrow = TRUE)) +
    coord_cartesian(xlim = shared_xlim) +
    labs(title = "Predictor sensitivity to aggregation strategy",
         subtitle = threshold_label, x = delta_axis, y = NULL,
         caption = paste("Each point is a strategy.",
                         "Predictors are ordered from least to most sensitive (mean absolute delta).")) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(colour = "black"),
          legend.position = "bottom", plot.caption = element_text(hjust = 0))

dir.create(outdir, showWarnings = FALSE)
write_tsv(sweep, file.path(outdir, "ROC_AUC_threshold_sweep.tsv"), na = "NA")
write_tsv(deltas, file.path(outdir, "ROC_AUC_sweep_deltas_by_predictor.tsv"), na = "NA")
write_tsv(strategy_summary, file.path(outdir, "ROC_AUC_sweep_summary_by_strategy.tsv"), na = "NA")
write_tsv(dispersion, file.path(outdir, "ROC_AUC_sweep_dispersion_summary.tsv"), na = "NA")
writeLines(c(
    "ROC-AUC uses positives defined by Splicing > threshold and higher scores favour positives.",
    "Grid: 0.00 to 0.99 by 0.01. Mean ROC-AUC weights each shared valid threshold equally.",
    "All eight strategies within each predictor use the same constructs with finite scores.",
    "A shared valid threshold has both outcome classes for every included predictor.",
    "Different predictors can retain different sets of constructs. See the sweep TSV for class counts.",
    "Delta = strategy mean ROC-AUC minus the mean across the eight strategies for that predictor.",
    "Both panels use the same deltas and x-axis limits. Zero marks the within-predictor strategy mean.",
    "Panel A rows are ordered by decreasing mean delta across predictors. Diamonds show those means.",
    "Panel B rows are ordered by increasing mean absolute delta across strategies.",
    "Boxes show the median and interquartile range.",
    paste("Shared thresholds:", paste(sprintf("%.2f", common_thresholds), collapse = ", ")),
    paste("Excluded predictors:", if (length(excluded)) paste(excluded, collapse = ", ") else "none")
), file.path(outdir, "Analysis_notes.txt"))

save_panel <- function(plot, filename, height) {
    stem <- file.path(outdir, filename)
    ggsave(paste0(stem, ".pdf"), plot, width = 10, height = height, useDingbats = FALSE)
    ggsave(paste0(stem, ".png"), plot, width = 10, height = height, dpi = 300)
    ggsave(paste0(stem, ".tiff"), plot, width = 10, height = height, dpi = 600, compression = "lzw")
}
save_panel(panel_a, "Aggregation_strategy_delta_mean_ROC_AUC_by_strategy", 6.4)
save_panel(panel_b, "Aggregation_strategy_delta_mean_ROC_AUC_by_predictor", 7.5)
if (interactive()) print(panel_a)
if (interactive()) print(panel_b)
message("Done. Results saved in: ", normalizePath(outdir))
