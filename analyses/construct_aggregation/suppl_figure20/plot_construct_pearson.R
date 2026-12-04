#!/usr/bin/env Rscript
# All eight aggregation strategies and top-three rankings vs construct-level spliced fraction.
# Run from R-GUI: source("plot_construct_pearson.R")
# Existing construct scores are used unchanged, including MaxEntScan GeomPaired.
# The top-three Pearson analysis uses continuous spliced fractions.
suppressPackageStartupMessages(library(tidyverse))

base_dir <- getwd()
main_file <- "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv"
output_dir <- file.path(base_dir, "CONSTRUCT_PEARSON_TOP3_8strategies")
min_pairs <- 11L # Same >10 available observations rule as the original script.
top_n <- 3L
roc_splicing_threshold <- 0.10 # ROC positives have spliced fraction above this value.
stopifnot(is.numeric(roc_splicing_threshold), length(roc_splicing_threshold) == 1L,
          is.finite(roc_splicing_threshold), roc_splicing_threshold >= 0,
          roc_splicing_threshold < 1)

# Search the working directory and the source() script directory.
script_dirs <- unique(unlist(lapply(sys.frames(), function(f) {
    if (is.null(f$ofile) || !file.exists(f$ofile[1])) return(character())
    dirname(normalizePath(f$ofile[1], mustWork = TRUE))
})))
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_arg)) script_dirs <- c(script_dirs, dirname(normalizePath(
    sub("^--file=", "", script_arg[1]), mustWork = TRUE)))
find_input <- function(filename) {
    candidates <- unique(c(filename, file.path(base_dir, filename),
                           file.path(script_dirs, filename)))
    candidates <- candidates[file.exists(candidates) & !dir.exists(candidates)]
    if (!length(candidates)) stop("Input not found: ", filename,
                                  "\nPlace the current eight-strategy matrix beside the script or set the working directory.", call. = FALSE)
    message("Reading: ", candidates[1])
    candidates[1]
}
read_input <- function(filename) readr::read_tsv(
    find_input(filename), col_types = cols(.default = col_character()),
    na = c("", "NA"), name_repair = "check_unique", progress = FALSE)
check_samples <- function(d, label) {
    if (!"Sample" %in% names(d)) stop("Missing Sample column in ", label)
    if (anyNA(d$Sample) || any(trimws(d$Sample) == "") || anyDuplicated(d$Sample))
        stop("Missing or duplicate Sample identifiers in ", label,
             "; expected one row per construct.", call. = FALSE)
}
numeric_checked <- function(x, column) {
    y <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & is.na(y))) stop("Non-numeric values in ", column, call. = FALSE)
    if (any(is.infinite(y), na.rm = TRUE))
        warning("Infinite values excluded pairwise in ", column, call. = FALSE)
    y
}

# Match a known strategy at the END of the header, preserving the predictor name.
# Accepted examples: Predictor  MaxDonor, Predictor_MaxDonor, Predictor | MaxDonor.
method_aliases <- c(
    "MaxDonor" = "MaxDonor", "MaxAcceptor" = "MaxAcceptor",
    "SumBestD&A" = "SumMaxD&A", "SumMaxD&A" = "SumMaxD&A",
    "SumAllDonors" = "SumAllDonors", "SumAllAcceptors" = "SumAllAcceptors",
    "SumAllD&As" = "SumAllD&As", "PairedSum" = "ArithmPaired",
    "ArithmPaired" = "ArithmPaired", "Arithmetic Paired" = "ArithmPaired",
    "Paired" = "GeomPaired", "GeomPaired" = "GeomPaired",
    "Geometric Paired" = "GeomPaired")
pretty_predictor <- function(x) {
    x <- str_replace_all(x, fixed("-RAW_RAW"), " (Raw)")
    x <- str_replace_all(x, fixed("-USAGE_USAGE"), " (Usage)")
    x <- str_replace_all(x, fixed("-RAW"), " (Raw)")
    x <- str_replace_all(x, fixed("-USAGE"), " (Usage)")
    x <- str_replace_all(x, regex("alphagenome", ignore_case = TRUE), "AlphaGenome")
    x <- str_replace_all(x, regex("openspliceai", ignore_case = TRUE), "OpenSpliceAI")
    x <- str_replace_all(x, regex("splicetransformer", ignore_case = TRUE), "SpliceTransformer")
    x <- str_replace_all(x, regex("splicefinder", ignore_case = TRUE), "SpliceFinder")
    str_squish(x)
}
parse_header <- function(header) {
    hits <- names(method_aliases)[vapply(names(method_aliases), function(m) {
        endsWith(header, m)
    }, logical(1))]
    hits <- hits[order(nchar(hits), decreasing = TRUE)]
    if (!length(hits)) return(tibble(FullName = header, Predictor = NA_character_,
                                     Method = NA_character_))
    m <- hits[1]
    prefix <- substr(header, 1, nchar(header) - nchar(m))
    # Require a separator so a bare predictor name cannot be misclassified.
    if (!grepl("[[:space:]_:|/;-]$", prefix)) return(tibble(
        FullName = header, Predictor = NA_character_, Method = NA_character_))
    prefix <- sub("[[:space:]_:|/;-]+$", "", prefix)
    tibble(FullName = header, Predictor = pretty_predictor(prefix),
           Method = unname(method_aliases[m]))
}

df <- read_input(main_file)
if (nrow(problems(df))) stop("Input parsing problems; inspect problems(df).")
check_samples(df, main_file)
if (!"Splicing" %in% names(df)) stop("Missing Splicing column.")
df$Splicing <- numeric_checked(df$Splicing, "Splicing")
if (any(!is.finite(df$Splicing)) || any(df$Splicing < 0 | df$Splicing > 1))
    stop("Splicing must be a fraction between 0 and 1.")
score_columns <- setdiff(names(df), c("Sample", "Splicing"))
header_map <- map_dfr(score_columns, parse_header)
if (anyNA(header_map$Method)) stop(
    "Unrecognized columns (no known strategy suffix). Inspect these headers:\n",
    paste(header_map$FullName[is.na(header_map$Method)], collapse = "\n"),
    "\nRename strategy suffixes or explicitly remove metadata columns before reshaping.", call. = FALSE)
if (anyDuplicated(paste(header_map$Predictor, header_map$Method, sep = "\t")))
    stop("Several columns map to the same predictor and strategy.")
# Validate all thirteen predictor tracks, with eight shared strategies each.
expected_methods <- c("MaxDonor", "MaxAcceptor", "SumAllDonors", "SumAllAcceptors",
    "SumAllD&As", "SumMaxD&A", "ArithmPaired", "GeomPaired")
expected_predictors <- c("NNSplice", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
    "GeneSplicer", "MaxEntScan", "OpenSpliceAI", "PSSM", "SpliceAI", "Spliceator",
    "SpliceFinder", "SpliceTransformer", "Pangolin (Raw)", "Pangolin (Usage)")
if (nrow(df) != 3125L || nrow(header_map) != 104L ||
    !setequal(header_map$Predictor, expected_predictors))
    stop("Expected 3125 constructs and exactly 13 predictors x 8 strategies.")
for (p in expected_predictors) {
    observed <- header_map$Method[header_map$Predictor == p]
    if (length(observed) != 8L || !setequal(observed, expected_methods))
        stop("Expected the eight current strategies without MaxScore for ", p)
}
for (col in score_columns) df[[col]] <- numeric_checked(df[[col]], col)

# Directly evaluate each existing summary-score column against construct splicing.
all_results <- map_dfr(seq_len(nrow(header_map)), function(i) {
    h <- header_map[i, ]
    x <- df[[h$FullName]]
    y <- df$Splicing
    valid <- is.finite(x) & is.finite(y)
    n_pairs <- sum(valid)
    reason <- if (n_pairs < min_pairs) "fewer than min_pairs complete constructs" else if (
        n_distinct(x[valid]) < 2L) "score has no variation" else if (
            n_distinct(y[valid]) < 2L) "spliced fraction has no variation" else ""
    r <- if (reason == "") cor(x[valid], y[valid], method = "pearson") else NA_real_
    if (reason == "" && !is.finite(r)) reason <- "non-finite correlation"
    tibble(Predictor = h$Predictor, Method = h$Method, Input_column = h$FullName,
           Pearson_r = r, N_pairs = n_pairs, N_excluded = nrow(df) - n_pairs,
           Status = if (reason == "") "VALID" else "EXCLUDED", Reason = reason)
}) %>% group_by(Predictor) %>%
    mutate(Rank_within_predictor = min_rank(desc(Pearson_r))) %>% ungroup() %>%
    mutate(Rank_all_combinations = min_rank(desc(Pearson_r)))
# Select exactly up to three per predictor. Exact cutoff ties use Method alphabetically.
top3 <- all_results %>% filter(Status == "VALID") %>%
    group_by(Predictor) %>% arrange(desc(Pearson_r), Method, .by_group = TRUE) %>%
    mutate(Selection_order = row_number()) %>% filter(Selection_order <= top_n) %>%
    ungroup() %>% arrange(desc(Pearson_r), Predictor, Method) %>%
    mutate(Rank_in_displayed_set = min_rank(desc(Pearson_r)))
if (!nrow(top3)) stop("No valid correlations; inspect score variation and missing values.")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv(header_map, file.path(output_dir, "Score_column_mapping.tsv"))
write_tsv(all_results %>% arrange(Predictor, desc(Pearson_r)),
          file.path(output_dir, "Pearson_ALL_strategies.tsv"), na = "NA")
write_tsv(top3, file.path(output_dir, "Pearson_TOP3_per_predictor.tsv"), na = "NA")
write_tsv(all_results %>% filter(Predictor %in% c("Pangolin (Raw)", "Pangolin (Usage)")) %>%
              arrange(Predictor, desc(Pearson_r)),
          file.path(output_dir, "Pearson_Pangolin_ALL_eight_strategies_per_output.tsv"), na = "NA")

# Figure 1: all predictor-strategy combinations, ordered by marginal mean r.
order_by_mean_r <- function(groups, correlations) {
    means <- tapply(correlations, groups, function(x) {
        valid <- x[is.finite(x)]
        if (length(valid)) mean(valid) else NA_real_
    })
    names(means)[order(-means, names(means), na.last = TRUE)]
}
predictor_order <- order_by_mean_r(all_results$Predictor, all_results$Pearson_r)
strategy_order <- order_by_mean_r(all_results$Method, all_results$Pearson_r)
hm <- all_results %>% mutate(
    Predictor = factor(Predictor, levels = rev(predictor_order)),
    Method = factor(Method, levels = strategy_order),
    R_label = if_else(is.finite(Pearson_r), sprintf("%.3f", Pearson_r), "NA"),
    Rank_label = if_else(is.na(Rank_within_predictor), "",
                         paste0("#", Rank_within_predictor)))
p_heat <- ggplot(hm, aes(Method, Predictor)) +
    geom_tile(aes(fill = Pearson_r), colour = "white", linewidth = 0.6) +
    geom_tile(data = filter(hm, Rank_within_predictor == 1L), fill = NA,
              colour = "black", linewidth = 0.75, width = 0.96, height = 0.94) +
    geom_text(aes(label = R_label), nudge_y = 0.13, size = 3.8 + 2 / ggplot2::.pt,
              fontface = "bold") +
    geom_text(aes(label = Rank_label), nudge_y = -0.19, size = 2.9 + 2 / ggplot2::.pt) +
    scale_x_discrete(position = "top", expand = expansion(add = 0.06)) +
    scale_y_discrete(expand = expansion(add = 0.06)) +
    scale_fill_gradient(low = "white", high = "#d73027", na.value = "grey90",
                        limits = c(min(0, hm$Pearson_r, na.rm = TRUE), 1),
                        name = "Pearson r") +
    labs(title = "Construct-level summary scores vs spliced fraction",
         subtitle = "Predictors and aggregation strategies ordered by mean Pearson r",
         caption = "Ranks are within predictor. Black outlines mark the highest correlation.",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 13) +
    theme(panel.grid = element_blank(),
          axis.text = element_text(size = 10.8, colour = "black", face = "bold"),
          plot.title = element_text(size = 15, face = "bold"),
          plot.title.position = "plot", plot.caption = element_text(size = 10.8, hjust = 0),
          legend.text = element_text(size = 10.8),
          legend.position = "bottom", plot.margin = margin(12, 12, 12, 12))

# Figure 2: global ranking of the retained top-three combinations, with the
# original TOP3 script's family colours: classical orange, CNN blue, attention green.
bar_data <- top3 %>% mutate(
    Family = case_when(
        grepl("PSSM|MaxEntScan|NNSplice|GeneSplicer", Predictor) ~ "Classical",
        grepl("SpliceTransformer|AlphaGenome", Predictor) ~ "Attention",
        grepl("SpliceFinder|Spliceator|SpliceAI|OpenSpliceAI|Pangolin", Predictor) ~ "CNN",
        TRUE ~ "Other"),
    Row_label = paste0(Predictor, " / ", Method),
    Row_label = factor(Row_label, levels = rev(Row_label)),
    Value_label = sprintf("%.3f  (#%d)", Pearson_r, Rank_in_displayed_set))
p_rank <- ggplot(bar_data, aes(Pearson_r, Row_label, fill = Family)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = Value_label), hjust = ifelse(bar_data$Pearson_r >= 0, -0.08, 1.08),
              size = 3) +
    scale_fill_manual(values = c(Classical = "#E69F00", CNN = "#0072B2",
                                 Attention = "#009E73", Other = "grey70")) +
    scale_x_continuous(limits = c(if (any(bar_data$Pearson_r < 0)) -1.18 else 0, 1.18),
                       breaks = seq(-1, 1, 0.25), expand = c(0, 0)) +
    labs(title = "Top three strategies per predictor", x = "Pearson r", y = NULL, fill = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.text.y = element_text(size = 9, colour = "black"),
          plot.title = element_text(face = "bold"), legend.position = "bottom",
          plot.margin = margin(10, 15, 10, 10))

# Compare all eight strategies on the same constructs within each predictor.
# Average ranks give half credit to positive-negative score ties.
rank_auc <- function(scores, positive) {
    n_positive <- sum(positive)
    n_negative <- sum(!positive)
    if (!n_positive || !n_negative) return(NA_real_)
    (sum(rank(scores, ties.method = "average")[positive]) -
        n_positive * (n_positive + 1) / 2) / (n_positive * n_negative)
}
compare_strategies <- function(scores, splicing, threshold, min_pairs) {
    common <- is.finite(splicing) & rowSums(!is.finite(scores)) == 0L
    scores <- scores[common, , drop = FALSE]
    splicing <- splicing[common]
    positive <- splicing > threshold
    pearson <- roc_auc <- rep(NA_real_, ncol(scores))
    if (length(splicing) >= min_pairs) {
        pearson <- apply(scores, 2, function(x) {
            if (length(unique(x)) < 2L || length(unique(splicing)) < 2L)
                return(NA_real_)
            cor(x, splicing, method = "pearson")
        })
        roc_auc <- apply(scores, 2, rank_auc, positive = positive)
    }
    data.frame(Method = colnames(scores), Pearson_r = unname(pearson),
               ROC_AUC = unname(roc_auc), N_common_constructs = length(splicing),
               N_positive = sum(positive), N_negative = sum(!positive))
}

strategy_deltas <- map_dfr(expected_predictors, function(predictor) {
    cols <- header_map %>% filter(Predictor == predictor)
    scores <- as.matrix(df[cols$FullName])
    colnames(scores) <- cols$Method
    compare_strategies(scores, df$Splicing, roc_splicing_threshold, min_pairs) %>%
        mutate(Predictor = predictor, .before = 1)
}) %>%
    pivot_longer(c(Pearson_r, ROC_AUC), names_to = "Metric", values_to = "Value") %>%
    group_by(Predictor, Metric) %>%
    mutate(Predictor_mean = if (all(is.finite(Value))) mean(Value) else NA_real_,
           Delta = Value - Predictor_mean) %>%
    ungroup()
strategy_summary <- strategy_deltas %>%
    filter(is.finite(Delta)) %>%
    group_by(Metric, Method) %>%
    summarise(N_predictors = n(), Mean_delta = mean(Delta),
              Median_delta = median(Delta), SD_delta = sd(Delta),
              N_above_mean = sum(Delta > 0), Fraction_above_mean = mean(Delta > 0),
              .groups = "drop") %>%
    arrange(Metric, desc(Mean_delta), Method)
write_tsv(strategy_deltas, file.path(output_dir, "Aggregation_strategy_deltas.tsv"), na = "NA")
write_tsv(strategy_summary, file.path(output_dir, "Aggregation_strategy_delta_summary.tsv"), na = "NA")

# Predictor colours from Plot_GFP6138_DONOR_ROC_AUC, with display names.
predictor_colors <- c(
    "AlphaGenome (Raw)" = "#0072B2",
    "AlphaGenome (Usage)" = "#009E73",
    "GeneSplicer" = "#AA4499",
    "MaxEntScan" = "#bc8a5f",
    "NNSplice" = "#F0E442",
    "OpenSpliceAI" = "purple2",
    "Pangolin (Raw)" = "#222222",
    "Pangolin (Usage)" = "#117733",
    "PSSM" = "#CC79A7",
    "SpliceAI" = "#56B4E9",
    "Spliceator" = "#999999",
    "SpliceFinder" = "#D55E00",
    "SpliceTransformer" = "red")

plot_strategy_deltas <- function(metric, x_label, subtitle) {
    summary <- strategy_summary %>% filter(Metric == metric)
    if (!nrow(summary)) {
        warning("No predictor has all eight valid values for ", metric, call. = FALSE)
        return(NULL)
    }
    plot_data <- strategy_deltas %>% filter(Metric == metric, is.finite(Delta)) %>%
        mutate(Method = factor(Method, levels = rev(summary$Method)))
    ggplot(plot_data, aes(x = Delta, y = Method)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        geom_boxplot(orientation = "y", width = 0.45, outlier.shape = NA,
                     fill = "#E5EEF3", colour = "#506878") +
        geom_point(aes(fill = Predictor),
                   position = position_jitter(width = 0, height = 0.10, seed = 42),
                   shape = 21, size = 2.2, stroke = 0.3, colour = "#333333") +
        geom_point(data = summary, aes(x = Mean_delta, y = Method), inherit.aes = FALSE,
                   shape = 23, size = 3.2, fill = "#E69F00", colour = "black") +
        scale_fill_manual(values = predictor_colors, breaks = names(predictor_colors),
                          name = "Predictor", guide = guide_legend(nrow = 3, byrow = TRUE)) +
        labs(title = "Aggregation strategy performance relative to each predictor",
             subtitle = subtitle, x = x_label, y = NULL,
             caption = "Diamonds show the mean delta. Zero marks the within-predictor mean.") +
        theme_classic(base_size = 11) +
        theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(colour = "black"),
              legend.position = "bottom", plot.caption = element_text(hjust = 0))
}

save_figure <- function(p, stem, width, height) {
    ggsave(file.path(output_dir, paste0(stem, ".pdf")), p,
           device = grDevices::pdf, useDingbats = FALSE,
           width = width, height = height, units = "in", bg = "white")
    ggsave(file.path(output_dir, paste0(stem, ".png")), p, device = "png",
           width = width, height = height, units = "in", dpi = 300, bg = "white")
    ggsave(file.path(output_dir, paste0(stem, ".tiff")), p, device = "tiff",
           width = width, height = height, units = "in", dpi = 600,
           compression = "lzw", bg = "white")
}
if (interactive()) print(p_heat)
if (interactive()) print(p_rank)
save_figure(p_heat, "Construct_Pearson_ALL_strategies_heatmap", 14, 9)
save_figure(p_rank, "Construct_Pearson_TOP3_global_ranking", 12,
            max(6, nrow(top3) * 0.23 + 1.5))
p_pearson_delta <- plot_strategy_deltas(
    "Pearson_r", expression(Delta~"Pearson r"), "Outcome: continuous spliced fraction")
p_roc_delta <- plot_strategy_deltas(
    "ROC_AUC", expression(Delta~"ROC-AUC"),
    paste0("Positive class: spliced fraction > ",
           format(100 * roc_splicing_threshold, trim = TRUE), "%"))
if (!is.null(p_pearson_delta))
    save_figure(p_pearson_delta, "Aggregation_strategy_delta_Pearson", 9, 6.4)
if (!is.null(p_roc_delta))
    save_figure(p_roc_delta, "Aggregation_strategy_delta_ROC_AUC", 9, 6.4)
writeLines(c(
    "Experimental outcome: construct-level spliced fraction (Splicing, fraction 0..1).",
    "One observation per Sample; zeros in Splicing are included.",
    "Pearson correlations use each column's own finite score/outcome pairs.",
    "No transformations, imputation or data-driven sign reversal are applied.",
    "Top three strategies are selected independently for each predictor using signed, unrounded r.",
    "Predictors with fewer than three valid strategies retain only their available strategies.",
    "AlphaGenome Raw/Usage and Pangolin Raw/Usage are separate predictor tracks here; each retains up to three of eight strategies.",
    "All 13 predictor tracks use the same eight aggregation strategies read unchanged from the current WIDE matrix; MaxScore is excluded.",
    "SumAllD&As uses the sum of both role-specific candidate tables, as defined in the current upstream aggregation; no union feed is used.",
    "ArithmPaired and GeomPaired use the donor/acceptor candidate roles defined in the upstream aggregation.",
    "Exact ties share a rank; alphabetical strategy order resolves selection ties at third place.",
    "Heatmap # ranks are within predictor; bar-chart # ranks are across the displayed combinations.",
    "Heatmap columns are strategies ordered by mean finite Pearson r across predictors.",
    "Heatmap rows are predictors ordered by mean finite Pearson r across strategies.",
    "The heatmap outlines all combinations tied for rank #1 within their predictor.",
    "These are descriptive rankings selected and evaluated on the same data, without held-out validation.",
    "Different columns in the top-three Pearson analysis may use different construct subsets because missing scores are excluded pairwise.",
    "Strategy deltas use the same complete constructs across all eight strategies within each predictor.",
    "Delta = strategy metric minus the predictor's arithmetic mean across all eight strategies.",
    "A predictor contributes to a metric's delta plot only when all eight strategy values are finite.",
    paste("ROC-AUC positive class: spliced fraction >", roc_splicing_threshold,
          "(higher scores favour positives, and tied scores receive half credit)."),
    "Strategy delta summaries report the mean, median, SD and proportion strictly above zero across predictor tracks."
), file.path(output_dir, "Analysis_notes.txt"))
message("Done. Results saved in: ", output_dir)
print(top3 %>% select(Predictor, Method, Pearson_r, Rank_within_predictor,
                      Rank_in_displayed_set, N_pairs), n = Inf)
