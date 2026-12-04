###############################################################################
# TOP THREE SCORE TYPES PER PREDICTOR AND ROC-AUC PANEL
# All thirteen predictors: select three of the same eight strategies from ONE matrix.
# R-GUI: source("plot_figure5c_roc_auc.R")
###############################################################################
suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
    library(pROC)
    library(ggplot2)
    library(tidyr)
    library(stringr)
})

input_file <- "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv"
output_dir <- "TOP3_SCORE_TYPES_Pangolin_same_as_rest"
figure_width_mm <- 180
figure_height_mm <- 170
# Fix orientation a priori: larger scores predict stronger splicing.
# Never reverse a score direction based on observed performance.
roc_direction <- "<"

###############################################################################
# LOAD ONE MATRIX -- NO LEGACY PANGOLIN JOIN
###############################################################################
df <- read_tsv(input_file, col_types = cols(Sample = col_character(), .default = col_double()),
               show_col_types = FALSE, name_repair = "check_unique")
if (nrow(problems(df))) stop("Input parsing problems; inspect problems(df).")
if (!all(c("Sample", "Splicing") %in% names(df))) stop("Missing Sample or Splicing column.")
if (!nrow(df) || anyNA(df$Sample) || any(df$Sample == "") || anyDuplicated(df$Sample)) {
    stop("Expected one nonmissing, unique Sample per construct.")
}
if (!is.numeric(df$Splicing) || any(!is.finite(df$Splicing)) ||
    any(df$Splicing < 0 | df$Splicing > 1)) stop("Splicing must be a finite construct-level fraction 0..1.")
score_columns <- setdiff(names(df), c("Sample", "Splicing"))
# readr can infer logical for a column containing only NA; explicitly allow it.
for (column in score_columns) {
    if (is.logical(df[[column]]) && all(is.na(df[[column]]))) df[[column]] <- as.numeric(df[[column]])
    if (!is.numeric(df[[column]])) stop("Non-numeric score column: ", column)
}
header_map <- tibble(FullName = score_columns) %>%
    separate(FullName, into = c("Predictor", "Method"), sep = "\\s*\\|\\s*",
             remove = FALSE, fill = "right", extra = "merge") %>%
    mutate(Predictor = str_trim(Predictor), Method = str_trim(Method),
           Predictor = str_replace_all(Predictor, fixed("-RAW_RAW"), " (Raw)"),
           Predictor = str_replace_all(Predictor, fixed("-USAGE_USAGE"), " (Usage)"))
if (anyNA(header_map$Method) || any(header_map$Method == "") || any(header_map$Predictor == "")) {
    stop("Expected score headers formatted as Predictor | Method.")
}
if (anyDuplicated(header_map[c("Predictor", "Method")])) stop("Duplicate predictor/method columns.")
# Every predictor must contain the same eight current aggregation methods.
expected_methods <- c("MaxDonor", "MaxAcceptor", "SumAllDonors",
    "SumAllAcceptors", "SumAllD&As", "SumBestD&A", "ArithmPaired", "GeomPaired")
expected_predictors <- c("NNSplice", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
    "GeneSplicer", "MaxEntScan", "OpenspliceAI", "PSSM", "SpliceAI", "Spliceator",
    "SpliceFinder", "SpliceTransformer", "Pangolin (Raw)", "Pangolin (Usage)")
if (nrow(df) != 3125L) stop("Expected 3125 constructs; found: ", nrow(df))
if (!setequal(unique(header_map$Predictor), expected_predictors) || nrow(header_map) != 104L)
    stop("Expected exactly 13 predictors and 104 score columns from the current aggregation script.")
for (predictor in expected_predictors) {
    actual <- header_map$Method[header_map$Predictor == predictor]
    if (length(actual) != 8L || !setequal(actual, expected_methods))
        stop(predictor, " must contain exactly the eight current aggregation strategies.")
}

###############################################################################
# RESHAPE AND RETAIN ORIGINAL >10 AVAILABLE SCORE RULE
###############################################################################
scores_long <- df %>%
    pivot_longer(cols = all_of(score_columns), names_to = "FullName", values_to = "Score") %>%
    left_join(header_map, by = "FullName") %>%
    filter(!is.na(Score), !is.infinite(Score), !is.na(Method)) %>%
    group_by(Predictor, Method) %>%
    filter(sum(!is.na(Score)) > 10) %>% ungroup()
input_audit <- scores_long %>% group_by(Predictor, Method) %>%
    summarise(N_complete_constructs = n(), Unique_scores = n_distinct(Score), .groups = "drop")

###############################################################################
# ORIGINAL ROC-AUC CALCULATION
###############################################################################
safe_auc <- function(label, score) {
    df_tmp <- data.frame(label, score)
    df_tmp <- df_tmp[!is.na(df_tmp$score), ]
    df_tmp <- df_tmp[!is.infinite(df_tmp$score), ]
    if (length(unique(df_tmp$label)) < 2) return(NA_real_)
    roc_obj <- tryCatch(
        pROC::roc(df_tmp$label, df_tmp$score, levels = c(0, 1), quiet = TRUE, direction = roc_direction),
        error = function(e) NULL)
    if (is.null(roc_obj)) return(NA_real_)
    as.numeric(roc_obj$auc)
}
compute_auc_set <- function(df) {
    thresholds <- seq(0, 0.99, 0.01)
    results <- lapply(thresholds, function(t) {
        label <- as.integer(df$Splicing > t)
        data.frame(Threshold = sprintf("%.2f", t),
            AUC = safe_auc(label, df$Score), N = nrow(df),
            N_positive = sum(label == 1L), N_negative = sum(label == 0L),
            Valid_thresholds = NA_integer_)
    })
    res <- bind_rows(results)
    valid <- is.finite(res$AUC)
    bind_rows(res, data.frame(Threshold = "Mean",
        AUC = if (any(valid)) mean(res$AUC[valid]) else NA_real_,
        N = nrow(df), N_positive = NA_integer_, N_negative = NA_integer_,
        Valid_thresholds = sum(valid)))
}

message("Computing ROC-AUCs for ", nrow(input_audit), " predictor/strategy combinations...")
threshold_audit <- scores_long %>% group_by(Predictor, Method) %>%
    group_modify(~compute_auc_set(.x)) %>% ungroup()
plot_df_all <- threshold_audit %>%
    filter(Threshold %in% c("Mean", "0.00", "0.10", "0.30"))

###############################################################################
# DISPLAY NAMES, FAMILIES AND PANELS
###############################################################################
pretty_predictor <- function(x) {
    x <- gsub("^Splicetransformer$", "SpliceTransformer", x)
    x <- gsub("^Splicefinder$", "SpliceFinder", x)
    x <- gsub("^OpenspliceAI$", "OpenSpliceAI", x)
    x <- str_replace_all(x, fixed("Alphagenome (Raw)"), "AlphaGenome (Raw)")
    x <- str_replace_all(x, fixed("Alphagenome (Usage)"), "AlphaGenome (Usage)")
    x
}
pretty_method <- function(x) {
    case_when(
        x == "Paired" ~ "GeomPaired",
        x == "PairedSum" ~ "ArithmPaired",
        x == "SumBestD&A" ~ "SumMaxD&A",
        x == "MaxAcceptor" ~ "MaxAcceptor",
        x == "MaxDonor" ~ "MaxDonor",
        x == "SumAllD&As" ~ "SumAllD&As",
        x == "SumAllAcceptors" ~ "SumAllAcceptors",
        x == "SumAllDonors" ~ "SumAllDonors",
        x == "RAW" ~ "Raw",
        x == "USAGE" ~ "Usage",
        TRUE ~ x)
}
plot_df_all <- plot_df_all %>% mutate(
    Predictor_pretty = pretty_predictor(Predictor),
    Method_pretty = pretty_method(Method),
    Predictor_clean = str_remove_all(Predictor_pretty, "\\s*\\((Raw|Usage)\\)"),
    Family = case_when(
        grepl("PSSM|MaxEntScan|NNSplice|GeneSplicer", Predictor_pretty) ~ "Classical",
        grepl("SpliceFinder|Spliceator|SpliceAI|OpenSpliceAI|Pangolin", Predictor_pretty) ~ "CNN",
        grepl("SpliceTransformer|AlphaGenome", Predictor_pretty) ~ "Attention",
        TRUE ~ "Other"),
    # Labels explicitly reflect the strict > used in the calculation.
    Panel = case_when(
        Threshold == "Mean" ~ "Mean ROC-AUC",
        Threshold == "0.30" ~ "Splicing > 0.3",
        Threshold == "0.10" ~ "Splicing > 0.1",
        TRUE ~ "Splicing > 0"))
plot_df_all$Panel <- factor(plot_df_all$Panel,
                            levels = c("Mean ROC-AUC", "Splicing > 0.3", "Splicing > 0.1", "Splicing > 0"))

###############################################################################
# SAME TOP-3 SELECTION, INDEPENDENTLY FOR EACH PREDICTOR AND PANEL
###############################################################################
plot_df <- plot_df_all %>% filter(!is.na(AUC)) %>%
    group_by(Panel, Predictor_pretty) %>%
    arrange(desc(AUC), .by_group = TRUE) %>%
    mutate(Rank_within_predictor = row_number(), is_top = Rank_within_predictor == 1) %>%
    filter(Rank_within_predictor <= 3) %>% ungroup()
if (!nrow(plot_df)) stop("No valid ROC-AUC results.")
plot_df <- plot_df %>% mutate(
    Label = paste(Predictor_pretty, Method_pretty, sep = " | "),
    Label_panel = stats::reorder(paste(Label, Panel, sep = "___"), AUC))
bold_labels <- as.character(plot_df$Label_panel[plot_df$is_top])
format_strategy_labels <- function(x) {
    labels <- sub("___.*$", "", x)
    as.expression(Map(
        function(label, is_top) {
            if (is_top) call("bold", label) else call("plain", label)
        },
        labels, x %in% bold_labels
    ))
}

###############################################################################
# SAVE TABLES
###############################################################################
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv(input_audit, file.path(output_dir, "Input_score_availability.tsv"))
write_tsv(threshold_audit, file.path(output_dir, "ROC_AUC_threshold_audit.tsv"), na = "NA")
write_tsv(plot_df_all %>%
              select(Panel, Predictor, Predictor_pretty, Method, Method_pretty, AUC) %>%
              arrange(Panel, Predictor_pretty, desc(AUC)),
          file.path(output_dir, "AUC_all_predictors_all_score_types_Pangolin_same_as_rest.tsv"), na = "NA")
write_tsv(plot_df %>%
              select(Panel, Predictor, Predictor_pretty, Method, Method_pretty,
                     Rank_within_predictor, AUC) %>%
              arrange(Panel, Predictor_pretty, Rank_within_predictor),
          file.path(output_dir, "AUC_TOP3_score_types_per_predictor_Pangolin_same_as_rest.tsv"), na = "NA")
selection_audit <- plot_df %>% group_by(Panel, Predictor_pretty) %>%
    summarise(Selected_strategies = n(), .groups = "drop")
write_tsv(selection_audit, file.path(output_dir, "TOP3_selection_audit.tsv"))

###############################################################################
# ORIGINAL FAMILY COLOURS AND 2x2 FIGURE FORMAT
###############################################################################
base_colors <- c(Classical = "#E69F00", CNN = "#0072B2", Attention = "#009E73", Other = "grey70")
p <- ggplot(plot_df, aes(x = AUC, y = Label_panel)) +
    geom_col(aes(fill = Family), width = 0.7, color = "black", linewidth = 0.2) +
    scale_fill_manual(values = base_colors) +
    facet_wrap(~Panel, scales = "free_y", ncol = 2) +
    scale_y_discrete(labels = format_strategy_labels) +
    scale_x_continuous(limits = c(0, 1.02), breaks = c(0, 0.25, 0.5, 0.75, 1), expand = c(0, 0)) +
    geom_vline(xintercept = c(0.6, 0.8, 0.9), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    theme_classic(base_size = 8) + labs(x = "ROC-AUC", y = "") +
    theme(strip.background = element_blank(), strip.text = element_text(size = 8, face = "bold"),
          axis.text.y = element_text(size = 5.2), axis.text.x = element_text(size = 7),
          legend.position = "none", plot.margin = margin(5, 10, 5, 5))
if (interactive()) print(p)
stem <- file.path(output_dir, "Splicing_predictor_TOP3_scoretypes_Pangolin_same_as_rest")
ggsave(paste0(stem, ".tiff"), p, width = figure_width_mm, height = figure_height_mm,
       units = "mm", dpi = 600, compression = "lzw", bg = "white")
ggsave(paste0(stem, ".pdf"), p, device = grDevices::pdf, useDingbats = FALSE,
       width = figure_width_mm, height = figure_height_mm, units = "mm", bg = "white")
ggsave(paste0(stem, ".png"), p, width = figure_width_mm, height = figure_height_mm,
       units = "mm", dpi = 300, bg = "white")
figure5c <- p %+% filter(plot_df, Panel %in% c("Mean ROC-AUC", "Splicing > 0.3"))
figure5c_stem <- file.path(output_dir, "Figure5C_construct_ROC_AUC")
ggsave(paste0(figure5c_stem, ".tiff"), figure5c, width = figure_width_mm,
       height = figure_height_mm / 2, units = "mm", dpi = 600,
       compression = "lzw", bg = "white")
ggsave(paste0(figure5c_stem, ".pdf"), figure5c, device = grDevices::pdf,
       useDingbats = FALSE, width = figure_width_mm,
       height = figure_height_mm / 2, units = "mm", bg = "white")
ggsave(paste0(figure5c_stem, ".png"), figure5c, width = figure_width_mm,
       height = figure_height_mm / 2, units = "mm", dpi = 300, bg = "white")

writeLines(c(
    paste("Input:", input_file),
    "All predictors, including Pangolin Raw and Usage, come from this one construct-level matrix.",
    "No General_Pangolin-RAW/USAGE or legacy VariantScore is imported.",
    "All 13 predictor tracks use the same eight methods; select the best three independently per predictor and panel.",
    "All scores are read unchanged from the supplied matrix; no aggregation is recalculated.",
    "ROC-AUC uses fixed pROC direction=< and levels=c(0,1); positive class is Splicing > threshold. Unlike the old script, no automatic direction reversal is allowed.",
    "Selected cutoffs: 0, 0.1 and 0.3. Mean ROC-AUC: seq(0, 0.99, 0.01), excluding undefined AUCs per predictor/strategy. All thresholds, sample/class counts and valid-threshold counts are exported.",
    "The mean is NOT restricted to thresholds shared across predictors; this preserves the original TOP3 calculation.",
    "Missing/infinite scores are removed separately per strategy; retain strategies with >10 complete scores.",
    "Top-three selection uses unrounded AUCs with row_number ranks and original stable ordering for exact ties.",
    "Bold labels identify each predictor's highest-AUC strategy in each panel.",
    "Colours: Classical orange #E69F00, CNN blue #0072B2, Attention green #009E73.",
    "Panels use strict > labels to agree with the actual class definition.",
    "These are descriptive in-sample rankings, not held-out evaluations."
), file.path(output_dir, "README_TOP3_Pangolin_same_as_rest.txt"))
message("Done. Results saved in: ", output_dir)
print(plot_df %>% filter(grepl("^Pangolin", Predictor_pretty)) %>%
          select(Panel, Predictor_pretty, Method_pretty, Rank_within_predictor, AUC), n = Inf)
