###############################################################################
# SCORE-TYPE DISPERSION WITHIN EACH PREDICTOR
# Residual = AUC(strategy) - mean AUC(eight strategies within predictor/summary)
# Mean uses the full common-valid 0-0.99 threshold grid; ordering uses Mean only.
###############################################################################

suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
    library(tidyr)
    library(ggplot2)
    library(pROC)
    library(stringr)
    library(forcats)
})

###############################################################################
# INPUT
###############################################################################

df <- read_tsv(
    "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv",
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

outdir <- "AUC_score_type_dispersion_fullMean_8strategies"
if (file.exists(outdir)) stop("Output directory already exists: ", outdir)
if (!dir.create(outdir, recursive = TRUE)) stop("Cannot create output directory")
panel_tag <- "B"  # Set to NULL when adding the tag in the composite figure.

thresholds <- c(
    "Splicing > 0"   = 0,
    "Splicing > 0.1" = 0.1,
    "Splicing > 0.3" = 0.3
)

###############################################################################
# PRETTY NAMES
###############################################################################

pretty_method <- function(x){
    case_when(
        x == "MaxDonor"        ~ "MaxDonor",
        x == "MaxAcceptor"     ~ "MaxAcceptor",
        x == "Paired"          ~ "GeomPaired",
        x == "SumAllDonors"    ~ "SumAllDonors",
        x == "SumAllAcceptors" ~ "SumAllAcceptors",
        x == "SumAllD&As"      ~ "SumAllD&As",
        x == "SumBestD&A"      ~ "SumMaxD&A",
        x == "PairedSum"       ~ "ArithmPaired",
        x == "ArithmPaired"    ~ "ArithmPaired",
        TRUE ~ x
    )
}

pretty_predictor <- function(x){
    case_when(
        str_detect(x, regex("Pangolin.*RAW", ignore_case = TRUE)) ~ "Pangolin (Raw)",
        str_detect(x, regex("Pangolin.*USAGE", ignore_case = TRUE)) ~ "Pangolin (Usage)",
        str_detect(x, regex("Alphagenome.*RAW", ignore_case = TRUE)) ~ "AlphaGenome (Raw)",
        str_detect(x, regex("Alphagenome.*USAGE", ignore_case = TRUE)) ~ "AlphaGenome (Usage)",
        str_detect(x, regex("Splicetransformer", ignore_case = TRUE)) ~ "SpliceTransformer",
        str_detect(x, regex("OpenspliceAI", ignore_case = TRUE))      ~ "OpenSpliceAI",
        str_detect(x, regex("SpliceAI", ignore_case = TRUE))          ~ "SpliceAI",
        str_detect(x, regex("Alphagenome-RAW", ignore_case = TRUE))   ~ "AlphaGenome (Raw)",
        str_detect(x, regex("Alphagenome-USAGE", ignore_case = TRUE)) ~ "AlphaGenome (Usage)",
        str_detect(x, regex("NNSplice", ignore_case = TRUE))          ~ "NNSplice",
        str_detect(x, regex("Splicefinder", ignore_case = TRUE))      ~ "SpliceFinder",
        str_detect(x, regex("Spliceator", ignore_case = TRUE))        ~ "Spliceator",
        str_detect(x, regex("MaxEntScan", ignore_case = TRUE))        ~ "MaxEntScan",
        str_detect(x, regex("GeneSplicer", ignore_case = TRUE))       ~ "GeneSplicer",
        str_detect(x, regex("PSSM", ignore_case = TRUE))              ~ "PSSM",
        TRUE ~ x
    )
}

###############################################################################
# RESHAPE
###############################################################################

scores_long <- df %>%
    pivot_longer(
        cols = -c(Sample, Splicing),
        names_to = "FullName",
        values_to = "Score"
    ) %>%
    separate(
        FullName,
        into = c("Predictor", "Method"),
        sep = " \\| ",
        fill = "right",
        extra = "merge"
    ) %>%
    filter(!is.na(Score), !is.na(Splicing), !is.na(Method)) %>%
    filter(!is.infinite(Score))

###############################################################################
# ROC-AUC FUNCTION
###############################################################################

compute_auc <- function(data, threshold_value){

    tmp <- data %>%
        mutate(Class = ifelse(Splicing > threshold_value, 1, 0)) %>%
        filter(!is.na(Score), !is.na(Class), !is.infinite(Score))

    if(length(unique(tmp$Class)) < 2){
        return(NA_real_)
    }

    roc_obj <- tryCatch(
        roc(
            response = tmp$Class,
            predictor = tmp$Score,
            levels = c(0, 1),
            direction = "<",
            quiet = TRUE
        ),
        error = function(e) NULL
    )

    if(is.null(roc_obj)){
        return(NA_real_)
    }

    as.numeric(auc(roc_obj))
}

###############################################################################
# CALCULATE AUCs
###############################################################################

# A shared valid grid across ALL 13 outputs x 8 strategies gives every
# displayed global mean the same experimental threshold definition.
threshold_grid <- seq(0, 0.99, by = 0.01)
model_keys <- scores_long %>% distinct(Predictor, Method)
if (nrow(model_keys) != 104L)
    stop("One or more score columns has no finite values; cannot compare all 104 combinations.")

auc_grid <- scores_long %>%
    group_by(Predictor, Method) %>%
    group_modify(~ {
        values <- vapply(threshold_grid, function(t) compute_auc(.x, t), numeric(1))
        tibble(
            Grid_index = seq_along(threshold_grid),
            Threshold_value = threshold_grid,
            AUC = values,
            N_scored = nrow(.x),
            N_missing_or_nonfinite = nrow(df) - nrow(.x),
            N_positive = vapply(threshold_grid, function(t) sum(.x$Splicing > t), integer(1)),
            N_negative = vapply(threshold_grid, function(t) sum(.x$Splicing <= t), integer(1))
        )
    }) %>% ungroup()

valid_grid <- auc_grid %>%
    group_by(Grid_index, Threshold_value) %>%
    summarise(N_combinations = n(), N_valid = sum(is.finite(AUC)), .groups = "drop") %>%
    mutate(Used_for_global_mean = N_combinations == 104L & N_valid == 104L)
common_indices <- valid_grid$Grid_index[valid_grid$Used_for_global_mean]
if (!length(common_indices)) stop("No thresholds evaluable in every predictor-strategy combination.")
message("Global mean uses ", length(common_indices), " of 100 thresholds, shared by all 104 combinations.")

coverage <- auc_grid %>% select(-AUC)
write_tsv(auc_grid, file.path(outdir, "ROC_AUC_ALL_strategies_full_threshold_grid.tsv"), na = "NA")
write_tsv(valid_grid, file.path(outdir, "ROC_AUC_common_valid_thresholds.tsv"), na = "NA")

# Keep the three individual cutoffs as illustrations, regardless of whether
# a cutoff is part of the common grid; undefined individual values remain NA.
focus_indices <- c(1L, 11L, 31L)
auc_table <- auc_grid %>%
    filter(Grid_index %in% focus_indices) %>%
    mutate(Threshold = names(thresholds)[match(Grid_index, focus_indices)]) %>%
    select(Predictor, Method, Threshold, AUC)

auc_average <- auc_grid %>%
    filter(Grid_index %in% common_indices) %>%
    group_by(Predictor, Method) %>%
    summarise(AUC = mean(AUC), N_valid_thresholds = n(), .groups = "drop") %>%
    mutate(Threshold = "Average")

auc_table_final <- bind_rows(auc_table, auc_average) %>%
    mutate(
        Threshold = factor(
            Threshold,
            levels = c(
                "Splicing > 0",
                "Splicing > 0.1",
                "Splicing > 0.3",
                "Average"
            )
        ),
        Method_pretty = pretty_method(Method),
        Predictor_pretty = pretty_predictor(Predictor)
    )

###############################################################################
# RESIDUALS WITHIN EACH PREDICTOR AND THRESHOLD
###############################################################################

write_tsv(coverage, file.path(outdir, "ROC_AUC_construct_coverage.tsv"))
if (!any(is.finite(auc_table_final$AUC))) stop("No valid ROC-AUCs to plot.")

residual_df <- auc_table_final %>%
    filter(!is.na(AUC)) %>%
    group_by(Predictor, Predictor_pretty, Threshold) %>%
    mutate(
        Mean_AUC_within_predictor_threshold = mean(AUC, na.rm = TRUE),
        Residual_AUC = AUC - Mean_AUC_within_predictor_threshold
    ) %>%
    ungroup()

###############################################################################
# ORDER PREDICTORS BY DISPERSION OF FULL-GRID MEAN ROC-AUC ONLY
###############################################################################

predictor_order_table <- residual_df %>%
    filter(Threshold == "Average") %>%
    group_by(Predictor_pretty) %>%
    summarise(
        Mean_abs_residual = mean(abs(Residual_AUC), na.rm = TRUE),
        Range_residual = max(Residual_AUC, na.rm = TRUE) -
            min(Residual_AUC, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    arrange(Mean_abs_residual, Predictor_pretty)
write_tsv(predictor_order_table, file.path(outdir, "Predictor_order_from_global_mean_dispersion.tsv"))
predictor_order <- predictor_order_table$Predictor_pretty

residual_df <- residual_df %>%
    mutate(
        Predictor_pretty = factor(
            Predictor_pretty,
            levels = predictor_order
        )
    )

###############################################################################
# SUMMARY TABLES
###############################################################################

dispersion_summary <- residual_df %>%
    group_by(Predictor_pretty, Threshold) %>%
    summarise(
        Mean_abs_residual = mean(abs(Residual_AUC), na.rm = TRUE),
        SD_residual = sd(Residual_AUC, na.rm = TRUE),
        Range_residual = max(Residual_AUC, na.rm = TRUE) -
            min(Residual_AUC, na.rm = TRUE),
        Min_residual = min(Residual_AUC, na.rm = TRUE),
        Max_residual = max(Residual_AUC, na.rm = TRUE),
        Median_residual = median(Residual_AUC, na.rm = TRUE),
        N_score_types = n(),
        .groups = "drop"
    ) %>%
    arrange(Predictor_pretty, Threshold)

write_tsv(
    residual_df,
    file.path(outdir, "AUC_score_type_residuals_by_predictor_threshold.tsv")
)

write_tsv(
    dispersion_summary,
    file.path(outdir, "AUC_score_type_dispersion_summary.tsv")
)

print(dispersion_summary, n = Inf)

###############################################################################
# RANGE SUMMARY FOR PLOT
###############################################################################

range_df <- residual_df %>%
    group_by(Predictor_pretty, Threshold) %>%
    summarise(
        Min_residual = min(Residual_AUC, na.rm = TRUE),
        Max_residual = max(Residual_AUC, na.rm = TRUE),
        Median_residual = median(Residual_AUC, na.rm = TRUE),
        .groups = "drop"
    )

###############################################################################
# COLORS FOR SCORE TYPES
###############################################################################

method_colors <- c(
    "MaxDonor"        = "#1b9e77",
    "MaxAcceptor"     = "#66a61e",
    "SumMaxD&A"       = "#7570b3",
    "SumAllDonors"    = "#d95f02",
    "SumAllAcceptors" = "#e7298a",
    "SumAllD&As"      = "#a6761d",
    "GeomPaired"      = "#1f78b4",
    "ArithmPaired"    = "#e31a1c"
)

###############################################################################
# MAIN PLOT
# Grey min-max range + colored points + black median marker
###############################################################################

threshold_labels <- c("Splicing > 0" = ">0%", "Splicing > 0.1" = ">10%",
                      "Splicing > 0.3" = ">30%", "Average" = "Mean")

p <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
    geom_linerange(data = range_df,
                   aes(x = Threshold, ymin = Min_residual, ymax = Max_residual),
                   linewidth = 0.65, colour = "grey65") +
    geom_point(data = residual_df, aes(x = Threshold, y = Residual_AUC, fill = Method_pretty),
               position = position_jitter(seed = 123, width = 0.18, height = 0),
               shape = 21, size = 1.8, stroke = 0.25, colour = "#333333") +
    geom_point(data = range_df, aes(x = Threshold, y = Median_residual),
               shape = 95, size = 4.3, colour = "black") +
    facet_wrap(~Predictor_pretty, ncol = 4) +
    scale_x_discrete(labels = threshold_labels, drop = FALSE) +
    scale_fill_manual(values = method_colors, breaks = names(method_colors),
                      guide = guide_legend(nrow = 2, byrow = TRUE)) +
    labs(title = "Effect of aggregation strategy within each predictor",
         x = "Observed spliced-fraction threshold",
         y = expression(Delta~"ROC-AUC within predictor"),
         fill = "Strategy", tag = panel_tag,
         caption = paste("Predictors are ordered from least to most sensitive to aggregation.",
                         paste0("Mean uses ", length(common_indices), " shared valid thresholds from the 0-0.99 grid.") ,
                         "Ordering uses dispersion of this global mean only. Grey bars show ranges; black ticks show medians.",
                         sep = "\n")) +
    theme_classic(base_size = 10.5) +
    theme(
        strip.background = element_rect(fill = "#F1F4F6", colour = NA),
        strip.text = element_text(face = "bold", margin = margin(4, 4, 4, 4)),
        axis.text = element_text(colour = "#222222"),
        axis.title.x = element_text(margin = margin(t = 7)),
        plot.title = element_text(face = "bold"),
        plot.tag = element_text(face = "bold", size = 15),
        plot.caption = element_text(hjust = 0, margin = margin(t = 5)),
        legend.position = "bottom",
        panel.spacing = grid::unit(1.15, "lines"),
        plot.margin = margin(8, 10, 8, 8)
    )

write_tsv(auc_table_final, file.path(outdir, "ROC_AUC_ALL_strategies_and_thresholds.tsv"))
writeLines(c(
    "Input: Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv",
    "Outcome: experimentally observed construct-level spliced fraction (Splicing).",
    "ROC-AUC: positive when Splicing > 0, > 0.1 or > 0.3; direction fixed to <.",
    "Average: arithmetic mean ROC-AUC over thresholds from 0 to 0.99 (step 0.01) valid for all 104 combinations.",
    paste0("Number of common valid thresholds: ",length(common_indices)),
    paste0("Included cutoffs: ",paste(sprintf("%.2f",valid_grid$Threshold_value[valid_grid$Used_for_global_mean]),collapse=", ")),
    "Residual: ROC-AUC minus the mean across available strategies for the same predictor/output and threshold.",
    "AlphaGenome Raw/Usage and Pangolin Raw/Usage are separate predictor outputs/facets.",
    "All thirteen predictor outputs use the same eight precomputed strategies; MaxScore is excluded.",
    "SumBestD&A is displayed as SumMaxD&A.",
    "ArithmPaired and GeomPaired retain their existing paired aggregation definitions.",
    "All precomputed scores are used unchanged; no aggregation or MaxEntScan shifts are recalculated.",
    "Dispersion is calculated across the eight strategies for each output, using only defined AUCs.",
    "Constant-score strategies have ROC-AUC 0.5 if both outcome classes exist; genuine zeros are retained.",
    "No minimum construct count is added; ROC-AUC is undefined if either outcome class is absent.",
    "Individual columns show >0, >0.1 and >0.3; the final column uses the complete common-valid threshold grid, not their three-value mean.",
    "This is a descriptive comparison on the input constructs, not held-out validation.",
    "Missing/non-finite scores are excluded separately for each strategy. Different strategies may use different construct subsets; see coverage TSV.",
    "Predictors are ordered by increasing mean absolute residual across the eight strategies in the global Average column ONLY; individual cutoffs do not enter ordering.",
    "Grey lines: residual min-max range; black marker: median residual. Point jitter affects only horizontal display positions (seed 123)."
), file.path(outdir, "Analysis_notes.txt"))
if (interactive()) print(p)

###############################################################################
# SAVE
###############################################################################

ggsave(
    file.path(outdir, "Score_type_dispersion_by_predictor_range_colored_points.tiff"),
    p,
    width = 250,
    height = 255,
    units = "mm",
    dpi = 600,
    compression = "lzw"
)

ggsave(
    file.path(outdir, "Score_type_dispersion_by_predictor_range_colored_points.pdf"),
    p,
    width = 250,
    height = 255,
    units = "mm"
)
ggsave(file.path(outdir, "Score_type_dispersion_by_predictor_range_colored_points.png"),
       p, width=250, height=255, units="mm", dpi=300)
writeLines(capture.output(sessionInfo()),file.path(outdir,"sessionInfo.txt"))
message("Done. Results saved in: ", normalizePath(outdir))
