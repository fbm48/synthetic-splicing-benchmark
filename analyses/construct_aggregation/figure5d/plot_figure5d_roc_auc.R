################################################################################################
# ROC-AUC CONTINUOUS ANALYSIS (0 → 0.1)
# BEST SCORE-TYPE PER PREDICTOR BY AVERAGE ROC-AUC
# LEGEND: PREDICTOR IN BOLD + SELECTED SCORE TYPE BELOW
################################################################################################

suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
    library(ggplot2)
    library(pROC)
    library(tidyr)
    library(stringr)
})

# =========================
# 1. Load the NEW summary matrix (single input)
# =========================

input_file <- "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv"
output_dir <- "ROC_AUC_0_TO_0p1_8strategies_harmonised"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read_tsv(input_file, col_types = cols(Sample = col_character(), .default = col_double()),
               show_col_types = FALSE, name_repair = "check_unique")
if (nrow(problems(df))) stop("Input parsing problems; inspect problems(df).")
if (!all(c("Sample", "Splicing") %in% names(df))) stop("Missing Sample or Splicing column.")
if (!nrow(df) || anyNA(df$Sample) || any(df$Sample == "") || anyDuplicated(df$Sample)) {
    stop("Expected one unique, nonmissing Sample per construct.")
}
if (!is.numeric(df$Splicing) || any(!is.finite(df$Splicing)) ||
    any(df$Splicing < 0 | df$Splicing > 1)) {
    stop("Splicing must be a finite construct-level fraction between 0 and 1.")
}
score_columns <- setdiff(names(df), c("Sample", "Splicing"))
for (column in score_columns) {
    if (is.logical(df[[column]]) && all(is.na(df[[column]]))) df[[column]] <- as.numeric(df[[column]])
    if (!is.numeric(df[[column]])) stop("Non-numeric score column: ", column)
}

# The current matrix has eight strategies for each of thirteen predictor tracks.
expected_methods <- c("MaxDonor", "MaxAcceptor", "SumAllDonors", "SumAllAcceptors",
                      "SumAllD&As", "SumBestD&A", "ArithmPaired", "GeomPaired")
expected_predictors <- c("NNSplice", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
                         "GeneSplicer", "MaxEntScan", "OpenspliceAI", "PSSM", "SpliceAI", "Spliceator",
                         "SpliceFinder", "SpliceTransformer", "Pangolin (Raw)", "Pangolin (Usage)")
expected_columns <- unlist(lapply(expected_predictors, function(p)
    paste(p, expected_methods, sep = " | ")), use.names = FALSE)
if (nrow(df) != 3125L || !setequal(score_columns, expected_columns) || length(score_columns) != 104L)
    stop("Expected 3125 constructs and 13 predictors x 8 strategies; MaxScore is excluded.")

###############################################################################
# DISPLAY NAMES
###############################################################################

pretty_predictor <- function(x){

    x <- gsub("^Splicetransformer$", "SpliceTransformer", x)
    x <- gsub("^Splicefinder$", "SpliceFinder", x)
    x <- gsub("^OpenspliceAI$", "OpenSpliceAI", x)
    x <- gsub("^Alphagenome \\(Raw\\)$", "AlphaGenome (Raw)", x)
    x <- gsub("^Alphagenome \\(Usage\\)$", "AlphaGenome (Usage)", x)

    x
}

pretty_method <- function(x){

    case_when(
        x == "Paired"          ~ "GeomPaired",
        x == "PairedSum"       ~ "ArithmPaired",
        x == "SumBestD&A"      ~ "SumMaxD&A",
        x == "MaxAcceptor"     ~ "MaxAcceptor",
        x == "MaxDonor"        ~ "MaxDonor",
        x == "SumAllD&As"      ~ "SumAllD&As",
        x == "SumAllAcceptors" ~ "SumAllAcceptors",
        x == "SumAllDonors"    ~ "SumAllDonors",
        TRUE ~ x
    )
}

clean_display_method <- function(predictor_group, predictor_pretty, method_pretty){

    display <- ifelse(
        predictor_group %in% c("AlphaGenome", "Pangolin"),
        paste(predictor_pretty, method_pretty, sep = " | "),
        method_pretty
    )

    display <- gsub("^AlphaGenome \\(Raw\\) \\| ", "Raw | ", display)
    display <- gsub("^AlphaGenome \\(Usage\\) \\| ", "Usage | ", display)
    display <- gsub("^Pangolin \\(Raw\\) \\| ", "Raw | ", display)
    display <- gsub("^Pangolin \\(Usage\\) \\| ", "Usage | ", display)

    display
}

###############################################################################
# COLOURS
###############################################################################

# Same output-specific palette as Plot_GFP6138_DONOR_PR_AUC_main.R.
fixed_colors <- c(
    "SpliceTransformer"    = "red",
    "AlphaGenome (Raw)"    = "#0072B2",
    "AlphaGenome (Usage)"  = "#009E73",
    "SpliceAI"             = "#56B4E9",
    "NNSplice"             = "#F0E442",
    "SpliceFinder"         = "#D55E00",
    "PSSM"                 = "#CC79A7",
    "Spliceator"           = "#999999",
    "MaxEntScan"           = "#bc8a5f",
    "GeneSplicer"          = "#AA4499",
    "OpenSpliceAI"         = "purple2",
    "Pangolin (Raw)"       = "#222222",
    "Pangolin (Usage)"     = "#117733"
)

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
    mutate(
        Splicing = suppressWarnings(as.numeric(Splicing)),
        Score = suppressWarnings(as.numeric(Score)),

        Predictor = gsub("-RAW|_RAW", " (Raw)", Predictor),
        Predictor = gsub("-USAGE|_USAGE", " (Usage)", Predictor),

        Predictor_pretty = pretty_predictor(Predictor),
        Method_pretty = pretty_method(Method),

        Predictor_group = case_when(
            grepl("^AlphaGenome", Predictor_pretty) ~ "AlphaGenome",
            grepl("^Pangolin", Predictor_pretty) ~ "Pangolin",
            TRUE ~ Predictor_pretty
        ),

        Display_method = clean_display_method(
            Predictor_group,
            Predictor_pretty,
            Method_pretty
        ),

        Model = paste(Predictor_group, Display_method, sep = " | ")
    ) %>%
    filter(!is.na(Score), is.finite(Score), !is.na(Splicing), !is.na(Method))

###############################################################################
# REQUIRE AT LEAST 11 CONSTRUCTS WITH FINITE SCORES
###############################################################################

scores_long <- scores_long %>%
    group_by(Predictor_group, Predictor_pretty, Method_pretty, Display_method, Model) %>%
    filter(n() >= 11L) %>%
    ungroup()

###############################################################################
# ROC FUNCTION
###############################################################################

compute_roc <- function(labels, scores) {

    ok <- complete.cases(labels, scores)
    labels <- labels[ok]
    scores <- scores[ok]

    if (length(unique(labels)) < 2) return(NULL)
    # With both classes present, pROC assigns constant scores an AUC of 0.5.

    r <- try(
        pROC::roc(
            response = labels,
            levels = c(0, 1),
            predictor = scores,
            quiet = TRUE,
            direction = "<"
        ),
        silent = TRUE
    )

    if (inherits(r, "try-error")) return(NULL)

    r
}

###############################################################################
# CONTINUOUS AUC COMPUTATION
###############################################################################

threshold_grid <- seq(0, 0.1, by = 0.01)

auc_continuous <- data.frame()

models <- scores_long %>%
    distinct(
        Predictor_group,
        Predictor_pretty,
        Method_pretty,
        Display_method,
        Model
    )

for(t in threshold_grid){

    for(i in seq_len(nrow(models))){

        model_i <- models[i, ]

        df_sub <- scores_long %>%
            filter(Model == model_i$Model)

        labels <- ifelse(df_sub$Splicing > t, 1, 0)

        roc_obj <- compute_roc(labels, df_sub$Score)
        auc_val <- if (is.null(roc_obj)) NA_real_ else as.numeric(pROC::auc(roc_obj))

        auc_continuous <- rbind(
            auc_continuous,
            data.frame(
                Predictor_group = model_i$Predictor_group,
                Predictor_pretty = model_i$Predictor_pretty,
                Method_pretty = model_i$Method_pretty,
                Display_method = model_i$Display_method,
                Model = model_i$Model,
                Threshold = t,
                AUC = auc_val,
                N = nrow(df_sub),
                N_positive = sum(labels == 1),
                N_negative = sum(labels == 0),
                Status = if (is.finite(auc_val)) "VALID" else "UNDEFINED"
            )
        )
    }
}

###############################################################################
# SELECT BEST SCORE-TYPE PER PREDICTOR BY MEAN AUC 0–0.1
###############################################################################

best_models <- auc_continuous %>%
    group_by(Predictor_group, Model, Display_method) %>%
    summarise(
        Mean_AUC_0_0.1 = if (any(is.finite(AUC))) mean(AUC[is.finite(AUC)]) else NA_real_,
        N_valid_thresholds = sum(is.finite(AUC)),
        .groups = "drop"
    ) %>%
    filter(is.finite(Mean_AUC_0_0.1)) %>%
    group_by(Predictor_group) %>%
    arrange(desc(Mean_AUC_0_0.1), .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    arrange(desc(Mean_AUC_0_0.1))

if (!nrow(best_models)) stop("No valid ROC-AUC results.")
print(best_models, n = Inf)

write_tsv(
    best_models,
    file.path(output_dir, "Best_scoretype_per_predictor_Average_ROCAUC_0_0.1_8strategies.tsv")
)

write_tsv(
    auc_continuous,
    file.path(output_dir, "All_scoretypes_ROCAUC_continuous_0_0.1_8strategies.tsv")
)

###############################################################################
# KEEP ONLY BEST MODELS FOR PLOT
###############################################################################

auc_plot <- auc_continuous %>%
    inner_join(
        best_models %>%
            select(Predictor_group, Model, Display_method, Mean_AUC_0_0.1),
        by = c("Predictor_group", "Model", "Display_method")
    ) %>%
    mutate(
        Predictor_group = factor(
            Predictor_group,
            levels = best_models$Predictor_group
        )
    )

# Keep selection unchanged; assign each family the colour of its winning output.
colour_selection <- auc_plot %>%
    distinct(Predictor_group, Predictor_pretty)
if (anyDuplicated(as.character(colour_selection$Predictor_group)))
    stop("More than one selected output within a predictor group.")
if (any(!colour_selection$Predictor_pretty %in% names(fixed_colors)))
    stop("Missing output-specific colour.")
colour_selection <- colour_selection %>%
    mutate(Colour = unname(fixed_colors[Predictor_pretty]))
plot_colors <- setNames(colour_selection$Colour,
                        as.character(colour_selection$Predictor_group))
write_tsv(colour_selection,
          file.path(output_dir, "Selected_output_colours.tsv"))

legend_methods <- setNames(best_models$Display_method, best_models$Predictor_group)
format_legend_labels <- function(breaks) {
    as.expression(lapply(as.character(breaks), function(predictor) {
        call("atop", call("bold", predictor), call("plain", legend_methods[[predictor]]))
    }))
}

###############################################################################
# PLOT
###############################################################################

p_auc <- ggplot(
    auc_plot,
    aes(
        x = Threshold,
        y = AUC,
        group = Predictor_group,
        color = Predictor_group
    )
) +
    geom_line(
        linewidth = 1.0,
        alpha = 0.95
    ) +
    scale_color_manual(
        values = plot_colors,
        labels = format_legend_labels
    ) +
    theme_bw(base_size = 13) +
    scale_x_continuous(
        breaks = seq(0, 0.1, 0.02),
        labels = function(x) sprintf("%.2f", x)
    ) +
    scale_y_continuous(
        breaks = seq(0.5, 1, 0.1),
        labels = function(x) sprintf("%.1f", x),
        expand = expansion(mult = 0)
    ) +
    coord_cartesian(ylim = c(0.5, 1)) +
    labs(
        x = "Splicing threshold",
        y = "ROC-AUC",
        color = NULL,
        title = "Performance across splicing thresholds"
    ) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid.major = element_line(color = "grey92"),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black"),
        legend.position = "right",
        legend.text = element_text(size = 8),
        legend.key.height = grid::unit(0.75, "cm"),
        legend.spacing.y = grid::unit(0.12, "cm")
    )

if (interactive()) print(p_auc)

###############################################################################
# BINNED SUMMARY TABLE
###############################################################################

auc_binned <- auc_plot %>%
    mutate(
        bin = cut(
            Threshold,
            breaks = seq(0, 0.1, by = 0.01),
            include.lowest = TRUE,
            right = FALSE
        )
    ) %>%
    group_by(Predictor_group, Display_method, bin) %>%
    summarise(
        mean_AUC = mean(AUC, na.rm = TRUE),
        .groups = "drop"
    )

auc_binned_wide <- auc_binned %>%
    pivot_wider(
        names_from = bin,
        values_from = mean_AUC
    )

print(auc_binned_wide, n = Inf)

write_tsv(
    auc_binned_wide,
    file.path(output_dir, "Best_scoretype_ROCAUC_binned_0_0.1_8strategies.tsv")
)

write_tsv(auc_plot %>%
              select(Predictor_group, Display_method, Threshold, AUC) %>%
              mutate(Threshold = sprintf("%.2f", Threshold)) %>%
              pivot_wider(names_from = Threshold, values_from = AUC),
          file.path(output_dir, "Best_models_AUC_by_exact_threshold.tsv"), na = "NA")

###############################################################################
# SAVE
###############################################################################

ggsave(
    file.path(output_dir, "AUC_continuous_0_0.1_best_scoretype_per_predictor_prettyLegend_8strategies.tiff"),
    p_auc,
    width = 180,
    height = 120,
    units = "mm",
    dpi = 600,
    compression = "lzw"
)

ggsave(
    file.path(output_dir, "AUC_continuous_0_0.1_best_scoretype_per_predictor_prettyLegend_8strategies.png"),
    p_auc,
    width = 180,
    height = 120,
    units = "mm",
    dpi = 300
)
# Additional provenance tables; do not change model selection or ROC calculation.
write_tsv(auc_continuous %>% filter(Predictor_group == "Pangolin"),
          file.path(output_dir, "Pangolin_16_candidates_ROCAUC_0_0.1.tsv"), na = "NA")
write_tsv(best_models %>% filter(Predictor_group == "Pangolin"),
          file.path(output_dir, "Pangolin_selected_strategy.tsv"), na = "NA")
writeLines(c(
    paste("Input:", input_file),
    "All construct-level scores and experimental Splicing are read from the current single eight-strategy matrix; MaxScore is excluded.",
    "No old General_Pangolin or VariantScore is imported.",
    "Positive class: observed construct-level Splicing > threshold.",
    "Original threshold grid retained: seq(0, 0.1, by=0.01), including both endpoints (11 cutoffs).",
    "Original pROC direction retained: direction='<'; larger scores indicate the positive class.",
    "Combinations require at least 11 constructs with finite scores. At each cutoff, ROC-AUC requires both outcome classes. Constant scores yield ROC-AUC = 0.5 when both classes are present.",
    "AlphaGenome Raw/Usage remain pooled into one AlphaGenome group.",
    "Pangolin Raw/Usage remain pooled into one Pangolin group; one strategy is selected among eight Raw and eight Usage candidates.",
    "For each group, choose the strategy with highest unrounded mean ROC-AUC across its available valid cutoffs.",
    "No shared-valid-cutoff restriction is introduced; valid-cutoff counts are exported for every selected model. Undefined cutoffs remain NA in the full audit.",
    "The selected strategy stays fixed over the full plotted threshold range; it is not reselected at every threshold.",
    "Display update: standard output-specific palette from the donor PR-AUC script; line width 0.8; y-axis view 0.5-1.0.",
    "Legend format, figure dimensions and original binned summary are retained.",
    "Binned results summarise the discrete cutoff grid; they are not independent splicing-usage bins.",
    "Missing scores are excluded separately per strategy, so evaluated construct sets can differ.",
    "Selected strategies and performance use the same dataset; these are descriptive in-sample comparisons.",
    "Run in R-GUI from the input matrix folder:",
    "source(\"plot_figure5d_roc_auc.R\")"
), file.path(output_dir, "README_ROCAUC_0_0.1_8strategies.txt"))
message("Done. Results saved in: ", output_dir)
