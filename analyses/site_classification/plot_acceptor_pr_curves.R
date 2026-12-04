#!/usr/bin/env Rscript

################################################################################
# ACCEPTOR PRECISION-RECALL CURVES — SUPPLEMENTARY FIGURE
# Four observed acceptor-site usage thresholds: 0.02, 0.05, 0.10 and 0.50
# Fixed predictor colors, 2 x 2 layout and one shared legend
################################################################################

suppressPackageStartupMessages({
    library(PRROC)
    library(tidyverse)
    library(patchwork)
})

# ==============================================================================
# 1) CONFIGURATION
# ==============================================================================

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
doe <- identical(args, "--doe")
if (length(args) && !doe)
    stop("Usage: Rscript plot_acceptor_pr_curves.R [--doe]", call. = FALSE)

infile <- if (doe) {
    "Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.no_GFP02.47.tsv"
} else {
    "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv"
}
output_prefix <- if (doe) {
    "PR_curves_MOH194_acceptor_002_005_010_050_supplementary_WITH_PANGOLIN"
} else {
    "PR_curves_acceptor_002_005_010_050_supplementary_WITH_PANGOLIN"
}

thresholds <- c(0.02, 0.05, 0.10, 0.50)

# TRUE produces one shared legend below the four panels.
# Change to FALSE if the journal layout supplies a separate common legend.
include_legend <- TRUE

predictors <- c(
    "Acceptor_Splicetransformer",
    "Acceptor_Alphagenome-RAW",
    "Acceptor_SpliceAI",
    "Acceptor_Alphagenome-USAGE",
    "Acceptor_NNSplice",
    "Acceptor_Splicefinder",
    "Acceptor_PSSM",
    "Acceptor_Spliceator",
    "Acceptor_MaxEntScan",
    "Acceptor_GeneSplicer",
    "Acceptor_OpenspliceAI",
    "Acceptor_Pangolin-RAW",
    "Acceptor_Pangolin-USAGE"
)

predictor_labels <- c(
    "Acceptor_Splicetransformer" = "SpliceTransformer",
    "Acceptor_Alphagenome-RAW"   = "AlphaGenome (Raw)",
    "Acceptor_SpliceAI"          = "SpliceAI",
    "Acceptor_Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "Acceptor_NNSplice"          = "NNSplice",
    "Acceptor_Splicefinder"      = "SpliceFinder",
    "Acceptor_PSSM"              = "PSSM",
    "Acceptor_Spliceator"        = "Spliceator",
    "Acceptor_MaxEntScan"        = "MaxEntScan",
    "Acceptor_GeneSplicer"       = "GeneSplicer",
    "Acceptor_OpenspliceAI"      = "OpenSpliceAI",
    "Acceptor_Pangolin-RAW"      = "Pangolin (Raw)",
    "Acceptor_Pangolin-USAGE"    = "Pangolin (Usage)"
)

fixed_colors <- c(
    "Acceptor_Splicetransformer" = "red",
    "Acceptor_Alphagenome-RAW"   = "#0072B2",
    "Acceptor_SpliceAI"          = "#56B4E9",
    "Acceptor_Alphagenome-USAGE" = "#009E73",
    "Acceptor_NNSplice"          = "#F0E442",
    "Acceptor_Splicefinder"      = "#D55E00",
    "Acceptor_PSSM"              = "#CC79A7",
    "Acceptor_Spliceator"        = "#999999",
    "Acceptor_MaxEntScan"        = "#bc8a5f",
    "Acceptor_GeneSplicer"       = "#AA4499",
    "Acceptor_OpenspliceAI"      = "purple2",
    "Acceptor_Pangolin-RAW"      = "#222222",
    "Acceptor_Pangolin-USAGE"    = "#117733"
)

# Direction is fixed before evaluating performance. For every predictor used
# here, larger scores represent stronger acceptor-site evidence. Negative score
# values do not imply that the ranking direction should be reversed.
score_directions <- setNames(rep(1, length(predictors)), predictors)

threshold_title <- function(threshold) {
    paste0(
        "Splicing >",
        format(threshold, scientific = FALSE, trim = TRUE)
    )
}

# ==============================================================================
# 2) INPUT VALIDATION AND CHECKED NUMERIC CONVERSION
# ==============================================================================

script_dirs <- unique(unlist(lapply(sys.frames(), function(f) {
    if (is.null(f$ofile) || !file.exists(f$ofile[1])) return(character())
    dirname(normalizePath(f$ofile[1], mustWork = TRUE))
})))
input_candidates <- unique(c(infile, file.path(script_dirs, infile)))
found_inputs <- input_candidates[file.exists(input_candidates) & !dir.exists(input_candidates)]
if (length(found_inputs)) infile <- found_inputs[1]

if (!file.exists(infile)) {
    stop("Input file not found: ", infile, call. = FALSE)
}

if (!identical(names(predictor_labels), predictors)) {
    stop("predictor_labels must follow exactly the predictor order", call. = FALSE)
}

if (!identical(names(fixed_colors), predictors)) {
    stop("fixed_colors must follow exactly the predictor order", call. = FALSE)
}

if (!identical(names(score_directions), predictors)) {
    stop("score_directions must name every predictor exactly once", call. = FALSE)
}

if (any(!score_directions %in% c(-1, 1))) {
    stop("Every score direction must be either +1 or -1", call. = FALSE)
}

df_raw <- readr::read_tsv(
    infile,
    col_types = readr::cols(.default = readr::col_character()),
    na = c("", "NA"),
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "check_unique"
)

required_columns <- c("Sample", "Position", "Splicing",
                      if (doe) "Acceptor_AG", predictors)
missing_columns <- setdiff(required_columns, names(df_raw))

if (length(missing_columns) > 0L) {
    stop(
        "Missing required columns: ",
        paste(missing_columns, collapse = ", "),
        call. = FALSE
    )
}

if (doe) {
    if (nrow(readr::problems(df_raw)) || !nrow(df_raw))
        stop("Expected a nonempty, well-formed GFP DoE input", call. = FALSE)
    if (anyNA(df_raw$Acceptor_AG) || any(df_raw$Acceptor_AG != "YES"))
        stop("Expected Acceptor_AG = YES for all rows", call. = FALSE)
}

to_numeric_checked <- function(x, column_name) {
    converted <- suppressWarnings(as.numeric(x))
    malformed <- !is.na(x) & is.na(converted)

    if (any(malformed)) {
        bad_values <- unique(x[malformed])
        examples <- bad_values[seq_len(min(5L, length(bad_values)))]
        stop(
            "Non-numeric values in ", column_name, ": ",
            paste(examples, collapse = ", "),
            call. = FALSE
        )
    }

    if (any(is.infinite(converted), na.rm = TRUE)) {
        stop("Infinite values in ", column_name, call. = FALSE)
    }

    converted
}

df <- df_raw %>%
    transmute(
        Sample = Sample,
        Position = to_numeric_checked(Position, "Position"),
        Splicing = to_numeric_checked(Splicing, "Splicing"),
        across(
            all_of(predictors),
            ~ to_numeric_checked(.x, cur_column())
        )
    )

if (any(is.na(df$Sample)) || any(df$Sample == "")) {
    stop("Missing Sample identifiers detected", call. = FALSE)
}

if (any(is.na(df$Position)) || any(df$Position %% 1 != 0)) {
    stop("Position must contain non-missing integers", call. = FALSE)
}
if (doe && any(df$Position < 71 | df$Position > 1027))
    stop("Expected integer positions in 71..1027", call. = FALSE)

if (any(is.na(df$Splicing))) {
    stop("Missing observed acceptor-site usage values detected", call. = FALSE)
}

if (any(df$Splicing < 0 | df$Splicing > 1)) {
    stop("Observed acceptor-site usage values must lie in [0,1]", call. = FALSE)
}

duplicate_keys <- sum(duplicated(df[c("Sample", "Position")]))

if (duplicate_keys > 0L) {
    stop("Duplicate Sample/Position keys detected", call. = FALSE)
}

# Role-assignment zeros remain finite scores and are included in PR curves.
for (column in c("Acceptor_Pangolin-RAW", "Acceptor_Pangolin-USAGE")) {
    if (any(!is.finite(df[[column]])) || any(df[[column]] < 0 | df[[column]] > 1))
        stop("Expected complete Pangolin scores in [0,1] in ", column, call. = FALSE)
}

# ==============================================================================
# 3) PR-CURVE FUNCTION — NO DATA-DRIVEN SCORE REVERSAL
# ==============================================================================

compute_pr_curve <- function(labels, scores, predictor, threshold, direction) {
    valid <- !is.na(labels) & is.finite(scores)
    labels_valid <- labels[valid]
    scores_valid <- scores[valid] * direction

    n_total <- length(labels_valid)
    n_positive <- sum(labels_valid)
    n_negative <- sum(!labels_valid)
    n_unique_scores <- length(unique(scores_valid))
    prevalence <- if (n_total > 0L) n_positive / n_total else NA_real_

    status <- "VALID"
    reason <- ""

    if (n_total == 0L) {
        status <- "EXCLUDED"
        reason <- "no complete label-score pairs"
    } else if (n_positive == 0L) {
        status <- "EXCLUDED"
        reason <- "no positive cases"
    } else if (n_negative == 0L) {
        status <- "EXCLUDED"
        reason <- "no negative cases"
    } else if (n_unique_scores < 2L) {
        status <- "EXCLUDED"
        reason <- "score has no variation"
    }

    audit <- tibble(
        Threshold = threshold,
        Predictor = predictor,
        Display_name = unname(predictor_labels[predictor]),
        Direction = direction,
        N = n_total,
        Positives = n_positive,
        Negatives = n_negative,
        Prevalence = prevalence,
        Unique_scores = n_unique_scores,
        PR_AUC = NA_real_,
        Fold_over_prevalence = NA_real_,
        Status = status,
        Reason = reason
    )

    if (status != "VALID") {
        return(list(curve = NULL, audit = audit))
    }

    # In PRROC, scores.class0 is the positive class.
    pr <- PRROC::pr.curve(
        scores.class0 = scores_valid[labels_valid],
        scores.class1 = scores_valid[!labels_valid],
        curve = TRUE
    )

    pr_auc <- as.numeric(pr$auc.integral)

    if (length(pr_auc) != 1L || !is.finite(pr_auc)) {
        audit$Status <- "EXCLUDED"
        audit$Reason <- "PR-AUC calculation returned a non-finite value"
        return(list(curve = NULL, audit = audit))
    }

    audit$PR_AUC <- pr_auc
    audit$Fold_over_prevalence <- pr_auc / prevalence

    curve <- tibble(
        Threshold = threshold,
        Predictor = predictor,
        Recall = pr$curve[, 1],
        Precision = pr$curve[, 2]
    )

    list(curve = curve, audit = audit)
}

# ==============================================================================
# 4) CALCULATE ALL 4 x 13 CURVES
# ==============================================================================

jobs <- tidyr::expand_grid(
    Threshold = thresholds,
    Predictor = predictors
) %>%
    mutate(
        Result = purrr::map2(
            Threshold,
            Predictor,
            ~ compute_pr_curve(
                labels = df$Splicing > .x,
                scores = df[[.y]],
                predictor = .y,
                threshold = .x,
                direction = score_directions[[.y]]
            )
        )
    )

pr_audit <- purrr::map_dfr(jobs$Result, "audit") %>%
    mutate(
        Predictor = factor(Predictor, levels = predictors, ordered = TRUE)
    ) %>%
    arrange(Threshold, Predictor) %>%
    mutate(Predictor = as.character(Predictor))

pr_curves <- purrr::map_dfr(jobs$Result, "curve") %>%
    mutate(
        Predictor = factor(Predictor, levels = predictors, ordered = TRUE)
    )

if (nrow(pr_curves) == 0L) {
    stop("No valid PR curve could be calculated", call. = FALSE)
}

if (any(pr_audit$Status != "VALID")) {
    warning(
        "Some predictor-threshold combinations were excluded; inspect the audit TSV",
        call. = FALSE
    )
}

readr::write_tsv(
    pr_audit,
    paste0(output_prefix, "_PR_AUC_audit.tsv"),
    na = "NA"
)

input_audit <- tibble(
    Input_file = infile,
    Rows = nrow(df),
    Constructs = n_distinct(df$Sample),
    Position_min = min(df$Position),
    Position_max = max(df$Position),
    Duplicate_keys = duplicate_keys,
    Usage_min = min(df$Splicing),
    Usage_max = max(df$Splicing),
    Predictors_requested = length(predictors),
    Thresholds = paste(sprintf("%.2f", thresholds), collapse = ";"),
    Evaluation = "pairwise complete observations per predictor",
    Score_orientation = "fixed a priori; higher score means stronger evidence",
    Shared_legend = include_legend
)

if (doe) input_audit <- add_column(input_audit, Dataset = "MOH194", .before = 1L)
readr::write_tsv(
    input_audit,
    paste0(output_prefix, "_input_audit.tsv")
)

# ==============================================================================
# 5) PLOT FUNCTION
# ==============================================================================

plot_pr <- function(pr_data, threshold) {
    panel_data <- pr_data %>% filter(Threshold == threshold)

    if (nrow(panel_data) == 0L) {
        return(
            ggplot() +
                geom_blank() +
                labs(
                    title = threshold_title(threshold),
                    x = "Recall",
                    y = "Precision"
                ) +
                theme_bw(base_size = 14)
        )
    }

    ggplot(panel_data, aes(Recall, Precision, color = Predictor)) +
        geom_path(
            linewidth = 1.05,
            alpha = 0.95,
            na.rm = TRUE
        ) +
        scale_color_manual(
            values = fixed_colors,
            breaks = predictors,
            labels = predictor_labels[predictors],
            drop = FALSE,
            guide = guide_legend(
                title = NULL,
                nrow = 3,
                byrow = TRUE,
                override.aes = list(linewidth = 1.4)
            )
        ) +
        coord_cartesian(
            xlim = c(0, 1),
            ylim = c(0, 1),
            expand = FALSE
        ) +
        labs(
            title = threshold_title(threshold),
            x = "Recall",
            y = "Precision"
        ) +
        theme_bw(base_size = 14) +
        theme(
            plot.title = element_text(
                face = "bold",
                hjust = 0.5,
                size = 15
            ),
            axis.title = element_text(face = "bold", size = 15),
            axis.text = element_text(face = "bold", size = 11),
            panel.grid.minor = element_blank(),
            plot.background = element_rect(fill = "white", color = NA),
            panel.background = element_rect(fill = "white", color = NA)
        )
}

# ==============================================================================
# 6) PATCHWORK 2 x 2
# ==============================================================================

p002 <- plot_pr(pr_curves, 0.02)
p005 <- plot_pr(pr_curves, 0.05)
p010 <- plot_pr(pr_curves, 0.10)
p050 <- plot_pr(pr_curves, 0.50)

final_pr_plot <- ((p002 | p005) / (p010 | p050)) +
    patchwork::plot_layout(guides = "collect")

if (include_legend) {
    final_pr_plot <- final_pr_plot &
        theme(
            legend.position = "bottom",
            legend.text = element_text(size = 10, face = "bold"),
            legend.box.margin = margin(t = 4),
            plot.background = element_rect(fill = "white", color = NA)
        )
} else {
    final_pr_plot <- final_pr_plot &
        theme(
            legend.position = "none",
            plot.background = element_rect(fill = "white", color = NA)
        )
}

if (interactive()) print(final_pr_plot)

# ==============================================================================
# 7) EXPORT
# ==============================================================================

# Narrow 10-inch layout required for the supplementary-figure boxes.
figure_width <- 10
figure_height <- if (include_legend) 10 else 8.5

ggsave(
    filename = paste0(output_prefix, ".tiff"),
    plot = final_pr_plot,
    device = "tiff",
    width = figure_width,
    height = figure_height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
)

ggsave(
    filename = paste0(output_prefix, ".png"),
    plot = final_pr_plot,
    width = figure_width,
    height = figure_height,
    units = "in",
    dpi = 300,
    bg = "white"
)

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggsave(
    filename = paste0(output_prefix, ".pdf"),
    plot = final_pr_plot,
    device = pdf_device,
    width = figure_width,
    height = figure_height,
    units = "in",
    bg = "white"
)

cat("\nPASS: supplementary acceptor PR-curve analysis completed\n")
cat("Rows:", nrow(df), "\n")
cat("Constructs:", n_distinct(df$Sample), "\n")
cat("Thresholds:", paste(sprintf("%.2f", thresholds), collapse = ", "), "\n")
cat("Score directions were fixed a priori; no data-driven reversal was used.\n")
cat("\nPR-AUC audit:\n")
print(pr_audit)
cat("\nWrote prefix:", output_prefix, "\n")

writeLines(c(
    paste0("Input: ", normalizePath(infile)),
    if (doe) "Dataset: GFP DoE (MOH194), AG candidates at positions 71..1027, 50-read cutoff, GFP02.47 excluded.",
    "Outcome: position-level observed acceptor splice-site usage (Splicing).",
    "Positive class: Splicing > threshold; thresholds 0.02, 0.05, 0.10 and 0.50.",
    "PR-AUC: PRROC::pr.curve auc.integral, exactly as in the original script (not average precision).",
    "Scores.class0 is the positive class; scores.class1 is the negative class.",
    "All score directions are fixed to +1; no automatic inversion or transformations.",
    "Pangolin Raw and Usage are separate curves, using near-black and dark green, matching the adapted ROC figures.",
    "Roles were assigned upstream using GT/AG and higher original mean PSSM at shared coordinates.",
    "Scores in the non-selected role remain zero and are included in every PR curve.",
    "Other missing scores are excluded pairwise; prevalence and sample counts are exported for each curve.",
    "Existing predictor colours, four thresholds and 2x2 panel layout are preserved.",
    "The shared legend uses three rows to accommodate thirteen predictors within the original 10-inch width.",
    "No construct-level aggregation or role reassignment is performed."
), paste0(output_prefix, "_Analysis_notes.txt"))
