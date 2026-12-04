#!/usr/bin/env Rscript

################################################################################
# POSITION-LEVEL PR-AUC ACROSS CONTINUOUS OBSERVED SITE-USAGE THRESHOLDS
# DONOR + ACCEPTOR
#
# Core rules:
#   - Thresholds: 0.00 to 0.99 in increments of 0.01.
#   - Positive label: observed site usage > threshold.
#   - PRROC scores.class0 is always the positive class.
#   - Score direction is fixed a priori; no data-driven reversal is permitted.
#   - Missing scores are handled pairwise for each predictor.
#   - Every predictor-threshold combination is audited.
#   - Each predictor uses its fixed historical color in both site types.
################################################################################

suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
    library(PRROC)
})

# ==============================================================================
# 1) CONFIGURATION
# ==============================================================================

methods <- c(
    "NNSplice",
    "Alphagenome-RAW",
    "Alphagenome-USAGE",
    "GeneSplicer",
    "MaxEntScan",
    "OpenspliceAI",
    "PSSM",
    "SpliceAI",
    "Spliceator",
    "Splicefinder",
    "Splicetransformer",
    "Pangolin-RAW",
    "Pangolin-USAGE"
)

method_labels <- c(
    "NNSplice"          = "NNSplice",
    "Alphagenome-RAW"   = "AlphaGenome (Raw)",
    "Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "GeneSplicer"       = "GeneSplicer",
    "MaxEntScan"        = "MaxEntScan",
    "OpenspliceAI"      = "OpenSpliceAI",
    "PSSM"              = "PSSM",
    "SpliceAI"          = "SpliceAI",
    "Spliceator"        = "Spliceator",
    "Splicefinder"      = "SpliceFinder",
    "Splicetransformer" = "SpliceTransformer",
    "Pangolin-RAW"      = "Pangolin (Raw)",
    "Pangolin-USAGE"    = "Pangolin (Usage)"
)

# Historical method colors used consistently across donor and acceptor figures.
method_colors <- c(
    "Splicetransformer" = "red",
    "Alphagenome-RAW"   = "#0072B2",
    "SpliceAI"          = "#56B4E9",
    "Alphagenome-USAGE" = "#009E73",
    "NNSplice"          = "#F0E442",
    "Splicefinder"      = "#D55E00",
    "PSSM"              = "#CC79A7",
    "Spliceator"        = "#999999",
    "MaxEntScan"        = "#bc8a5f",
    "GeneSplicer"       = "#AA4499",
    "OpenspliceAI"      = "purple2",
    "Pangolin-RAW"      = "#222222",
    "Pangolin-USAGE"    = "#117733"
)

threshold_grid <- seq(0, 0.99, by = 0.01)
fixed_thresholds <- c(0, 0.01, 0.02, 0.05, 0.10, 0.25, 0.50)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
doe <- identical(args, "--doe")
if (length(args) && !doe)
    stop("Usage: Rscript plot_site_pr_auc_sweep.R [--doe]", call. = FALSE)

dataset_tag <- if (doe) "MOH194_" else ""

analyses <- list(
    Donor = list(
        site = "Donor",
        input_filename = if (doe) {
            "Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.no_GFP02.47.tsv"
        } else {
            "Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv"
        },
        column_prefix = "Donor_",
        motif_column = if (doe) "Donor_GT",
        position_range = if (doe) c(21L, 977L),
        output_stub = paste0("PR_AUC_vs_threshold_", dataset_tag, "DonorPredictors_WITH_PANGOLIN")
    ),
    Acceptor = list(
        site = "Acceptor",
        input_filename = if (doe) {
            "Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.no_GFP02.47.tsv"
        } else {
            "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv"
        },
        column_prefix = "Acceptor_",
        motif_column = if (doe) "Acceptor_AG",
        position_range = if (doe) c(71L, 1027L),
        output_stub = paste0("PR_AUC_vs_threshold_", dataset_tag, "AcceptorPredictors_WITH_PANGOLIN")
    )
)

if (!setequal(names(method_labels), methods)) {
    stop("method_labels must define every method exactly once", call. = FALSE)
}

if (!setequal(names(method_colors), methods)) {
    stop("method_colors must define every method exactly once", call. = FALSE)
}

# ==============================================================================
# 2) GENERIC HELPERS
# ==============================================================================

safe_mean <- function(x) {
    if (length(x) == 0L || all(!is.finite(x))) {
        return(NA_real_)
    }
    mean(x[is.finite(x)])
}

script_dirs <- unique(unlist(lapply(sys.frames(), function(f) {
    if (is.null(f$ofile) || !file.exists(f$ofile[1])) return(character())
    dirname(normalizePath(f$ofile[1], mustWork = TRUE))
})))

resolve_input_file <- function(site, filename) {
    site_dir <- toupper(site)
    candidates <- unique(c(
        filename,
        file.path(site_dir, filename),
        file.path("..", site_dir, filename),
        file.path("PANGOLIN_ASSIGNED_PSSM", filename),
        file.path(script_dirs, filename),
        file.path(script_dirs, site_dir, filename),
        file.path(script_dirs, "PANGOLIN_ASSIGNED_PSSM", filename)
    ))
    existing <- candidates[file.exists(candidates) & !dir.exists(candidates)]

    if (length(existing) == 0L) {
        stop(
            site, " input file not found. Checked: ",
            paste(candidates, collapse = ", "),
            call. = FALSE
        )
    }

    normalizePath(existing[[1]], mustWork = TRUE)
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

safe_correlation <- function(x, y, method) {
    valid <- is.finite(x) & is.finite(y)
    x_valid <- x[valid]
    y_valid <- y[valid]
    n <- length(x_valid)

    if (
        n < 3L ||
        length(unique(x_valid)) < 2L ||
        length(unique(y_valid)) < 2L
    ) {
        return(tibble(N = n, Estimate = NA_real_, P_value = NA_real_))
    }

    test <- if (method == "spearman") {
        suppressWarnings(
            cor.test(x_valid, y_valid, method = "spearman", exact = FALSE)
        )
    } else {
        suppressWarnings(cor.test(x_valid, y_valid, method = "pearson"))
    }

    tibble(
        N = n,
        Estimate = unname(as.numeric(test$estimate)),
        P_value = test$p.value
    )
}

compute_prauc_audit <- function(
        splicing,
        scores,
        threshold,
        predictor,
        display_name,
        direction
) {
    labels <- splicing > threshold
    valid <- is.finite(splicing) & is.finite(scores)

    labels_valid <- labels[valid]
    scores_valid <- scores[valid] * direction

    n_total <- length(labels_valid)
    n_positive <- sum(labels_valid)
    n_negative <- sum(!labels_valid)
    n_unique_scores <- length(unique(scores_valid))
    prevalence <- if (n_total > 0L) n_positive / n_total else NA_real_

    status <- "VALID"
    reason <- ""

    if (n_total < 5L) {
        status <- "EXCLUDED"
        reason <- "fewer than five complete label-score pairs"
    } else if (n_positive < 2L) {
        status <- "EXCLUDED"
        reason <- "fewer than two positive cases"
    } else if (n_negative < 2L) {
        status <- "EXCLUDED"
        reason <- "fewer than two negative cases"
    } else if (n_unique_scores < 2L) {
        status <- "EXCLUDED"
        reason <- "score has no variation"
    }

    pr_auc <- NA_real_

    if (status == "VALID") {
        # PRROC defines scores.class0 as the positive class.
        pr <- PRROC::pr.curve(
            scores.class0 = scores_valid[labels_valid],
            scores.class1 = scores_valid[!labels_valid],
            curve = FALSE
        )

        pr_auc <- as.numeric(pr$auc.integral)

        if (length(pr_auc) != 1L || !is.finite(pr_auc)) {
            pr_auc <- NA_real_
            status <- "EXCLUDED"
            reason <- "PR-AUC calculation returned a non-finite value"
        }
    }

    tibble(
        Threshold = threshold,
        Predictor = predictor,
        Display_name = display_name,
        Direction = direction,
        N = n_total,
        Positives = n_positive,
        Negatives = n_negative,
        Prevalence = prevalence,
        Unique_scores = n_unique_scores,
        PR_AUC = pr_auc,
        Fold_over_prevalence = if_else(
            is.finite(pr_auc) & is.finite(prevalence) & prevalence > 0,
            pr_auc / prevalence,
            NA_real_
        ),
        Status = status,
        Reason = reason
    )
}

# ==============================================================================
# 3) COMPLETE ANALYSIS FOR ONE SITE TYPE
# ==============================================================================

run_site_analysis <- function(config) {
    site <- config$site
    predictors <- paste0(config$column_prefix, methods)
    display_names <- unname(method_labels[methods])
    predictor_colors <- setNames(unname(method_colors[methods]), predictors)
    input_file <- resolve_input_file(site, config$input_filename)
    output_prefix <- file.path(dirname(input_file), config$output_stub)

    # Direction is declared before reading or analysing performance.
    # All predictors here use higher scores for stronger splice-site evidence.
    score_directions <- setNames(rep(1, length(predictors)), predictors)

    cat("\n============================================================\n")
    cat(toupper(site), "POSITION-LEVEL CONTINUOUS PR-AUC ANALYSIS\n")
    cat("============================================================\n")

    df_raw <- readr::read_tsv(
        input_file,
        col_types = readr::cols(.default = readr::col_character()),
        na = c("", "NA"),
        show_col_types = FALSE,
        progress = FALSE,
        name_repair = "check_unique"
    )

    if (doe && (nrow(readr::problems(df_raw)) || !nrow(df_raw)))
        stop(site, ": expected a nonempty, well-formed GFP DoE input", call. = FALSE)
    required_columns <- c("Sample", "Position", "Splicing", config$motif_column, predictors)
    missing_columns <- setdiff(required_columns, names(df_raw))

    if (length(missing_columns) > 0L) {
        stop(
            site, " input is missing required columns: ",
            paste(missing_columns, collapse = ", "),
            call. = FALSE
        )
    }

    if (doe) {
        motif <- df_raw[[config$motif_column]]
        if (anyNA(motif) || any(motif != "YES"))
            stop(site, ": expected ", config$motif_column, " = YES for all rows", call. = FALSE)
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
        stop(site, ": missing Sample identifiers detected", call. = FALSE)
    }

    if (any(is.na(df$Position)) || any(df$Position %% 1 != 0)) {
        stop(site, ": Position must contain non-missing integers", call. = FALSE)
    }

    if (doe && any(df$Position < config$position_range[1] |
                   df$Position > config$position_range[2]))
        stop(site, ": positions outside the GFP DoE evaluation range", call. = FALSE)

    if (any(is.na(df$Splicing))) {
        stop(site, ": missing observed site-usage values detected", call. = FALSE)
    }

    if (any(df$Splicing < 0 | df$Splicing > 1)) {
        stop(site, ": observed site usage must lie in [0,1]", call. = FALSE)
    }

    duplicate_keys <- sum(duplicated(df[c("Sample", "Position")]))

    if (duplicate_keys > 0L) {
        stop(site, ": duplicate Sample/Position keys detected", call. = FALSE)
    }

    # Assigned-out Pangolin scores remain zero and enter every metric.
    for (column in paste0(config$column_prefix, c("Pangolin-RAW", "Pangolin-USAGE"))) {
        if (any(!is.finite(df[[column]])) || any(df[[column]] < 0 | df[[column]] > 1))
            stop("Expected complete Pangolin scores in [0,1] in ", column, call. = FALSE)
    }

    # --------------------------------------------------------------------------
    # Correlations
    # --------------------------------------------------------------------------

    correlation_table <- purrr::map2_dfr(
        predictors,
        display_names,
        function(predictor, display_name) {
            pearson <- safe_correlation(
                df$Splicing,
                df[[predictor]],
                method = "pearson"
            )
            spearman <- safe_correlation(
                df$Splicing,
                df[[predictor]],
                method = "spearman"
            )

            tibble(
                Predictor = predictor,
                Display_name = display_name,
                N = pearson$N,
                Pearson_r = pearson$Estimate,
                Pearson_p = pearson$P_value,
                Spearman_rho = spearman$Estimate,
                Spearman_p = spearman$P_value
            )
        }
    )

    # --------------------------------------------------------------------------
    # One hundred thresholds x all predictors
    # --------------------------------------------------------------------------

    jobs <- tidyr::expand_grid(
        Threshold = threshold_grid,
        Predictor_index = seq_along(predictors)
    )

    threshold_audit <- purrr::map2_dfr(
        jobs$Threshold,
        jobs$Predictor_index,
        function(threshold, predictor_index) {
            predictor <- predictors[[predictor_index]]
            if (predictor_index == 1L && round(threshold * 100) %% 10L == 0L)
                message(site, ": evaluating usage threshold ", sprintf("%.2f", threshold))
            compute_prauc_audit(
                splicing = df$Splicing,
                scores = df[[predictor]],
                threshold = threshold,
                predictor = predictor,
                display_name = display_names[[predictor_index]],
                direction = score_directions[[predictor]]
            )
        }
    ) %>%
        mutate(
            Predictor = factor(Predictor, levels = predictors, ordered = TRUE)
        ) %>%
        arrange(Threshold, Predictor) %>%
        mutate(Predictor = as.character(Predictor))

    readr::write_tsv(
        threshold_audit,
        paste0(output_prefix, "_threshold_audit.tsv"),
        na = "NA"
    )

    # --------------------------------------------------------------------------
    # Predictor summary: correlations, fixed thresholds and interval means
    # --------------------------------------------------------------------------

    get_auc <- function(one_predictor, threshold) {
        value <- one_predictor$PR_AUC[
            abs(one_predictor$Threshold - threshold) < 1e-12
        ]
        if (length(value) == 1L) value else NA_real_
    }

    prauc_summary <- purrr::map_dfr(
        predictors,
        function(predictor) {
            one_predictor <- threshold_audit %>%
                filter(Predictor == predictor)

            correlation <- correlation_table %>%
                filter(Predictor == predictor)

            tibble(
                Site_type = site,
                Predictor = predictor,
                Display_name = correlation$Display_name,
                N = correlation$N,
                Pearson_r = correlation$Pearson_r,
                Pearson_p = correlation$Pearson_p,
                Spearman_rho = correlation$Spearman_rho,
                Spearman_p = correlation$Spearman_p,
                PR_AUC_gt0 = get_auc(one_predictor, 0),
                PR_AUC_gt0.01 = get_auc(one_predictor, 0.01),
                PR_AUC_gt0.02 = get_auc(one_predictor, 0.02),
                PR_AUC_gt0.05 = get_auc(one_predictor, 0.05),
                PR_AUC_gt0.10 = get_auc(one_predictor, 0.10),
                PR_AUC_gt0.25 = get_auc(one_predictor, 0.25),
                PR_AUC_gt0.50 = get_auc(one_predictor, 0.50),
                PR_AUC_mean_0_to_0.05 = safe_mean(
                    one_predictor$PR_AUC[one_predictor$Threshold <= 0.05]
                ),
                PR_AUC_mean_0_to_0.10 = safe_mean(
                    one_predictor$PR_AUC[one_predictor$Threshold <= 0.10]
                ),
                PR_AUC_mean_0_to_0.25 = safe_mean(
                    one_predictor$PR_AUC[one_predictor$Threshold <= 0.25]
                ),
                PR_AUC_mean_0_to_0.50 = safe_mean(
                    one_predictor$PR_AUC[one_predictor$Threshold <= 0.50]
                ),
                PR_AUC_mean_0_to_0.99 = safe_mean(one_predictor$PR_AUC),
                Valid_thresholds_0_to_0.99 = sum(is.finite(one_predictor$PR_AUC)),
                Mean_fold_over_prevalence = safe_mean(
                    one_predictor$Fold_over_prevalence
                ),
                Status = if_else(
                    any(is.finite(one_predictor$PR_AUC)),
                    "INCLUDED",
                    "EXCLUDED"
                ),
                Reason = if_else(
                    any(is.finite(one_predictor$PR_AUC)),
                    "",
                    "no valid predictor-threshold combinations"
                )
            )
        }
    ) %>%
        arrange(desc(PR_AUC_mean_0_to_0.99), Predictor)

    readr::write_tsv(
        prauc_summary,
        paste0(output_prefix, "_summary.tsv"),
        na = "NA"
    )

    input_audit <- tibble(
        Site_type = site,
        Input_file = input_file,
        Rows = nrow(df),
        Constructs = n_distinct(df$Sample),
        Position_min = min(df$Position),
        Position_max = max(df$Position),
        Duplicate_keys = duplicate_keys,
        Usage_min = min(df$Splicing),
        Usage_max = max(df$Splicing),
        Predictors_requested = length(predictors),
        Threshold_min = min(threshold_grid),
        Threshold_max = max(threshold_grid),
        Threshold_increment = 0.01,
        Threshold_count = length(threshold_grid),
        Evaluation = "pairwise complete observations per predictor",
        Score_orientation = "fixed a priori; higher score means stronger evidence",
        Data_driven_reversal = FALSE
    )

    if (doe) input_audit <- add_column(input_audit, Dataset = "MOH194", .after = "Site_type")
    readr::write_tsv(
        input_audit,
        paste0(output_prefix, "_input_audit.tsv")
    )

    # --------------------------------------------------------------------------
    # Identify the highest valid mean PR-AUC for descriptive title text
    # --------------------------------------------------------------------------

    valid_summary <- prauc_summary %>%
        filter(is.finite(PR_AUC_mean_0_to_0.99))

    if (nrow(valid_summary) == 0L) {
        stop(site, ": no predictor has a valid mean PR-AUC", call. = FALSE)
    }

    best_predictor <- valid_summary$Predictor[[1]]
    best_display_name <- valid_summary$Display_name[[1]]

    plot_data <- threshold_audit %>%
        mutate(
            Predictor = factor(Predictor, levels = predictors, ordered = TRUE)
        )

    site_lower <- tolower(site)

    p <- ggplot(
        plot_data,
        aes(
            x = Threshold,
            y = PR_AUC,
            color = Predictor,
            group = Predictor
        )
    ) +
        geom_line(
            linewidth = 1.2,
            alpha = 0.9,
            na.rm = TRUE
        ) +
        scale_color_manual(
            values = predictor_colors,
            breaks = predictors,
            labels = display_names,
            drop = FALSE
        ) +
        coord_cartesian(
            xlim = c(0, 0.99),
            ylim = c(0, 1),
            expand = FALSE
        ) +
        labs(
            title = paste0(
                "PR-AUC vs Splicing (",
                ifelse(site_lower == "donor", "Donor", "Acceptor"),
                " sites)"
            ),
            x = paste0(
                "Splicing threshold (", site_lower, " activity)"
            ),
            y = "PR-AUC"
        ) +
        theme_bw(base_size = 18) +
        theme(
            plot.title = element_text(face = "bold", hjust = 0.5, size = 19),
            axis.title = element_text(face = "bold", size = 17),
            axis.text = element_text(face = "bold", size = 15),
            panel.grid.minor = element_blank(),
            legend.position = "none",
            plot.background = element_rect(fill = "white", color = NA),
            panel.background = element_rect(fill = "white", color = NA)
        )

    if (interactive()) print(p)

    ggsave(
        filename = paste0(output_prefix, "_600dpi.tiff"),
        plot = p,
        device = "tiff",
        width = 8,
        height = 6,
        units = "in",
        dpi = 600,
        compression = "lzw",
        bg = "white"
    )

    ggsave(
        filename = paste0(output_prefix, ".png"),
        plot = p,
        width = 8,
        height = 6,
        units = "in",
        dpi = 300,
        bg = "white"
    )

    pdf_device <- if (capabilities("cairo")) {
        grDevices::cairo_pdf
    } else {
        grDevices::pdf
    }

    ggsave(
        filename = paste0(output_prefix, ".pdf"),
        plot = p,
        device = pdf_device,
        width = 8,
        height = 6,
        units = "in",
        bg = "white"
    )

    cat("PASS:", site, "continuous PR-AUC analysis completed\n")
    cat("Best descriptive mean performer:", best_display_name, "\n")
    cat("Valid thresholds for best predictor:",
        valid_summary$Valid_thresholds_0_to_0.99[[1]], "of",
        length(threshold_grid), "\n")
    cat("No data-driven score reversal was used.\n")
    print(prauc_summary, n = Inf)

    list(
        summary = prauc_summary,
        threshold_audit = threshold_audit,
        input_audit = input_audit,
        best_predictor = best_predictor
    )
}

# ==============================================================================
# 4) RUN DONOR AND ACCEPTOR, THEN WRITE A COMBINED SUMMARY
# ==============================================================================

all_results <- purrr::map(analyses, run_site_analysis)

combined_summary <- purrr::map_dfr(all_results, "summary")
combined_stem <- paste0("PR_AUC_continuous_", dataset_tag, "Donor_Acceptor_WITH_PANGOLIN")
combined_summary_file <- paste0(combined_stem, "_combined_summary.tsv")

readr::write_tsv(
    combined_summary,
    combined_summary_file,
    na = "NA"
)

cat("\n============================================================\n")
cat("PASS: DONOR + ACCEPTOR CONTINUOUS PR-AUC PIPELINE COMPLETE\n")
cat("Thresholds: 0.00 to 0.99 by 0.01\n")
cat("Combined summary: ", combined_summary_file, "\n", sep = "")
cat("============================================================\n")

writeLines(c(
    if (doe) "Dataset: GFP DoE (MOH194), 50-read cutoff, GFP02.47 excluded.",
    paste0("Inputs: ", analyses$Donor$input_filename, " and ", analyses$Acceptor$input_filename, "."),
    "Position-level outcome: observed donor/acceptor site usage; strict positive class Splicing > threshold.",
    "100 thresholds from 0.00 through 0.99 in increments of 0.01, for thirteen predictor outputs per site type.",
    "PRROC::pr.curve auc.integral calculation and original validity rules are unchanged.",
    "At least five complete observations, two positives, two negatives and two distinct scores are required.",
    "Pangolin Raw/Usage assigned-out zeros are retained in PR-AUC, Pearson and Spearman calculations.",
    "Pangolin roles were assigned upstream using GT/AG and higher original mean PSSM at shared coordinates.",
    "All orientations are fixed to higher-score-positive; no score reversal, normalization or aggregation is performed.",
    "Other missing scores are excluded pairwise per predictor; sample counts and prevalence are audited.",
    "Interval means use each predictor's own valid thresholds, as in the original script; valid-threshold counts are exported.",
    "Means are descriptive summaries over changing positive-class definitions, not PR-AUC of a single pooled classifier.",
    "Original colours and 8x6-inch no-legend figures are retained; Pangolin Raw #222222 and Usage #117733 match the previous plots.",
    "Per-site figures and tables are saved alongside each resolved input; the combined summary and these notes use the current working directory."
), paste0(combined_stem, "_Analysis_notes.txt"))
