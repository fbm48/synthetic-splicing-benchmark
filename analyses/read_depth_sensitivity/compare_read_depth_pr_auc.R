#!/usr/bin/env Rscript

################################################################################
# COVERAGE SENSITIVITY: POSITION-LEVEL PR-AUC, >=20 / >=50 / >=100 READS
# DONOR + ACCEPTOR
# Consolidated plotting: endpoint labels 0/1, horizontal/vertical panel spacing,
# and direct PNG/PDF export (no automatic interactive plotting).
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

threshold_grid <- (0:99) / 100
fixed_thresholds <- c(0, 0.01, 0.02, 0.05, 0.10, 0.25, 0.50)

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
# 3) COVERAGE SENSITIVITY CONFIGURATION -- EDIT ONLY THIS BLOCK IF NEEDED
# ==============================================================================
# In R-GUI set the working directory to the folder containing DONOR/ACCEPTOR,
# or to either of these two folders. Absolute paths also work below.
output_folder <- "PR_AUC_COVERAGE_20_50_100_GT_AG_PANGOLIN"
output_dir <- output_folder
coverage_cutoffs <- c(20L, 50L, 100L)
coverage_labels <- c("20" = ">=20 reads", "50" = ">=50 reads",
                     "100" = ">=100 reads")
coverage_colors <- c("20" = "#009E73", "50" = "#0072B2", "100" = "#D55E00")
coverage_lines <- c("20" = "dashed", "50" = "solid", "100" = "dotdash")
# No imputation of missing scores. Preserve the original pairwise evaluation.
# Coverage is applied upstream to each best barcode using BC_reads.tsv.

make_filename <- function(site, coverage) {
    if (site == "Donor") {
        paste0("Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads",
               coverage, "_GTshift.tsv")
    } else {
        paste0("Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads",
               coverage, "_AGshift.tsv")
    }
}
# Locate the script directory when executed with source(), even if getwd()
# points elsewhere. No file selection dialogs or manual renaming are needed.
script_dirs <- unique(unlist(lapply(sys.frames(), function(frame) {
    x <- frame$ofile
    if (is.null(x) || !length(x) || !file.exists(x[1])) return(character())
    dirname(normalizePath(x[1], mustWork = TRUE))
})))
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg)) {
    script_dirs <- c(script_dirs, dirname(normalizePath(
        sub("^--file=", "", script_arg[1]), mustWork = TRUE)))
}
roots <- unique(c(".", script_dirs))
search_dirs <- unique(unlist(lapply(roots, function(root) {
    c(root, file.path(root, c("DONOR", "ACCEPTOR", "Donor", "Acceptor")),
      file.path(root, "..", c("DONOR", "ACCEPTOR", "Donor", "Acceptor")))
})))
search_dirs <- search_dirs[dir.exists(search_dirs)]
# Keep relative paths when possible for Windows/UNC shares. Deduplicate folder
# aliases without normalizing the full TSV paths, which can be long.
search_dirs <- search_dirs[!duplicated(normalizePath(search_dirs, mustWork = TRUE))]
canonical_filename <- function(x) {
    x <- tolower(basename(x))
    sub("(\\.(tsv|txt|csv))+$", "", x)
}
find_file <- function(site, coverage) {
    filename <- make_filename(site, coverage)
    exact <- file.path(search_dirs, filename)
    exact <- exact[file.exists(exact) & !dir.exists(exact)]
    if (length(exact)) {
        selected <- exact[1]
        message(site, " >=", coverage, ": ", selected)
        return(selected)
    }
    inventory <- unique(unlist(lapply(search_dirs, function(folder) {
        list.files(folder, full.names = TRUE, all.files = FALSE)
    })))
    inventory <- inventory[!dir.exists(inventory)]
    matches <- inventory[canonical_filename(inventory) == canonical_filename(filename)]
    if (length(matches) == 1L) {
        selected <- matches[1]
        message(site, " >=", coverage, " (normalized filename): ", selected)
        return(selected)
    }
    if (length(matches) > 1L) {
        stop("Ambiguous files for ", site, " >=", coverage, ":\n",
             paste(matches, collapse = "\n"),
             "\nKeep only the intended dataset in the searched folders.", call. = FALSE)
    }
    related <- inventory[grepl(paste0("^", site, ".*", coverage),
                               basename(inventory), ignore.case = TRUE)]
    stop("Input not found: ", filename,
         "\nWorking directory: ", getwd(),
         "\nSearched directories:\n", paste(search_dirs, collapse = "\n"),
         "\nFiles containing the site type and coverage:\n",
         if (length(related)) paste(related, collapse = "\n") else "(none)",
         "\nCheck that the file exists locally beside this script.", call. = FALSE)
}
jobs <- tidyr::expand_grid(Site_type = c("Donor", "Acceptor"),
                           Coverage = coverage_cutoffs)
# Resolve ALL six files before starting the calculation.
jobs$Input_file <- purrr::map2_chr(jobs$Site_type, jobs$Coverage, find_file)
# If all six inputs share a folder, keep the results beside those inputs.
input_dirs <- unique(dirname(jobs$Input_file))
if (length(input_dirs) == 1L) {
    output_dir <- file.path(input_dirs, output_folder)
}
print(jobs)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 4) READ AND VALIDATE EACH DATASET; CALCULATE ORIGINAL PRROC METRIC
# ==============================================================================
input_rows <- list()
key_sets <- list()
curve_rows <- list()

for (job in seq_len(nrow(jobs))) {
    site <- jobs$Site_type[job]
    coverage <- jobs$Coverage[job]
    path <- jobs$Input_file[job]
    message("Reading ", site, ", >=", coverage, " reads")
    d <- readr::read_tsv(path, col_types = cols(.default = col_character()),
                          na = c("", "NA"), show_col_types = FALSE,
                          progress = FALSE, name_repair = "check_unique")
    readr::stop_for_problems(d)
    predictors <- paste0(site, "_", methods)
    compatibility_column <- if (site == "Donor") "Donor_GT" else "Acceptor_AG"
    position_limits <- if (site == "Donor") c(21L, 977L) else c(71L, 1027L)
    required <- c("Sample", "Position", "Splicing", compatibility_column, predictors)
    if (length(setdiff(required, names(d)))) {
        stop("Missing columns in ", basename(path), ": ",
             paste(setdiff(required, names(d)), collapse = ", "))
    }
    compatibility <- d[[compatibility_column]]
    if (any(is.na(compatibility) | toupper(trimws(compatibility)) != "YES")) {
        stop("Unexpected non-compatible positions in ", basename(path))
    }
    d <- d %>% select(all_of(required)) %>%
        mutate(across(all_of(c("Position", "Splicing", predictors)),
                      ~to_numeric_checked(.x, cur_column())))
    if (!nrow(d) || anyNA(d$Sample) || any(d$Sample == "") ||
        anyNA(d$Position) || any(d$Position %% 1 != 0) ||
        anyNA(d$Splicing) || any(d$Splicing < 0 | d$Splicing > 1)) {
        stop("Invalid identifiers, positions or usage values in ", basename(path))
    }
    if (any(d$Position < position_limits[1] | d$Position > position_limits[2])) {
        stop("Positions outside ", paste(position_limits, collapse = "-"),
             " in ", basename(path))
    }
    keys <- paste(d$Sample, d$Position, sep = "\t")
    if (anyDuplicated(keys)) stop("Duplicate Sample/Position keys: ", basename(path))
    key_sets[[paste(site, coverage)]] <- keys
    input_rows[[job]] <- tibble(Site_type = site, Coverage = coverage,
                               Input_file = path, Constructs = n_distinct(d$Sample),
                               Positions = nrow(d),
                               Position_min = min(d$Position),
                               Position_max = max(d$Position))
    method_rows <- vector("list", length(methods))
    for (m in seq_along(methods)) {
        message("  ", methods[m], " [", m, "/", length(methods), "]")
        # Same positive definition, score direction and exclusions as source script.
        # No need to run predictor models again; use existing scores.
        method_rows[[m]] <- purrr::map_dfr(threshold_grid, function(threshold) {
            compute_prauc_audit(d$Splicing, d[[predictors[m]]], threshold,
                               methods[m], unname(method_labels[methods[m]]), 1)
        }) %>% mutate(Site_type = site, Coverage = coverage, .before = 1)
    }
    this_result <- bind_rows(method_rows)
    curve_rows[[job]] <- this_result
    # Checkpoint after each file so partial results are available if interrupted.
    write_tsv(this_result, file.path(output_dir,
              paste0(site, "_reads", coverage, "_threshold_audit.tsv")), na = "NA")
    rm(d, this_result, method_rows)
    invisible(gc())
}
input_audit <- bind_rows(input_rows)
write_tsv(input_audit, file.path(output_dir, "Input_summary.tsv"))
# Labels reflect actual unique Sample identifiers, independently for each site.
fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
site_coverage_labels <- function(site) {
    a <- input_audit %>% filter(Site_type == site)
    setNames(paste0(">=", a$Coverage, " reads (n = ", fmt_n(a$Constructs), ")"),
             as.character(a$Coverage))
}
coverage_labels <- setNames(vapply(coverage_cutoffs, function(cutoff) {
    a <- input_audit %>% filter(Coverage == cutoff)
    if (n_distinct(a$Constructs) == 1L) {
        paste0(">=", cutoff, " reads (n = ", fmt_n(a$Constructs[1]), ")")
    } else {
        paste0(">=", cutoff, " reads\nDonor n = ",
               fmt_n(a$Constructs[a$Site_type == "Donor"]),
               "; Acceptor n = ", fmt_n(a$Constructs[a$Site_type == "Acceptor"]))
    }
}, character(1)), as.character(coverage_cutoffs))


# Verify nesting of evaluated positions, not just counts.
nesting <- purrr::map_dfr(c("Donor", "Acceptor"), function(site) {
    bind_rows(lapply(list(c(20, 50), c(50, 100)), function(pair) {
        missing <- sum(!key_sets[[paste(site, pair[2])]] %in%
                         key_sets[[paste(site, pair[1])]])
        tibble(Site_type = site, Lower_filter = pair[1], Higher_filter = pair[2],
               Higher_filter_positions_missing_from_lower = missing)
    }))
})
write_tsv(nesting, file.path(output_dir, "Coverage_nesting_audit.tsv"))
if (any(nesting$Higher_filter_positions_missing_from_lower > 0)) {
    stop("Coverage subsets are not nested. Inspect Coverage_nesting_audit.tsv.")
}
rm(key_sets)
results <- bind_rows(curve_rows)
# For coverage comparisons, calculate means on thresholds valid in ALL 3 filters
# for the same predictor and site. This prevents different averaging domains.
results <- results %>% group_by(Site_type, Predictor, Threshold) %>%
    mutate(Common_valid_threshold = all(is.finite(PR_AUC)) && n() == 3L) %>%
    ungroup()
write_tsv(results, file.path(output_dir, "PR_AUC_all_thresholds.tsv"), na = "NA")
summary_table <- results %>%
    group_by(Site_type, Predictor, Display_name, Coverage) %>%
    summarise(
        N = first(N),
        Mean_PR_AUC_all_valid = safe_mean(PR_AUC),
        Valid_thresholds = sum(is.finite(PR_AUC)),
        Mean_PR_AUC_common = safe_mean(PR_AUC[Common_valid_threshold]),
        Common_thresholds = sum(Common_valid_threshold),
        Mean_PR_AUC_common_0_to_010 = safe_mean(
            PR_AUC[Common_valid_threshold & Threshold <= 0.10]),
        Common_thresholds_0_to_010 = sum(Common_valid_threshold & Threshold <= 0.10),
        .groups = "drop") %>% group_by(Site_type, Coverage) %>%
    mutate(Rank_common_mean = min_rank(desc(Mean_PR_AUC_common))) %>% ungroup()
# Ranks are descriptive: each predictor retains its own pairwise-complete sites.
write_tsv(summary_table, file.path(output_dir, "PR_AUC_summary.tsv"), na = "NA")
write_tsv(results %>% filter(Threshold %in% fixed_thresholds),
          file.path(output_dir, "PR_AUC_selected_thresholds.tsv"), na = "NA")
# Prevalence is predictor-specific because available score positions differ.
write_tsv(results %>% select(Site_type, Coverage, Predictor, Threshold,
                             N, Positives, Negatives, Prevalence),
          file.path(output_dir, "Positive_prevalence.tsv"), na = "NA")

# ==============================================================================
# 5) FIGURES: 2x3 OVERVIEW + PER-PREDICTOR COVERAGE COMPARISONS
# ==============================================================================
plot_data <- results %>%
    mutate(Site_type = factor(Site_type, levels = c("Donor", "Acceptor")),
           Coverage = factor(Coverage, levels = coverage_cutoffs),
           Predictor = factor(Predictor, levels = methods))
plot_theme <- theme_bw(base_size = 12) + theme(
    panel.spacing.x = grid::unit(2, "lines"),
    panel.spacing.y = grid::unit(1.5, "lines"),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#F1F3F5", color = "#CBD1D8"),
    strip.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    plot.background = element_rect(fill = "white", color = NA))

# Save directly to files without drawing to the interactive graphics pane.
# Use base PDF and the native Windows PNG device, as in the standalone replot.
save_plot <- function(p, name, width, height) {
    pdf_file <- file.path(output_dir, paste0(name, ".pdf"))
    ggsave(pdf_file, plot = p, device = grDevices::pdf, useDingbats = FALSE,
           width = width, height = height, units = "in", bg = "white")
    message("PDF saved: ", pdf_file)
    png_file <- file.path(output_dir, paste0(name, ".png"))
    if (.Platform$OS.type == "windows") {
        ggsave(png_file, plot = p, device = "png", type = "windows",
               width = width, height = height, units = "in", dpi = 300, bg = "white")
    } else {
        ggsave(png_file, plot = p, device = "png",
               width = width, height = height, units = "in", dpi = 300, bg = "white")
    }
    message("PNG saved: ", png_file)
}
# Keep explicit NA rows: breaks in curves remain visible for invalid thresholds.
p_overview <- ggplot(plot_data, aes(Threshold, PR_AUC, colour = Predictor,
                                    group = Predictor)) +
    geom_line(linewidth = 0.7, na.rm = TRUE) +
    facet_grid(Site_type ~ Coverage,
               labeller = labeller(Coverage = coverage_labels)) +
    scale_colour_manual(values = method_colors, breaks = methods,
                         labels = unname(method_labels[methods]), drop = FALSE) +
    scale_x_continuous(breaks = c(0, .25, .5, .75, 1),
                       labels = c("0", "0.25", "0.50", "0.75", "1")) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1),
                       labels = c("0", "0.25", "0.50", "0.75", "1")) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(title = "Splice-site prediction across read-coverage filters",
         x = "Observed splice-site usage threshold (positive: usage > threshold)",
         y = "PR-AUC", colour = "Predictor") + plot_theme +
    guides(colour = guide_legend(nrow = 3, byrow = TRUE))
save_plot(p_overview, "PR_AUC_Coverage_overview_2x3", 13, 8)

for (site in c("Donor", "Acceptor")) {
    local_coverage_labels <- site_coverage_labels(site)
    p_method <- ggplot(filter(plot_data, Site_type == site),
        aes(Threshold, PR_AUC, colour = Coverage, linetype = Coverage,
            group = Coverage)) +
        geom_line(linewidth = 0.85, na.rm = TRUE) +
        facet_wrap(~Predictor, ncol = 4,
                   labeller = labeller(Predictor = method_labels)) +
        scale_colour_manual(values = coverage_colors, labels = local_coverage_labels,
                            drop = FALSE) +
        scale_linetype_manual(values = coverage_lines, labels = local_coverage_labels,
                              drop = FALSE) +
        scale_x_continuous(breaks = c(0, .25, .5, .75, 1),
                       labels = c("0", "0.25", "0.50", "0.75", "1")) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1),
                       labels = c("0", "0.25", "0.50", "0.75", "1")) +
        coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
        labs(title = paste(site, "sites: sensitivity to read-coverage filtering"),
             x = "Observed splice-site usage threshold (positive: usage > threshold)",
             y = "PR-AUC", colour = "Minimum coverage", linetype = "Minimum coverage") +
        plot_theme
    save_plot(p_method, paste0("PR_AUC_Coverage_by_predictor_", site), 13, 10)
    # Extra view of the low-usage regime, particularly relevant to this comment.
    p_low <- suppressMessages(p_method + coord_cartesian(xlim = c(0, .10), ylim = c(0, 1),
                                        expand = FALSE) +
        scale_x_continuous(breaks = c(0, .02, .04, .06, .08, .10)))
    save_plot(p_low, paste0("PR_AUC_Coverage_low_usage_", site), 13, 10)
}
writeLines(capture.output(sessionInfo()), file.path(output_dir, "SessionInfo.txt"))
message("DONE. Output folder: ", output_dir)
print(input_audit)
print(summary_table, n = Inf)
# This analysis compares nested coverage-filtered construct subsets. It is NOT
# downsampling and does not isolate read depth from construct composition.
# PR-AUC also depends on class prevalence. Positive_prevalence.tsv records this.

# ==============================================================================
# 6) GROUPED BARS AND RANKS -- FROM THE SAME RESULTS, NO RECALCULATION
# ==============================================================================
d <- summary_table
required <- c("Site_type", "Predictor", "Display_name", "Coverage",
              "Mean_PR_AUC_common", "Common_thresholds")
if (length(setdiff(required, names(d)))) stop("Unexpected summary table columns.")
if (anyDuplicated(d[c("Site_type", "Predictor", "Coverage")])) {
    stop("Duplicate site/predictor/coverage combinations in summary.")
}
# Same summary metric as the coverage script: mean over usage thresholds valid
# in all three coverage filters for a given predictor and site.
# Different predictors may have different valid threshold domains or score
# coverage; the ranks are descriptive, as in the original pairwise benchmark.
d <- d %>%
    mutate(Coverage = as.integer(Coverage),
           Site_type = factor(Site_type, levels = c("Donor", "Acceptor"))) %>%
    filter(is.finite(Mean_PR_AUC_common), Coverage %in% c(20, 50, 100)) %>%
    group_by(Site_type, Coverage) %>%
    mutate(Rank = min_rank(desc(Mean_PR_AUC_common))) %>% ungroup()
if (!nrow(d)) stop("No valid mean PR-AUC values available.")
# Record exact values/ranks, including valid-threshold counts.
write_tsv(d, file.path(output_dir, "PR_AUC_bars_values_and_ranks.tsv"))
reference <- d %>% filter(Coverage == 50) %>%
    arrange(Site_type, desc(Mean_PR_AUC_common), Predictor)
if (nrow(anti_join(distinct(d, Site_type, Predictor), reference,
                   by = c("Site_type", "Predictor")))) {
    stop("A displayed predictor has no valid >=50-read reference score.")
}
reference$Key <- paste(reference$Site_type, reference$Predictor, sep = "::")
key_labels <- setNames(reference$Display_name, reference$Key)
d <- d %>% mutate(
    Key = factor(paste(Site_type, Predictor, sep = "::"),
                 levels = rev(reference$Key)),
    Coverage = factor(Coverage, levels = c(20, 50, 100)),
    Bar_label = sprintf("%.3f (R%d)", Mean_PR_AUC_common, Rank))

dodge <- position_dodge(width = 0.82)
p <- ggplot(d, aes(x = Mean_PR_AUC_common, y = Key, fill = Coverage,
                   group = Coverage)) +
    geom_col(position = dodge, width = 0.72, orientation = "y") +
    geom_text(aes(label = Bar_label), position = dodge,
              hjust = -0.12, size = 3.0) +
    facet_wrap(~Site_type, nrow = 1, scales = "free_y") +
    scale_y_discrete(labels = function(x) unname(key_labels[x])) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2),
                        expand = expansion(mult = c(0, .01))) +
    scale_fill_manual(values = coverage_colors,
                       labels = coverage_labels) +
    labs(title = "Predictor performance across read-coverage filters",
         subtitle = "Bars: mean PR-AUC; R: rank within each site type and coverage filter",
         x = "Mean PR-AUC across shared valid usage thresholds (0.00-0.99)",
         y = NULL, fill = "Minimum coverage",
         caption = "Predictors ordered by >=50-read mean PR-AUC. Ranks use unrounded values; missing scores excluded per predictor.") +
    theme_bw(base_size = 12) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "#F1F3F5"),
          strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          axis.title.x = element_text(face = "bold"),
          legend.position = "bottom",
          plot.caption = element_text(hjust = 0))
save_plot(p, "PR_AUC_Coverage_bars_and_ranks", 15, 11)
message("DONE: bars, ranks and source values saved in ", output_dir)
