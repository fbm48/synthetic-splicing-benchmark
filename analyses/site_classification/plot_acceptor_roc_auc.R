# Standalone script: ready to run directly from R-GUI.

# Shared ROC-AUC implementation for the main GFP and MOH validation libraries.
# Mathematical rules:
#   - positive class: Splicing > threshold
#   - higher predictor score means stronger positive prediction
#   - ROC direction is fixed (pROC direction = "<"); scores are never inverted
#   - predictor NA/Inf values are excluded pairwise; genuine zero scores are retained

suppressPackageStartupMessages({
    library(dplyr)
    library(purrr)
    library(tibble)
    library(readr)
    library(ggplot2)
    library(pROC)
    library(patchwork)
})

roc_thresholds <- c(0.02, 0.05, 0.10, 0.50)

numeric_checked <- function(x, column_name) {
    y <- suppressWarnings(as.numeric(x))
    malformed <- !is.na(x) & is.na(y)
    if (any(malformed)) {
        examples <- unique(x[malformed])
        examples <- paste(head(examples, 5), collapse = ", ")
        stop(sprintf(
            "Column '%s' contains non-numeric values (examples: %s)",
            column_name,
            examples
        ))
    }
    y
}

analyse_predictor <- function(splicing, scores, predictor, threshold) {
    valid_splicing <- is.finite(splicing)
    valid_score <- is.finite(scores)
    ok <- valid_splicing & valid_score

    labels <- splicing[ok] > threshold
    scores_ok <- scores[ok]

    n_evaluated <- length(scores_ok)
    n_positive <- sum(labels)
    n_negative <- n_evaluated - n_positive
    n_distinct_scores <- n_distinct(scores_ok)

    status <- case_when(
        n_evaluated == 0L ~ "no_valid_scores",
        n_positive == 0L ~ "no_positive_class",
        n_negative == 0L ~ "no_negative_class",
        n_distinct_scores < 2L ~ "constant_scores",
        TRUE ~ "ok"
    )

    stats <- tibble(
        Threshold = threshold,
        Predictor_raw = predictor,
        N_total_rows = length(splicing),
        N_evaluated = n_evaluated,
        N_positive = n_positive,
        N_negative = n_negative,
        N_splicing_excluded = sum(!valid_splicing),
        N_score_excluded = sum(valid_splicing & !valid_score),
        N_distinct_scores = n_distinct_scores,
        ROC_AUC = NA_real_,
        Direction = "higher_score_is_positive",
        Status = status
    )

    if (status != "ok") {
        return(list(stats = stats, curve = tibble(
            Threshold = double(), Predictor_raw = character(),
            FPR = double(), TPR = double(), ROC_AUC = double()
        )))
    }

    roc_object <- pROC::roc(
        response = labels,
        predictor = scores_ok,
        levels = c(FALSE, TRUE),
        direction = "<",
        quiet = TRUE
    )

    auc_value <- as.numeric(pROC::auc(roc_object))
    stats$ROC_AUC <- auc_value

    curve <- tibble(
        Threshold = threshold,
        Predictor_raw = predictor,
        FPR = 1 - roc_object$specificities,
        TPR = roc_object$sensitivities,
        ROC_AUC = auc_value
    )

    list(stats = stats, curve = curve)
}

print_roc_statistics <- function(stats, threshold, site_label) {
    tab <- stats %>%
        filter(Threshold == threshold) %>%
        arrange(is.na(ROC_AUC), desc(ROC_AUC), Predictor)

    cat("\n===============================================================\n")
    cat(sprintf("ROC-AUC — %s — Splicing > %.2f\n", site_label, threshold))
    cat("Direction: higher predictor score = positive class\n")
    cat("===============================================================\n\n")
    cat(sprintf(
        "%-4s %-24s %10s %10s %10s %10s  %s\n",
        "Rank", "Predictor", "ROC-AUC", "N", "Positive", "Negative", "Status"
    ))

    rank_counter <- 0L
    for (i in seq_len(nrow(tab))) {
        if (is.finite(tab$ROC_AUC[i])) {
            rank_counter <- rank_counter + 1L
            rank_text <- as.character(rank_counter)
            auc_text <- sprintf("%.4f", tab$ROC_AUC[i])
        } else {
            rank_text <- "-"
            auc_text <- "NA"
        }

        cat(sprintf(
            "%-4s %-24s %10s %10d %10d %10d  %s\n",
            rank_text,
            tab$Predictor[i],
            auc_text,
            tab$N_evaluated[i],
            tab$N_positive[i],
            tab$N_negative[i],
            tab$Status[i]
        ))
    }
    cat("\n")
}

plot_roc_panel <- function(curves, threshold, predictors, fixed_colors,
                           pretty_names, site_label) {
    panel_data <- curves %>% filter(Threshold == threshold)

    base_plot <- ggplot() +
        geom_abline(linetype = 2, linewidth = 0.4, colour = "grey45") +
        coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
        labs(
            title = sprintf("ROC: Splicing > %.2f", threshold),
            x = "False Positive Rate",
            y = "True Positive Rate",
            colour = "Predictor"
        ) +
        theme_bw(base_size = 11) +
        theme(
            plot.title = element_text(face = "bold", hjust = 0.5),
            axis.title = element_text(face = "bold", size = 14),
            axis.text = element_text(face = "bold"),
            legend.position = "right",
            legend.title = element_text(face = "bold"),
            panel.grid.minor = element_blank()
        )

    if (nrow(panel_data) == 0L) return(base_plot)

    panel_data <- panel_data %>%
        mutate(Predictor_raw = factor(Predictor_raw, levels = predictors))

    base_plot +
        geom_path(
            data = panel_data,
            aes(FPR, TPR, colour = Predictor_raw, group = Predictor_raw),
            linewidth = 0.9,
            alpha = 0.95
        ) +
        scale_colour_manual(
            values = fixed_colors,
            limits = predictors,
            breaks = predictors,
            labels = unname(pretty_names[predictors]),
            drop = FALSE,
            name = "Predictor"
        )
}

run_roc_analysis <- function(
        infile,
        site = c("Donor", "Acceptor"),
        predictors,
        fixed_colors,
        pretty_names,
        output_tsv,
        output_tiff,
        allow_missing_predictors = character(),
        doe = FALSE
) {
    site <- match.arg(site)

    script_dirs <- unique(unlist(lapply(sys.frames(), function(f) {
        if (is.null(f$ofile) || !file.exists(f$ofile[1])) return(character())
        dirname(normalizePath(f$ofile[1], mustWork = TRUE))
    })))
    paths <- unique(c(infile, file.path(script_dirs, infile)))
    found <- paths[file.exists(paths) & !dir.exists(paths)]
    if (!length(found)) stop("Input file not found: ", infile)
    infile <- found[1]
    message("Reading: ", infile)
    if (anyDuplicated(predictors)) stop("Duplicated names in predictors")
    if (!all(predictors %in% names(fixed_colors))) {
        stop("Missing fixed colours for: ", paste(setdiff(predictors, names(fixed_colors)), collapse = ", "))
    }
    if (!all(predictors %in% names(pretty_names))) {
        stop("Missing pretty names for: ", paste(setdiff(predictors, names(pretty_names)), collapse = ", "))
    }

    df <- readr::read_tsv(
        infile,
        col_types = cols(.default = col_character()),
        na = c("", "NA", "NaN"),
        show_col_types = FALSE,
        progress = FALSE,
        name_repair = "check_unique"
    )

    if (!all(c("Sample", "Position", "Splicing") %in% names(df)))
        stop("Missing required Sample, Position or Splicing columns")
    if (anyNA(df$Sample) || any(trimws(df$Sample) == "") || anyNA(df$Position) ||
        anyDuplicated(df[c("Sample", "Position")]))
        stop("Missing or duplicate Sample/Position identifiers")

    if (doe) {
        if (nrow(readr::problems(df)) || !nrow(df))
            stop("Expected a nonempty, well-formed GFP DoE input")
        positions <- numeric_checked(df$Position, "Position")
        if (any(!is.finite(positions) | positions != trunc(positions) |
                positions < 71 | positions > 1027))
            stop("Expected integer positions in 71..1027")
        if (!"Acceptor_AG" %in% names(df) || anyNA(df$Acceptor_AG) || any(df$Acceptor_AG != "YES"))
            stop("Expected Acceptor_AG = YES for all rows")
    }

    missing_predictors <- setdiff(predictors, names(df))
    unexpected_missing <- setdiff(missing_predictors, allow_missing_predictors)
    if (length(unexpected_missing) > 0L) {
        stop("Missing required predictor columns: ", paste(unexpected_missing, collapse = ", "))
    }
    for (p in intersect(missing_predictors, allow_missing_predictors)) {
        warning(sprintf("Predictor '%s' is absent; it will be reported as no_valid_scores", p))
        df[[p]] <- NA_character_
    }

    df$Splicing <- numeric_checked(df$Splicing, "Splicing")
    for (p in predictors) df[[p]] <- numeric_checked(df[[p]], p)
    if (any(is.finite(df$Splicing) & (df$Splicing < 0 | df$Splicing > 1)))
        stop("Finite Splicing values must be usage fractions in [0,1]")
    # Zero scores assigned to the other role are genuine inputs to this procedure.
    # They are retained in every ROC analysis, never converted to NA.
    for (p in c("Acceptor_Pangolin-RAW", "Acceptor_Pangolin-USAGE")) {
        if (any(!is.finite(df[[p]])) || any(df[[p]] < 0 | df[[p]] > 1))
            stop("Expected complete Pangolin scores in [0,1] in ", p)
    }

    analysed <- map(
        roc_thresholds,
        function(threshold) {
            map(
                predictors,
                ~ analyse_predictor(df$Splicing, df[[.x]], .x, threshold)
            )
        }
    ) %>% flatten()

    stats <- map_dfr(analysed, "stats") %>%
        mutate(Predictor = unname(pretty_names[Predictor_raw])) %>%
        select(
            Threshold, Predictor_raw, Predictor,
            N_total_rows, N_evaluated, N_positive, N_negative,
            N_splicing_excluded, N_score_excluded, N_distinct_scores,
            ROC_AUC, Direction, Status
        ) %>%
        group_by(Threshold) %>%
        arrange(is.na(ROC_AUC), desc(ROC_AUC), Predictor, .by_group = TRUE) %>%
        ungroup()

    curves <- map_dfr(analysed, "curve")

    walk(roc_thresholds, ~ print_roc_statistics(stats, .x, toupper(site)))
    readr::write_tsv(stats, output_tsv, na = "NA")

    panels <- map(
        roc_thresholds,
        ~ plot_roc_panel(
            curves, .x, predictors, fixed_colors, pretty_names, toupper(site)
        )
    )

    final_plot <- (panels[[1]] | panels[[2]]) / (panels[[3]] | panels[[4]]) +
        patchwork::plot_layout(guides = "collect")
    final_plot <- final_plot & theme(
        plot.background = element_rect(fill = "white", colour = NA),
        legend.position = "right"
    )

    if (interactive()) print(final_plot)
    ggsave(
        output_tiff,
        final_plot,
        device = "tiff",
        width = 10,
        height = 7,
        dpi = 600,
        compression = "lzw",
        bg = "white"
    )

    output_stem <- tools::file_path_sans_ext(output_tiff)
    ggsave(paste0(output_stem, ".png"), final_plot, width = 10, height = 7,
           units = "in", dpi = 300, bg = "white")
    ggsave(paste0(output_stem, ".pdf"), final_plot, device = grDevices::pdf,
           useDingbats = FALSE, width = 10, height = 7, units = "in", bg = "white")
    writeLines(c(
        paste0("Input: ", normalizePath(infile)),
        "Outcome: position-level observed acceptor splice-site usage (Splicing).",
        "Positive class: Splicing > threshold; thresholds 0.02, 0.05, 0.10, 0.50.",
        "ROC direction fixed to <; higher scores indicate positives; no automatic sign reversal.",
        if (doe) "Dataset: GFP DoE (MOH194), AG candidates at positions 71..1027, 50-read cutoff, GFP02.47 excluded.",
        "Original predictors, colours, ROC calculations and 2x2 layout retained.",
        "Added Pangolin Raw (near-black) and Usage (dark green).",
        "Pangolin roles were assigned upstream using GT/AG motifs and higher original mean PSSM at shared coordinates.",
        "Scores in the non-selected role remain zero and are included in ROC calculations.",
        "Other missing/non-finite scores and outcomes are excluded pairwise as in the original script.",
        "Exact AUCs and evaluated positive/negative counts are exported per predictor and threshold.",
        "No aggregation or role reassignment is performed."
    ), paste0(output_stem, "_Analysis_notes.txt"))
    cat(sprintf("Saved: %s\n", output_tsv))
    cat(sprintf("Saved: %s\n", output_tiff))
    invisible(list(statistics = stats, curves = curves, plot = final_plot))
}
predictors <- c(
    "Acceptor_Splicetransformer", "Acceptor_Alphagenome-RAW",
    "Acceptor_SpliceAI", "Acceptor_Alphagenome-USAGE",
    "Acceptor_NNSplice", "Acceptor_Splicefinder", "Acceptor_PSSM",
    "Acceptor_Spliceator", "Acceptor_MaxEntScan", "Acceptor_GeneSplicer",
    "Acceptor_OpenspliceAI",
    "Acceptor_Pangolin-RAW", "Acceptor_Pangolin-USAGE"
)

fixed_colors <- c(
    "Acceptor_Splicetransformer" = "red",
    "Acceptor_Alphagenome-RAW" = "#0072B2",
    "Acceptor_SpliceAI" = "#56B4E9",
    "Acceptor_Alphagenome-USAGE" = "#009E73",
    "Acceptor_NNSplice" = "#F0E442",
    "Acceptor_Splicefinder" = "#D55E00",
    "Acceptor_PSSM" = "#CC79A7",
    "Acceptor_Spliceator" = "#999999",
    "Acceptor_MaxEntScan" = "#bc8a5f",
    "Acceptor_GeneSplicer" = "#AA4499",
    "Acceptor_OpenspliceAI" = "purple2",
    "Acceptor_Pangolin-RAW" = "#222222",
    "Acceptor_Pangolin-USAGE" = "#117733"
)

pretty_names <- c(
    "Acceptor_Splicetransformer" = "Splicetransformer",
    "Acceptor_Alphagenome-RAW" = "Alphagenome (Raw)",
    "Acceptor_SpliceAI" = "SpliceAI",
    "Acceptor_Alphagenome-USAGE" = "Alphagenome (Usage)",
    "Acceptor_NNSplice" = "NNSplice",
    "Acceptor_Splicefinder" = "Splicefinder",
    "Acceptor_PSSM" = "PSSM",
    "Acceptor_Spliceator" = "Spliceator",
    "Acceptor_MaxEntScan" = "MaxEntScan",
    "Acceptor_GeneSplicer" = "GeneSplicer",
    "Acceptor_OpenspliceAI" = "OpenspliceAI",
    "Acceptor_Pangolin-RAW" = "Pangolin (Raw)",
    "Acceptor_Pangolin-USAGE" = "Pangolin (Usage)"
)

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
doe <- identical(args, "--doe")
if (length(args) && !doe)
    stop("Usage: Rscript plot_acceptor_roc_auc.R [--doe]", call. = FALSE)

input_file <- if (doe) {
    "Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.no_GFP02.47.tsv"
} else {
    "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv"
}
output_site <- if (doe) "MOH194_ACCEPTOR" else "ACCEPTOR"

run_roc_analysis(
    infile = input_file,
    site = "Acceptor",
    predictors = predictors,
    fixed_colors = fixed_colors,
    pretty_names = pretty_names,
    output_tsv = paste0("ROC_AUC_values_", output_site, "_WITH_PANGOLIN.tsv"),
    output_tiff = paste0("ROC_curves_2x2_fixed_colors_", output_site, "_WITH_PANGOLIN.tiff"),
    doe = doe
)
