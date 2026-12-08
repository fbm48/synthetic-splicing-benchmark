################################################################################
# CAPTURE MATRICES — DONOR OR ACCEPTOR PREDICTORS
# INCLUDE ALL SCORE TIES + SATURATED COLOR SCALE AT 25%
# DISPLAY NAMES + COMMON AXIS LABELS
# PANELS ORDERED BY MEAN FRACTION OF POSITIONS REQUIRED
################################################################################

suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
    library(patchwork)
    library(cowplot)
})

# ---------------------------------------------------------
# LOAD DATA
# ---------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[[1L]] %in% c("Donor", "Acceptor"))
    stop("Usage: Rscript plot_capture_matrices.R Donor|Acceptor INPUT_TSV")
site <- args[[1L]]
infile <- args[[2L]]
df <- read_tsv(infile, col_types = cols(.default = col_character()),
    na = c("", "NA"), name_repair = "check_unique", progress = FALSE)
output_prefix <- paste0("Matrix_ALL_", toupper(site),
                        "_predictors_WITH_PANGOLIN_includeTies_saturated25percent")

# ---------------------------------------------------------
# DISPLAY NAMES (ALSO USED TO BREAK EXACT RANKING TIES)
# ---------------------------------------------------------

name_map <- c(
    "Splicetransformer" = "SpliceTransformer",
    "SpliceAI"          = "SpliceAI",
    "Alphagenome-RAW"   = "AlphaGenome (Raw)",
    "Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "OpenspliceAI"      = "OpenSpliceAI",
    "MaxEntScan"        = "MaxEntScan",
    "NNSplice"          = "NNSplice",
    "PSSM"              = "PSSM",
    "Spliceator"        = "Spliceator",
    "Splicefinder"      = "SpliceFinder",
    "GeneSplicer"       = "GeneSplicer",
    "Pangolin-RAW"      = "Pangolin (Raw)",
    "Pangolin-USAGE"    = "Pangolin (Usage)"
)

names(name_map) <- paste0(site, "_", names(name_map))
predictors <- names(name_map)

# ---------------------------------------------------------
# TYPE CONVERSION
# ---------------------------------------------------------

required <- c("Sample", "Position", "Splicing", predictors)
if (!all(required %in% names(df)))
    stop("Missing columns: ", paste(setdiff(required, names(df)), collapse = ", "))
numeric_checked <- function(x, column) {
    y <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & is.na(y))) stop("Non-numeric values in ", column)
    y
}
for (column in c("Position", "Splicing", predictors))
    df[[column]] <- numeric_checked(df[[column]], column)
if (anyNA(df$Sample) || any(trimws(df$Sample) == "") ||
    any(!is.finite(df$Position)) || any(df$Position %% 1 != 0) ||
    anyDuplicated(df[c("Sample", "Position")]))
    stop("Missing, malformed or duplicated Sample/Position identifiers")
if (any(!is.finite(df$Splicing)) || any(df$Splicing < 0 | df$Splicing > 1))
    stop("Splicing must contain complete site-usage fractions in [0,1]")
for (column in paste0(site, "_", c("Pangolin-RAW", "Pangolin-USAGE"))) {
    if (any(!is.finite(df[[column]])) || any(df[[column]] < 0 | df[[column]] > 1))
        stop("Expected complete Pangolin scores in [0,1] in ", column)
}
# All finite zeros, including assigned-out Pangolin zeros, are retained.

# ---------------------------------------------------------
# PARAMETERS
# ---------------------------------------------------------

capture_targets <- c(0.75, 0.80, 0.85, 0.90, 0.95, 0.975)

splice_thresholds <- c(
    0.02, 0.05, 0.10, 0.20, 0.30, 0.50, 0.75
)

# ---------------------------------------------------------
# FUNCTION — INCLUDE ALL TIES AT THRESHOLD SCORE
# ---------------------------------------------------------

build_matrix <- function(tmp_df) {

    TOTAL_POS <- nrow(tmp_df)

    analyze_cell <- function(splice_cut, capture_target) {

        true_sites <- tmp_df %>% filter(Splicing > splice_cut)
        if (nrow(true_sites) == 0) return(NULL)

        TOTAL_TRUE <- nrow(true_sites)

        tmp <- tmp_df %>%
            arrange(desc(score)) %>%
            mutate(
                rank = row_number(),
                is_true = Splicing > splice_cut,
                cum_true = cumsum(is_true),
                frac_true = cum_true / TOTAL_TRUE
            )

        row <- tmp %>%
            filter(frac_true >= capture_target) %>%
            slice(1)

        threshold_score <- row$score

        tmp_tie_included <- tmp %>%
            filter(score >= threshold_score)

        tibble(
            splice_cut = splice_cut,
            capture_target = capture_target,
            score_threshold = threshold_score,
            positions_required = nrow(tmp_tie_included) / TOTAL_POS
        )
    }

    expand_grid(
        splice_cut = splice_thresholds,
        capture_target = capture_targets
    ) %>%
        pmap_dfr(~ analyze_cell(..1, ..2)) %>%
        bind_rows(tibble(splice_cut = numeric(), capture_target = numeric(),
                         score_threshold = numeric(), positions_required = numeric()), .)
}

# ---------------------------------------------------------
# BUILD ALL MATRICES
# ---------------------------------------------------------

all_results <- map_dfr(predictors, function(pred) {

    message("Processing: ", pred)

    tmp_df <- df %>%
        select(Splicing, score = all_of(pred)) %>%
        filter(!is.na(score), is.finite(score))

    mat <- build_matrix(tmp_df)

    mat$Predictor <- name_map[[pred]]

    mat
})

# ---------------------------------------------------------
# PANEL ORDER: LOWER MEAN POSITIONS REQUIRED FIRST
# Equal weight per valid cell, using uncapped, unrounded fractions.
# Predictors with no valid cells are placed last.
# ---------------------------------------------------------

panel_ranking <- tibble(Predictor = unname(name_map)) %>%
    left_join(
        all_results %>%
            group_by(Predictor) %>%
            summarise(
                N_valid_cells = sum(is.finite(positions_required)),
                Mean_positions_required = if (any(is.finite(positions_required)))
                    mean(positions_required[is.finite(positions_required)]) else NA_real_,
                .groups = "drop"
            ),
        by = "Predictor"
    ) %>%
    mutate(
        N_valid_cells = replace_na(N_valid_cells, 0L),
        N_expected_cells = length(splice_thresholds) * length(capture_targets),
        Original_order = match(Predictor, unname(name_map))
    ) %>%
    arrange(is.na(Mean_positions_required), Mean_positions_required, Original_order) %>%
    mutate(
        Rank = min_rank(Mean_positions_required),
        Panel_order = row_number(),
        Mean_percent_positions_required = 100 * Mean_positions_required
    ) %>%
    select(Panel_order, Rank, Predictor, Mean_positions_required,
           Mean_percent_positions_required, N_valid_cells, N_expected_cells)

if (any(panel_ranking$N_valid_cells < panel_ranking$N_expected_cells))
    warning("Some predictors have missing cells; panel means use valid cells only. See panel_ranking.tsv.")
print(panel_ranking, n = nrow(panel_ranking))

# ---------------------------------------------------------
# FORMAT LABELS
# ---------------------------------------------------------

all_results <- all_results %>%
    mutate(
        splice_label = paste0(">", splice_cut * 100, "%"),
        capture_label = paste0(capture_target * 100, "%"),
        score_label = sapply(score_threshold, function(x) {
            if (is.na(x)) return("")
            format(round(x, 6), nsmall = 0, scientific = FALSE, trim = TRUE)
        })
    )

all_results$splice_label <- factor(
    all_results$splice_label,
    levels = paste0(">", splice_thresholds * 100, "%")
)

all_results$capture_label <- factor(
    all_results$capture_label,
    levels = paste0(capture_targets * 100, "%")
)

all_results$Predictor <- factor(
    all_results$Predictor,
    levels = panel_ranking$Predictor
)

# ---------------------------------------------------------
# PLOT FUNCTION
# ---------------------------------------------------------

plot_list <- lapply(levels(all_results$Predictor), function(pred_name) {

    mat <- all_results %>% filter(Predictor == pred_name)

    ggplot(
        mat,
        aes(
            x = capture_label,
            y = splice_label,
            fill = positions_required
        )
    ) +
        geom_tile(color = "white") +
        geom_text(
            aes(label = score_label),
            size = 3,
            fontface = "bold"
        ) +
        scale_fill_gradientn(
            colours = c(
                "lightblue2",
                "gold",
                "#FF8A70",
                "#d987ff"
            ),
            values = scales::rescale(c(
                0.00,
                0.05,
                0.10,
                0.25
            )),
            limits = c(0, 0.25),
            oob = scales::squish,
            breaks = c(0, 0.05, 0.10, 0.25),
            labels = c("0%", "5%", "10%", "25%+"),
            name = "% positions required"
        ) +
        labs(
            title = pred_name,
            x = NULL,
            y = NULL
        ) +
        theme_classic(base_size = 11) +
        theme(
            legend.position = "bottom",
            legend.title = element_text(face = "bold"),
            legend.key.width = grid::unit(2, "cm"),
            plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
            axis.text.x = element_text(face = "bold", size = 9),
            axis.text.y = element_text(face = "bold", size = 9)
        )
})

# ---------------------------------------------------------
# PATCHWORK WITH LEGEND
# ---------------------------------------------------------

panel_plot <- wrap_plots(plot_list, ncol = 3) +
    plot_layout(guides = "collect")

panel_plot <- panel_plot &
    theme(
        legend.position = "bottom"
    )

# ---------------------------------------------------------
# ADD COMMON AXIS LABELS
# ---------------------------------------------------------

combined_plot <- ggdraw() +
    draw_plot(
        panel_plot,
        x = 0.07,
        y = 0.08,
        width = 0.91,
        height = 0.89
    ) +
    draw_label(
        "% of splicing sites captured",
        x = 0.535,
        y = 0.025,
        size = 16,
        fontface = "bold"
    ) +
    draw_label(
        "Splicing threshold",
        x = 0.018,
        y = 0.53,
        angle = 90,
        size = 16,
        fontface = "bold"
    )

print(combined_plot)

# ---------------------------------------------------------
# SAVE
# ---------------------------------------------------------

ggsave(
    paste0(output_prefix, ".png"),
    combined_plot,
    width = 15,
    height = 16.25,
    dpi = 300,
    bg = "white"
)

ggsave(
    paste0(output_prefix, ".tiff"),
    combined_plot,
    width = 15,
    height = 16.25,
    dpi = 300,
    compression = "lzw",
    bg = "white"
)
write_tsv(all_results, paste0(output_prefix, "_capture_matrices.tsv"), na = "NA")
write_tsv(panel_ranking, paste0(output_prefix, "_panel_ranking.tsv"), na = "NA")
predictor_audit <- map_dfr(predictors, function(pred) {
    valid <- is.finite(df[[pred]])
    tibble(Predictor = pred, Display_name = name_map[[pred]],
           N_total = nrow(df), N_evaluated = sum(valid), N_excluded = sum(!valid),
           N_zero_scores = sum(df[[pred]][valid] == 0),
           N_distinct_scores = n_distinct(df[[pred]][valid]))
})
write_tsv(predictor_audit, paste0(output_prefix, "_predictor_audit.tsv"))
ggsave(paste0(output_prefix, ".pdf"), combined_plot, device = grDevices::pdf,
       useDingbats = FALSE, width = 15, height = 16.25, bg = "white")
writeLines(c(
    paste0("Input: ", normalizePath(infile)),
    paste0("Outcome: position-level experimentally observed ", tolower(site),
           "-site usage (Splicing)."),
    "Positive sites: Splicing strictly greater than 0.02, 0.05, 0.10, 0.20, 0.30, 0.50 or 0.75.",
    "Targets: 75%, 80%, 85%, 90%, 95% and 97.5% of positive sites.",
    "Scores ranked descending; every position tied at the selected cutoff is retained (score >= cutoff).",
    "Cell labels are score cutoffs, displayed rounded to six decimal places; exact values are exported in TSV.",
    "Cell colours show the fraction of all finite-score candidates retained, saturated at 25%; exported fractions are not capped.",
    "Denominators and positive-site totals use each predictor's finite-score subset, as in the original code.",
    "Panels are ordered independently for this site type by increasing mean positions_required across valid cells.",
    "Panel-order means use equal cell weights and uncapped, unrounded fractions, including values above 25%.",
    "Exact mean ties keep the original name-map order and share a rank; predictors with no valid cells are last.",
    "The panel_ranking TSV reports means as fractions and percentages and valid-cell counts.",
    "Pangolin assigned-out zeros remain in the data and in all cutoff ties; if cutoff=0, all nonnegative scores are retained.",
    "Role assignment was performed upstream by GT/AG and higher original mean PSSM at shared coordinates.",
    "No scores are transformed and no roles or construct aggregates are recalculated.",
    "Cells with no positive sites in the evaluated subset are omitted; empty predictors retain an empty panel.",
    "Original palette, targets and tie-inclusion algorithm are unchanged. Height increases for thirteen panels in five rows."
), paste0(output_prefix, "_Analysis_notes.txt"))
message("Done. Outputs saved in: ", getwd(), "; prefix: ", output_prefix)
