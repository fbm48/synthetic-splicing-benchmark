#!/usr/bin/env Rscript

################################################################################
# ACCEPTOR PREDICTOR SCORE DISTRIBUTIONS ACROSS NON-CUMULATIVE SITE-USAGE BINS
# Zero usage + ten positive intervals; panels follow fixed Donor Pearson order
# Acceptor-specific blue gradient, consistent with the historical figures
################################################################################

suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
    library(grid)
})

# ==============================================================================
# 1) CONFIGURATION
# ==============================================================================

infile <- "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv"

output_prefix <- "GFP6138_Acceptor_violin_zero_plus_10_positive_usage_bins"

predictor_columns <- c(
    "Acceptor_Splicetransformer",
    "Acceptor_SpliceAI",
    "Acceptor_Alphagenome-RAW",
    "Acceptor_Alphagenome-USAGE",
    "Acceptor_MaxEntScan",
    "Acceptor_NNSplice",
    "Acceptor_PSSM",
    "Acceptor_Spliceator",
    "Acceptor_Splicefinder",
    "Acceptor_OpenspliceAI",
    "Acceptor_GeneSplicer",
    "Acceptor_Pangolin-RAW",
    "Acceptor_Pangolin-USAGE"
)

# Fixed panel order from the donor Pearson results supplied by the user.
# Acceptor Pearson values are still calculated, but never used to reorder panels.
donor_panel_order <- c(
    "Acceptor_Splicetransformer",
    "Acceptor_Alphagenome-RAW",
    "Acceptor_SpliceAI",
    "Acceptor_Pangolin-USAGE",
    "Acceptor_Alphagenome-USAGE",
    "Acceptor_Pangolin-RAW",
    "Acceptor_OpenspliceAI",
    "Acceptor_GeneSplicer",
    "Acceptor_NNSplice",
    "Acceptor_PSSM",
    "Acceptor_Splicefinder",
    "Acceptor_Spliceator",
    "Acceptor_MaxEntScan"
)
stopifnot(setequal(donor_panel_order, predictor_columns))
panel_order_source <- "GFP6138_Donor_violin_zero_plus_10_positive_usage_bins_Pearson_panel_order.tsv supplied by user; ranking embedded in this script"

predictor_labels <- c(
    "Acceptor_Splicetransformer" = "SpliceTransformer",
    "Acceptor_SpliceAI"          = "SpliceAI",
    "Acceptor_Alphagenome-RAW"   = "AlphaGenome (Raw)",
    "Acceptor_Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "Acceptor_MaxEntScan"        = "MaxEntScan",
    "Acceptor_NNSplice"          = "NNSplice",
    "Acceptor_PSSM"              = "PSSM",
    "Acceptor_Spliceator"        = "Spliceator",
    "Acceptor_Splicefinder"      = "SpliceFinder",
    "Acceptor_OpenspliceAI"      = "OpenSpliceAI",
    "Acceptor_GeneSplicer"       = "GeneSplicer",
    "Acceptor_Pangolin-RAW"      = "Pangolin (Raw)",
    "Acceptor_Pangolin-USAGE"    = "Pangolin (Usage)"
)

bin_levels <- c(
    "0",
    "(0–0.1]",
    "(0.1–0.2]",
    "(0.2–0.3]",
    "(0.3–0.4]",
    "(0.4–0.5]",
    "(0.5–0.6]",
    "(0.6–0.7]",
    "(0.7–0.8]",
    "(0.8–0.9]",
    "(0.9–1.0]"
)

bin_colors <- c(
    "0"         = "#e6e6ff",
    "(0–0.1]"   = "#d8d8ff",
    "(0.1–0.2]" = "#c7c7ff",
    "(0.2–0.3]" = "#b3b3ff",
    "(0.3–0.4]" = "#9c9cff",
    "(0.4–0.5]" = "#8585ff",
    "(0.5–0.6]" = "#6f6fff",
    "(0.6–0.7]" = "#5a5aff",
    "(0.7–0.8]" = "#4444f0",
    "(0.8–0.9]" = "#2e2ed6",
    "(0.9–1.0]" = "#1f1fb3"
)

# ==============================================================================
# 2) INPUT VALIDATION AND NUMERIC CONVERSION
# ==============================================================================

# Resolve from the working directory or beside the script when using source().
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

# Read as character first so malformed numeric tokens cannot be silently lost.
df_raw <- read_tsv(
    infile,
    col_types = cols(.default = col_character()),
    na = c("", "NA"),
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "check_unique"
)

if (nrow(problems(df_raw)) > 0L) {
    stop("Malformed TSV rows detected. Inspect readr::problems(df_raw).", call. = FALSE)
}
if (nrow(df_raw) == 0L) stop("Input table is empty", call. = FALSE)

required_columns <- c("Sample", "Position", "Splicing", "Acceptor_AG")
missing_columns <- setdiff(required_columns, names(df_raw))

if (length(missing_columns) > 0L) {
    stop(
        "Missing required columns: ",
        paste(missing_columns, collapse = ", "),
        call. = FALSE
    )
}

missing_predictors <- setdiff(predictor_columns, names(df_raw))
if (length(missing_predictors) > 0L) {
    stop("Missing predictor columns: ", paste(missing_predictors, collapse = ", "),
         call. = FALSE)
}
present_predictors <- predictor_columns

if (any(is.na(df_raw$Acceptor_AG)) || any(df_raw$Acceptor_AG != "YES")) {
    stop("Expected Acceptor_AG = YES for every input row", call. = FALSE)
}

to_numeric_checked <- function(x, column_name) {
    values <- suppressWarnings(as.numeric(x))
    malformed <- !is.na(x) & is.na(values)

    if (any(malformed)) {
        bad_values <- unique(x[malformed])
        examples <- bad_values[seq_len(min(5L, length(bad_values)))]
        stop(
            "Non-numeric values in ", column_name, ": ",
            paste(examples, collapse = ", "),
            call. = FALSE
        )
    }

    if (any(is.infinite(values), na.rm = TRUE)) {
        stop("Infinite values in ", column_name, call. = FALSE)
    }

    values
}

df_clean <- df_raw %>%
    transmute(
        Sample = Sample,
        Position = to_numeric_checked(Position, "Position"),
        Splicing = to_numeric_checked(Splicing, "Splicing"),
        across(
            all_of(present_predictors),
            ~ to_numeric_checked(.x, cur_column())
        )
    )

for (predictor in missing_predictors) {
    df_clean[[predictor]] <- NA_real_
}

if (any(is.na(df_clean$Sample)) || any(df_clean$Sample == "")) {
    stop("Missing Sample identifiers detected", call. = FALSE)
}

if (any(is.na(df_clean$Position)) || any(!is.finite(df_clean$Position)) ||
    any(df_clean$Position %% 1 != 0)) {
    stop("Position must contain non-missing integers", call. = FALSE)
}

if (any(df_clean$Position < 71 | df_clean$Position > 1027)) {
    stop("Expected acceptor positions within 71..1027", call. = FALSE)
}

if (any(is.na(df_clean$Splicing))) {
    stop("Missing observed acceptor-site usage values detected", call. = FALSE)
}

if (any(df_clean$Splicing < 0 | df_clean$Splicing > 1)) {
    stop("Observed acceptor-site usage values must lie in [0,1]", call. = FALSE)
}

duplicate_keys <- sum(duplicated(df_clean[c("Sample", "Position")]))

if (duplicate_keys > 0L) {
    stop("Duplicate Sample/Position keys detected", call. = FALSE)
}

# ==============================================================================
# 3) GLOBAL PEARSON CORRELATIONS AND FIXED DONOR PANEL ORDER
# ==============================================================================

safe_pearson <- function(x, y) {
    keep <- is.finite(x) & is.finite(y)

    if (sum(keep) < 2L || sd(x[keep]) == 0 || sd(y[keep]) == 0) {
        return(NA_real_)
    }

    cor(x[keep], y[keep], method = "pearson")
}

predictor_audit <- tibble(
    Predictor = predictor_columns,
    Display_name = unname(predictor_labels[predictor_columns]),
    Source_column_present = predictor_columns %in% present_predictors,
    Finite_scores = map_int(
        predictor_columns,
        ~ sum(is.finite(df_clean[[.x]]))
    ),
    Distinct_finite_scores = map_int(
        predictor_columns,
        ~ n_distinct(df_clean[[.x]][is.finite(df_clean[[.x]])])
    ),
    Pairwise_n = map_int(
        predictor_columns,
        ~ sum(is.finite(df_clean$Splicing) & is.finite(df_clean[[.x]]))
    ),
    Pearson_r = map_dbl(
        predictor_columns,
        ~ safe_pearson(df_clean$Splicing, df_clean[[.x]])
    )
) %>%
    mutate(
        Status = case_when(
            !Source_column_present | Finite_scores == 0L ~ "EMPTY_PANEL",
            Distinct_finite_scores < 2L ~ "CONSTANT_PANEL",
            TRUE ~ "DISTRIBUTION_PANEL"
        ),
        Reason = case_when(
            !Source_column_present ~ "source column absent",
            Finite_scores == 0L ~ "no finite scores",
            Pairwise_n < 2L ~ "fewer than two complete pairs",
            Distinct_finite_scores < 2L ~ "score has no variation",
            !is.finite(Pearson_r) ~ "Pearson correlation unavailable",
            TRUE ~ ""
        )
    ) %>%
    mutate(Panel_order = match(Predictor, donor_panel_order))

pearson_table <- predictor_audit %>%
    select(Panel_order, Predictor, Display_name, Pearson_r, Pairwise_n) %>%
    arrange(Panel_order)

excluded_predictors <- predictor_audit %>%
    filter(Status == "EMPTY_PANEL") %>%
    select(
        Predictor,
        Display_name,
        Finite_scores,
        Distinct_finite_scores,
        Pairwise_n,
        Reason
    )

ordered_predictors <- donor_panel_order

write_tsv(
    pearson_table,
    paste0(output_prefix, "_Pearson_panel_order.tsv"),
    na = "NA"
)

write_tsv(
    excluded_predictors,
    paste0(output_prefix, "_excluded_predictors.tsv"),
    na = "NA"
)

# ==============================================================================
# 4) ZERO CATEGORY + TEN NON-CUMULATIVE POSITIVE USAGE BINS
# ==============================================================================

df_clean <- df_clean %>%
    mutate(
        Usage_bin = case_when(
            Splicing == 0                         ~ "0",
            Splicing > 0   & Splicing <= 0.1     ~ "(0–0.1]",
            Splicing > 0.1 & Splicing <= 0.2     ~ "(0.1–0.2]",
            Splicing > 0.2 & Splicing <= 0.3     ~ "(0.2–0.3]",
            Splicing > 0.3 & Splicing <= 0.4     ~ "(0.3–0.4]",
            Splicing > 0.4 & Splicing <= 0.5     ~ "(0.4–0.5]",
            Splicing > 0.5 & Splicing <= 0.6     ~ "(0.5–0.6]",
            Splicing > 0.6 & Splicing <= 0.7     ~ "(0.6–0.7]",
            Splicing > 0.7 & Splicing <= 0.8     ~ "(0.7–0.8]",
            Splicing > 0.8 & Splicing <= 0.9     ~ "(0.8–0.9]",
            Splicing > 0.9 & Splicing <= 1.0     ~ "(0.9–1.0]",
            TRUE                                  ~ NA_character_
        ),
        Usage_bin = factor(Usage_bin, levels = bin_levels, ordered = TRUE)
    )

if (any(is.na(df_clean$Usage_bin))) {
    stop("At least one valid usage value was not assigned to a bin", call. = FALSE)
}

# ==============================================================================
# 5) LONG TABLE AND AUDIT SUMMARIES
# ==============================================================================

df_long <- df_clean %>%
    select(Sample, Position, Splicing, Usage_bin, all_of(ordered_predictors)) %>%
    pivot_longer(
        cols = all_of(ordered_predictors),
        names_to = "Predictor",
        values_to = "Score"
    ) %>%
    filter(is.finite(Score)) %>%
    mutate(
        Predictor = factor(
            Predictor,
            levels = ordered_predictors,
            ordered = TRUE
        )
    )

bin_summary <- df_long %>%
    group_by(Predictor, Usage_bin, .drop = FALSE) %>%
    summarise(
        n = n(),
        median = if (n > 0L) median(Score) else NA_real_,
        q1 = if (n > 0L) {
            as.numeric(quantile(Score, 0.25, names = FALSE))
        } else NA_real_,
        q3 = if (n > 0L) {
            as.numeric(quantile(Score, 0.75, names = FALSE))
        } else NA_real_,
        minimum = if (n > 0L) min(Score) else NA_real_,
        maximum = if (n > 0L) max(Score) else NA_real_,
        .groups = "drop"
    ) %>%
    mutate(
        Predictor = as.character(Predictor),
        Display_name = unname(predictor_labels[Predictor]),
        Usage_bin = as.character(Usage_bin)
    ) %>%
    select(Predictor, Display_name, Usage_bin, everything())

write_tsv(
    bin_summary,
    paste0(output_prefix, "_bin_summary.tsv"),
    na = "NA"
)

input_audit <- tibble(
    Input_file = infile,
    Rows = nrow(df_clean),
    Constructs = n_distinct(df_clean$Sample),
    Position_min = min(df_clean$Position),
    Position_max = max(df_clean$Position),
    Duplicate_keys = duplicate_keys,
    Usage_min = min(df_clean$Splicing),
    Usage_max = max(df_clean$Splicing),
    Predictors_requested = length(predictor_columns),
    Predictors_plotted = length(ordered_predictors),
    Empty_panels = nrow(excluded_predictors),
    Usage_categories = length(bin_levels)
)

write_tsv(
    input_audit,
    paste0(output_prefix, "_input_audit.tsv")
)

# ==============================================================================
# 6) PLOT
# ==============================================================================

violin_data <- df_long %>%
    group_by(Predictor, Usage_bin) %>%
    filter(n() >= 2L, n_distinct(Score) >= 2L) %>%
    ungroup()

empty_panel_labels <- predictor_audit %>%
    filter(Status == "EMPTY_PANEL") %>%
    transmute(
        Predictor = factor(Predictor, levels = ordered_predictors, ordered = TRUE),
        Usage_bin = factor("(0.4–0.5]", levels = bin_levels, ordered = TRUE),
        Score = 0.5,
        Label = "No prediction data\navailable"
    )

base_theme <- theme_minimal(base_size = 13) +
    theme(
        strip.text = element_text(face = "bold", size = 18),
        strip.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        plot.caption = element_text(hjust = 0, size = 10, color = "grey30"),
        axis.title.x = element_text(
            size = 18,
            face = "bold",
            margin = margin(t = 8)
        ),
        axis.title.y = element_text(
            size = 18,
            face = "bold",
            margin = margin(r = 8)
        ),
        axis.text.x = element_text(
            angle = 45,
            hjust = 1,
            size = 13,
            face = "bold"
        ),
        axis.text.y = element_text(size = 13, face = "bold"),
        panel.grid.major.x = element_line(color = "grey85", linewidth = 0.4),
        panel.grid.major.y = element_line(color = "grey85", linewidth = 0.4),
        panel.grid.minor = element_blank(),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        legend.position = "none"
    )

p <- ggplot(
    df_long,
    aes(x = Usage_bin, y = Score, fill = Usage_bin)
) +
    geom_violin(
        data = violin_data,
        trim = TRUE,
        scale = "width",
        color = "black",
        linewidth = 0.35,
        na.rm = TRUE
    ) +
    geom_boxplot(
        width = 0.12,
        outlier.shape = NA,
        fill = "white",
        color = "black",
        linewidth = 0.35,
        na.rm = TRUE
    ) +
    geom_text(
        data = empty_panel_labels,
        aes(x = Usage_bin, y = Score, label = Label),
        inherit.aes = FALSE,
        color = "grey35",
        size = 4,
        fontface = "italic"
    ) +
    scale_fill_manual(values = bin_colors, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    facet_wrap(
        ~ Predictor,
        ncol = 3,
        scales = "free_y",
        drop = FALSE,
        labeller = labeller(Predictor = as_labeller(predictor_labels))
    ) +
    labs(
        x = "Observed acceptor-site usage bin",
        y = "Predictor score (acceptor)",
        title = "Acceptor Predictor Scores Across Non-Cumulative Site-Usage Bins",
        caption = paste0(
            "Zero usage is shown separately from ten positive intervals. ",
            "Violin widths are normalized within each group; sample sizes and ",
            "summary statistics are provided in the accompanying TSV.\n",
            "Pangolin roles: GT/AG candidates; shared coordinates assigned by higher original mean PSSM. ",
            "Scores assigned to the other role are retained as zero."
        )
    ) +
    base_theme

print(p)

# ==============================================================================
# 7) EXPORT
# ==============================================================================

ggsave(
    filename = paste0(output_prefix, ".tiff"),
    plot = p,
    device = "tiff",
    width = 12,
    height = 17.5,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
)

ggsave(
    filename = paste0(output_prefix, ".png"),
    plot = p,
    width = 12,
    height = 17.5,
    units = "in",
    dpi = 300,
    bg = "white"
)

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggsave(
    filename = paste0(output_prefix, ".pdf"),
    plot = p,
    device = pdf_device,
    width = 12,
    height = 17.5,
    units = "in",
    bg = "white"
)

cat("\nPASS: acceptor violin analysis complete\n")
cat("Rows:", nrow(df_clean), "\n")
cat("Constructs:", n_distinct(df_clean$Sample), "\n")
cat("Predictors plotted:", length(ordered_predictors), "\n")
cat("Panel order (fixed from Donor; Pearson_r is Acceptor-specific):\n")
print(pearson_table)

if (nrow(excluded_predictors) > 0L) {
    cat("\nPredictors with empty panels:\n")
    print(excluded_predictors)
}

cat("\nWrote prefix:", output_prefix, "\n")
write_tsv(predictor_audit %>% arrange(Panel_order),
          paste0(output_prefix, "_predictor_audit.tsv"), na = "NA")
writeLines(c(
    paste0("Input: ", normalizePath(infile)),
    paste0("Panel order source: ", panel_order_source),
    "Pangolin Raw and Usage are separate panels; all assigned-out zeros remain in Pearson and distributions.",
    "No role assignment, score transformations or construct-level aggregation are performed here.",
    "Experimental acceptor usage, non-cumulative bins, blue palette, violin and boxplot calculations are unchanged.",
    "Acceptor Pearson r is reported per panel; panels follow donor order, not acceptor correlation rank.",
    "Panel order is fixed in the script using the supplied donor Pearson ranking; no external order TSV is read.",
    "Export width 12 inches; height 17.5 inches accommodates five rows of panels.",
    "Outputs are saved in the current R working directory using the GFP6138_Acceptor_violin_zero_plus_10_positive_usage_bins prefix."
), paste0(output_prefix, "_Analysis_notes.txt"))
