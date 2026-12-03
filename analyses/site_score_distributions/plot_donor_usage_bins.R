#!/usr/bin/env Rscript

################################################################################
# DONOR PREDICTOR SCORE DISTRIBUTIONS ACROSS NON-CUMULATIVE SITE-USAGE BINS
# Zero usage + ten positive intervals; panels ordered by global Pearson r
################################################################################

suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
    library(grid)
})

# ==============================================================================
# 1) CONFIGURATION
# ==============================================================================

infile <- "Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv"

output_prefix <- "GFP6138_Donor_violin_zero_plus_10_positive_usage_bins"

predictor_columns <- c(
    "Donor_Splicetransformer",
    "Donor_SpliceAI",
    "Donor_Alphagenome-RAW",
    "Donor_Alphagenome-USAGE",
    "Donor_MaxEntScan",
    "Donor_NNSplice",
    "Donor_PSSM",
    "Donor_Spliceator",
    "Donor_Splicefinder",
    "Donor_OpenspliceAI",
    "Donor_GeneSplicer",
    "Donor_Pangolin-RAW",
    "Donor_Pangolin-USAGE"
)

predictor_labels <- c(
    "Donor_Splicetransformer" = "SpliceTransformer",
    "Donor_SpliceAI"          = "SpliceAI",
    "Donor_Alphagenome-RAW"   = "AlphaGenome (Raw)",
    "Donor_Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "Donor_MaxEntScan"        = "MaxEntScan",
    "Donor_NNSplice"          = "NNSplice",
    "Donor_PSSM"              = "PSSM",
    "Donor_Spliceator"        = "Spliceator",
    "Donor_Splicefinder"      = "SpliceFinder",
    "Donor_OpenspliceAI"      = "OpenSpliceAI",
    "Donor_GeneSplicer"       = "GeneSplicer",
    "Donor_Pangolin-RAW"      = "Pangolin (Raw)",
    "Donor_Pangolin-USAGE"    = "Pangolin (Usage)"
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
    "0"         = "grey80",
    "(0–0.1]"   = "#fee5d9",
    "(0.1–0.2]" = "#fcbba1",
    "(0.2–0.3]" = "#fc9272",
    "(0.3–0.4]" = "#fb6a4a",
    "(0.4–0.5]" = "#ef3b2c",
    "(0.5–0.6]" = "#cb181d",
    "(0.6–0.7]" = "#a50f15",
    "(0.7–0.8]" = "#800026",
    "(0.8–0.9]" = "#67000d",
    "(0.9–1.0]" = "#49000a"
)

# ==============================================================================
# 2) INPUT VALIDATION AND NUMERIC CONVERSION
# ==============================================================================

# Resolve the input from the working directory or beside this script under source().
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

core_columns <- c("Sample", "Position", "Splicing", "Donor_GT")
missing_columns <- setdiff(core_columns, names(df_raw))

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

if (any(is.na(df_raw$Donor_GT)) || any(df_raw$Donor_GT != "YES")) {
    stop("Expected Donor_GT = YES for every input row", call. = FALSE)
}

to_numeric_checked <- function(x, column_name) {
    values <- suppressWarnings(as.numeric(x))
    malformed <- !is.na(x) & is.na(values)

    if (any(malformed)) {
        examples <- unique(x[malformed])[seq_len(min(5L, length(unique(x[malformed]))))]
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

if (any(df_clean$Position < 21 | df_clean$Position > 977)) {
    stop("Expected donor positions within 21..977", call. = FALSE)
}

if (any(is.na(df_clean$Splicing))) {
    stop("Missing observed donor-site usage values detected", call. = FALSE)
}

if (any(df_clean$Splicing < 0 | df_clean$Splicing > 1)) {
    stop("Observed donor-site usage values must lie in [0,1]", call. = FALSE)
}

duplicate_keys <- sum(duplicated(df_clean[c("Sample", "Position")]))

if (duplicate_keys > 0L) {
    stop("Duplicate Sample/Position keys detected", call. = FALSE)
}

# ==============================================================================
# 3) GLOBAL PEARSON CORRELATIONS AND AUTOMATIC PANEL ORDER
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
    Pearson_r = map_dbl(
        predictor_columns,
        ~ safe_pearson(df_clean$Splicing, df_clean[[.x]])
    ),
    Pairwise_n = map_int(
        predictor_columns,
        ~ sum(is.finite(df_clean$Splicing) & is.finite(df_clean[[.x]]))
    )
) %>%
    mutate(
        Status = case_when(
            !Source_column_present ~ "EMPTY_PANEL",
            Finite_scores == 0L ~ "EMPTY_PANEL",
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
    )

pearson_table <- predictor_audit %>%
    filter(is.finite(Pearson_r)) %>%
    select(Predictor, Display_name, Pearson_r, Pairwise_n) %>%
    arrange(desc(Pearson_r), Predictor)

if (nrow(pearson_table) == 0L) {
    warning("No predictor has a calculable Pearson correlation", call. = FALSE)
}

ordered_predictors <- c(
    pearson_table$Predictor,
    predictor_audit %>%
        filter(!is.finite(Pearson_r)) %>%
        arrange(match(Predictor, predictor_columns)) %>%
        pull(Predictor)
)

predictor_audit <- predictor_audit %>%
    mutate(Panel_order = match(Predictor, ordered_predictors))

write_tsv(
    pearson_table,
    paste0(output_prefix, "_Pearson_panel_order.tsv"),
    na = "NA"
)

write_tsv(
    predictor_audit,
    paste0(output_prefix, "_predictor_audit.tsv"),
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
    pivot_longer(
        cols = all_of(predictor_columns),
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
    Predictors = length(predictor_columns),
    Empty_panels = sum(predictor_audit$Status == "EMPTY_PANEL"),
    Constant_panels = sum(predictor_audit$Status == "CONSTANT_PANEL"),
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
        Predictor = factor(
            Predictor,
            levels = ordered_predictors,
            ordered = TRUE
        ),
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
        x = "Observed donor-site usage bin",
        y = "Predictor score (donor)",
        title = "Donor Predictor Scores Across Non-Cumulative Site-Usage Bins",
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

cat("\nPASS: donor violin analysis complete\n")
cat("Rows:", nrow(df_clean), "\n")
cat("Constructs:", n_distinct(df_clean$Sample), "\n")
cat("Panel order:\n")
print(pearson_table)
if (any(predictor_audit$Status != "DISTRIBUTION_PANEL")) {
    cat("\nNon-distribution panels:\n")
    print(predictor_audit %>% filter(Status != "DISTRIBUTION_PANEL"))
}
cat("\nWrote prefix:", output_prefix, "\n")

writeLines(c(
    paste0("Input: ", normalizePath(infile)),
    "Pangolin Raw and Usage are added as two independent panels (13 predictors in total).",
    "Global Pearson correlations and all distributions include zero-valued Pangolin scores in the non-selected role.",
    "Zeros are not converted to NA, filtered out or reclassified by observed usage.",
    "Input rows are the upstream GT-compatible donor positions 21..977 for best barcodes with at least 50 reads.",
    "Pangolin role assignment was computed upstream using GT/AG compatibility and original mean PSSM at shared coordinates.",
    "The script does not assign roles again and does not calculate construct-level aggregation.",
    "Panels have independent y-axis scales; colours denote usage bins, not predictors.",
    "Panel order is descending signed global Pearson r, including zero-use positions.",
    "Export height increased from 14 to 17.5 inches to accommodate five rows of panels; width stays 12 inches.",
    "All outputs are written in the current R working directory using the GFP6138_Donor_violin_zero_plus_10_positive_usage_bins prefix."
), paste0(output_prefix, "_Analysis_notes.txt"))
