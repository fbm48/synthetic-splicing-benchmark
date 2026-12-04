#!/usr/bin/env Rscript

################################################################################
# MOH194 ACCEPTOR: PREDICTOR SCORES ACROSS FOUR SITE-USAGE CATEGORIES
################################################################################

required_pkgs <- c("tidyverse", "readr")
missing_pkgs <- required_pkgs[
    !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0L) {
    stop("Missing R packages: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
})

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
    stop("Usage: Rscript Plot_MOH194_Acceptor_4_usage_bins.R [input.tsv]", call. = FALSE)
}

default_infile <- "Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.no_GFP02.47.tsv"
infile <- if (length(args) == 1L) args[[1]] else default_infile
output_prefix <- "Acceptor_MOH194_four_usage_categories_13_predictors"

predictors <- c(
    "Acceptor_Splicetransformer",
    "Acceptor_OpenspliceAI",
    "Acceptor_SpliceAI",
    "Acceptor_Alphagenome-RAW",
    "Acceptor_Alphagenome-USAGE",
    "Acceptor_Splicefinder",
    "Acceptor_NNSplice",
    "Acceptor_GeneSplicer",
    "Acceptor_PSSM",
    "Acceptor_Spliceator",
    "Acceptor_MaxEntScan",
    "Acceptor_Pangolin-RAW",
    "Acceptor_Pangolin-USAGE"
)

predictor_labels <- c(
    "Acceptor_Splicetransformer" = "SpliceTransformer",
    "Acceptor_OpenspliceAI"      = "OpenSpliceAI",
    "Acceptor_SpliceAI"          = "SpliceAI",
    "Acceptor_Alphagenome-RAW"   = "AlphaGenome (Raw)",
    "Acceptor_Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "Acceptor_Splicefinder"      = "SpliceFinder",
    "Acceptor_NNSplice"          = "NNSplice",
    "Acceptor_GeneSplicer"       = "GeneSplicer",
    "Acceptor_PSSM"              = "PSSM",
    "Acceptor_Spliceator"        = "Spliceator",
    "Acceptor_MaxEntScan"        = "MaxEntScan",
    "Acceptor_Pangolin-RAW"      = "Pangolin (Raw)",
    "Acceptor_Pangolin-USAGE"    = "Pangolin (Usage)"
)

category_levels <- c("0", "(0–0.1]", "(0.1–0.9]", "(0.9–1.0]")
category_colors <- c(
    "0" = "grey75",
    "(0–0.1]" = "#ccccff",
    "(0.1–0.9]" = "#6f63ff",
    "(0.9–1.0]" = "#2e1fd1"
)

if (!file.exists(infile)) stop("Input file not found: ", infile, call. = FALSE)

df_raw <- read_tsv(
    infile,
    col_types = cols(.default = col_character()),
    na = c("", "NA"),
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "check_unique"
)
if (nrow(problems(df_raw)) > 0L) {
    print(head(problems(df_raw), 5L))
    stop("Malformed TSV rows in ", infile, call. = FALSE)
}
if (nrow(df_raw) == 0L) stop("Input TSV contains no data rows", call. = FALSE)

core_columns <- c("Sample", "Position", "Splicing", "Acceptor_AG")
missing_core_columns <- setdiff(core_columns, names(df_raw))
if (length(missing_core_columns) > 0L) {
    stop("Missing required columns: ", paste(missing_core_columns, collapse = ", "),
         call. = FALSE)
}

if (anyNA(df_raw$Acceptor_AG) || any(df_raw$Acceptor_AG != "YES")) {
    stop("The acceptor table must contain only AG positions (Acceptor_AG = YES)", call. = FALSE)
}

present_predictors <- intersect(predictors, names(df_raw))
missing_predictors <- setdiff(predictors, names(df_raw))
if (length(missing_predictors) > 0L) {
    warning(
        "Predictor columns absent; empty panels will be retained for: ",
        paste(missing_predictors, collapse = ", "),
        call. = FALSE
    )
}

to_numeric_checked <- function(x, column_name) {
    values <- suppressWarnings(as.numeric(x))
    malformed <- !is.na(x) & is.na(values)
    if (any(malformed)) {
        stop(
            "Non-numeric values in ", column_name, ": ",
            paste(head(unique(x[malformed]), 5L), collapse = ", "),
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
        Sample,
        Position = to_numeric_checked(Position, "Position"),
        Splicing = to_numeric_checked(Splicing, "Splicing"),
        across(all_of(present_predictors), ~ to_numeric_checked(.x, cur_column()))
    )

for (predictor in missing_predictors) {
    df_clean[[predictor]] <- NA_real_
}

if (any(is.na(df_clean$Sample) | df_clean$Sample == "")) {
    stop("Missing Sample identifiers detected", call. = FALSE)
}
if (any(is.na(df_clean$Position)) || any(df_clean$Position %% 1 != 0)) {
    stop("Position must contain non-missing integers", call. = FALSE)
}
if (any(df_clean$Position < 71 | df_clean$Position > 1027)) {
    stop("Positions outside acceptor evaluation range 71–1027", call. = FALSE)
}
if (any(is.na(df_clean$Splicing))) {
    stop("Missing observed acceptor-site usage values detected", call. = FALSE)
}
if (any(df_clean$Splicing < 0 | df_clean$Splicing > 1)) {
    stop("Observed acceptor-site usage values must lie in [0,1]", call. = FALSE)
}
if (anyDuplicated(df_clean[c("Sample", "Position")]) > 0L) {
    stop("Duplicate Sample/Position keys detected", call. = FALSE)
}

df_clean <- df_clean %>%
    mutate(
        Splicing_category = case_when(
            Splicing == 0                     ~ "0",
            Splicing > 0   & Splicing <= 0.1 ~ "(0–0.1]",
            Splicing > 0.1 & Splicing <= 0.9 ~ "(0.1–0.9]",
            Splicing > 0.9 & Splicing <= 1.0 ~ "(0.9–1.0]",
            TRUE ~ NA_character_
        ),
        Splicing_category = factor(
            Splicing_category,
            levels = category_levels,
            ordered = TRUE
        )
    )

if (any(is.na(df_clean$Splicing_category))) {
    stop("At least one valid usage value was not assigned to a category", call. = FALSE)
}

predictor_audit <- tibble(
    Predictor = predictors,
    Display_name = unname(predictor_labels[predictors]),
    Source_column_present = predictors %in% present_predictors,
    Finite_scores = map_int(predictors, ~ sum(is.finite(df_clean[[.x]]))),
    Distinct_finite_scores = map_int(
        predictors,
        ~ n_distinct(df_clean[[.x]][is.finite(df_clean[[.x]])])
    ),
    Pearson_r = map_dbl(predictors, function(predictor) {
        keep <- is.finite(df_clean$Splicing) & is.finite(df_clean[[predictor]])
        if (sum(keep) < 2L ||
            sd(df_clean$Splicing[keep]) == 0 ||
            sd(df_clean[[predictor]][keep]) == 0) return(NA_real_)
        cor(df_clean$Splicing[keep], df_clean[[predictor]][keep], method = "pearson")
    })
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
            Distinct_finite_scores < 2L ~ "score has no variation",
            TRUE ~ ""
        )
    )

# Use the order in the current MOH194 Donor bin summary and TIFF.
# Acceptor Pearson correlations are retained for auditing.
ordered_predictors <- c(
    "Acceptor_Pangolin-USAGE",
    "Acceptor_Splicetransformer",
    "Acceptor_OpenspliceAI",
    "Acceptor_Alphagenome-RAW",
    "Acceptor_Pangolin-RAW",
    "Acceptor_SpliceAI",
    "Acceptor_Alphagenome-USAGE",
    "Acceptor_GeneSplicer",
    "Acceptor_NNSplice",
    "Acceptor_Splicefinder",
    "Acceptor_PSSM",
    "Acceptor_Spliceator",
    "Acceptor_MaxEntScan"
)
stopifnot(setequal(ordered_predictors, predictors))

predictor_audit <- predictor_audit %>%
    mutate(Panel_order = match(Predictor, ordered_predictors))

df_long <- df_clean %>%
    select(Sample, Position, Splicing, Splicing_category,
           all_of(ordered_predictors)) %>%
    pivot_longer(
        cols = all_of(ordered_predictors),
        names_to = "Predictor",
        values_to = "Score"
    ) %>%
    filter(is.finite(Score)) %>%
    mutate(Predictor = factor(Predictor, levels = ordered_predictors))

bin_summary <- df_long %>%
    group_by(Predictor, Splicing_category, .drop = FALSE) %>%
    summarise(
        positions = n(),
        constructs = n_distinct(Sample),
        median = if (n() > 0L) median(Score) else NA_real_,
        q1 = if (n() > 0L) quantile(Score, 0.25, names = FALSE) else NA_real_,
        q3 = if (n() > 0L) quantile(Score, 0.75, names = FALSE) else NA_real_,
        .groups = "drop"
    )

# Inferential results are exported but deliberately not drawn on the figure.
# The construct is the inferential unit: each construct contributes one median
# score per category, and every positive category is paired with category 0.
construct_medians <- df_long %>%
    group_by(Predictor, Sample, Splicing_category) %>%
    summarise(Construct_median = median(Score), .groups = "drop")

test_one <- function(predictor, positive_category) {
    candidate <- construct_medians %>%
        filter(
            as.character(Predictor) == predictor,
            Splicing_category %in% c("0", positive_category)
        )

    if (nrow(candidate) == 0L) {
        return(tibble(
            paired_constructs = 0L,
            median_paired_difference = NA_real_,
            p_raw = NA_real_
        ))
    }

    paired <- candidate %>%
        mutate(Splicing_category = as.character(Splicing_category)) %>%
        pivot_wider(
            names_from = Splicing_category,
            values_from = Construct_median
        )

    needed <- c("0", positive_category)
    if (!all(needed %in% names(paired))) {
        return(tibble(
            paired_constructs = 0L,
            median_paired_difference = NA_real_,
            p_raw = NA_real_
        ))
    }

    paired <- paired %>%
        filter(is.finite(.data[["0"]]), is.finite(.data[[positive_category]]))
    n_pairs <- nrow(paired)

    if (n_pairs < 3L) {
        return(tibble(
            paired_constructs = n_pairs,
            median_paired_difference = if (n_pairs > 0L) {
                median(paired[[positive_category]] - paired[["0"]])
            } else NA_real_,
            p_raw = NA_real_
        ))
    }

    differences <- paired[[positive_category]] - paired[["0"]]
    # Match the archived asymptotic signed-rank test: omit zero differences,
    # correct for ties and continuity, and evaluate the small normal tail directly.
    nonzero <- differences[differences != 0]
    n_nonzero <- length(nonzero)
    p_raw <- if (n_nonzero == 0L) {
        1
    } else {
        ranks <- rank(abs(nonzero))
        tie_counts <- as.numeric(table(ranks))
        centered <- sum(ranks[nonzero > 0]) - n_nonzero * (n_nonzero + 1) / 4
        variance <- n_nonzero * (n_nonzero + 1) * (2 * n_nonzero + 1) / 24 -
            sum(tie_counts^3 - tie_counts) / 48
        corrected <- centered - sign(centered) * 0.5
        2 * pnorm(-abs(corrected / sqrt(variance)))
    }

    tibble(
        paired_constructs = n_pairs,
        median_paired_difference = median(differences),
        p_raw = p_raw
    )
}

stat_df <- expand_grid(
    Predictor = ordered_predictors,
    reference_category = "0",
    comparison_category = category_levels[-1]
) %>%
    mutate(
        result = map2(Predictor, comparison_category, test_one)
    ) %>%
    unnest(result) %>%
    group_by(Predictor) %>%
    mutate(
        p_adj = {
            adjusted <- rep(NA_real_, n())
            testable <- is.finite(p_raw)
            adjusted[testable] <- p.adjust(p_raw[testable], method = "BH")
            adjusted
        }
    ) %>%
    ungroup() %>%
    mutate(
        significant_at_0.05 = case_when(
            is.na(p_adj) ~ NA,
            TRUE ~ p_adj <= 0.05
        ),
        significance_code = case_when(
            is.na(p_adj) ~ NA_character_,
            p_adj <= 1e-4 ~ "****",
            p_adj <= 1e-3 ~ "***",
            p_adj <= 1e-2 ~ "**",
            p_adj <= 0.05 ~ "*",
            TRUE ~ "ns"
        ),
        correction = "BH within predictor"
    )

write_tsv(bin_summary, paste0(output_prefix, "_bin_summary.tsv"), na = "NA")
write_tsv(
    stat_df,
    paste0(output_prefix, "_construct_paired_wilcoxon.tsv"),
    na = "NA"
)
write_tsv(predictor_audit, paste0(output_prefix, "_predictor_audit.tsv"), na = "NA")

violin_data <- df_long %>%
    group_by(Predictor, Splicing_category) %>%
    filter(n() >= 2L, n_distinct(Score) >= 2L) %>%
    ungroup()

empty_panel_labels <- predictor_audit %>%
    filter(Status == "EMPTY_PANEL") %>%
    transmute(
        Predictor = factor(Predictor, levels = ordered_predictors),
        Splicing_category = factor("(0.1–0.9]", levels = category_levels),
        Score = 0.5,
        Label = "No prediction data\navailable"
    )

# Anchor empty acceptor panels to their biologically valid score range. These
# invisible rows affect only facets with no data and do not invent observations.
empty_panel_range <- predictor_audit %>%
    filter(
        Status == "EMPTY_PANEL" |
            (Predictor == "Acceptor_GeneSplicer" & Status == "CONSTANT_PANEL")
    ) %>%
    transmute(
        Predictor = factor(Predictor, levels = ordered_predictors)
    ) %>%
    crossing(
        Splicing_category = factor("0", levels = category_levels),
        Score = c(0, 1)
    )

p <- ggplot(
    df_long,
    aes(x = Splicing_category, y = Score, fill = Splicing_category)
) +
    geom_violin(
        data = violin_data,
        trim = TRUE, scale = "width", colour = "black", linewidth = 0.35
    ) +
    geom_boxplot(
        width = 0.12, outlier.shape = NA, fill = "white",
        colour = "black", linewidth = 0.35, na.rm = TRUE
    ) +
    geom_blank(
        data = empty_panel_range,
        aes(x = Splicing_category, y = Score),
        inherit.aes = FALSE
    ) +
    geom_text(
        data = empty_panel_labels,
        aes(x = Splicing_category, y = Score, label = Label),
        inherit.aes = FALSE,
        colour = "grey35", size = 4, fontface = "italic"
    ) +
    scale_fill_manual(values = category_colors, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
    facet_wrap(
        ~ Predictor,
        ncol = 3,
        scales = "free_y",
        drop = FALSE,
        labeller = labeller(Predictor = as_labeller(predictor_labels))
    ) +
    labs(
        x = "Observed acceptor-site usage category",
        y = "Predictor score (acceptor)",
        title = "Acceptor splice-site predictor score distributions"
    ) +
    theme_bw(base_size = 13) +
    theme(
        strip.text = element_text(face = "bold", size = 16),
        strip.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y = element_text(size = 10),
        panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.5),
        legend.position = "none",
        plot.margin = margin(t = 10, r = 15, b = 25, l = 15)
    ) +
    coord_cartesian(clip = "off")

print(p)
ggsave(
    paste0(output_prefix, "_600ppi.tiff"), p,
    device = "tiff", width = 10, height = 9.5 * ceiling(length(predictors) / 3) / 4, units = "in",
    dpi = 600, compression = "lzw", bg = "white"
)

cat("\nPASS: MOH194 acceptor four-category analysis complete\n")
cat("Rows:", nrow(df_clean), "\n")
cat("Constructs:", n_distinct(df_clean$Sample), "\n")
cat("Predictor panels:", length(ordered_predictors), "\n")
testable_results <- stat_df %>% filter(is.finite(p_adj))
cat("Testable comparisons:", nrow(testable_results), "\n")
cat("Significant after within-predictor BH:",
    sum(testable_results$significant_at_0.05), "\n")
if (nrow(testable_results) > 0L && all(testable_results$significant_at_0.05)) {
    cat("PASS: all testable comparisons have adjusted p <= 0.05\n")
}
if (any(predictor_audit$Status != "DISTRIBUTION_PANEL")) {
    cat("Non-distribution panels:\n")
    print(predictor_audit %>% filter(Status != "DISTRIBUTION_PANEL"))
}
