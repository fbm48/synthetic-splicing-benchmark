######################################################################################################################################################
# BEST SCORE TYPE PER SPLICING PREDICTOR
# SELECTED BY KENDALL TAU CORRELATION WITH SPLICING
# EIGHT SHARED STRATEGIES FOR ALL THIRTEEN PREDICTOR TRACKS
# ALPHAGENOME RAW/USAGE GROUPED AS ALPHAGENOME
# PANGOLIN RAW/USAGE GROUPED AS PANGOLIN
# CLEAN TITLES: NO TAU, NO PARENTHESES
######################################################################################################################################################

suppressPackageStartupMessages({
    library(tidyverse)
    library(patchwork)
    library(scales)
    library(cowplot)
})

# =========================
# 1. Load the NEW summary matrix (single input)
# =========================

input_file <- "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv"
output_dir <- "RED_GREEN_SORTING_Pangolin_same_as_rest"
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

# Validate the uniform 13 x 8 aggregation matrix, including both Pangolin tracks.
expected_methods <- c("MaxDonor", "MaxAcceptor", "SumAllDonors",
    "SumAllAcceptors", "SumAllD&As", "SumBestD&A", "ArithmPaired", "GeomPaired")
expected_predictors <- c("NNSplice", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
    "GeneSplicer", "MaxEntScan", "OpenspliceAI", "PSSM", "SpliceAI", "Spliceator",
    "SpliceFinder", "SpliceTransformer", "Pangolin (Raw)", "Pangolin (Usage)")
expected_columns <- unlist(lapply(expected_predictors, function(p)
    paste(p, expected_methods, sep = " | ")), use.names = FALSE)
if (nrow(df) != 3125L || !setequal(score_columns, expected_columns) || length(score_columns) != 104L)
    stop("Expected 3125 constructs and exactly 13 predictors x 8 strategies.")

# =========================
# 3. Pretty names
# =========================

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

# =========================
# 4. Convert to long format
# =========================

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
    filter(!is.na(Score), !is.infinite(Score), !is.na(Method)) %>%
    mutate(
        Predictor = gsub("-RAW|_RAW", " (Raw)", Predictor),
        Predictor = gsub("-USAGE|_USAGE", " (Usage)", Predictor),
        Predictor_pretty = pretty_predictor(Predictor),
        Method_pretty = pretty_method(Method),

        Predictor_group = case_when(
            grepl("^AlphaGenome", Predictor_pretty) ~ "AlphaGenome",
            grepl("^Pangolin", Predictor_pretty) ~ "Pangolin",
            TRUE ~ Predictor_pretty
        )
    )

# =========================
# 5. Kendall tau per predictor/score type
# =========================

kendall_table <- scores_long %>%
    group_by(Predictor_group, Predictor_pretty, Method_pretty) %>%
    summarise(
        Kendall_tau = if (n() < 2L || n_distinct(Score) < 2L || n_distinct(Splicing) < 2L)
            NA_real_ else suppressWarnings(cor(Score, Splicing, method = "kendall")),
        N = sum(complete.cases(Score, Splicing)),
        .groups = "drop"
    ) %>%
    mutate(
        Kendall_tau_clean = ifelse(is.na(Kendall_tau), -Inf, Kendall_tau)
    )

write_tsv(
    kendall_table,
    file.path(output_dir, "Kendall_tau_all_predictors_all_score_types_GROUPED_same_as_rest.tsv")
)

# =========================
# 6. Select best score type per predictor group
# =========================

best_table <- kendall_table %>%
    filter(is.finite(Kendall_tau)) %>%
    group_by(Predictor_group) %>%
    arrange(desc(Kendall_tau_clean), .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    arrange(desc(Kendall_tau_clean)) %>%
    mutate(
        Display_method = ifelse(
            Predictor_group %in% c("AlphaGenome", "Pangolin"),
            paste(Predictor_pretty, Method_pretty, sep = " | "),
            Method_pretty
        ),
        Display_method = gsub(
            "^AlphaGenome \\(Raw\\) \\| ",
            "Raw | ",
            Display_method
        ),
        Display_method = gsub(
            "^AlphaGenome \\(Usage\\) \\| ",
            "Usage | ",
            Display_method
        ),
        Display_method = gsub(
            "^Pangolin \\(Raw\\) \\| ",
            "Raw | ",
            Display_method
        ),
        Display_method = gsub(
            "^Pangolin \\(Usage\\) \\| ",
            "Usage | ",
            Display_method
        )
    )

write_tsv(
    best_table,
    file.path(output_dir, "Kendall_tau_best_score_type_per_predictor_GROUPED_same_as_rest.tsv")
)

if (!nrow(best_table)) stop("No valid Kendall correlations.")
missing_groups <- setdiff(unique(scores_long$Predictor_group), best_table$Predictor_group)
if (length(missing_groups)) warning("Groups without valid strategies: ", paste(missing_groups, collapse = ", "))
print(best_table, n = Inf)

# =========================
# 7. Recover best columns
# =========================

best_predictors <- scores_long %>%
    inner_join(
        best_table %>%
            select(
                Predictor_group,
                Predictor_pretty,
                Method_pretty,
                Display_method
            ),
        by = c("Predictor_group", "Predictor_pretty", "Method_pretty")
    )

predictor_order <- best_table$Predictor_group

# =========================
# 8. Plot function
# =========================

make_plot <- function(df_plot, title_text) {

    df_plot <- df_plot %>%
        mutate(
            ID = row_number(),
            Spliced = Splicing,
            Full.length = 1 - Splicing
        ) %>%
        pivot_longer(
            cols = c(Spliced, Full.length),
            names_to = "Type",
            values_to = "Fraction"
        )

    ggplot(df_plot, aes(x = ID, y = Fraction, fill = Type)) +
        geom_bar(stat = "identity", width = 1) +
        scale_fill_manual(
            values = c(
                "Spliced" = "#e41a1c",
                "Full.length" = "lightgreen"
            )
        ) +
        theme_minimal(base_size = 10) +
        theme(
            panel.grid = element_blank(),
            axis.line = element_line(color = "black"),
            axis.ticks = element_line(color = "black"),
            axis.text = element_text(size = 9, face = "bold"),
            axis.title = element_blank(),
            plot.title = element_text(hjust = 0.5, size = 9.5, face = "bold"),
            legend.position = "none"
        ) +
        scale_y_continuous(
            labels = percent_format(),
            expand = c(0, 0)
        ) +
        scale_x_continuous(
            expand = c(0, 0)
        ) +
        labs(
            x = NULL,
            y = NULL,
            title = title_text
        )
}

# =========================
# 9. Generate plots
# =========================

set.seed(123)

plots <- list()
ranked_constructs <- list()

plots[["Optimal"]] <- make_plot(
    df %>% arrange(Splicing),
    "Optimal"
)

for(pred in predictor_order){

    tmp_info <- best_table %>%
        filter(Predictor_group == pred)

    best_predictor <- tmp_info$Predictor_pretty[1]
    best_method <- tmp_info$Method_pretty[1]
    display_method <- tmp_info$Display_method[1]

    df_sorted <- best_predictors %>%
        filter(
            Predictor_group == pred,
            Predictor_pretty == best_predictor,
            Method_pretty == best_method
        ) %>%
        select(Sample, Splicing, Score) %>%
        mutate(
            tie_break = runif(n())
        ) %>%
        arrange(Score, tie_break)
    ranked_constructs[[pred]] <- df_sorted %>%
        mutate(Predictor_group = pred, Predictor = best_predictor,
               Method = best_method, Rank = row_number()) %>%
        select(Predictor_group, Predictor, Method, Rank, Sample, Splicing, Score)

    title_text <- paste0(
        pred,
        "\n",
        display_method
    )

    plots[[pred]] <- make_plot(df_sorted, title_text)
}

# =========================
# 10. Final layout
# =========================

panel_plot <- wrap_plots(plots, ncol = 6)

final_plot <- ggdraw() +
    draw_plot(
        panel_plot,
        x = 0.055,
        y = 0.10,
        width = 0.93,
        height = 0.88
    ) +
    draw_label(
        "GFP variants ranked by predictor score",
        x = 0.53,
        y = 0.035,
        size = 13,
        fontface = "bold"
    ) +
    draw_label(
        "Transcript composition",
        x = 0.018,
        y = 0.55,
        angle = 90,
        size = 13,
        fontface = "bold"
    )

if (interactive()) print(final_plot)

# =========================
# 11. Save
# =========================

ggsave(
    filename = file.path(output_dir, "Splicing_best_scoretype_per_predictor_KendallTau_GROUPED_same_as_rest.tiff"),
    plot = final_plot,
    device = "tiff",
    width = 330,
    height = 125,
    units = "mm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
)

ggsave(
    filename = file.path(output_dir, "Splicing_best_scoretype_per_predictor_KendallTau_GROUPED_same_as_rest.png"),
    plot = final_plot,
    width = 330,
    height = 125,
    units = "mm",
    dpi = 300,
    bg = "white"
)
# Export all sixteen Pangolin candidates and the selected combination.
write_tsv(kendall_table %>% filter(Predictor_group == "Pangolin"),
          file.path(output_dir, "Pangolin_16_candidates_Kendall.tsv"), na = "NA")
write_tsv(best_table %>% filter(Predictor_group == "Pangolin"),
          file.path(output_dir, "Pangolin_selected_strategy.tsv"), na = "NA")
writeLines(c(
    paste("Input:", input_file),
    "This is the red/green construct composition figure, NOT the ROC-AUC TOP3 figure.",
    "Selection statistic remains Kendall tau (complete observations) as in the original script.",
    "AlphaGenome Raw/Usage remain pooled into one AlphaGenome group.",
    "Pangolin Raw/Usage remain pooled into one Pangolin group: choose ONE best combination among sixteen candidates.",
    "All thirteen predictor tracks contribute the same eight aggregation strategies from the current matrix.",
    "No obsolete General_Pangolin or VariantScore is imported.",
    "Other predictors retain all available strategies and the original selection procedure.",
    "Each panel displays the experimental spliced fraction in red and 1-Splicing in light green.",
    "Optimal panel is sorted by observed Splicing; predictor panels by their selected summary score.",
    "set.seed(123): ordering uses Score first, then a random secondary key only for exact ties; scores remain unchanged.",
    "Distinct score ordering is never modified by jitter. Undefined Kendall correlations are not eligible for selection.",
    "Missing/infinite scores are excluded per strategy; different selected panels can include different numbers of constructs.",
    "Best strategies are selected and displayed on the same dataset; these are descriptive in-sample comparisons.",
    "Outputs: 6-column panel layout; TIFF 600 dpi and PNG 300 dpi; original colours and dimensions retained.",
    "Run in R-GUI with the input folder selected as working directory:",
    "source(\"Plot_GFP6138_construct_sorting_8strategies.R\")"
), file.path(output_dir, "README_RED_GREEN_Pangolin_same_as_rest.txt"))
write_tsv(bind_rows(ranked_constructs), file.path(output_dir, "Selected_construct_rankings.tsv"), na = "NA")
message("Done. Results saved in: ", output_dir)
