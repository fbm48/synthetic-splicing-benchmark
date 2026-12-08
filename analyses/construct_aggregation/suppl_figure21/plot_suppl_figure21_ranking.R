#################################################################################################################
# SUPPLEMENTARY FIGURE
# TOP 3 SCORE TYPES PER SPLICING PREDICTOR
# ALL PANELS SORTED GLOBALLY BY KENDALL TAU-B
# RED/GREEN TRANSCRIPT COMPOSITION
# DISPLAY NAMES + COMMON AXIS LABELS
#################################################################################################################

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
output_dir <- "RED_GREEN_TOP3_8strategies"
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

# The same eight strategies are required for all thirteen predictor tracks.
expected_methods <- c("MaxDonor", "MaxAcceptor", "SumAllDonors", "SumAllAcceptors",
    "SumAllD&As", "SumBestD&A", "ArithmPaired", "GeomPaired")
expected_predictors <- c("NNSplice", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
    "GeneSplicer", "MaxEntScan", "OpenspliceAI", "PSSM", "SpliceAI", "Spliceator",
    "SpliceFinder", "SpliceTransformer", "Pangolin (Raw)", "Pangolin (Usage)")
expected_columns <- unlist(lapply(expected_predictors, function(p)
    paste(p, expected_methods, sep = " | ")), use.names = FALSE)
if (nrow(df) != 3125L || !setequal(score_columns, expected_columns) || length(score_columns) != 104L)
    stop("Expected 3125 constructs and exactly 13 predictors x 8 strategies; MaxScore is excluded.")

# =========================
# 3. Pretty names
# =========================

pretty_predictor <- function(x) {

    x <- gsub("^Splicetransformer$", "SpliceTransformer", x)
    x <- gsub("^Splicefinder$", "SpliceFinder", x)
    x <- gsub("^OpenspliceAI$", "OpenSpliceAI", x)

    x <- gsub("^Alphagenome \\(Raw\\)$", "AlphaGenome (Raw)", x)
    x <- gsub("^Alphagenome \\(Usage\\)$", "AlphaGenome (Usage)", x)

    x
}

pretty_method <- function(x) {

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

clean_display_method <- function(predictor_group, predictor_pretty, method_pretty) {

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
    mutate(
        Splicing = suppressWarnings(as.numeric(Splicing)),
        Score = suppressWarnings(as.numeric(Score))
    ) %>%
    filter(!is.na(Score), is.finite(Score), !is.na(Method)) %>%
    mutate(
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
        )
    )

# Remove score types with no usable variation
scores_long <- scores_long %>%
    group_by(Predictor_group, Predictor_pretty, Method_pretty, Display_method) %>%
    filter(
        sum(!is.na(Score) & is.finite(Score)) > 5,
        n_distinct(Score[!is.na(Score) & is.finite(Score)]) > 1
    ) %>%
    ungroup()

# =========================
# 5. Kendall tau-b ranking
# =========================

kendall_table <- scores_long %>%
    group_by(Predictor_group, Predictor_pretty, Method_pretty, Display_method) %>%
    summarise(
        Kendall_tau = if (n_distinct(Splicing) < 2L) NA_real_ else
            suppressWarnings(cor(Score, Splicing, method = "kendall")),
        N = sum(complete.cases(Score, Splicing)),
        .groups = "drop"
    ) %>%
    mutate(
        Kendall_tau_clean = ifelse(is.na(Kendall_tau), -Inf, Kendall_tau)
    )

write_tsv(
    kendall_table,
    file.path(output_dir, "SUPP_Kendall_tau_all_predictors_all_score_types_8strategies.tsv")
)

# =========================
# 6. Keep top 3 per predictor group
# =========================

top3_table <- kendall_table %>%
    filter(is.finite(Kendall_tau)) %>%
    group_by(Predictor_group) %>%
    arrange(desc(Kendall_tau_clean), .by_group = TRUE) %>%
    slice_head(n = 3) %>%
    ungroup() %>%
    arrange(desc(Kendall_tau_clean)) %>%
    mutate(
        Global_rank = row_number(),
        Panel_label = paste0(
            Predictor_group,
            "\n",
            Display_method
        )
    )

write_tsv(
    top3_table,
    file.path(output_dir, "SUPP_Kendall_tau_TOP3_score_types_per_predictor_GLOBAL_ORDER_8strategies.tsv"),
    quote = "needed"
)

if (!nrow(top3_table)) stop("No valid Kendall correlations.")
print(top3_table, n = Inf)

# =========================
# 7. Recover top 3 score vectors
# =========================

top3_scores <- scores_long %>%
    inner_join(
        top3_table %>%
            select(
                Predictor_group,
                Predictor_pretty,
                Method_pretty,
                Display_method,
                Kendall_tau,
                Global_rank
            ),
        by = c(
            "Predictor_group",
            "Predictor_pretty",
            "Method_pretty",
            "Display_method"
        )
    )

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
            axis.text = element_text(size = 7.5, face = "bold"),
            axis.title = element_blank(),
            plot.title = element_text(
                hjust = 0.5,
                size = 8.5,
                face = "bold",
                lineheight = 0.9
            ),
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

for(i in seq_len(nrow(top3_table))) {

    row_i <- top3_table[i, ]

    df_sorted <- top3_scores %>%
        filter(
            Predictor_group == row_i$Predictor_group,
            Predictor_pretty == row_i$Predictor_pretty,
            Method_pretty == row_i$Method_pretty,
            Display_method == row_i$Display_method
        ) %>%
        select(Sample, Splicing, Score) %>%
        mutate(
            tie_break = runif(n())
        ) %>%
        arrange(Score, tie_break)
    ranked_constructs[[i]] <- df_sorted %>%
        mutate(Global_rank = row_i$Global_rank,
               Predictor = row_i$Predictor_pretty, Method = row_i$Method_pretty,
               Construct_rank = row_number()) %>%
        select(Global_rank, Predictor, Method, Construct_rank, Sample, Splicing, Score)

    title_text <- paste0(
        row_i$Predictor_group,
        "\n",
        row_i$Display_method
    )

    plots[[paste0("Rank_", row_i$Global_rank)]] <- make_plot(
        df_sorted,
        title_text
    )
}

# =========================
# 10. Final layout with common axis labels
# =========================

panel_plot <- wrap_plots(plots, ncol = 4)

final_plot <- ggdraw() +
    draw_plot(
        panel_plot,
        x = 0.055,
        y = 0.075,
        width = 0.93,
        height = 0.91
    ) +
    draw_label(
        "GFP variants ranked by predictor score",
        x = 0.53,
        y = 0.025,
        size = 15,
        fontface = "bold"
    ) +
    draw_label(
        "Transcript composition",
        x = 0.018,
        y = 0.53,
        angle = 90,
        size = 15,
        fontface = "bold"
    )

if (interactive()) print(final_plot)

# =========================
# 11. Save
# =========================

ggsave(
    filename = file.path(output_dir, "SUPP_Splicing_ranking_TOP3_scoretypes_per_predictor_GLOBAL_KendallTau_8strategies.tiff"),
    plot = final_plot,
    device = "tiff",
    width = 340,
    height = 480,
    units = "mm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
)

ggsave(
    filename = file.path(output_dir, "SUPP_Splicing_ranking_TOP3_scoretypes_per_predictor_GLOBAL_KendallTau_8strategies.png"),
    plot = final_plot,
    width = 340,
    height = 480,
    units = "mm",
    dpi = 300,
    bg = "white"
)
# Additional audit: all Pangolin candidates and the three selected combinations.
write_tsv(kendall_table %>% filter(Predictor_group == "Pangolin"),
          file.path(output_dir, "Pangolin_16_candidates_Kendall.tsv"), na = "NA")
write_tsv(top3_table %>% filter(Predictor_group == "Pangolin"),
          file.path(output_dir, "Pangolin_TOP3_selected_strategies.tsv"), na = "NA", quote = "needed")
writeLines(c(
    paste("Input:", input_file),
    "All scores and experimental construct-level Splicing come from the current eight-strategy WIDE matrix only; MaxScore is excluded.",
    "No old General_Pangolin scores or VariantScore are loaded or joined.",
    "Original Kendall tau-b selection is retained, including the >5-score and >1-unique-score filters.",
    "AlphaGenome Raw/Usage remain one AlphaGenome group, as in the original script.",
    "Pangolin Raw/Usage remain one Pangolin group; choose THREE TOTAL among eight Raw plus eight Usage strategies.",
    "The three selected Pangolin combinations can mix Raw and Usage; they are not three per output separately.",
    "All other predictor groups and score methods are unchanged from the supplied matrix.",
    "Selected panels are ordered globally by unrounded Kendall tau, after the Optimal panel.",
    "Global_rank follows row_number ordering, as in the original; exact ties receive sequential ranks.",
    "Within each panel, constructs are sorted by original score, with a random secondary key only for exact ties (seed 123).",
    "Distinct score ordering and score values are never modified. Undefined Kendall correlations cannot be selected.",
    "Red represents observed spliced fraction; light green represents 1-Splicing.",
    "Missing/infinite scores are excluded per strategy; panel sample sizes can differ.",
    "Optimal sorts constructs by observed Splicing. Selection and display use the same data, without held-out validation.",
    "Original layout retained: four columns, common axis labels, TIFF 600 dpi and PNG 300 dpi, 340 x 480 mm.",
    "Run from the folder containing the input matrix:",
    "source(\"plot_suppl_figure21_ranking.R\")"
), file.path(output_dir, "README_RED_GREEN_TOP3_8strategies.txt"))
write_tsv(bind_rows(ranked_constructs), file.path(output_dir, "Selected_construct_rankings.tsv"), na = "NA")
message("Done. Results saved in: ", output_dir)
