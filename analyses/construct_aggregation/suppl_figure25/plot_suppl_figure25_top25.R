####################################################################################################################################
# TOP-25 SAMPLES HEATMAP
# TOP 3 SCORE TYPES PER PREDICTOR BY LOWEST EXPECTED MEAN SPLICING IN TOP-25
# CURRENT MATRIX: EIGHT SHARED STRATEGIES FOR ALL PREDICTOR TRACKS
####################################################################################################################################

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(stringr)
    library(purrr)
    library(scales)
    library(readr)
    library(tidyr)
})

set.seed(123)

# =========================
# 1. Load the NEW summary matrix (single input)
# =========================

input_file <- "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv"
output_dir <- "TOP25_8strategies_expected"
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

# All thirteen predictor tracks must provide the same eight aggregation methods.
expected_methods <- c("MaxDonor", "MaxAcceptor", "SumAllDonors", "SumAllAcceptors",
                      "SumAllD&As", "SumBestD&A", "ArithmPaired", "GeomPaired")
expected_predictors <- c("NNSplice", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
                         "GeneSplicer", "MaxEntScan", "OpenspliceAI", "PSSM", "SpliceAI", "Spliceator",
                         "SpliceFinder", "SpliceTransformer", "Pangolin (Raw)", "Pangolin (Usage)")
expected_columns <- unlist(lapply(expected_predictors, function(p)
    paste(p, expected_methods, sep = " | ")), use.names = FALSE)
if (nrow(df) != 3125L || !setequal(score_columns, expected_columns) || length(score_columns) != 104L)
    stop("Expected 3125 constructs and exactly 13 predictors x 8 strategies; MaxScore is excluded.")

###############################################################################
# CONFIG
###############################################################################

top_k <- 25
top_n_scoretypes <- 3

###############################################################################
# PRETTY NAMES
###############################################################################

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

clean_display_method <- function(predictor_group, predictor_pretty, method_pretty){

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

###############################################################################
# COLOR PALETTE
###############################################################################

pal_cols <- c(
    "#0B960B", "#0B960B", "#78CB78", "#78CB78",
    "#C4EAC4", "#C4EAC4", "yellow", "orange",
    "red", "darkred", "black"
)

pal_values <- scales::rescale(c(
    0.00000, 0.000001,
    0.00001, 0.01,
    0.01001, 0.02,
    0.02001, 0.05,
    0.2, 0.5, 1.0
))

###############################################################################
# LONG FORMAT
###############################################################################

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
        Score = suppressWarnings(as.numeric(Score)),
        Splicing = suppressWarnings(as.numeric(Splicing)),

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
        ),

        Pretty = paste0(
            "<b>", Predictor_group, "</b>",
            "<br>",
            Display_method
        )
    ) %>%
    filter(
        is.finite(Score),
        is.finite(Splicing),
        !is.na(Method)
    )

###############################################################################
# REMOVE SPARSE / CONSTANT SCORE TYPES
###############################################################################

scores_long <- scores_long %>%
    group_by(Predictor_group, Predictor_pretty, Method_pretty, Display_method, Pretty) %>%
    filter(
        sum(is.finite(Score)) >= top_k,
        n_distinct(Score[is.finite(Score)]) > 1
    ) %>%
    ungroup()

###############################################################################
# BUILD TOP-25 TABLE FOR ALL SCORE TYPES
###############################################################################

scoretype_keys <- c(
    "Predictor_group", "Predictor_pretty", "Method_pretty", "Display_method", "Pretty"
)

topk_tbl_all <- scores_long %>%
    group_by(across(all_of(scoretype_keys))) %>%
    mutate(.rand = runif(n())) %>%
    arrange(Score, .rand, .by_group = TRUE) %>%
    mutate(
        Score_cutoff_Top25 = Score[top_k],
        N_below_cutoff = sum(Score < Score_cutoff_Top25),
        N_at_cutoff = sum(Score == Score_cutoff_Top25),
        N_selected_at_cutoff = top_k - N_below_cutoff,
        N_excluded_at_cutoff = N_at_cutoff - N_selected_at_cutoff,
        # Calculate the expected mean before retaining the 25 rows.
        Expected_Mean_Splicing_Top25 = (
            sum(Splicing[Score < Score_cutoff_Top25]) +
                N_selected_at_cutoff * mean(Splicing[Score == Score_cutoff_Top25])
        ) / top_k,
        Randomized_at_cutoff = Score == Score_cutoff_Top25 & N_excluded_at_cutoff > 0L,
        Rank = row_number()
    ) %>%
    filter(Rank <= top_k) %>%
    ungroup() %>%
    select(
        all_of(scoretype_keys), Rank, Sample, Score, Splicing, Randomized_at_cutoff,
        Expected_Mean_Splicing_Top25, Score_cutoff_Top25, N_below_cutoff, N_at_cutoff,
        N_selected_at_cutoff, N_excluded_at_cutoff
    )

all_scoretype_summary <- topk_tbl_all %>%
    group_by(across(all_of(scoretype_keys))) %>%
    summarise(
        N_selected = n(),
        Expected_Mean_Splicing_Top25 = first(Expected_Mean_Splicing_Top25),
        Mean_Splicing_Top25 = mean(Splicing),
        Median_Splicing_Top25 = median(Splicing),
        Max_Splicing_Top25 = max(Splicing),
        Score_cutoff_Top25 = first(Score_cutoff_Top25),
        N_below_cutoff = first(N_below_cutoff),
        N_at_cutoff = first(N_at_cutoff),
        N_selected_at_cutoff = first(N_selected_at_cutoff),
        N_excluded_at_cutoff = first(N_excluded_at_cutoff),
        N_randomized_at_cutoff = sum(Randomized_at_cutoff),
        .groups = "drop"
    ) %>%
    arrange(
        Predictor_group, Expected_Mean_Splicing_Top25, Predictor_pretty, Method_pretty
    )

stopifnot(
    all(all_scoretype_summary$N_selected == top_k),
    all(all_scoretype_summary$N_randomized_at_cutoff == ifelse(
        all_scoretype_summary$N_excluded_at_cutoff > 0L,
        all_scoretype_summary$N_selected_at_cutoff, 0L
    ))
)

scoretype_ranking <- all_scoretype_summary %>%
    group_by(Predictor_group) %>%
    slice_head(n = top_n_scoretypes) %>%
    ungroup() %>%
    arrange(Expected_Mean_Splicing_Top25, Predictor_group, Predictor_pretty, Method_pretty)

if (!nrow(scoretype_ranking)) stop("No eligible strategies for TOP25 selection.")
print(scoretype_ranking, n = Inf, width = Inf)
write_tsv(
    scoretype_ranking,
    file.path(output_dir, "Top25_scoretype_ranking_by_mean_splicing_TOP3_per_predictor_8strategies.tsv")
)

col_order <- scoretype_ranking$Pretty
topk_tbl <- topk_tbl_all %>%
    semi_join(scoretype_ranking, by = scoretype_keys) %>%
    mutate(Pretty = factor(Pretty, levels = col_order))
boundary_tiles <- filter(topk_tbl, Randomized_at_cutoff)

predictor_labels <- setNames(scoretype_ranking$Predictor_group, col_order)
strategy_labels <- setNames(scoretype_ranking$Display_method, col_order)
format_column_labels <- function(labels) {
    as.expression(lapply(as.character(labels), function(label) {
        call("atop", call("bold", predictor_labels[[label]]),
             call("plain", strategy_labels[[label]]))
    }))
}

mean_rows <- top_k + c(1.25, 2.45)
column_means <- scoretype_ranking %>%
    transmute(
        Pretty = factor(Pretty, levels = col_order),
        Rank = mean_rows[1L + (row_number() - 1L) %% 2L],
        Label = scales::percent(Expected_Mean_Splicing_Top25, accuracy = 0.01)
    )

###############################################################################
# PLOT
###############################################################################

p_grid_25 <- ggplot(topk_tbl, aes(x = Pretty, y = Rank, fill = Splicing)) +

    geom_tile(width = 0.95, height = 0.95) +
    scale_x_discrete(labels = format_column_labels) +
    # White backing keeps the dashed black outlines visible on dark tiles.
    geom_tile(
        data = boundary_tiles, fill = NA, colour = "white",
        width = 0.89, height = 0.89, linewidth = 0.40, show.legend = FALSE
    ) +
    geom_tile(
        data = boundary_tiles, fill = NA, colour = "black", linetype = "dashed",
        width = 0.89, height = 0.89, linewidth = 0.23, show.legend = FALSE
    ) +
    geom_text(
        data = column_means, aes(x = Pretty, y = Rank, label = Label),
        inherit.aes = FALSE, size = 2.2, fontface = "bold"
    ) +
    scale_y_reverse(
        breaks = c(1, 5, 10, 15, 20, 25, mean(mean_rows)),
        labels = c("1", "5", "10", "15", "20", "25", "Mean splicing"),
        limits = c(max(mean_rows) + 0.5, 0.5)
    ) +

    scale_fill_gradientn(
        colours = pal_cols,
        values  = pal_values,
        limits  = c(0, 1),
        name    = "Splicing"
    ) +

    labs(
        title = "Top 25 lowest-score variants per score type",
        subtitle = "Top 3 score types per predictor selected by lowest expected mean splicing",
        caption = "Dashed outlines mark variants randomly selected from a tie at the top-25 cutoff.",
        x = "Predictor and score type",
        y = "Rank (1 = lowest score)"
    ) +

    theme_bw(base_size = 11) +

    theme(
        axis.title = element_text(face = "bold"),

        axis.text.x = element_text(
            angle = 90,
            vjust = 0.5,
            hjust = 1,
            size = 6
        ),

        axis.text.y = element_text(
            face = "bold"
        ),

        panel.grid = element_blank(),

        panel.background = element_rect(
            fill = "white",
            color = NA
        ),

        plot.title = element_text(
            face = "bold",
            hjust = 0.5
        ),

        plot.subtitle = element_text(
            hjust = 0.5
        )
    )

if (interactive()) print(p_grid_25)

###############################################################################
# SAVE
###############################################################################

ggsave(
    file.path(output_dir, "Top25_splicing_heatmap_TOP3_scoretypes_per_predictor_8strategies.png"),
    p_grid_25,
    width = 16,
    height = 11,
    dpi = 300
)

ggsave(
    file.path(output_dir, "Top25_splicing_heatmap_TOP3_scoretypes_per_predictor_8strategies.tiff"),
    p_grid_25,
    width = 240,
    height = 160,
    units = "mm",
    dpi = 600,
    compression = "lzw"
)
# Audit outputs for the sampled variants and both versions of the mean.
write_tsv(topk_tbl_all,
          file.path(output_dir, "Top25_variants_ALL_scoretypes_8strategies.tsv"), na = "NA")
write_tsv(topk_tbl,
          file.path(output_dir, "Top25_variants_SELECTED_TOP3_8strategies.tsv"), na = "NA")
write_tsv(all_scoretype_summary,
          file.path(output_dir, "Top25_summary_ALL_scoretypes_8strategies.tsv"), na = "NA")
write_tsv(all_scoretype_summary %>% filter(Predictor_group == "Pangolin"),
          file.path(output_dir, "Pangolin_16_candidates_Top25_summary.tsv"), na = "NA")
writeLines(c(
    paste("Input:", input_file),
    "All scores and construct-level experimental Splicing come from the current eight-strategy WIDE matrix; MaxScore is excluded.",
    "No separate General_Pangolin or legacy VariantScore is loaded.",
    "For each output/strategy: remove nonfinite values; require >=25 scores and >1 distinct score.",
    "Sort constructs by ascending summary score, randomly breaking exact score ties (set.seed(123)).",
    "Retain the 25 LOWEST-score constructs, not the 25 highest-score constructs.",
    "Compute mean, median and maximum experimental construct-level spliced fraction in that set.",
    "Expected_Mean_Splicing_Top25 = (sum below the cutoff + number of remaining slots times mean at the cutoff) / 25.",
    "Mean_Splicing_Top25, Median_Splicing_Top25 and Max_Splicing_Top25 describe the 25 variants actually drawn.",
    "Choose three strategies per predictor GROUP by the lowest unrounded expected mean. Exact strategy ties are ordered by predictor output and strategy name.",
    "AlphaGenome Raw and Usage remain grouped together, as in the original script.",
    "Pangolin Raw and Usage remain grouped together: select three TOTAL among eight Raw plus eight Usage options.",
    "Heatmap columns are globally sorted by increasing expected mean, which is printed as a percentage below each column in two alternating rows.",
    "Dashed black outlines and Randomized_at_cutoff mark drawn variants at the cutoff only if some variants tied at that score were excluded.",
    "Rows indicate score rank within each column: samples are not necessarily the same between columns.",
    "Each colour represents experimental Splicing, not predictor score; the original palette and mapping are unchanged.",
    "Original PNG size 16 x 11 inches and TIFF size 240 x 160 mm are retained; 300/600 dpi respectively.",
    "The criterion uses the same experimental data to choose and assess strategies; it is a descriptive in-sample comparison.",
    "The expected means and strategy ranking are seed-independent. The displayed variants use seed 123.",
    "Run in R-GUI with the input matrix folder as working directory:",
    "source(\"plot_suppl_figure25_top25.R\")"
), file.path(output_dir, "README_TOP25_8strategies.txt"))
message("Done. Results saved in: ", output_dir)
