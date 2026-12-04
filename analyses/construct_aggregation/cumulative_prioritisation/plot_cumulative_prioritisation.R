########################################################################################################################
# CUMULATIVE SPLICING-DISTRIBUTION PLOT
# Figure 5E and Supplementary Figure 24
# Scores are precomputed; no aggregation is recalculated here.
#
# Constructs tied at the same score are added together. Therefore, every
# displayed cumulative subset corresponds to a real threshold Score <= t.
########################################################################################################################

suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
    library(ggplot2)
    library(scales)
})

###############################################################################
# CONFIGURATION
###############################################################################

input_file <- "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv"

panels <- list(
    "5E" = c("AlphaGenome (Raw) | GeomPaired", "AlphaGenome (Raw) GeomPaired",
             "density_full_tile_AlphaGenome_RAW_GeomPaired"),
    "S24A" = c("Pangolin (Raw) | GeomPaired", "Pangolin (Raw) GeomPaired",
               "density_full_tile_Pangolin_RAW_GeomPaired"),
    "S24B" = c("SpliceTransformer | ArithmPaired", "SpliceTransformer ArithmPaired",
               "density_full_tile_SpliceTransformer_ArithmPaired")
)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[[1L]] %in% names(panels)) {
    stop("Usage: Rscript plot_cumulative_prioritisation.R <5E|S24A|S24B>")
}
panel <- panels[[args[[1L]]]]
score_candidates <- panel[[1L]]
score_label <- panel[[2L]]
output_prefix <- panel[[3L]]

y_limit_max <- 0.10
minimum_subset_size <- 10L

###############################################################################
# LOAD AND VALIDATE DATA
###############################################################################

df <- read_tsv(input_file, show_col_types = FALSE,
               col_types = cols(.default = col_character()),
               na = c("", "NA"), name_repair = "check_unique")
if (nrow(problems(df))) stop("TSV parsing problems; inspect problems(df).")

required_id_columns <- c("Sample", "Splicing")
missing_id_columns <- setdiff(required_id_columns, names(df))

if(length(missing_id_columns) > 0L){
    stop(
        "Missing required column(s): ",
        paste(missing_id_columns, collapse = ", ")
    )
}

score_col <- intersect(score_candidates, names(df))

if(length(score_col) != 1L){
    stop(
        "Expected exactly one selected score column, but found ",
        length(score_col), ". Expected one of: ",
        paste(score_candidates, collapse = "; ")
    )
}

if(anyNA(df$Sample) || any(trimws(df$Sample) == ""))
    stop("Sample identifiers must not be missing or blank.")

if(anyDuplicated(df$Sample)){
    duplicated_samples <- unique(df$Sample[duplicated(df$Sample)])
    stop(
        "Sample must be unique in the construct-level table. Duplicated sample(s): ",
        paste(head(duplicated_samples, 10L), collapse = ", ")
    )
}

plot_input <- df %>%
    transmute(
        Sample   = as.character(Sample),
        Splicing = suppressWarnings(as.numeric(Splicing)),
        Score    = suppressWarnings(as.numeric(.data[[score_col]]))
    )

bad_splicing <- !is.finite(plot_input$Splicing) |
    plot_input$Splicing < 0 |
    plot_input$Splicing > 1

if(any(bad_splicing)){
    stop(
        sum(bad_splicing),
        " construct(s) have missing, non-finite, or out-of-range Splicing values."
    )
}

bad_score <- !is.finite(plot_input$Score)

if(any(bad_score)){
    stop(
        sum(bad_score),
        " construct(s) have missing or non-finite values in '",
        score_col,
        "'. The figure would silently omit them, so execution was stopped."
    )
}

# This predictor aggregation must be non-negative.
if(any(plot_input$Score < 0)){
    stop(
        "Negative values detected in '", score_col,
        "'. Check the upstream aggregation calculation."
    )
}

df_sorted <- plot_input %>%
    arrange(Score, Sample)

n_samples <- nrow(df_sorted)

if(n_samples < minimum_subset_size){
    stop(
        "Only ", n_samples, " constructs are available; at least ",
        minimum_subset_size, " are required."
    )
}

###############################################################################
# ATTAINABLE SCORE THRESHOLDS
#
# A score threshold cannot select only part of a tied score group. We therefore
# build one cumulative subset per unique score, including every construct with
# Score <= threshold.
###############################################################################

threshold_tbl <- df_sorted %>%
    group_by(Score) %>%
    summarise(
        Added = n(),
        Splicing_sum = sum(Splicing),
        .groups = "drop"
    ) %>%
    arrange(Score) %>%
    mutate(
        Bin = cumsum(Added),
        Previous_bin = lag(Bin, default = 0L),
        X_mid = (Previous_bin + Bin) / 2,
        X_width = Bin - Previous_bin,
        Cumulative_splicing_sum = cumsum(Splicing_sum),
        Avg_Splicing = Cumulative_splicing_sum / Bin,
        Avg_Splicing_scaled = Avg_Splicing / y_limit_max
    )

n_thresholds <- nrow(threshold_tbl)

###############################################################################
# BUILD DISTRIBUTION TILES
###############################################################################

all_tiles <- vector("list", n_thresholds)

for(i in seq_len(n_thresholds)){
    threshold <- threshold_tbl$Score[i]
    subset_splicing <- sort(df_sorted$Splicing[df_sorted$Score <= threshold])
    n <- length(subset_splicing)

    all_tiles[[i]] <- data.frame(
        Threshold = threshold,
        Bin = threshold_tbl$Bin[i],
        xmin = threshold_tbl$Previous_bin[i],
        xmax = threshold_tbl$Bin[i],
        Splicing = subset_splicing,
        ymin = (0:(n - 1L)) / n,
        ymax = (1:n) / n
    )
}

plot_df <- bind_rows(all_tiles)

###############################################################################
# SUMMARY VALUES AND MINIMUM
###############################################################################

global_avg_splicing <- mean(df_sorted$Splicing)
global_avg_scaled <- global_avg_splicing / y_limit_max

if(any(threshold_tbl$Avg_Splicing > y_limit_max)){
    stop(
        "At least one cumulative mean exceeds y_limit_max = ", y_limit_max,
        ". Increase y_limit_max to avoid clipping the blue line."
    )
}

valid_thresholds <- threshold_tbl$Bin >= minimum_subset_size

if(!any(valid_thresholds)){
    stop("No attainable score threshold contains at least ", minimum_subset_size, " constructs.")
}

valid_rows <- which(valid_thresholds)
min_idx <- valid_rows[
    which.min(threshold_tbl$Avg_Splicing[valid_thresholds])
]

min_bin <- threshold_tbl$Bin[min_idx]
min_val <- threshold_tbl$Avg_Splicing[min_idx]
min_scaled <- threshold_tbl$Avg_Splicing_scaled[min_idx]
score_threshold <- threshold_tbl$Score[min_idx]

# For a step curve, the value for each threshold applies across the horizontal
# interval occupied by the newly added tied group.
avg_step_df <- threshold_tbl %>%
    select(Bin, Avg_Splicing_scaled)

avg_step_df <- bind_rows(
    tibble(Bin = 0, Avg_Splicing_scaled = avg_step_df$Avg_Splicing_scaled[1]),
    avg_step_df
)

###############################################################################
# PLOT
###############################################################################

p <- ggplot() +
    geom_rect(
        data = plot_df,
        aes(
            xmin = xmin,
            xmax = xmax,
            ymin = ymin,
            ymax = ymax,
            fill = Splicing
        )
    ) +
    geom_step(
        data = avg_step_df,
        aes(x = Bin, y = Avg_Splicing_scaled),
        direction = "vh",
        color = "blue",
        linewidth = 0.9
    ) +
    geom_point(
        aes(x = min_bin, y = min_scaled),
        shape = 17,
        size = 3,
        color = "blue"
    ) +
    geom_hline(
        yintercept = global_avg_scaled,
        linetype = "dashed",
        color = "darkblue"
    ) +
    scale_fill_gradientn(
        colours = c(
            "#0B960B", "#0B960B", "#78CB78", "#78CB78",
            "#C4EAC4", "#C4EAC4", "yellow", "orange",
            "red", "darkred", "black"
        ),
        values = scales::rescale(c(
            0, 1e-8, 1e-7, 0.01, 0.0100001, 0.02,
            0.0200001, 0.05, 0.2, 0.5, 1
        )),
        limits = c(0, 1),
        name = "Splicing"
    ) +
    scale_x_continuous(
        breaks = pretty(c(0, n_samples), n = 4),
        limits = c(0, n_samples),
        expand = c(0, 0),
        name = paste0(
            "Cumulative number of variants with ",
            score_label,
            " score <= threshold"
        )
    ) +
    scale_y_continuous(
        expand = c(0, 0),
        limits = c(0, 1),
        sec.axis = sec_axis(
            ~ . * y_limit_max,
            name = "Average splicing below score threshold",
            breaks = seq(0, y_limit_max, by = 0.02),
            labels = function(x) sprintf("%.3f", x)
        )
    ) +
    labs(
        y = "Splicing percentile per score threshold",
        title = paste0(
            "Splicing distribution across cumulative ",
            score_label,
            " thresholds"
        )
    ) +
    theme_minimal(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        axis.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title.y.right = element_text(color = "blue", face = "bold"),
        axis.text.y.right = element_text(color = "blue")
    )

if (interactive()) print(p)

###############################################################################
# REPORT
###############################################################################

cat("Selected score column:", score_col, "\n")
cat("Constructs:", n_samples, "\n")
cat("Unique attainable thresholds:", n_thresholds, "\n")
cat("Tied score groups:", sum(threshold_tbl$Added > 1L), "\n")
cat("Largest tied group:", max(threshold_tbl$Added), "\n\n")

cat("Minimum cumulative average splicing point:\n")
cat("  Number of variants:", min_bin, "\n")
cat("  Minimum average splicing:", sprintf("%.6f", min_val), "\n")
cat("  Corresponding score threshold:", format(score_threshold, digits = 10), "\n")
cat("  Global average splicing:", sprintf("%.6f", global_avg_splicing), "\n\n")

###############################################################################
# SAVE
###############################################################################

ggsave(
    paste0(output_prefix, ".tiff"),
    p,
    width = 240,
    height = 140,
    units = "mm",
    dpi = 600,
    compression = "lzw"
)

ggsave(
    paste0(output_prefix, ".png"),
    p,
    width = 240,
    height = 140,
    units = "mm",
    dpi = 300
)

# Export the attainable thresholds and the reported minimum for reproducibility.
write_tsv(threshold_tbl, paste0(output_prefix, "_thresholds.tsv"))
write_tsv(tibble(
    Score_column = score_col, N_constructs = n_samples,
    Minimum_subset_size = minimum_subset_size,
    N_at_minimum = min_bin, Score_threshold = score_threshold,
    Minimum_average_splicing = min_val, Global_average_splicing = global_avg_splicing
), paste0(output_prefix, "_summary.tsv"))
message("Done. Output prefix: ", output_prefix)
