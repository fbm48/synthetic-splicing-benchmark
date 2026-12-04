######################################################################
# PLOT CORRELATION OF SCORES VS SPLICING AND AMONG PREDICTORS: ACCEPTOR #
######################################################################

suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
    library(ggnewscale)
    library(grid)
})

# ============================================================
# 1) LOAD DATA
# ============================================================

infile <- "Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.no_GFP02.47.tsv"
# Resolve input from the working directory, the script directory, or their
# PANGOLIN_ASSIGNED_PSSM subdirectory (compatible with source() in R-GUI).
script_dirs <- unique(unlist(lapply(sys.frames(), function(f) {
    if (is.null(f$ofile) || !file.exists(f$ofile[1])) return(character())
    dirname(normalizePath(f$ofile[1], mustWork = TRUE))
})))
input_candidates <- unique(c(infile, file.path("PANGOLIN_ASSIGNED_PSSM", infile),
                             file.path(script_dirs, infile),
                             file.path(script_dirs, "PANGOLIN_ASSIGNED_PSSM", infile)))
found_inputs <- input_candidates[file.exists(input_candidates) & !dir.exists(input_candidates)]
if (!length(found_inputs)) stop("Input not found: ", infile, call. = FALSE)
infile <- found_inputs[1]
message("Reading: ", infile)
df <- read_tsv(infile, col_types = cols(.default = col_character()),
               na = c("", "NA"), name_repair = "check_unique", progress = FALSE)
if (nrow(problems(df))) {
    print(head(problems(df), 5L))
    stop("Malformed TSV rows in ", infile, call. = FALSE)
}
if (!nrow(df)) stop("Input TSV contains no data rows.", call. = FALSE)
output_prefix <- "Acceptor_MOH194_Pearson_Correlation_Matrix_WITH_PANGOLIN"

predictors <- c(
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

cols_for_corr <- c("Splicing", predictors)
missing_columns <- setdiff(c("Sample", "Position", "Acceptor_AG", cols_for_corr), names(df))
if (length(missing_columns)) stop("Missing columns: ", paste(missing_columns, collapse = ", "))
if (anyNA(df$Sample) || any(trimws(df$Sample) == "") ||
    anyNA(df$Position))
    stop("Missing Sample or Position identifiers.")
to_numeric_checked <- function(x, column) {
    y <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & is.na(y))) stop("Non-numeric values in ", column)
    if (any(is.infinite(y), na.rm = TRUE)) stop("Infinite values in ", column)
    y
}
position <- to_numeric_checked(df$Position, "Position")
if (anyNA(position) || any(position %% 1 != 0 | position < 71 | position > 1027))
    stop("Positions must be integers in [71, 1027].")
if (anyDuplicated(data.frame(Sample = df$Sample, Position = position)))
    stop("Duplicate Sample/Position keys detected.")
if (anyNA(df$Acceptor_AG) || any(df$Acceptor_AG != "YES"))
    stop("Expected Acceptor_AG = YES on every candidate row.")
df_corr <- df %>% select(all_of(cols_for_corr))
for (column in cols_for_corr) df_corr[[column]] <- to_numeric_checked(df_corr[[column]], column)
if (anyNA(df_corr$Splicing) || any(df_corr$Splicing < 0 | df_corr$Splicing > 1))
    stop("Splicing must contain complete acceptor-site usage fractions in [0,1].")
for (column in c("Acceptor_Pangolin-RAW", "Acceptor_Pangolin-USAGE")) {
    if (anyNA(df_corr[[column]]) || any(df_corr[[column]] < 0 | df_corr[[column]] > 1))
        stop("Expected complete Pangolin scores in [0,1] in ", column)
}
# Assigned-out Pangolin scores remain zero; no positive-score filter is applied.

# ============================================================
# 2) PEARSON CORRELATION
# ============================================================

cor_matrix <- cor(
    df_corr,
    method = "pearson",
    use = "pairwise.complete.obs"
)

# ============================================================
# 3) ORDER PREDICTORS BY CORRELATION WITH SPLICING
# ============================================================

splicing_r <- cor_matrix["Splicing", predictors]
ordered_predictors <- predictors[order(splicing_r, decreasing = TRUE, na.last = TRUE)]
new_order <- c("Splicing", ordered_predictors)

cor_matrix <- cor_matrix[new_order, new_order]

# ============================================================
# 4) DISPLAY NAME MAPPING
# ============================================================

display_names <- c(
    "Splicing" = "Splicing",
    "Acceptor_Splicetransformer" = "SpliceTransformer",
    "Acceptor_SpliceAI" = "SpliceAI",
    "Acceptor_Alphagenome-RAW" = "AlphaGenome (Raw)",
    "Acceptor_Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "Acceptor_MaxEntScan" = "MaxEntScan",
    "Acceptor_NNSplice" = "NNSplice",
    "Acceptor_PSSM" = "PSSM",
    "Acceptor_Spliceator" = "Spliceator",
    "Acceptor_Splicefinder" = "SpliceFinder",
    "Acceptor_OpenspliceAI" = "OpenSpliceAI",
    "Acceptor_GeneSplicer" = "GeneSplicer",
    "Acceptor_Pangolin-RAW" = "Pangolin (Raw)",
    "Acceptor_Pangolin-USAGE" = "Pangolin (Usage)"
)

# ============================================================
# 5) LONG FORMAT + LOWER TRIANGLE (CATHEUS TOP + LEFT)
#    (keep values below diagonal once; no diagonal)
# ============================================================

cor_long <- as.data.frame(cor_matrix) %>%
    rownames_to_column("Var1") %>%
    pivot_longer(-Var1, names_to = "Var2", values_to = "Correlation") %>%
    mutate(
        Var1 = factor(Var1, levels = new_order),
        Var2 = factor(Var2, levels = new_order)
    ) %>%
    filter(as.numeric(Var1) > as.numeric(Var2))

# Color scale rule: anything <= 0 becomes white
cor_long <- cor_long %>%
    mutate(Correlation_plot = ifelse(Correlation > 0, Correlation, 0))

splicing_corr <- cor_long %>%
    filter(Var1 == "Splicing" | Var2 == "Splicing")

predictor_corr <- cor_long %>%
    filter(!(Var1 == "Splicing" | Var2 == "Splicing"))

# ============================================================
# 6) BUILD PLOT
#    KEY FIX: swap axes so triangle is TOP + LEFT catheti
# ============================================================

p <- ggplot() +

    # --- Splicing vs Predictor (RED) ---
    geom_tile(
        data = splicing_corr,
        aes(x = Var2, y = Var1, fill = Correlation_plot)
    ) +
    scale_fill_gradient(
        low = "white",
        high = "#d73027",
        limits = c(0, 1),
        guide = guide_colorbar(
            title = NULL,
            barwidth = 6,
            barheight = 0.4
        )
    ) +

    ggnewscale::new_scale_fill() +

    # --- Predictor vs Predictor (BLUE) ---
    geom_tile(
        data = predictor_corr,
        aes(x = Var2, y = Var1, fill = Correlation_plot)
    ) +
    scale_fill_gradient(
        low = "white",
        high = "#2166ac",
        limits = c(0, 1),
        guide = guide_colorbar(
            title = NULL,
            barwidth = 6,
            barheight = 0.4
        )
    ) +

    # --- Correlation labels ---
    geom_text(
        data = cor_long,
        aes(x = Var2, y = Var1, label = sprintf("%.2f", Correlation)),
        size = 3.5,
        fontface = "bold"
    ) +

    scale_x_discrete(labels = display_names, limits = new_order) +
    scale_y_discrete(labels = display_names, limits = rev(new_order)) +

    coord_fixed() +
    theme_minimal(base_size = 12) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
        axis.text.y = element_text(size = 12, face = "bold"),
        panel.grid = element_blank(),
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.spacing.x = unit(0.3, "cm"),
        plot.margin = margin(2, 2, 2, 2),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA)
    )

# ============================================================
# 7) SAVE (600 DPI TIFF, LZW)
# ============================================================

ggsave(
    filename = paste0(output_prefix, ".tiff"),
    plot = p,
    device = "tiff",
    width = 8.5,
    height = 8.5,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
)

# Display in R-GUI and export additional formats and exact correlation values.
print(p)
ggsave(paste0(output_prefix, ".png"), p, width = 8.5, height = 8.5,
       units = "in", dpi = 300, bg = "white")
ggsave(paste0(output_prefix, ".pdf"), p, device = grDevices::pdf,
       useDingbats = FALSE, width = 8.5, height = 8.5, units = "in", bg = "white")
write_tsv(as.data.frame(cor_matrix) %>% rownames_to_column("Predictor"),
          paste0(output_prefix, "_correlations.tsv"), na = "NA")
complete_matrix <- as.matrix(!is.na(df_corr[, new_order]))
pairwise_n <- crossprod(complete_matrix)
write_tsv(as.data.frame(pairwise_n) %>% rownames_to_column("Predictor"),
          paste0(output_prefix, "_pairwise_n.tsv"))
pearson_order <- tibble(
    Predictor = ordered_predictors,
    Display_name = unname(display_names[ordered_predictors]),
    Pearson_r = unname(cor_matrix["Splicing", ordered_predictors]),
    Pairwise_n = as.integer(pairwise_n["Splicing", ordered_predictors])
)
write_tsv(pearson_order, paste0(output_prefix, "_Pearson_panel_order.tsv"), na = "NA")
writeLines(c(
    paste0("Input: ", normalizePath(infile)),
    "Outcome: position-level experimentally observed acceptor splice-site usage (Splicing).",
    "Thirteen score columns, including Pangolin Raw and Usage. Pearson correlations use pairwise complete observations.",
    "Predictor order is descending signed Pearson r with acceptor usage. Undefined correlations appear last.",
    "Pangolin roles were assigned upstream by GT/AG compatibility and higher original mean PSSM at shared coordinates.",
    "Assigned-out Pangolin zeros are retained in all correlations; no scores or outcomes are transformed.",
    "Red cells: score versus experimental usage; blue cells: predictor versus predictor.",
    "The original colour rule is retained: correlations <=0 are coloured white; printed values retain their sign.",
    "Missing correlations are not converted to zero and use ggplot2's default missing fill.",
    "Figure size increased from 7x7 to 8.5x8.5 inches for the additional predictors.",
    "MOH194 input contains AG candidates at positions 71–1027 from the reads50 subset."
), paste0(output_prefix, "_Analysis_notes.txt"))
print(pearson_order, n = Inf)
message("Done. Files saved in: ", getwd(), "; prefix: ", output_prefix)
