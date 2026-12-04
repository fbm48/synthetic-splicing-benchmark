#!/usr/bin/env Rscript

# Shared GFP413 logo plots from archived SpliceTransformer or AlphaGenome score tables.
suppressPackageStartupMessages({
    library(tidyverse)
    library(ggseqlogo)
})

if (interactive()) {
    input_dir <- getwd()
    output_dir <- tempfile("GFP413_logos_", tmpdir = input_dir)
} else {
    args <- commandArgs(trailingOnly = TRUE)
    if (length(args) != 2L) {
        stop("Usage: Rscript plot_gfp413_final_logos.R <score-table-directory> <new-output-directory>")
    }
    input_dir <- args[[1L]]
    output_dir <- args[[2L]]
}

inputs <- file.path(input_dir, c("summed_up_Donor_236_scores.tsv", "summed_up_Acceptor_455.tsv"))
if (!all(file.exists(inputs))) {
    stop("Missing score tables: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
}
if (!dir.create(output_dir, showWarnings = FALSE)) {
    stop("Could not create a new output directory: ", output_dir)
}

############################################################################################################
#FOR LOGO (DONOR) - SIZE REPRESENTATION OF FULL SCORES                                                     #
############################################################################################################


###############################################################################
# LOAD TABLE
###############################################################################
df <- read_tsv(file.path(input_dir, "summed_up_Donor_236_scores.tsv"), show_col_types = FALSE)

###############################################################################
# FILTER REGION 226-246
###############################################################################
df_region <- df %>%
    filter(Mutated_Pos >= 226, Mutated_Pos <= 246) %>%
    select(Mutated_Pos, A, C, G, T)

if (nrow(df_region) == 0) {
    stop("No positions found in range 226-246")
}

###############################################################################
# BUILD MATRIX FOR ggseqlogo
###############################################################################
mat <- df_region %>%
    column_to_rownames("Mutated_Pos") %>%
    as.matrix()

# transpose so rows = bases, cols = positions
mat <- t(mat)

###############################################################################
# NORMALIZE COLUMNS TO SUM = 1
###############################################################################
mat <- apply(mat, 2, function(x) {
    s <- sum(x, na.rm = TRUE)
    if (s == 0) {
        rep(0, length(x))
    } else {
        x / s
    }
})

mat <- as.matrix(mat)

###############################################################################
# SET NAMES
###############################################################################
rownames(mat) <- c("A", "C", "G", "T")
colnames(mat) <- df_region$Mutated_Pos

###############################################################################
# PLOT LOGO (FIXED AXIS)
###############################################################################
p <- ggseqlogo(mat, method = "custom", seq_type = "dna") +

    # 🔥 THIS IS THE KEY PART
    scale_x_continuous(
        breaks = seq_len(ncol(mat)),                # 1..N internal
        labels = colnames(mat)                      # real positions (226–246)
    ) +

    theme_minimal(base_size = 14) +
    labs(
        title = "Donor 236 functional logo (positions 226-246)",
        x = "Position",
        y = "Normalized score"
    ) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),

        # 🔥 horizontal labels
        axis.text.x = element_text(angle = 0, hjust = 0.5)
    )

if (interactive()) print(p)

###############################################################################
# SAVE
###############################################################################
ggsave(file.path(output_dir, "Donor236_logo_226_246.png"), p, width = 10, height = 4, dpi = 300)
ggsave(file.path(output_dir, "Donor236_logo_226_246.pdf"), p, width = 10, height = 4)


############################################################################################################
# FOR LOGO - SIZE REPRESENTATION OF FULL SCORES
# Input dataset: summed_up_Donor_236_scores.tsv
# Window: 425-465
############################################################################################################


###############################################################################
# LOAD TABLE
###############################################################################
df <- read_tsv(file.path(input_dir, "summed_up_Donor_236_scores.tsv"), show_col_types = FALSE)

###############################################################################
# FILTER REGION 425-465
###############################################################################
df_region <- df %>%
    filter(Mutated_Pos >= 425, Mutated_Pos <= 465) %>%
    select(Mutated_Pos, A, C, G, T)

if (nrow(df_region) == 0) {
    stop("No positions found in range 425-465")
}

###############################################################################
# BUILD MATRIX FOR ggseqlogo
###############################################################################
mat <- df_region %>%
    column_to_rownames("Mutated_Pos") %>%
    as.matrix()

# transpose → rows = bases, cols = positions
mat <- t(mat)

###############################################################################
# NORMALIZE COLUMNS TO SUM = 1
###############################################################################
mat <- apply(mat, 2, function(x) {
    s <- sum(x, na.rm = TRUE)
    if (s == 0) {
        rep(0, length(x))
    } else {
        x / s
    }
})

mat <- as.matrix(mat)

###############################################################################
# SET NAMES
###############################################################################
rownames(mat) <- c("A", "C", "G", "T")
colnames(mat) <- df_region$Mutated_Pos

###############################################################################
# PLOT
###############################################################################
p <- ggseqlogo(mat, method = "custom", seq_type = "dna") +

    scale_x_continuous(
        breaks = seq_len(ncol(mat)),
        labels = colnames(mat)
    ) +

    theme_minimal(base_size = 14) +
    labs(
        title = "Functional logo (positions 425-465)",
        x = "Position",
        y = "Normalized score"
    ) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 0, hjust = 0.5)
    )

if (interactive()) print(p)

###############################################################################
# SAVE
###############################################################################
ggsave(file.path(output_dir, "Donor236_logo_425_465.png"), p, width = 12, height = 4, dpi = 300)
ggsave(file.path(output_dir, "Donor236_logo_425_465.pdf"), p, width = 12, height = 4)


################################################################################################################
################################################################################################################



############################################################################################################
#FOR LOGO (ACCEPTOR) - SIZE REPRESENTATION OF FULL SCORES                                                     #
############################################################################################################

###############################################################################
# LOAD TABLE
###############################################################################
df <- read_tsv(file.path(input_dir, "summed_up_Acceptor_455.tsv"), show_col_types = FALSE)

###############################################################################
# FILTER REGION 425-465
###############################################################################
df_region <- df %>%
    filter(Mutated_Pos >= 425, Mutated_Pos <= 465) %>%
    select(Mutated_Pos, A, C, G, T)

if (nrow(df_region) == 0) {
    stop("No positions found in range 425-465")
}

###############################################################################
# BUILD MATRIX FOR ggseqlogo
###############################################################################
mat <- df_region %>%
    column_to_rownames("Mutated_Pos") %>%
    as.matrix()

# transpose → rows = bases, cols = positions
mat <- t(mat)

###############################################################################
# NORMALIZE COLUMNS TO SUM = 1
###############################################################################
mat <- apply(mat, 2, function(x) {
    s <- sum(x, na.rm = TRUE)
    if (s == 0) {
        rep(0, length(x))
    } else {
        x / s
    }
})

mat <- as.matrix(mat)

###############################################################################
# SET NAMES
###############################################################################
rownames(mat) <- c("A", "C", "G", "T")
colnames(mat) <- df_region$Mutated_Pos

###############################################################################
# PLOT
###############################################################################
p <- ggseqlogo(mat, method = "custom", seq_type = "dna") +

    scale_x_continuous(
        breaks = seq_len(ncol(mat)),
        labels = colnames(mat)
    ) +

    theme_minimal(base_size = 14) +
    labs(
        title = "Acceptor 455 functional logo (positions 425-465)",
        x = "Position",
        y = "Normalized score"
    ) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 0, hjust = 0.5)
    )

if (interactive()) print(p)

###############################################################################
# SAVE
###############################################################################
ggsave(file.path(output_dir, "Acceptor455_logo_425_465.png"), p, width = 12, height = 4, dpi = 300)
ggsave(file.path(output_dir, "Acceptor455_logo_425_465.pdf"), p, width = 12, height = 4)




############################################################################################################
# FOR LOGO (ACCEPTOR) - SIZE REPRESENTATION OF FULL SCORES
# Window: 226-246
############################################################################################################


###############################################################################
# LOAD TABLE
###############################################################################
df <- read_tsv(file.path(input_dir, "summed_up_Acceptor_455.tsv"), show_col_types = FALSE)

###############################################################################
# FILTER REGION 226-246
###############################################################################
df_region <- df %>%
    filter(Mutated_Pos >= 226, Mutated_Pos <= 246) %>%
    select(Mutated_Pos, A, C, G, T)

if (nrow(df_region) == 0) {
    stop("No positions found in range 226-246")
}

###############################################################################
# BUILD MATRIX FOR ggseqlogo
###############################################################################
mat <- df_region %>%
    column_to_rownames("Mutated_Pos") %>%
    as.matrix()

# transpose so rows = bases, cols = positions
mat <- t(mat)

###############################################################################
# NORMALIZE COLUMNS TO SUM = 1
###############################################################################
mat <- apply(mat, 2, function(x) {
    s <- sum(x, na.rm = TRUE)
    if (s == 0) {
        rep(0, length(x))
    } else {
        x / s
    }
})

mat <- as.matrix(mat)

###############################################################################
# SET NAMES
###############################################################################
rownames(mat) <- c("A", "C", "G", "T")
colnames(mat) <- df_region$Mutated_Pos

###############################################################################
# PLOT LOGO
###############################################################################
p <- ggseqlogo(mat, method = "custom", seq_type = "dna") +

    scale_x_continuous(
        breaks = seq_len(ncol(mat)),
        labels = colnames(mat)
    ) +

    theme_minimal(base_size = 14) +
    labs(
        title = "Acceptor 455 functional logo (positions 226-246)",
        x = "Position",
        y = "Normalized score"
    ) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 0, hjust = 0.5)
    )

if (interactive()) print(p)

###############################################################################
# SAVE
###############################################################################
ggsave(file.path(output_dir, "Acceptor455_logo_226_246.png"), p, width = 10, height = 4, dpi = 300)
ggsave(file.path(output_dir, "Acceptor455_logo_226_246.pdf"), p, width = 10, height = 4)

message("GFP413 logos written to: ", normalizePath(output_dir))
