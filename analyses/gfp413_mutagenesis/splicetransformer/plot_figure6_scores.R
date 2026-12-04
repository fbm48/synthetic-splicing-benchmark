# Figure 6 SpliceTransformer score plots for GFP413.

# Shared axes for all absolute donor and acceptor score panels.
# Keep the two score types separate; zero is the exact lower boundary.
axis_summary <- readr::read_tsv("GFP413_splicingScores_change.txt", show_col_types = FALSE)
axis_wt <- readr::read_tsv("wtGFP413_scores.tsv", show_col_types = FALSE)
get_reference_wt <- function(position, column) {
    x <- axis_wt[[column]][axis_wt$Position == position]
    if (length(x) != 1L || !is.finite(x))
        stop(sprintf("Expected one finite WT %s score at position %s", column, position))
    x
}
wt_donor_reference <- get_reference_wt(236, "score_Donor")
wt_acceptor_reference <- get_reference_wt(455, "score_Acceptor")
get_absolute_axis <- function(scores, wt_score, label) {
    scores <- scores[is.finite(scores)]
    if (!length(scores) || any(scores < 0) || wt_score < 0)
        stop(sprintf("Cannot make a 0-based absolute axis for %s", label))
    c(0, max(c(scores, wt_score)) * 1.02)
}
donor_absolute_ylim <- get_absolute_axis(
    axis_summary$Donor_Position_236, wt_donor_reference, "donor")
acceptor_absolute_ylim <- get_absolute_axis(
    axis_summary$Acceptor_Position_455, wt_acceptor_reference, "acceptor")

# Report any points that the requested reference-derived common scale clips.
check_absolute_range <- function(scores, ylim, label) {
    n <- sum(is.finite(scores) & (scores < ylim[1] | scores > ylim[2]))
    if (n) warning(sprintf("%s: %d point(s) outside shared absolute y axis [%.4g, %.4g]",
                           label, n, ylim[1], ylim[2]), call. = FALSE)
}

#To plot the ABSOLUTE SCORES in scores at DONOR_236 depending on the mutation:

library(tidyverse)

################################################################################
# LOAD DATA
################################################################################
df <- read_tsv("GFP413_splicingScores_change.txt")

df <- df %>%
    filter(is.finite(Donor_Position_236))

################################################################################
# COLORS (same palette)
################################################################################
base_colors <- c(
    "A" = "blue",
    "C" = "red",
    "G" = "green3",
    "T" = "gold"
)

################################################################################
# LOAD WT
################################################################################
wt <- read_tsv("wtGFP413_scores.tsv")

wt_Donor_236 <- wt %>%
    filter(Position == 236) %>%
    pull(score_Donor)

################################################################################
# Shared reference-derived absolute axis
check_absolute_range(df$Donor_Position_236, donor_absolute_ylim, "Donor 236")

################################################################################
# PLOT
################################################################################
p_donor <- ggplot(df, aes(x = Mutated_Pos, y = Donor_Position_236)) +

    # --- SHADED REGION (same as acceptor)
    annotate(
        "rect",
        xmin = 236, xmax = 455,
        ymin = -Inf, ymax = Inf,
        fill = "grey85",
        alpha = 0.4
    ) +

    # --- VERTICAL LINES
    geom_vline(xintercept = 236, color = "#cc6666", linewidth = 0.7) +
    geom_vline(xintercept = 455, color = "#5c6fe6", linewidth = 0.7) +

    # --- WT REFERENCE LINE
    geom_hline(
        yintercept = wt_Donor_236,
        linetype = "dotted",
        color = "grey20",
        linewidth = 1.2
    ) +

    # --- POINTS
    geom_point(
        aes(color = Mutated_base),
        size = 1.6,
        alpha = 0.75,
        position = position_jitter(width = 0.2)
    ) +

    scale_color_manual(values = base_colors) +

    scale_x_continuous(
        breaks = seq(0, 1050, by = 100),
        limits = c(1, 1047)
    ) +

    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = donor_absolute_ylim) +

    labs(
        title = "Absolute Donor Strength at Position 236 Across Mutations",
        x = "Mutated Position",
        y = "Donor Score (Position 236)",
        color = "Base"
    ) +

    theme_minimal(base_size = 15) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),

        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()
    )

################################################################################
# SAVE
################################################################################
ggsave(
    "GFP413_Donor236_absolute_scores.png",
    p_donor,
    width = 12,
    height = 5,
    dpi = 300
)

#To plot the ABSOLUTE SCORES at ACCEPTOR_455 depending on the mutation:
#####################################################################################

library(tidyverse)

################################################################################
# LOAD DATA
################################################################################
df <- read_tsv("GFP413_splicingScores_change.txt")

df <- df %>%
    filter(is.finite(Acceptor_Position_455))

################################################################################
# COLORS
################################################################################
base_colors <- c(
    "A" = "blue",
    "C" = "red",
    "G" = "green3",
    "T" = "gold"
)

################################################################################
# LOAD WT (updated filename as you said)
################################################################################
wt <- read_tsv("wtGFP413_scores.tsv")

wt_Acceptor_455 <- wt %>%
    filter(Position == 455) %>%
    pull(score_Acceptor)

################################################################################
# Shared reference-derived absolute axis
check_absolute_range(df$Acceptor_Position_455, acceptor_absolute_ylim, "Acceptor 455")

################################################################################
# PLOT
################################################################################
p_acceptor <- ggplot(df, aes(x = Mutated_Pos, y = Acceptor_Position_455)) +

    # --- SHADED REGION (between donor and acceptor)
    annotate(
        "rect",
        xmin = 236, xmax = 455,
        ymin = -Inf, ymax = Inf,
        fill = "grey85",
        alpha = 0.4
    ) +

    # --- VERTICAL LINES
    geom_vline(xintercept = 236, color = "#cc6666", linewidth = 0.7) +
    geom_vline(xintercept = 455, color = "#5c6fe6", linewidth = 0.7) +

    # --- WT REFERENCE LINE (absolute value now)
    geom_hline(
        yintercept = wt_Acceptor_455,
        linetype = "dotted",
        color = "grey20",
        linewidth = 1.2
    ) +

    # --- POINTS
    geom_point(
        aes(color = Mutated_base),
        size = 1.6,
        alpha = 0.75,
        position = position_jitter(width = 0.2)
    ) +

    scale_color_manual(values = base_colors) +

    scale_x_continuous(
        breaks = seq(0, 1050, by = 100),
        limits = c(1, 1047)
    ) +

    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = acceptor_absolute_ylim) +

    labs(
        title = "Absolute Acceptor Strength at Position 455 Across Mutations",
        x = "Mutated Position",
        y = "Acceptor Score (Position 455)",
        color = "Base"
    ) +

    theme_minimal(base_size = 15) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),

        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()
    )

################################################################################
# SAVE
################################################################################
ggsave(
    "GFP413_Acceptor455_absolute_scores.png",
    p_acceptor,
    width = 12,
    height = 5,
    dpi = 300
)

# To plot the MAXIMUM DONOR SCORE ACCROSS ALL MUTANT, PER POSITION:

library(tidyverse)

################################################################################
# LOAD DATA
################################################################################
df <- read_tsv("GFP413_splicingScores_change.txt")

df <- df %>%
    filter(is.finite(Max_Donor))

################################################################################
# COLORS (same palette)
################################################################################
base_colors <- c(
    "A" = "blue",
    "C" = "red",
    "G" = "green3",
    "T" = "gold"
)

################################################################################
# LOAD WT
################################################################################
wt <- read_tsv("wtGFP413_scores.tsv")

wt_Max_Donor <- max(wt$score_Donor, na.rm = TRUE)

################################################################################
# Shared reference-derived absolute axis
check_absolute_range(df$Max_Donor, donor_absolute_ylim, "Max donor")

################################################################################
# PLOT
################################################################################
p_max_donor <- ggplot(df, aes(x = Mutated_Pos, y = Max_Donor)) +

    # --- SHADED REGION (same as other plots)
    annotate(
        "rect",
        xmin = 236, xmax = 455,
        ymin = -Inf, ymax = Inf,
        fill = "grey85",
        alpha = 0.4
    ) +

    # --- VERTICAL LINES
    geom_vline(xintercept = 236, color = "#cc6666", linewidth = 0.7) +
    geom_vline(xintercept = 455, color = "#5c6fe6", linewidth = 0.7) +

    # --- WT SCORE AT DONOR 236
    geom_hline(
        yintercept = wt_donor_reference,
        linetype = "dotted",
        color = "grey20",
        linewidth = 1.2
    ) +

    # --- POINTS
    geom_point(
        aes(color = Mutated_base),
        size = 1.6,
        alpha = 0.75,
        position = position_jitter(width = 0.2)
    ) +

    scale_color_manual(values = base_colors) +

    scale_x_continuous(
        breaks = seq(0, 1050, by = 100),
        limits = c(1, 1047)
    ) +

    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = donor_absolute_ylim) +

    labs(
        title = "Maximum Donor Strength Across Mutations",
        x = "Mutated Position",
        y = "Maximum Donor Score",
        color = "Base"
    ) +

    theme_minimal(base_size = 15) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),

        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()
    )

################################################################################
# SAVE
################################################################################
ggsave(
    "GFP413_MaxDonor_absolute_scores.png",
    p_max_donor,
    width = 12,
    height = 5,
    dpi = 300
)

# To plot the MAXIMUM ACCEPTOR SCORE ACCROSS ALL MUTANT, PER POSITION:

library(tidyverse)

################################################################################
# LOAD DATA
################################################################################
df <- read_tsv("GFP413_splicingScores_change.txt")

df <- df %>%
    filter(is.finite(Max_Acceptor))

################################################################################
# COLORS (same palette)
################################################################################
base_colors <- c(
    "A" = "blue",
    "C" = "red",
    "G" = "green3",
    "T" = "gold"
)

################################################################################
# LOAD WT
################################################################################
wt <- read_tsv("wtGFP413_scores.tsv")

wt_Max_Acceptor <- max(wt$score_Acceptor, na.rm = TRUE)

################################################################################
# Shared reference-derived absolute axis
check_absolute_range(df$Max_Acceptor, acceptor_absolute_ylim, "Max acceptor")

################################################################################
# PLOT
################################################################################
p_max_acceptor <- ggplot(df, aes(x = Mutated_Pos, y = Max_Acceptor)) +

    # --- SHADED REGION (same as other plots)
    annotate(
        "rect",
        xmin = 236, xmax = 455,
        ymin = -Inf, ymax = Inf,
        fill = "grey85",
        alpha = 0.4
    ) +

    # --- VERTICAL LINES
    geom_vline(xintercept = 236, color = "#cc6666", linewidth = 0.7) +
    geom_vline(xintercept = 455, color = "#5c6fe6", linewidth = 0.7) +

    # --- WT SCORE AT ACCEPTOR 455
    geom_hline(
        yintercept = wt_acceptor_reference,
        linetype = "dotted",
        color = "grey20",
        linewidth = 1.2
    ) +

    # --- POINTS
    geom_point(
        aes(color = Mutated_base),
        size = 1.6,
        alpha = 0.75,
        position = position_jitter(width = 0.2)
    ) +

    scale_color_manual(values = base_colors) +

    scale_x_continuous(
        breaks = seq(0, 1050, by = 100),
        limits = c(1, 1047)
    ) +

    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = acceptor_absolute_ylim) +

    labs(
        title = "Maximum Acceptor Strength Across Mutations",
        x = "Mutated Position",
        y = "Maximum Acceptor Score",
        color = "Base"
    ) +

    theme_minimal(base_size = 15) +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"),

        panel.grid.major = element_line(color = "grey90"),
        panel.grid.minor = element_blank()
    )

################################################################################
# SAVE
################################################################################
ggsave(
    "GFP413_MaxAcceptor_absolute_scores.png",
    p_max_acceptor,
    width = 12,
    height = 5,
    dpi = 300
)

# TO PRODUCE THE GRAPH WITH THE NEW DOMINANT DONORS (WITHOUT LEGEND)                                                                                                                    #
########################################################################################################################################################################################

library(tidyverse)
library(ggrepel)

################################################################################
# INPUT FILES
################################################################################
summary_file <- "GFP413_splicingScores_change.txt"
raw_file     <- "mutGFP413_scores.tsv"

################################################################################
# LOAD DATA
################################################################################
df  <- read_tsv(summary_file)
raw <- read_tsv(raw_file)

################################################################################
# COLORS
################################################################################
base_colors <- c(
    "A" = "blue",
    "C" = "red",
    "G" = "green3",
    "T" = "gold"
)

################################################################################
# COMPUTE MAX DONOR POSITION + SCORE
################################################################################
max_pos <- raw %>%
    group_by(BC, Mutated_Pos, Mutated_base) %>%
    slice_max(order_by = score_Donor, n = 1, with_ties = FALSE) %>%
    mutate(Max_Donor_no_reference = score_Donor) %>%
    select(
        BC,
        Mutated_Pos,
        Mutated_base,
        Max_Donor_Position = Position,
        Max_Donor_no_reference
    )

################################################################################
# MERGE + COMPUTE DELTA
################################################################################
df <- df %>%
    left_join(max_pos, by = c("BC", "Mutated_Pos", "Mutated_base")) %>%
    filter(is.finite(Max_Donor_no_reference), is.finite(Donor_Position_236)) %>%
    mutate(delta_donor = Max_Donor_no_reference - Donor_Position_236)

################################################################################
# CAP VALUES
################################################################################
df <- df %>%
    mutate(delta_donor_capped = pmin(delta_donor, 0.8))

################################################################################
# GLOBAL SIZE SCALE (IMPORTANT FIX)
################################################################################
size_limits <- range(df$delta_donor_capped, na.rm = TRUE)

# ABSOLUTE DATA
################################################################################
df_newmax <- df %>%
    filter(delta_donor > 0, Max_Donor_Position != 236)

df_labels_newmax <- df_newmax %>%
    slice_max(Max_Donor_no_reference, n = 30)

################################################################################
# PLOT 2 — ABSOLUTE
################################################################################
check_absolute_range(df_newmax$Max_Donor_no_reference, donor_absolute_ylim, "New donor sites")
p_absolute <- ggplot() +

    annotate(
        "rect",
        xmin = 236, xmax = 455,
        ymin = -Inf, ymax = Inf,
        fill = "grey85",
        alpha = 0.4
    ) +

    geom_vline(xintercept = 236, color = "#cc6666", linewidth = 0.7) +
    geom_vline(xintercept = 455, color = "#5c6fe6", linewidth = 0.7) +

    geom_hline(yintercept = wt_donor_reference, linetype = "dotted", color = "grey20", linewidth = 1.2) +

    geom_point(
        data = df_newmax,
        aes(
            x = Mutated_Pos,
            y = Max_Donor_no_reference,
            color = Mutated_base,
            size = delta_donor_capped
        ),
        alpha = 0.9,
        position = position_jitter(width = 0.2)
    ) +

    geom_text_repel(
        data = df_labels_newmax,
        aes(x = Mutated_Pos, y = Max_Donor_no_reference, label = Max_Donor_Position),
        size = 3,
        max.overlaps = 100,
        segment.color = "grey50"
    ) +

    scale_color_manual(values = base_colors) +

    scale_size_continuous(
        limits = c(0, 0.8),
        range = c(0.5, 4),
        name = "Δ Donor\n(New - 236)"
    ) +
    guides(size = "none") +

    scale_x_continuous(
        breaks = seq(0, 1050, by = 100),
        limits = c(1, 1047)
    ) +

    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = donor_absolute_ylim) +

    labs(
        title = "Absolute Strength of Newly Created Donor Sites",
        x = "Mutated Position",
        y = "Donor Score",
        color = "Base"
    ) +

    theme_minimal(base_size = 15) +
    theme(axis.title = element_text(face = "bold"))

################################################################################
# SAVE ABSOLUTE
################################################################################
ggsave(
    str_replace(summary_file, "_splicingScores_change.txt", "_DonorAbsolute_plot_noleg.png"),
    p_absolute,
    width = 12,
    height = 5,
    dpi = 300
)

# TO PRODUCE THE GRAPH WITH THE NEW DOMINANT ACCEPTOR (WITHOUT LEGEND)                                                                                                                    #
#######################################################################################################################################################################################


#############################################################################################
# SAME CALCULATION FOR ACCEPTOR                                                             #
#############################################################################################

library(tidyverse)
library(ggrepel)

################################################################################
# INPUT FILES
################################################################################
summary_file <- "GFP413_splicingScores_change.txt"
raw_file     <- "mutGFP413_scores.tsv"

################################################################################
# LOAD DATA
################################################################################
df  <- read_tsv(summary_file)
raw <- read_tsv(raw_file)

################################################################################
# COLORS
################################################################################
base_colors <- c(
    "A" = "blue",
    "C" = "red",
    "G" = "green3",
    "T" = "gold"
)

################################################################################
# COMPUTE MAX ACCEPTOR POSITION + SCORE
################################################################################
max_pos <- raw %>%
    group_by(BC, Mutated_Pos, Mutated_base) %>%
    slice_max(order_by = score_Acceptor, n = 1, with_ties = FALSE) %>%
    mutate(Max_Acceptor_no_reference = score_Acceptor) %>%
    select(
        BC,
        Mutated_Pos,
        Mutated_base,
        Max_Acceptor_Position = Position,
        Max_Acceptor_no_reference
    )

################################################################################
# MERGE + COMPUTE DELTA
################################################################################
df <- df %>%
    left_join(max_pos, by = c("BC", "Mutated_Pos", "Mutated_base")) %>%
    filter(is.finite(Max_Acceptor_no_reference), is.finite(Acceptor_Position_455)) %>%
    mutate(delta_acceptor = Max_Acceptor_no_reference - Acceptor_Position_455)

################################################################################
# CAP VALUES
################################################################################
df <- df %>%
    mutate(delta_acceptor_capped = pmin(delta_acceptor, 0.8))

################################################################################
# GLOBAL SIZE SCALE (KEY FIX)
################################################################################
size_limits <- range(df$delta_acceptor_capped, na.rm = TRUE)

################################################################################
# ABSOLUTE DATA
################################################################################
df_newmax <- df %>%
    filter(delta_acceptor > 0, Max_Acceptor_Position != 455)

df_labels_newmax <- df_newmax %>%
    slice_max(Max_Acceptor_no_reference, n = 30)

################################################################################
# PLOT 2 — ABSOLUTE MAX ACCEPTOR
################################################################################
check_absolute_range(df_newmax$Max_Acceptor_no_reference, acceptor_absolute_ylim, "New acceptor sites")
p_absolute <- ggplot() +

    annotate(
        "rect",
        xmin = 236, xmax = 455,
        ymin = -Inf, ymax = Inf,
        fill = "grey85",
        alpha = 0.4
    ) +

    geom_vline(xintercept = 236, color = "#cc6666", linewidth = 0.7) +
    geom_vline(xintercept = 455, color = "#5c6fe6", linewidth = 0.7) +

    geom_hline(yintercept = wt_acceptor_reference, linetype = "dotted", color = "grey20", linewidth = 1.2) +

    geom_point(
        data = df_newmax,
        aes(
            x = Mutated_Pos,
            y = Max_Acceptor_no_reference,
            color = Mutated_base,
            size = delta_acceptor_capped
        ),
        alpha = 0.9,
        position = position_jitter(width = 0.2)
    ) +

    geom_text_repel(
        data = df_labels_newmax,
        aes(
            x = Mutated_Pos,
            y = Max_Acceptor_no_reference,
            label = Max_Acceptor_Position
        ),
        size = 3,
        max.overlaps = 100,
        segment.color = "grey50"
    ) +

    scale_color_manual(values = base_colors) +

    scale_size_continuous(
        limits = c(0, 0.8),
        range = c(0.5, 4),
        name = "Δ Acceptor\n(New - 455)"
    ) +

    guides(size = "none") +

    scale_x_continuous(
        breaks = seq(0, 1050, by = 100),
        limits = c(1, 1047)
    ) +

    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = acceptor_absolute_ylim) +

    labs(
        title = "Absolute Strength of Newly Created Acceptor Sites",
        x = "Mutated Position",
        y = "Acceptor Score",
        color = "Base"
    ) +

    theme_minimal(base_size = 15) +
    theme(axis.title = element_text(face = "bold"))

################################################################################
# SAVE ABSOLUTE
################################################################################
ggsave(
    str_replace(summary_file, "_splicingScores_change.txt", "_AcceptorAbsolute_plot_nolegend.png"),
    p_absolute,
    width = 12,
    height = 5,
    dpi = 300
)
