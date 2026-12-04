#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript plot_supplementary_figure26.R INPUT_DIR NEW_OUTPUT_DIR")
}
input_dir <- args[[1L]]
output_dir <- args[[2L]]

read_scores <- function(name) {
    read_tsv(file.path(input_dir, name), show_col_types = FALSE)
}

scores <- read_scores("GFP413_splicingScores_change.txt")
wild_type <- read_scores("wtGFP413_scores.tsv")
mutants <- read_scores("mutGFP413_scores.tsv")
mutation_key <- c("BC", "Mutated_Pos", "Mutated_base")

if (nrow(scores) != 3141L || anyDuplicated(scores[mutation_key]) ||
    nrow(wild_type) != 1047L || !setequal(wild_type$Position, seq_len(1047L)) ||
    nrow(mutants) != 3141L * 1047L) {
    stop("Unexpected number of substitutions or scored positions.")
}

base_colours <- c(A = "blue", C = "red", G = "green3", T = "gold")
shade_sites <- list(
    annotate("rect", xmin = 236, xmax = 455, ymin = -Inf, ymax = Inf,
             fill = "grey85", alpha = 0.4),
    geom_vline(xintercept = 236, colour = "#cc6666", linewidth = 0.7),
    geom_vline(xintercept = 455, colour = "#5c6fe6", linewidth = 0.7)
)

prepare_site <- function(site, reference_position) {
    score_column <- paste0("score_", site)
    fixed_column <- paste0(site, "_Position_", reference_position)
    maximum_column <- paste0("Max_", site)

    maxima <- mutants |>
        group_by(across(all_of(mutation_key))) |>
        slice_max(order_by = .data[[score_column]], n = 1, with_ties = FALSE) |>
        ungroup() |>
        select(all_of(mutation_key), Best_position = Position,
               Best_score = all_of(score_column))

    data <- left_join(scores, maxima, by = mutation_key, relationship = "one-to-one")
    if (nrow(maxima) != nrow(scores) || any(!is.finite(data$Best_score)) ||
        any(!is.finite(data[[fixed_column]])) ||
        !isTRUE(all.equal(data$Best_score, data[[maximum_column]], tolerance = 0))) {
        stop(site, " maxima recomputed from the position scores differ from the summary.")
    }
    data <- data |>
        mutate(Reference_score = .data[[fixed_column]], Delta = Best_score - Reference_score)
    list(
        data = data,
        wild_type_fixed = wild_type[[score_column]][wild_type$Position == reference_position],
        wild_type_max = max(wild_type[[score_column]]),
        alternatives = filter(data, Delta > 0, Best_position != reference_position)
    )
}

sites <- list(Donor = prepare_site("Donor", 236L), Acceptor = prepare_site("Acceptor", 455L))

expected_alternatives <- c(Donor = 11L, Acceptor = 43L)
alternative_counts <- vapply(sites, function(site) nrow(site$alternatives), integer(1L))
if (!identical(alternative_counts, expected_alternatives) ||
    !28L %in% sites$Acceptor$alternatives$Best_position) {
    stop("Unexpected number or position of alternative dominant sites.")
}

if (!dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) {
    stop("Could not create a new output directory: ", output_dir)
}

save_panel <- function(plot, prefix) {
    ggsave(file.path(output_dir, paste0(prefix, ".png")), plot,
           width = 12, height = 5, dpi = 300)
}

for (site in names(sites)) {
    input <- sites[[site]]
    reference_position <- if (site == "Donor") 236L else 455L
    upper <- 1.02 * max(input$data$Best_score, input$data$Reference_score,
                        input$wild_type_fixed, input$wild_type_max)
    style <- list(
        scale_x_continuous(breaks = seq(0, 1050, by = 100)),
        scale_y_continuous(expand = expansion(mult = 0)),
        coord_cartesian(xlim = c(1, 1047), ylim = c(0, upper)),
        scale_colour_manual(values = base_colours),
        labs(x = "Mutated Position", colour = "Base"),
        theme_minimal(base_size = 15),
        theme(axis.title = element_text(face = "bold"))
    )
    baseline <- function(score) {
        geom_hline(yintercept = score, linetype = "dotted",
                   colour = "grey20", linewidth = 1.2)
    }

    plot <- ggplot(input$data, aes(Mutated_Pos, Reference_score)) +
        shade_sites + baseline(input$wild_type_fixed) +
        geom_point(aes(colour = Mutated_base), alpha = 0.9,
                   position = position_jitter(width = 0.2, height = 0, seed = 26)) +
        labs(y = sprintf("%s Score (Position %d)", site, reference_position)) + style
    save_panel(plot, sprintf("GFP413_%s%d_absolute_scores", site, reference_position))

    plot <- ggplot(input$data, aes(Mutated_Pos, Best_score)) +
        shade_sites + baseline(input$wild_type_max) +
        geom_point(aes(colour = Mutated_base), alpha = 0.9,
                   position = position_jitter(width = 0.2, height = 0, seed = 26)) +
        labs(y = sprintf("Maximum %s Score", site)) + style
    save_panel(plot, sprintf("GFP413_Max%s_absolute_scores", site))

    alternatives <- input$alternatives |>
        mutate(Plot_size = pmin(Delta, 0.8))
    labels <- slice_max(alternatives, Best_score, n = 30)
    plot <- ggplot(alternatives, aes(Mutated_Pos, Best_score)) +
        shade_sites + baseline(input$wild_type_fixed) +
        geom_point(aes(colour = Mutated_base, size = Plot_size), alpha = 0.9,
                   position = position_jitter(width = 0.2, height = 0, seed = 26)) +
        geom_text_repel(data = labels, aes(label = Best_position),
                        size = 3, max.overlaps = 100, segment.color = "grey50", seed = 26) +
        scale_size_continuous(limits = c(0, 0.8), breaks = seq(0, 0.8, by = 0.2),
                              range = c(0.5, 4),
                              name = sprintf("Δ %s\n(New - %d)", site, reference_position)) +
        labs(title = paste("New dominant", tolower(site), "sites"), y = paste(site, "Score")) +
        style
    save_panel(plot, sprintf("GFP413_%sAbsolute_plot", site))

    write_tsv(
        select(alternatives, all_of(mutation_key), Best_position, Best_score, Reference_score, Delta),
        file.path(output_dir, sprintf("GFP413_%s_alternative_sites.tsv", site))
    )
}
message("PASS: all 3,141 donor and acceptor maxima match the archived summary.")
message("PASS: 11 alternative donors, 43 alternative acceptors, including acceptor position 28.")
