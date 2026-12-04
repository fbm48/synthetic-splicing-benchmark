suppressPackageStartupMessages({
    library(tidyverse)
    library(readr)
})

# Run from the folder containing the donor TSV:
#   Rscript GFP023_Pearson_WideRange_Pangolin.R
# Optionally pass the acceptor TSV to use the same family order in both plots:
#   Rscript GFP023_Pearson_WideRange_Pangolin.R Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.tsv

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1) {
    stop("Usage: Rscript GFP023_Pearson_WideRange_Pangolin.R [acceptor_tsv]", call. = FALSE)
}

donor_infile <- "Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.tsv"
acceptor_infile <- if (length(args) == 1) args[[1]] else NULL

sample_id <- "GFP023"
x_min <- 1
x_max <- 1047

method_names <- c(
    "NNSplice",
    "Alphagenome-RAW",
    "Alphagenome-USAGE",
    "GeneSplicer",
    "MaxEntScan",
    "OpenspliceAI",
    "PSSM",
    "SpliceAI",
    "Spliceator",
    "Splicefinder",
    "Splicetransformer",
    "Pangolin-RAW",
    "Pangolin-USAGE"
)

global_method_names <- c("GeneSplicer", "MaxEntScan")

pretty_method <- function(method) {
    method %>%
        str_remove("^(Donor|Acceptor)_") %>%
        str_replace_all("_", " ")
}

read_site_data <- function(infile, site) {
    if (!file.exists(infile)) {
        stop(site, " input file not found: ", infile, call. = FALSE)
    }

    methods <- paste0(site, "_", method_names)
    data <- read_tsv(infile, show_col_types = FALSE)
    missing <- setdiff(c("Sample", "Position", "Splicing", methods), names(data))
    if (length(missing) > 0) {
        stop(site, " input is missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
    }

    data <- data %>%
        mutate(
            Position = as.integer(Position),
            Splicing = as.numeric(Splicing),
            across(all_of(methods), as.numeric)
        )
    data <- shift_maxent_positive(data, paste0(site, "_MaxEntScan"))

    sample <- data %>% filter(Sample == sample_id)
    if (nrow(sample) == 0) {
        stop("Sample ", sample_id, " was not found in the ", site, " file.", call. = FALSE)
    }
    if (anyDuplicated(sample$Position)) {
        warning(
            "The selected ", site, " sample contains duplicated positions. ",
            "This may indicate that several barcodes share the same Sample name.",
            call. = FALSE
        )
    }

    # Match the original Pearson calculation across the full amplicon.
    # The tracks themselves use the positions and scores supplied in the TSV.
    sample_full <- sample %>%
        select(Position, Splicing, all_of(methods)) %>%
        complete(Position = x_min:x_max) %>%
        mutate(across(c(Splicing, all_of(methods)), ~ replace_na(.x, 0))) %>%
        arrange(Position)

    correlations <- vapply(
        methods,
        function(method) safe_cor(sample_full$Splicing, sample_full[[method]]),
        numeric(1),
        USE.NAMES = FALSE
    )

    list(data = data, sample = sample, methods = methods, correlations = correlations)
}

shift_maxent_positive <- function(data, column_name) {

    minimum_value <- suppressWarnings(
        min(
            data[[column_name]],
            na.rm = TRUE
        )
    )

    if (
        is.finite(minimum_value) &&
        minimum_value < 0
    ) {
        data[[column_name]] <-
            data[[column_name]] - minimum_value
    }

    data
}

safe_cor <- function(x, y) {

    valid <- is.finite(x) & is.finite(y)

    if (sum(valid) < 3) {
        return(NA_real_)
    }

    x_valid <- x[valid]
    y_valid <- y[valid]

    x_sd <- sd(x_valid)
    y_sd <- sd(y_valid)

    if (
        !is.finite(x_sd) ||
        !is.finite(y_sd) ||
        x_sd == 0 ||
        y_sd == 0
    ) {
        return(NA_real_)
    }

    cor(
        x_valid,
        y_valid,
        method = "pearson"
    )
}

calculate_ranges <- function(
        complete_data,
        methods_global,
        methods_01
) {

    global_ranges_observed <- complete_data %>%
        pivot_longer(
            cols = all_of(methods_global),
            names_to = "Method",
            values_to = "Score"
        ) %>%
        filter(
            is.finite(Score)
        ) %>%
        mutate(
            MethodLabel = pretty_method(Method)
        ) %>%
        group_by(MethodLabel) %>%
        summarise(
            ymin = min(Score),
            ymax = max(Score),
            .groups = "drop"
        )

    # Ensures that a completely missing predictor,
    # such as Acceptor GeneSplicer, still gets a panel.
    global_ranges <- tibble(
        MethodLabel = pretty_method(methods_global)
    ) %>%
        left_join(
            global_ranges_observed,
            by = "MethodLabel"
        ) %>%
        mutate(
            ymin = replace_na(ymin, 0),
            ymax = replace_na(ymax, 1)
        )

    fixed_ranges <- tibble(
        MethodLabel = c(
            "Splicing",
            pretty_method(methods_01)
        ),
        ymin = 0,
        ymax = 1
    )

    bind_rows(
        fixed_ranges,
        global_ranges
    ) %>%
        distinct(
            MethodLabel,
            .keep_all = TRUE
        ) %>%
        mutate(
            pad = 0.03 * (ymax - ymin),

            pad = if_else(
                !is.finite(pad) | pad == 0,
                0.01,
                pad
            ),

            ymin = ymin - pad,
            ymax = ymax + pad
        )
}

prepare_plot_data <- function(
        sample_data,
        methods,
        ranges,
        ordered_labels
) {

    method_tracks <- sample_data %>%
        pivot_longer(
            cols = all_of(methods),
            names_to = "Method",
            values_to = "Score"
        ) %>%
        mutate(
            MethodLabel = pretty_method(Method)
        ) %>%
        filter(
            is.finite(Position),
            is.finite(Score)
        )

    splicing_track <- sample_data %>%
        transmute(
            Position,
            Score = Splicing,
            MethodLabel = "Splicing"
        ) %>%
        filter(
            is.finite(Position),
            is.finite(Score)
        )

    bind_rows(
        splicing_track,
        method_tracks
    ) %>%
        left_join(
            ranges,
            by = "MethodLabel"
        ) %>%
        mutate(
            MethodLabel = factor(
                MethodLabel,
                levels = ordered_labels
            )
        )
}

make_track_plot <- function(
        plot_data,
        ranges,
        ordered_labels,
        title_text
) {

    # Forces every predictor panel to remain visible,
    # including predictors with no finite scores.
    panel_limits <- ranges %>%
        mutate(
            Position = x_min,
            MethodLabel = factor(
                MethodLabel,
                levels = ordered_labels
            )
        )

    ggplot(
        plot_data,
        aes(x = Position)
    ) +
        geom_blank(
            data = panel_limits,
            aes(
                x = Position,
                y = ymin
            ),
            inherit.aes = FALSE
        ) +
        geom_blank(
            data = panel_limits,
            aes(
                x = Position,
                y = ymax
            ),
            inherit.aes = FALSE
        ) +
        geom_hline(
            yintercept = 0,
            linewidth = 0.25,
            colour = "grey85"
        ) +
        geom_vline(
            xintercept = seq(
                100,
                x_max,
                by = 100
            ),
            colour = "grey90",
            linewidth = 0.4
        ) +
        geom_linerange(
            data = plot_data %>%
                filter(MethodLabel != "Splicing"),
            aes(
                ymin = 0,
                ymax = Score
            ),
            linewidth = 1.2,
            colour = "grey35"
        ) +
        geom_linerange(
            data = plot_data %>%
                filter(MethodLabel == "Splicing"),
            aes(
                ymin = 0,
                ymax = Score
            ),
            linewidth = 1.2,
            colour = "firebrick3"
        ) +
        facet_grid(
            rows = vars(MethodLabel),
            scales = "free_y",
            switch = "y",
            drop = FALSE
        ) +
        scale_x_continuous(
            limits = c(
                x_min,
                x_max
            ),
            breaks = seq(
                100,
                x_max,
                by = 100
            ),
            expand = c(0, 0)
        ) +
        labs(
            x = "Position (nt)",
            y = "Score",
            title = title_text
        ) +
        theme_bw(base_size = 12) +
        theme(
            strip.background = element_blank(),

            strip.placement = "outside",

            strip.text.y.left = element_text(
                angle = 0,
                face = "bold",
                size = 10
            ),

            panel.spacing.y = grid::unit(
                0.10,
                "lines"
            ),

            panel.border = element_rect(
                linewidth = 0.35
            ),

            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),

            plot.title = element_text(
                face = "bold"
            )
        )
}

donor <- read_site_data(donor_infile, "Donor")
acceptor <- if (!is.null(acceptor_infile)) read_site_data(acceptor_infile, "Acceptor") else NULL

ranking <- tibble(
    Method = method_names,
    DonorPearson = donor$correlations,
    AcceptorPearson = if (is.null(acceptor)) NA_real_ else acceptor$correlations
) %>%
    mutate(
        MeanPearson = case_when(
            is.finite(DonorPearson) & is.finite(AcceptorPearson) ~
                (DonorPearson + AcceptorPearson) / 2,
            TRUE ~ coalesce(DonorPearson, AcceptorPearson)
        ),
        CorrelationsAvailable = case_when(
            is.finite(DonorPearson) & is.finite(AcceptorPearson) ~ "Donor + Acceptor",
            is.finite(DonorPearson) ~ "Donor only",
            is.finite(AcceptorPearson) ~ "Acceptor only",
            TRUE ~ "None"
        )
    ) %>%
    arrange(desc(MeanPearson), desc(DonorPearson), desc(AcceptorPearson)) %>%
    mutate(RankNumber = row_number(), .before = Method)

# Order each family by its best-ranked member and keep its variants together.
plot_order <- ranking %>%
    mutate(Family = sub("-(RAW|USAGE)$", "", Method)) %>%
    group_by(Family) %>%
    mutate(FamilyRank = min(RankNumber)) %>%
    ungroup() %>%
    arrange(FamilyRank, RankNumber)

ordered_labels <- c("Splicing", plot_order$Method)
if (is.null(acceptor)) {
    ranking_out_tsv <- paste0(sample_id, "_Donor_Pearson_ranking_with_Pangolin.tsv")
    order_suffix <- "_tracks_sorted_by_Donor_Pearson_with_Pangolin"
    order_label <- "Donor Pearson r"
} else {
    ranking_out_tsv <- paste0(sample_id, "_Donor_Acceptor_mean_Pearson_ranking_with_Pangolin.tsv")
    order_suffix <- "_tracks_sorted_by_mean_DA_Pearson_with_Pangolin"
    order_label <- "mean Donor/Acceptor Pearson r"
}

save_site_plot <- function(site_data, site) {
    methods_global <- paste0(site, "_", global_method_names)
    ranges <- calculate_ranges(
        complete_data = site_data$data,
        methods_global = methods_global,
        methods_01 = setdiff(site_data$methods, methods_global)
    )
    plot_data <- prepare_plot_data(
        sample_data = site_data$sample,
        methods = site_data$methods,
        ranges = ranges,
        ordered_labels = ordered_labels
    )
    plot <- make_track_plot(
        plot_data = plot_data,
        ranges = ranges,
        ordered_labels = ordered_labels,
        title_text = paste0(
            sample_id, " — ", site, " predictors (families ordered by best ", order_label, ")"
        )
    )
    out_base <- paste0(sample_id, "_", tolower(site), order_suffix)
    out_png <- paste0(out_base, ".png")
    out_tiff <- paste0(out_base, ".tiff")
    ggsave(out_png, plot = plot, width = 14, height = 7, units = "in", dpi = 300)
    ggsave(
        out_tiff, plot = plot, device = "tiff", width = 14, height = 7,
        units = "in", dpi = 600, compression = "lzw"
    )
    message("Saved ", out_png, " and ", out_tiff)
}

save_site_plot(donor, "Donor")
if (!is.null(acceptor)) {
    save_site_plot(acceptor, "Acceptor")
}
print(ranking, n = Inf)
write_tsv(ranking, ranking_out_tsv)
message("Saved ", ranking_out_tsv)
