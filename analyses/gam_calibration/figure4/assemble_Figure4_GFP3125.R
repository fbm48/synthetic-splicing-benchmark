#!/usr/bin/env Rscript

# Updated Figure 4 for High-GC GFP only. Run from GAM.
# Usage: Rscript assemble_Figure4_GFP3125.R [historical_manifest.tsv]

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: [historical_manifest.tsv]")
root_dir <- getwd()
output_dir <- file.path(root_dir, "Figure4_GFP3125_updated")
if (file.exists(output_dir) || dir.exists(output_dir)) {
  stop("Output already exists: ", output_dir)
}

predictors <- tribble(
  ~suffix,               ~display,
  "Splicetransformer", "SpliceTransformer",
  "Alphagenome-RAW", "AlphaGenome (Raw)",
  "Alphagenome-USAGE", "AlphaGenome (Usage)",
  "SpliceAI", "SpliceAI",
  "Pangolin-RAW", "Pangolin (Raw)",
  "Pangolin-USAGE", "Pangolin (Usage)",
  "OpenspliceAI", "OpenSpliceAI",
  "GeneSplicer", "GeneSplicer",
  "NNSplice", "NNSplice",
  "PSSM", "PSSM",
  "Splicefinder", "SpliceFinder",
  "Spliceator", "Spliceator",
  "MaxEntScan", "MaxEntScan"
)

probability_columns <- c(
  "cat_none", "cat_verylow", "cat_low", "cat_mid", "cat_high"
)

category_labels <- c(
  cat_none    = "No detected usage",
  cat_verylow = ">0-0.02",
  cat_low     = ">0.02-0.10",
  cat_mid     = ">0.10-0.30",
  cat_high    = ">0.30"
)

category_colours <- c(
  "No detected usage" = "#C6F6CE",
  ">0-0.02"          = "#FFD20A",
  ">0.02-0.10"       = "#FFA514",
  ">0.10-0.30"       = "#DF0B0B",
  ">0.30"             = "#5B2A91"
)

read_checked <- function(path) {
  dat <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE,
                         name_repair = "check_unique")
  readr::stop_for_problems(dat)
  dat
}

probability_source <- function(site, suffix) {
  predictor <- paste(site, suffix, sep = "_")
  if (site == "Acceptor" && suffix == "Alphagenome-USAGE") {
    rescue <- file.path(root_dir, "rescue_GFP3125_Acceptor_AGU")
    decision <- readLines(file.path(rescue, "DECISION.txt"), n = 1L, warn = FALSE)
    if (!identical(decision, "FALLBACK SELECT: newton_from_bfgs")) {
      stop("Unexpected rescue decision in ", rescue)
    }
    variant <- file.path(rescue, "newton_from_bfgs")
    audit <- read_checked(file.path(variant, "audit.tsv"))
    if (nrow(audit) != 1L || !identical(audit$Status, "CANDIDATE_OK") ||
        !identical(audit$Dataset, "GFP3125") ||
        !identical(audit$Variant, "newton_from_bfgs")) stop("Unexpected rescue audit")
    return(list(path = file.path(variant, "probabilities.tsv"), status = decision,
                n = audit$N, gradient = audit$Maximum_absolute_gradient))
  }
  dir <- file.path(root_dir, paste0("full_GFP3125_", site))
  audit <- read_checked(file.path(dir, paste0(site, "_fullrow_standardized_audit.tsv")))
  row <- audit[which(audit$Predictor == predictor), ]
  if (nrow(row) != 1L || !identical(row$Status, "CANDIDATE_OK") ||
      !identical(row$Dataset, "GFP3125") || !identical(row$Site, site)) {
    stop("Expected one CANDIDATE_OK audit row for ", predictor)
  }
  list(path = file.path(dir, paste0(predictor, "_probabilities.tsv")),
       status = row$Status, n = row$N, gradient = row$Maximum_absolute_gradient)
}

read_and_validate_probabilities <- function(path) {
  if (!file.exists(path)) {
    stop("Missing probability file: ", path, call. = FALSE)
  }

  dat <- read_checked(path)

  # Standard runs use Score_real; the final AG Usage rescue uses score_real.
  if ("Score_real" %in% names(dat) && !"score_real" %in% names(dat)) {
    dat <- dplyr::rename(dat, score_real = Score_real)
  }

  required <- c("score_real", probability_columns)
  missing_columns <- setdiff(required, names(dat))
  if (length(missing_columns)) {
    stop(
      "Missing columns in ", path, ": ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  if (!all(vapply(dat[required], is.numeric, logical(1))) ||
      nrow(dat) < 2L || any(!is.finite(as.matrix(dat[required])))) {
    stop("Invalid or non-finite values in ", path)
  }
  dat <- arrange(dat, score_real)
  if (any(diff(dat$score_real) <= 0)) stop("Repeated score grid values in ", path)

  raw_matrix <- as.matrix(dat[, probability_columns])
  if (any(raw_matrix < -1e-8 | raw_matrix > 1 + 1e-8)) {
    stop("Probabilities outside [0,1] in: ", path, call. = FALSE)
  }

  # Remove only floating-point excursions, then renormalize each row.
  # Clamp tiny numerical excursions without pmin()/pmax(), which can drop
  # matrix dimensions in some R versions and make rowSums() fail.
  raw_matrix[raw_matrix < 0] <- 0
  raw_matrix[raw_matrix > 1] <- 1
  row_totals <- rowSums(raw_matrix)
  if (any(!is.finite(row_totals) | row_totals <= 0)) {
    stop("Invalid probability sums in: ", path, call. = FALSE)
  }
  if (max(abs(row_totals - 1)) > 1e-4) {
    stop("Probability rows do not sum to one in: ", path, call. = FALSE)
  }
  raw_matrix <- raw_matrix / row_totals
  dat[, probability_columns] <- as.data.frame(raw_matrix)

  dat
}

as_long_grid <- function(dat) {
  dat %>%
    pivot_longer(all_of(probability_columns), names_to = "category_code",
                 values_to = "probability") %>%
    mutate(category = factor(unname(category_labels[category_code]),
                             levels = unname(category_labels)))
}

panel_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    axis.title = element_blank(),
    axis.text = element_text(colour = "black", size = 10),
    axis.ticks = element_line(colour = "black"),
    panel.border = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    plot.margin = margin(5.5, 7, 5.5, 7)
  )

make_probability_panel <- function(dat, panel_title) {
  ggplot(dat, aes(x = score_real, y = probability, fill = category)) +
    geom_area(position = "stack", colour = NA) +
    scale_fill_manual(
      values = category_colours,
      breaks = names(category_colours),
      drop = FALSE
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, by = 0.25),
      labels = scales::label_number(accuracy = 0.01),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_x_continuous(expand = expansion(mult = c(0, 0))) +
    # Do not use scale_y_continuous(limits=...): tiny rounding excursions can
    # otherwise remove vertices from a stacked area and trigger geom errors.
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = panel_title, fill = NULL) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    panel_theme
}

make_site_figure <- function(site, panels) {
  title_text <- paste0(
    "Splice-site usage composition across ",
    tolower(site), " predictors"
  )

  assembled <- wrap_plots(panels, ncol = 4, nrow = 4, guides = "collect") +
    plot_annotation(
      title = title_text,
      theme = theme(
        plot.title = element_text(
          face = "bold", size = 20, hjust = 0.5,
          margin = margin(b = 8)
        )
      )
    ) &
    theme(legend.position = "bottom")

  # Add one shared pair of axis titles around the complete panel grid.
  cowplot::ggdraw() +
    cowplot::draw_plot(assembled, x = 0.055, y = 0.075, width = 0.94, height = 0.91) +
    cowplot::draw_label(
      paste0(site, " predictor score"),
      x = 0.53, y = 0.018, size = 16, fontface = "bold"
    ) +
    cowplot::draw_label(
      "Predicted category probability",
      x = 0.012, y = 0.53, angle = 90, size = 16, fontface = "bold"
    )
}

save_site_figure <- function(site, fig) {
  stem <- paste0("Figure4_", site, "_multinomial_GFP3125")
  png_path <- file.path(output_dir, paste0(stem, ".png"))
  tiff_path <- file.path(output_dir, paste0(stem, ".tiff"))

  ggsave(
    png_path, fig,
    width = 16, height = 13.5, units = "in", dpi = 300,
    bg = "white"
  )
  ggsave(
    tiff_path, fig,
    width = 16, height = 13.5, units = "in", dpi = 300,
    compression = "lzw", bg = "white"
  )

  message("Saved: ", png_path)
  message("Saved: ", tiff_path)
  invisible(c(png_path, tiff_path))
}

history <- if (length(args)) read_checked(args[1]) else NULL
if (!is.null(history)) {
  needed <- c("Site", "File_suffix", "Status", "Source")
  if (!all(needed %in% names(history)) ||
      anyDuplicated(history[c("Site", "File_suffix")])) stop("Invalid historical manifest")
}

compare_curves <- function(old, new, site, suffix, old_path) {
  lo <- max(min(old$score_real), min(new$score_real))
  hi <- min(max(old$score_real), max(new$score_real))
  base <- tibble(
    Site = site, File_suffix = suffix, Historical_source = old_path,
    Old_min = min(old$score_real), Old_max = max(old$score_real),
    New_min = min(new$score_real), New_max = max(new$score_real),
    Overlap_min = lo, Overlap_max = hi
  )
  if (lo >= hi) return(mutate(base, Status = "NO_OVERLAP"))
  x <- sort(unique(c(lo, hi, old$score_real, new$score_real)))
  x <- x[x >= lo & x <= hi]
  bind_rows(lapply(probability_columns, function(category) {
    previous <- approx(old$score_real, old[[category]], xout = x)$y
    current <- approx(new$score_real, new[[category]], xout = x)$y
    delta <- current - previous
    i <- which.max(abs(delta))
    # Trapezoidal integration on a dense uniform grid for mean absolute difference.
    grid <- seq(lo, hi, length.out = 1001L)
    difference <- abs(approx(old$score_real, old[[category]], xout = grid)$y -
                      approx(new$score_real, new[[category]], xout = grid)$y)
    mutate(base, Status = "COMPARED", Category = category,
           Mean_absolute_difference = mean(head(difference, -1) + tail(difference, -1)) / 2,
           Maximum_absolute_difference = abs(delta[i]), Score_at_maximum = x[i],
           Old_probability_at_maximum = previous[i], New_probability_at_maximum = current[i])
  }))
}

sources <- list()
support <- list()
comparison <- list()
figures <- list()
for (site in c("Donor", "Acceptor")) {
  panels <- lapply(seq_len(nrow(predictors)), function(i) {
    suffix <- predictors$suffix[i]
    display <- predictors$display[i]
    src <- probability_source(site, suffix)
    dat <- read_and_validate_probabilities(src$path)
    counts <- c("N_nearest_cell", "N_constructs_nearest_cell")
    if (nrow(dat) != 200L ||
        !all(c(counts, "Site", "Predictor") %in% names(dat)) ||
        !identical(unique(dat$Site), site) ||
        !identical(unique(dat$Predictor), paste(site, suffix, sep = "_")) ||
        any(!is.finite(as.matrix(dat[counts]))) ||
        any(as.matrix(dat[counts]) < 0) ||
        sum(dat$N_nearest_cell) != src$n) stop("Unexpected grid audit in ", src$path)

    sources[[length(sources) + 1L]] <<- tibble(
      Site = site, Predictor = display, File_suffix = suffix, Status = src$status,
      Score_min = min(dat$score_real), Score_max = max(dat$score_real),
      N_finite_scores = src$n, Grid_cells_with_observations = sum(dat$N_nearest_cell > 0L),
      Maximum_absolute_gradient = src$gradient,
      Source = src$path, MD5 = unname(tools::md5sum(src$path))
    )
    support[[length(support) + 1L]] <<- mutate(
      select(dat, Site, Predictor, score_real, all_of(counts)),
      File_suffix = suffix
    )
    if (!is.null(history)) {
      old <- history[which(history$Site == site & history$File_suffix == suffix), ]
      if (!nrow(old)) {
        result <- tibble(Site = site, File_suffix = suffix, Status = "NO_HISTORICAL_PANEL")
      } else if (!identical(old$Status, "FITTED") || is.na(old$Source)) {
        result <- tibble(Site = site, File_suffix = suffix, Status = "HISTORICAL_NOT_FITTED")
      } else if (!file.exists(old$Source)) {
        result <- tibble(Site = site, File_suffix = suffix, Status = "HISTORICAL_SOURCE_MISSING",
                         Historical_source = old$Source)
      } else {
        result <- compare_curves(read_and_validate_probabilities(old$Source),
                                 dat, site, suffix, old$Source)
      }
      comparison[[length(comparison) + 1L]] <<- result
    }
    make_probability_panel(as_long_grid(dat), display)
  })
  figures[[site]] <- make_site_figure(site, panels)
}
if (!dir.create(output_dir)) stop("Cannot create ", output_dir)
write_tsv(bind_rows(sources), file.path(output_dir, "Figure4_GFP3125_source_and_ranges.tsv"))
write_tsv(bind_rows(support), file.path(output_dir, "Figure4_GFP3125_score_grid_support.tsv"))
if (!is.null(history)) {
  write_tsv(bind_rows(comparison), file.path(output_dir, "Figure4_GFP3125_old_vs_new_curves.tsv"))
}
for (site in names(figures)) save_site_figure(site, figures[[site]])
message("Outputs: ", output_dir)
