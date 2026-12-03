#!/usr/bin/env Rscript
# Original AlphaGenome and SpliceTransformer scores across four libraries; no model fitting.
# Usage >0.02 is highlighted. Jitter has no biological interpretation.
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# Run with the file manifest prepared by reproduce.sh.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript plot_four_libraries.R INPUT_MANIFEST OUTPUT_DIRECTORY")
inputs <- read_tsv(args[1], col_types = cols(.default = col_character()), show_col_types = FALSE)
input_keys <- c("Site", "Library", "Role")
if (nrow(inputs) != 10L || anyDuplicated(inputs[input_keys])) stop("Expected ten unique figure inputs.")
library_names <- c("High-GC GFP library", "DoE GFP library", "ORFeome library", "mKate library")
method_names <- c("RAW", "USAGE", "ST")
method_labels <- c(RAW = "AlphaGenome (Raw)", USAGE = "AlphaGenome (Usage)", ST = "SpliceTransformer")
seed <- 20261012L
max_background_points <- 2000L
score_offset <- 1e-6
set.seed(seed)
input_path <- function(site, lib, role = "plot") {
  row <- inputs[inputs$Site == site & inputs$Library == lib & inputs$Role == role, ]
  if (nrow(row) != 1L || !file.exists(row$Input) ||
      unname(tools::md5sum(row$Input)) != row$MD5) {
    stop("Missing or changed figure input: ", site, " / ", lib, " / ", role)
  }
  row$Input[[1L]]
}
expected_counts <- tibble::tribble(
  ~Site, ~Library, ~N, ~N_positive,
  "Donor", library_names[1], 147014L, 1054L,
  "Donor", library_names[2], 8413L, 72L,
  "Donor", library_names[4], 1203L, 8L,
  "Acceptor", library_names[1], 229387L, 1152L,
  "Acceptor", library_names[2], 12671L, 73L,
  "Acceptor", library_names[4], 1913L, 7L
)

data_list <- list()
manifest <- list()
for (site in c("Donor", "Acceptor")) for (lib in library_names) {
  path <- input_path(site, lib)
  if (!file.exists(path)) stop("Missing canonical input: ", path)
  raw <- read_tsv(path, show_col_types = FALSE, progress = FALSE,
                  name_repair = "check_unique")
  if (lib == library_names[4]) {
    source_st <- paste0(site, "_SpliceTransformer")
    if (!source_st %in% names(raw)) stop("Missing column: ", source_st)
    raw[[paste0(site, "_Splicetransformer")]] <- raw[[source_st]]
    # Verify that the combined mKate table preserved every original row/value.
    canonical_path <- input_path(site, lib, "canonical")
    original <- read_tsv(canonical_path, show_col_types = FALSE, progress = FALSE,
                         name_repair = "check_unique")
    if (anyDuplicated(original[c("Sample", "Position")])) stop("Duplicate canonical mKate keys")
    key <- function(x) paste(x$Sample, x$Position, sep = "|")
    idx <- match(key(original), key(raw))
    if (nrow(original) != nrow(raw) || anyNA(idx)) stop("mKate key mismatch")
    for (column in names(original)) {
      if (!column %in% names(raw) ||
          !isTRUE(all.equal(original[[column]], raw[[column]][idx],
                            check.attributes = FALSE, tolerance = 1e-12)))
        stop("Combined mKate input changed canonical column: ", column)
    }
    manifest[[length(manifest) + 1L]] <- tibble(
      Site = site, Library = lib, Input = normalizePath(canonical_path),
      MD5 = unname(tools::md5sum(canonical_path))
    )
  }
  flag <- if (site == "Donor") "Donor_GT" else "Acceptor_AG"
  required <- c("Sample", "Position", "Splicing", flag,
                paste0(site, "_Alphagenome-", c("RAW", "USAGE")),
                paste0(site, "_Splicetransformer"))
  if (!all(required %in% names(raw)))
    stop("Missing columns in ", path, ": ", paste(setdiff(required, names(raw)), collapse = ", "))
  if (anyDuplicated(raw[c("Sample", "Position")])) stop("Duplicate site keys: ", path)
  manifest[[length(manifest) + 1L]] <- tibble(
    Site = site, Library = lib, Input = normalizePath(path),
    MD5 = unname(tools::md5sum(path))
  )
  score_columns <- c(RAW = paste0(site, "_Alphagenome-RAW"),
                     USAGE = paste0(site, "_Alphagenome-USAGE"),
                     ST = paste0(site, "_Splicetransformer"))
  usage_all <- suppressWarnings(as.numeric(raw$Splicing))
  eligible <- which(!is.na(raw[[flag]]) & raw[[flag]] == "YES" & is.finite(usage_all))
  for (column in score_columns) {
    vals <- suppressWarnings(as.numeric(raw[[column]]))
    if (any(!is.finite(vals[eligible])) || any(vals[eligible] < 0 | vals[eligible] > 1))
      stop("Missing or invalid scores; rows are NOT silently removed: ", path, " / ", column)
  }
  expected <- expected_counts %>% filter(Site == site, Library == lib)
  if (nrow(expected) == 1L && (length(eligible) != expected$N || sum(usage_all[eligible] > .02) != expected$N_positive))
    stop("Eligible/positive counts changed: ", site, " / ", lib)
  for (method in method_names) {
    column <- score_columns[[method]]
    score <- suppressWarnings(as.numeric(raw[[column]]))
    usage <- suppressWarnings(as.numeric(raw$Splicing))
    keep <- eligible
    if (!length(keep)) stop("No eligible rows: ", lib, " / ", column)
    if (any(score[keep] < 0) || any(usage[keep] < 0 | usage[keep] > 1))
      stop("Invalid score or usage: ", lib, " / ", column)
    data_list[[length(data_list) + 1L]] <- tibble(
      Site = site, Method = method, Library = lib,
      Sample = as.character(raw$Sample[keep]), Position = raw$Position[keep],
      Score = score[keep], Usage = usage[keep], Positive = usage[keep] > 0.02,
      Display_score = log10(score[keep] + score_offset)
    )
  }
}
dat <- bind_rows(data_list)
# Percentile of a position among all eligible positions of the same library/site/method.
# Mid-distribution convention: 100 * (number lower + 0.5 * number tied) / N.
dat <- dat %>% group_by(Site, Method, Library) %>%
  mutate(Score_percentile = 100 * (rank(Score, ties.method = "average") - 0.5) / n()) %>%
  ungroup()
positive_percentiles <- dat %>% filter(Positive) %>%
  select(Site, Method, Library, Sample, Position, Usage, Score, Score_percentile)
percentile_summary <- positive_percentiles %>% group_by(Site, Method, Library) %>%
  summarise(N_positive = n(), N_positive_constructs = n_distinct(Sample),
            Percentile_min = min(Score_percentile), Percentile_median = median(Score_percentile),
            Percentile_max = max(Score_percentile),
            N_percentile_ge97 = sum(Score_percentile >= 97),
            N_percentile_ge99 = sum(Score_percentile >= 99), .groups = "drop")
dat$Library <- factor(dat$Library, levels = library_names)
summary_table <- dat %>% group_by(Site, Method, Library) %>% summarise(
  N = n(), N_constructs = n_distinct(Sample),
  N_positive_over2pct = sum(Positive),
  Prevalence_pct = 100 * mean(Positive),
  Score_min = min(Score), Score_median = median(Score), Score_max = max(Score),
  .groups = "drop"
)

plots <- list()
shown <- list()
for (site in c("Donor", "Acceptor")) for (method in method_names) {
  panel <- dat %>% filter(Site == site, Method == method)
  background <- bind_rows(lapply(library_names, function(lib) {
    rows <- panel %>% filter(Library == lib, !Positive)
    if (nrow(rows) > max_background_points)
      rows <- rows[sample.int(nrow(rows), max_background_points), ]
    rows
  }))
  positive <- panel %>% filter(Positive)
  points <- bind_rows(background, positive)
  # Fixed, reproducible horizontal jitter shared by both plotted layers.
  points$Jitter_x <- as.numeric(points$Library) + runif(nrow(points), -0.26, 0.26)
  shown[[length(shown) + 1L]] <- points
  stats <- summary_table %>% filter(Site == site, Method == method)
  tick_labels <- vapply(library_names, function(lib) {
    row <- stats[as.character(stats$Library) == lib, ]
    sprintf("%s\nn = %s\nUsage >2%%: %s",
            c("High-GC GFP", "DoE GFP", "ORFeome", "mKate")[match(lib, library_names)],
            format(row$N, big.mark = ",", trim = TRUE),
            format(row$N_positive_over2pct, big.mark = ",", trim = TRUE))
  }, character(1))
  # Breaks are transformed from exact original-score values, not rounded
  # back-transformations of evenly spaced display coordinates.
  tick_scores <- c(0, 10^(-6:0))
  axis_breaks <- log10(tick_scores + score_offset)
  axis_labels <- as.expression(c(list(0), lapply(-6:0, function(exponent) {
    bquote(10^.(exponent))
  })))
  plots[[paste(site, method)]] <- ggplot(panel, aes(x = as.numeric(Library), y = Display_score)) +
    geom_violin(aes(group = Library), fill = "grey88", colour = "grey55",
                linewidth = 0.35, width = 0.86, scale = "width", trim = TRUE) +
    geom_point(data = points[!points$Positive, ], aes(x = Jitter_x, fill = "Usage <=2%"),
               shape = 21, colour = "grey60", stroke = 0.18, size = 0.65, alpha = 0.6) +
    geom_point(data = points[points$Positive, ], aes(x = Jitter_x, fill = "Usage >2%"),
               shape = 21, colour = "#791515", stroke = 0.2, size = 1.35, alpha = 0.85) +
    scale_fill_manual(name = "Observed splice-site usage",
                      values = c("Usage <=2%" = "white", "Usage >2%" = "#D73027"),
                      breaks = c("Usage <=2%", "Usage >2%"), drop = FALSE) +
    scale_x_continuous(breaks = 1:4, labels = tick_labels, limits = c(0.45, 4.55)) +
    scale_y_continuous(labels = axis_labels,
                        breaks = axis_breaks,
                        expand = expansion(mult = c(0.035, 0.07))) +
    labs(title = paste0(site, ": ", method_labels[[method]]),
         x = NULL, y = "Original predictor score") +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          axis.text.x = element_text(size = 8.5, colour = "black",
                                     margin = margin(t = 5), lineheight = 1.1),
          axis.text.y = element_text(colour = "black"),
          plot.margin = margin(7, 10, 7, 7), legend.position = "bottom") +
    guides(fill = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
}
final <- wrap_plots(plots, ncol = 3, guides = "collect") + plot_annotation(
  title = "Predictor scores across four reporter libraries",
  caption = paste0(
    "Red: observed usage >2%; white: usage <=2%. All positive sites are shown; up to ",
    max_background_points, " other sites per library and panel are displayed.\n",
    "Violins use all eligible sites and show density in log10(score + 0.000001) space; tick labels show original scores.\n",
    "Violin widths are normalized separately; horizontal dispersion is random."
  ),
  theme = theme(plot.title = element_text(face = "bold", size = 17, hjust = 0.5),
                plot.caption = element_text(size = 8, hjust = 0))
) & theme(legend.position = "bottom")

out <- args[2]
if (dir.exists(out)) stop("Output already exists: ", out)
dir.create(out, recursive = TRUE)
for (extension in c("pdf", "png", "tiff")) {
  options <- list(filename = file.path(out, paste0("AlphaGenome_SpliceTransformer_four_libraries_violin.", extension)),
                  plot = final, width = 20, height = 9, units = "in", dpi = 600, bg = "white")
  if (extension == "tiff") options$compression <- "lzw"
  do.call(ggsave, options)
}
write_tsv(positive_percentiles, file.path(out, "positive_site_score_percentiles.tsv"))
write_tsv(percentile_summary, file.path(out, "positive_percentile_summary.tsv"))
write_tsv(dat, file.path(out, "all_eligible_scores.tsv.gz"))
write_tsv(summary_table, file.path(out, "score_distribution_summary.tsv"))
write_tsv(bind_rows(shown), file.path(out, "displayed_points.tsv.gz"))
write_tsv(bind_rows(manifest), file.path(out, "source_manifest.tsv"))
writeLines(c(
  "ALPHAGENOME AND SPLICETRANSFORMER SCORES ACROSS FOUR REPORTER LIBRARIES",
  "Layout: donors above acceptors; AlphaGenome Raw, AlphaGenome Usage, SpliceTransformer columns.",
  "Identical eligible positions across methods within each library and site type; incomplete scores cause an error.",
  "SpliceTransformer uses acceptor channel 1 and donor channel 2 (zero-based), already softmax transformed.",
  "mKate SpliceTransformer scores joined using one-based exonic coordinates; no additional score transformation.",
  "Percentiles: 100 * (number of lower scores + half the number of tied scores) / N.",
  "Percentile reference is the same library and site type, including positives and nonpositives.",
  "Repeated positions and multiple observations from a construct are not independent replicates.",
  "Original scores only; no GAM fitting or probability mapping.",
  "Eligibility: canonical input, sequence-compatible motif YES, finite score and finite usage.",
  "Positive: usage strictly >0.02. Exactly 0.02 belongs to the nonpositive group.",
  "Each panel shares one score axis across its four libraries. Different predictors use different axes.",
  "Display transformation: log10(score + 1e-6), with original-score tick labels.",
  "This display offset is independent of the GAM transformation and changes no model or score.",
  "Violin KDE uses all eligible scores in transformed space, trimmed to the observed range.",
  "Widths are normalized per violin and do not represent library sample size.",
  paste0("All positive points; at most ", max_background_points, " nonpositive points per library/panel."),
  paste0("Random seed: ", seed, ". Horizontal jitter carries no biological information."),
  "Counts describe all eligible input sites, not the background point subsample.",
  "mKate uses mean site usage across barcodes with >=50 reads; GFP uses its canonical BESTBC input.",
  "DoE uses its canonical reads50 input; its representation is inherited without reaggregation.",
  "ORFeome uses prepared >=50-read ONLYGT/ONLYAG inputs with construct-length-specific eligibility; no GFP/mKate coordinate filter is imposed.",
  "Coverage, aggregation, score ties and dependence within constructs affect cross-library comparisons.",
  "This is a descriptive comparison with no significance tests or calibration claims.",
  "Inputs are read only. Source paths and MD5 checksums are recorded in source_manifest.tsv."
), file.path(out, "README.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
print(summary_table, n = Inf, width = Inf)
print(percentile_summary, n = Inf, width = Inf)
message("Outputs: ", normalizePath(out))
