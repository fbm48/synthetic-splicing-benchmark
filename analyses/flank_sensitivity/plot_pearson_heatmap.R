#!/usr/bin/env Rscript
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript SCRIPT <data-dir> <output-dir>")
data_dir <- args[1]
output_dir <- args[2]
predictor_dirs <- c(
  "AlphaGenome (Raw)" = file.path(data_dir, "alphagenome"),
  "SpliceTransformer" = file.path(data_dir, "splicetransformer")
)

site_types <- c("Donor", "Acceptor")
conditions <- c("Original N padding", "Real flanks")

find_column <- function(data, candidates, path) {
  matches <- match(tolower(candidates), tolower(names(data)))
  matches <- matches[!is.na(matches)]

  if (!length(matches)) {
    stop(
      "Expected one of: ", paste(candidates, collapse = ", "), "\n",
      "File: ", path, "\n",
      "Available columns: ", paste(names(data), collapse = ", "),
      call. = FALSE
    )
  }

  data[[matches[1L]]]
}

calculate_correlations <- function(predictor, site_type) {
  path <- file.path(
    predictor_dirs[[predictor]],
    paste0(tolower(site_type), "_paired_50reads.tsv.gz")
  )

  if (!file.exists(path)) {
    stop("Cannot find input file: ", path, call. = FALSE)
  }

  data <- read.delim(path, check.names = FALSE)
  usage <- find_column(data, c("Splicing", "observed_usage", "usage"), path)
  original <- find_column(data, c("original", "score_original", "original_score"), path)
  flanks <- find_column(data, c("flanks", "score_flanks", "flanks_score"), path)

  if (!all(vapply(list(usage, original, flanks), is.numeric, logical(1)))) {
    stop("Usage and score columns must be numeric in ", path, call. = FALSE)
  }

  # Use identical positions for both correlations, including sites with zero usage.
  eligible <- is.finite(usage) & is.finite(original) & is.finite(flanks)
  paired <- data.frame(
    usage = usage[eligible],
    original = original[eligible],
    flanks = flanks[eligible]
  )

  if (nrow(paired) < 3L ||
      any(vapply(paired, function(x) length(unique(x)) < 2L, logical(1)))) {
    stop("Insufficient positions or variation in ", path, call. = FALSE)
  }

  data.frame(
    Predictor = predictor,
    Site_type = site_type,
    Condition = conditions,
    N_positions = nrow(paired),
    Pearson_r = c(
      cor(paired$original, paired$usage, method = "pearson"),
      cor(paired$flanks, paired$usage, method = "pearson")
    )
  )
}

comparisons <- expand.grid(
  Predictor = names(predictor_dirs),
  Site_type = site_types,
  stringsAsFactors = FALSE
)
results <- do.call(rbind, Map(
  calculate_correlations, comparisons$Predictor, comparisons$Site_type
))

reference <- read.delim(file.path(data_dir, "Pearson_score_vs_usage.tsv"))
keys <- c("Predictor", "Site_type", "Condition")
if (nrow(results) != 8L || nrow(reference) != 8L ||
    anyDuplicated(results[keys]) || anyDuplicated(reference[keys])) {
  stop("Expected eight unique computed and archived comparisons.")
}
check <- merge(results, reference, by = keys, suffixes = c("_run", "_reference"))
if (nrow(check) != 8L || !all(check$N_positions_run == check$N_positions_reference)) {
  stop("Computed and archived Pearson pairs or counts differ.")
}
difference <- max(abs(check$Pearson_r_run - check$Pearson_r_reference))
if (!is.finite(difference) || difference > 1e-12) {
  stop("Pearson coefficients differ from the archive: ", difference)
}
cat(sprintf("PASS: eight Pearson correlations and counts match (max absolute difference %.3g).\n",
            difference))
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
write.table(
  results, file.path(output_dir, "Pearson_score_vs_usage.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
print(results, row.names = FALSE)

plot_data <- results
plot_data$Site_type <- factor(
  plot_data$Site_type,
  levels = site_types,
  labels = c("Donor sites", "Acceptor sites")
)
plot_data$Condition <- factor(plot_data$Condition, levels = conditions)
plot_data$Predictor <- factor(
  plot_data$Predictor, levels = rev(names(predictor_dirs))
)

panel <- ggplot(plot_data, aes(Condition, Predictor, fill = Pearson_r)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.3f", Pearson_r)), size = 4.1) +
  facet_wrap(~ Site_type, nrow = 1) +
  scale_x_discrete(
    position = "top",
    labels = c(
      "Original N padding" = "Original\nN padding",
      "Real flanks" = "Real\nflanks"
    )
  ) +
  scale_fill_gradient(
    low = "#FFF5F0", high = "#CB181D",
    limits = c(min(0, results$Pearson_r), 1),
    name = "Pearson r"
  ) +
  labs(title = "Splice-site score and usage correlation", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = grid::unit(0.35, "in"),
    axis.text.x.top = element_text(size = 10, colour = "grey20", lineheight = 0.95),
    axis.text.y = element_text(size = 10, colour = "grey20", margin = margin(r = 6)),
    strip.placement = "outside",
    strip.text = element_text(size = 11, face = "bold"),
    plot.title = element_text(
      size = 13, face = "bold", hjust = 0.5, margin = margin(b = 8)
    ),
    plot.margin = margin(8, 12, 6, 12),
    legend.position = "bottom",
    legend.key.width = grid::unit(0.45, "in")
  )

ggsave(
  file.path(output_dir, "Pearson_score_vs_usage.pdf"),
  plot = panel, width = 9, height = 3.2, units = "in", bg = "white"
)

ggsave(
  file.path(output_dir, "Pearson_score_vs_usage.png"),
  plot = panel, width = 9, height = 3.2, units = "in",
  dpi = 300, bg = "white"
)

ggsave(
  file.path(output_dir, "Pearson_score_vs_usage.tiff"),
  plot = panel, device = "tiff",
  width = 9, height = 3.2, units = "in",
  dpi = 600, compression = "lzw", bg = "white"
)
