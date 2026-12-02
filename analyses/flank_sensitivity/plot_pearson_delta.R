#!/usr/bin/env Rscript
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript SCRIPT <output-dir>")
output_dir <- args[1]
input_file <- file.path(output_dir, "Pearson_score_vs_usage.tsv")

if (!file.exists(input_file)) {
  stop(
    "Cannot find ", input_file,
    ". Run plot_pearson_heatmap.R first.",
    call. = FALSE
  )
}

pearson <- read.delim(input_file)
original <- subset(pearson, Condition == "Original N padding")
flanks <- subset(pearson, Condition == "Real flanks")

changes <- merge(
  original, flanks,
  by = c("Predictor", "Site_type"),
  suffixes = c("_original", "_flanks")
)

changes$Delta_r <- changes$Pearson_r_flanks - changes$Pearson_r_original
changes$Direction <- ifelse(changes$Delta_r < 0, "Decrease", "Increase")
changes$Site_type <- factor(
  changes$Site_type,
  levels = c("Donor", "Acceptor"),
  labels = c("Donor sites", "Acceptor sites")
)
changes$Predictor <- factor(
  changes$Predictor,
  levels = c("SpliceTransformer", "AlphaGenome (Raw)")
)

delta_panel <- ggplot(changes, aes(x = Delta_r, y = Predictor)) +
  geom_col(aes(fill = Direction), width = 0.48, orientation = "y") +
  scale_fill_manual(
    values = c(Decrease = "#C95353", Increase = "#B8DDB0"),
    guide = "none"
  ) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.4) +
  geom_text(
    aes(
      label = sprintf("%+.3f", Delta_r),
      hjust = ifelse(Delta_r < 0, 1.12, -0.12)
    ),
    size = 4.3
  ) +
  facet_grid(Site_type ~ .) +
  scale_x_continuous(
    breaks = seq(-0.04, 0.04, by = 0.02),
    labels = function(x) sprintf("%.2f", x)
  ) +
  coord_cartesian(xlim = c(-0.055, 0.055)) +
  labs(
    x = "Change in Pearson's r (real flanks minus N padding)",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 11, colour = "grey20"),
    axis.text.y = element_text(size = 12, colour = "grey20"),
    axis.title.x = element_text(size = 12, margin = margin(t = 7)),
    strip.text.y = element_text(size = 12, face = "bold"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(output_dir, "Pearson_score_vs_usage_delta.pdf"),
  plot = delta_panel, width = 8, height = 3.6, units = "in",
  bg = "white"
)

ggsave(
  file.path(output_dir, "Pearson_score_vs_usage_delta.png"),
  plot = delta_panel, width = 8, height = 3.6, units = "in",
  dpi = 300, bg = "white"
)

ggsave(
  file.path(output_dir, "Pearson_score_vs_usage_delta.tiff"),
  plot = delta_panel, device = "tiff",
  width = 8, height = 3.6, units = "in",
  dpi = 600, compression = "lzw", bg = "white"
)
