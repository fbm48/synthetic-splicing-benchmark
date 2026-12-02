#!/usr/bin/env Rscript
# Redraw Supplementary Figure 6 panels A and C from archived tables.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript SCRIPT <input-dir> <output-dir>")
analysis_dir <- args[1]
output_dir <- args[2]
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
if (!requireNamespace('ggplot2', quietly = TRUE)) stop('Package ggplot2 is required.')
library(ggplot2)

read_saved <- function(filename, required) {
  path <- file.path(analysis_dir, filename)
  if (!file.exists(path)) stop('Missing saved table: ', path)
  d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  missing <- setdiff(required, names(d))
  if (length(missing)) stop('Missing columns in ', filename, ': ', paste(missing, collapse = ', '))
  d
}
scatter <- read_saved('Scatter_plot_sample.tsv', c('Site', 'original', 'flanks'))
metrics <- read_saved('Score_comparison_summary.tsv',
                      c('Site', 'Comparison', 'Subset', 'Pearson', 'Spearman', 'N_constructs', 'N_positions'))
results <- read_saved('PR_AUC_all_thresholds.tsv',
                      c('Site', 'Condition', 'Usage_threshold', 'PR_AUC', 'N_constructs'))

site_levels <- c('donor', 'acceptor')
site_titles <- c(donor = 'Donor', acceptor = 'Acceptor')
for (d in list(scatter, metrics, results)) {
  if (any(!d$Site %in% site_levels)) stop('Unexpected site type in saved tables.')
}
scatter$Site <- factor(scatter$Site, levels = site_levels)
metrics$Site <- factor(metrics$Site, levels = site_levels)
results$Site <- factor(results$Site, levels = site_levels)
if (any(!is.finite(as.matrix(scatter[c('original', 'flanks')])))) stop('Invalid scatter values.')
if (any(as.matrix(scatter[c('original', 'flanks')]) < 0) ||
    any(as.matrix(scatter[c('original', 'flanks')]) > 1)) stop('Scatter scores outside [0,1].')

annotations <- metrics[metrics$Comparison == 'Current original vs flanks' &
                         metrics$Subset == 'All evaluated', ]
if (nrow(annotations) != 2 || anyDuplicated(annotations$Site)) {
  stop('Expected one full-data correlation summary per site type.')
}
annotations$label <- sprintf('Pearson r = %.3f\nSpearman rho = %.3f',
                            annotations$Pearson, annotations$Spearman)

# Keep precisely the previous display transform, but label ticks by Raw score.
# Tick placement log10(score + epsilon) makes the zero label exact as well.
epsilon <- 1e-6
scatter$x <- log10(scatter$original + epsilon)
scatter$y <- log10(scatter$flanks + epsilon)
score_ticks <- c(0, 0.0001, 0.01, 1)
tick_positions <- log10(score_ticks + epsilon)
tick_labels <- c('0', '0.0001', '0.01', '1')
limits <- log10(c(0, 1) + epsilon)

style <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = '#ECEFF1', linewidth = 0.35),
    panel.border = element_rect(colour = '#737A80', linewidth = 0.5),
    strip.background = element_rect(fill = '#F0F3F5', colour = '#737A80', linewidth = 0.5),
    strip.text = element_text(face = 'bold', size = 11),
    panel.spacing.x = grid::unit(1.7, 'lines'),
    legend.position = 'bottom',
    legend.title = element_blank(),
    legend.key.width = grid::unit(1.3, 'lines'),
    plot.title = element_text(face = 'bold', size = 13, margin = margin(b = 8)),
    plot.subtitle = element_text(size = 9.5, colour = '#505860', margin = margin(b = 9)),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10, colour = '#40464C'),
    plot.margin = margin(10, 16, 10, 12)
  )

panel_a <- ggplot(scatter, aes(x, y)) +
  geom_abline(slope = 1, intercept = 0, colour = '#C66A52', linewidth = 0.55) +
  geom_point(size = 0.3, alpha = 0.14, colour = '#246478') +
  geom_text(data = annotations, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.04, vjust = 1.15,
            size = 3.25, lineheight = 1.15) +
  facet_wrap(~Site, nrow = 1, labeller = as_labeller(site_titles)) +
  scale_x_continuous(breaks = tick_positions, labels = tick_labels,
                     expand = expansion(mult = 0.04)) +
  scale_y_continuous(breaks = tick_positions, labels = tick_labels,
                     expand = expansion(mult = 0.04)) +
  coord_fixed(xlim = limits, ylim = limits) +
  labs(
    title = 'A  Concordance of SpliceTransformer scores',
    subtitle = 'Logarithmic axes with a 0.000001 offset; tick labels show original scores',
    x = 'SpliceTransformer score: original N padding',
    y = 'SpliceTransformer score: real flanks'
  ) + style

condition_labels <- c(original = 'Original N padding', flanks = 'Real flanks')
if (any(!results$Condition %in% names(condition_labels))) stop('Unexpected condition.')
results$Condition_label <- factor(condition_labels[results$Condition], levels = unname(condition_labels))
colours <- c('Original N padding' = '#454545', 'Real flanks' = '#008C95')
counts <- unique(results[c('Site', 'N_constructs')])
if (nrow(counts) != 2 || anyDuplicated(counts$Site)) stop('Inconsistent construct counts.')
results <- results[order(results$Site, results$Condition_label, results$Usage_threshold), ]

# Average only thresholds with valid PR-AUC in both conditions.
original <- subset(results, Condition == 'original', c('Site', 'Usage_threshold', 'PR_AUC'))
flanks <- subset(results, Condition == 'flanks', c('Site', 'Usage_threshold', 'PR_AUC'))
paired <- merge(original, flanks, by = c('Site', 'Usage_threshold'),
                suffixes = c('_original', '_flanks'))
paired <- subset(paired, is.finite(PR_AUC_original) & is.finite(PR_AUC_flanks))
means <- aggregate(cbind(PR_AUC_original, PR_AUC_flanks) ~ Site, paired, mean)
if (nrow(means) != 2L) stop('Expected a paired PR-AUC mean for each site type.')
means$original_label <- sprintf('Original N padding PR-AUC: %.3f', means$PR_AUC_original)
means$flanks_label <- sprintf('Real flanks PR-AUC: %.3f', means$PR_AUC_flanks)

panel_c <- ggplot(results, aes(Usage_threshold, PR_AUC, colour = Condition_label)) +
  geom_line(linewidth = 0.75, na.rm = TRUE) +
  geom_text(data = means, aes(x = 0.99, y = 0.95, label = original_label),
            inherit.aes = FALSE, hjust = 1, size = 3.1) +
  geom_text(data = means, aes(x = 0.99, y = 0.85, label = flanks_label),
            inherit.aes = FALSE, hjust = 1, size = 3.1, colour = '#008C95') +
  facet_wrap(~Site, nrow = 1, labeller = as_labeller(site_titles)) +
  scale_colour_manual(values = colours, drop = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = c('0', '0.25', '0.50', '0.75', '1')) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = c('0', '0.25', '0.50', '0.75', '1')) +
  labs(
    title = 'C  Predictive performance on identical experimental positions',
    subtitle = 'Constructs with at least 50 reads; positives exceed each indicated usage threshold',
    x = 'Experimental splice-site usage threshold',
    y = 'PR-AUC'
  ) + style

render_figure <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    2, 1, heights = grid::unit(c(1.23, 1), 'null'))))
  print(panel_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(panel_c, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  grid::popViewport()
}

prefix <- file.path(output_dir, 'SpliceTransformer_flanks_sensitivity_AC')
pdf(paste0(prefix, '.pdf'), width = 10, height = 9.4, useDingbats = FALSE)
tryCatch(render_figure(), finally = dev.off())
# Use native Windows device when applicable; no interactive plotting window.
if (.Platform$OS.type == 'windows') {
  png(paste0(prefix, '.png'), width = 10, height = 9.4, units = 'in', res = 300, type = 'windows')
} else {
  png(paste0(prefix, '.png'), width = 10, height = 9.4, units = 'in', res = 300)
}
tryCatch(render_figure(), finally = dev.off())
message('Saved: ', prefix, '.pdf and .png')
message('Replot only: predictions, correlations and PR-AUC were not recalculated.')
# Scatter uses the saved sample (up to 30,000 points per site type); correlations
# come from all evaluated positions. Missing/invalid PR-AUC values remain NA.
