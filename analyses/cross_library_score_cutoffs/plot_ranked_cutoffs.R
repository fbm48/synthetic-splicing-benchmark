#!/usr/bin/env Rscript
# Usage: Rscript plot_ranked_cutoffs.R [folder] [Acceptor|Donor] [2|5|10]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) stop("Usage: Rscript plot_ranked_cutoffs.R [folder] [Acceptor|Donor] [2|5|10]")
folder <- if (length(args) >= 1L) args[[1L]] else "score_cutoffs_gt05"
site <- if (length(args) >= 2L) args[[2L]] else "Acceptor"
usage <- if (length(args) >= 3L) args[[3L]] else "5"
if (!site %in% c("Acceptor", "Donor") || !usage %in% c("2", "5", "10")) {
  stop("Expected Acceptor or Donor and an observed-usage threshold of 2, 5 or 10.")
}

prefix <- file.path(folder, sprintf("%s_usage_gt%02d", tolower(site), as.integer(usage)))
input <- paste0(prefix, "_library_cutoffs.tsv")
if (!file.exists(input)) stop("Missing input TSV: ", input)
data <- read.delim(input, na.strings = c("", "NA"), stringsAsFactors = FALSE,
                   colClasses = c(Score_cutoff = "character"))
predictors <- c(
  Splicetransformer = "SpliceTransformer", "Alphagenome-RAW" = "AlphaGenome (Raw)",
  "Alphagenome-USAGE" = "AlphaGenome (Usage)", SpliceAI = "SpliceAI",
  "Pangolin-RAW" = "Pangolin (Raw)", "Pangolin-USAGE" = "Pangolin (Usage)",
  OpenspliceAI = "OpenSpliceAI", NNSplice = "NNSplice",
  Splicefinder = "SpliceFinder", Spliceator = "Spliceator"
)
colors <- c(
  "Splicetransformer" = "red",
  "Alphagenome-RAW" = "#0072B2",
  "Alphagenome-USAGE" = "#009E73",
  "SpliceAI" = "#56B4E9",
  "Pangolin-RAW" = "#222222",
  "Pangolin-USAGE" = "#117733",
  "OpenspliceAI" = "purple2",
  "NNSplice" = "#F0E442",
  "Splicefinder" = "#D55E00",
  "Spliceator" = "#999999"
)
libraries <- c("GFP3125", "DoE", "ORFeome")
labels <- c("GFP_optimized", "GFP_DOE", "ORFeome")
markers <- c(16, 15, 17)
offsets <- c(0.19, 0, -0.19)
required <- c("Predictor", "Library", "Site", "Usage_gt", "Policy",
              "Target_recall_pct", "Score_cutoff", "Flagged_of_scored_pct", "Recall_pct",
              "Active")
if (!all(required %in% names(data))) stop("Missing columns in ", input)
data <- data[data$Predictor %in% names(predictors), ]
keys <- paste(data$Predictor, data$Library)
if (anyDuplicated(keys) || !setequal(keys, as.vector(outer(names(predictors), libraries, paste))) ||
    !isTRUE(all(data$Site == site & data$Usage_gt == as.integer(usage) / 100 &
                data$Policy == "Library-specific cutoff" & data$Target_recall_pct == 90))) {
  stop("Expected one matching cutoff row per predictor and library in ", input)
}
cutoff_text <- data$Score_cutoff
data$Score_cutoff <- suppressWarnings(as.numeric(cutoff_text))
has_cutoff <- !is.na(cutoff_text)
if (!is.numeric(data$Active) ||
    !isTRUE(all(is.finite(data$Active) & data$Active >= 0 & data$Active == floor(data$Active)))) {
  stop("Expected nonnegative integer counts in the Active column of ", input)
}
if (!identical(has_cutoff, !is.na(data$Flagged_of_scored_pct)) ||
    !isTRUE(all(data$Score_cutoff[has_cutoff] >= 0 & data$Score_cutoff[has_cutoff] <= 1 &
                data$Flagged_of_scored_pct[has_cutoff] >= 0 &
                data$Flagged_of_scored_pct[has_cutoff] <= 100 &
                data$Recall_pct[has_cutoff] >= 90 & data$Recall_pct[has_cutoff] <= 100))) {
  stop("Invalid cutoff, flagged fraction, or recall in ", input)
}
means <- vapply(names(predictors), function(p) {
  mean(data$Flagged_of_scored_pct[data$Predictor == p])
}, numeric(1))
order_ids <- names(means)[order(means, predictors, na.last = TRUE)]
ranks <- rank(means, ties.method = "min", na.last = "keep")
n <- length(order_ids)
ink <- "#182739"

# The original TSV values preserve the full precision of the reported cuts.
cutoff_table <- data.frame(
  Site = site,
  Usage_gt = as.integer(usage) / 100,
  Target_recall_pct = 90,
  Figure_rank = unname(ranks[order_ids]),
  Predictor = unname(predictors[order_ids]),
  Mean_flagged_pct = unname(means[order_ids])
)
for (library in libraries) {
  rows <- match(paste(order_ids, library), keys)
  cutoff_table[[paste0(library, "_score_cutoff")]] <- cutoff_text[rows]
  cutoff_table[[paste0(library, "_positive_sites")]] <- data$Active[rows]
}
cutoff_table$Observed_cutoff_min <- NA_character_
cutoff_table$Observed_cutoff_max <- NA_character_
for (i in seq_along(order_ids)) {
  rows <- which(data$Predictor == order_ids[i] & has_cutoff)
  if (length(rows) == length(libraries)) {
    cutoff_table$Observed_cutoff_min[i] <- cutoff_text[rows[which.min(data$Score_cutoff[rows])]]
    cutoff_table$Observed_cutoff_max[i] <- cutoff_text[rows[which.max(data$Score_cutoff[rows])]]
  }
}


draw <- function() {
  # Use the same linear-to-log transition for every site and usage threshold.
  lower <- 0.000001
  decade <- log10(lower)
  transform_score <- function(scores) {
    lower_segment <- scores < lower
    result <- log10(pmax(scores, lower))
    result[lower_segment] <- decade - 1 + scores[lower_segment] / lower
    result
  }
  ticks <- c(0, 10^seq(decade, 0))
  x <- transform_score(ticks)
  span <- diff(range(x))
  axis_limits <- range(x) + c(-1, 1) * 0.018 * span
  par(mar = c(7.3, 14, 8, 9.5), family = "sans", fg = ink)
  plot.new()
  plot.window(xlim = axis_limits, ylim = c(0.45, n + 0.55), xaxs = "i", yaxs = "i")
  shades <- rev(seq_len(n))[seq_len(n) %% 2L == 1L]
  rect(axis_limits[1], shades - 0.5, axis_limits[2], shades + 0.5,
       col = "#F4F7FA", border = NA)
  abline(v = x, col = "#DFE7EF")
  axis(1, at = x, labels = vapply(ticks, format, "", scientific = FALSE, trim = TRUE),
       cex.axis = 0.83, mgp = c(2, 0.55, 0), tcl = -0.24, gap.axis = 0)
  mtext(paste(site, "score cutoff"), side = 1, line = 2, cex = 0.93)

  left <- axis_limits[1] - 0.035 * span
  right <- axis_limits[2] + 0.035 * span
  text(left, n + 0.9, "Predictor", adj = c(1, 0.5), xpd = NA, font = 2)
  text(right, n + 0.9, "Mean flagged (%)", adj = c(0, 0.5), xpd = NA, font = 2)
  filled_markers <- c(21, 22, 24)
  for (i in seq_along(order_ids)) {
    id <- order_ids[[i]]
    y <- n + 1 - i
    label <- if (is.na(ranks[id])) predictors[id] else sprintf("%02d  %s", ranks[id], predictors[id])
    flagged <- if (is.na(means[id])) "n/a" else sprintf("%.2f", means[id])
    # Keep the yellow NNSplice markers visible on both row backgrounds.
    label_color <- if (id == "NNSplice") ink else colors[id]
    text(left, y, label, adj = c(1, 0.5), xpd = NA, col = label_color, font = 2, cex = 0.94)
    text(right, y, flagged, adj = c(0, 0.5), xpd = NA, cex = 0.94)
    panel <- data[data$Predictor == id, ]
    cutoff <- panel$Score_cutoff[match(libraries, panel$Library)]
    ok <- !is.na(cutoff)
    points(transform_score(cutoff[ok]), y + offsets[ok],
           pch = filled_markers[ok], bg = colors[id],
           col = if (id == "NNSplice") ink else colors[id], cex = 0.94)
  }
  legend(grconvertX(0.06, "ndc", "user"), grconvertY(0.88, "ndc", "user"),
         legend = labels, pch = markers, col = "#354C63",
         horiz = TRUE, bty = "n", xpd = NA, cex = 0.94)
  header_x <- grconvertX(0.06, "ndc", "user")
  text(header_x, grconvertY(0.962, "ndc", "user"),
       "Predictor score cutoffs across libraries", adj = c(0, 1), xpd = NA, font = 2, cex = 1.65)
  text(header_x, grconvertY(0.913, "ndc", "user"),
       sprintf("%s sites with observed usage >%s%%  |  At least 90%% recovery", site, usage),
       adj = c(0, 1), xpd = NA, col = "#42566B", cex = 0.96)
  note <- paste("Rows are ordered by the mean percentage of scored positions flagged, with equal weight per library.",
                "Symbols show the highest cutoff reaching at least 90% recovery, with ties retained.",
                "The score axis is linear from 0 to 0.000001 and log10 from 0.000001 to 1.",
                "Symbols are offset vertically for legibility.", sep = "\n")
  if (anyNA(means)) note <- paste(note, "Predictors missing a cutoff in any library are unranked.")
  text(header_x, grconvertY(0.028, "ndc", "user"), note,
       adj = c(0, 0), xpd = NA, col = "#42566B", cex = 0.74)
}

render <- function(open_device) {
  open_device()
  on.exit(dev.off())
  draw()
}

stem <- paste0(prefix, "_ranked_cutoffs")
table_path <- paste0(stem, ".tsv")
write.table(cutoff_table, table_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
message("Saved ", table_path)
pdf_path <- paste0(stem, ".pdf")
png_path <- paste0(stem, ".png")
render(function() pdf(pdf_path, width = 10, height = 6.8, useDingbats = FALSE))
message("Saved ", pdf_path)

temporary_png <- tempfile(tmpdir = folder, fileext = ".png")
if (capabilities("cairo")) {
  tryCatch(
    suppressWarnings(render(function() png(temporary_png, width = 10, height = 6.8,
                                            units = "in", res = 300, type = "cairo",
                                            bg = "white"))),
    error = function(error) unlink(temporary_png)
  )
}
if (!isTRUE(file.size(temporary_png) > 0) && nzchar(Sys.which("pdftoppm"))) {
  status <- system2("pdftoppm", c("-singlefile", "-r", "300", "-png", shQuote(pdf_path),
                                 shQuote(tools::file_path_sans_ext(temporary_png))))
  if (status != 0L) unlink(temporary_png)
}
if (isTRUE(file.size(temporary_png) > 0)) {
  if (!file.rename(temporary_png, png_path)) {
    unlink(temporary_png)
    stop("Could not write ", png_path)
  }
  message("Saved ", png_path)
} else {
  warning("PNG could not be generated. The PDF was saved.", call. = FALSE)
}
