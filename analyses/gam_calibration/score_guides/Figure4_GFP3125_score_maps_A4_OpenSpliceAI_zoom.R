# GFP3125 score maps with the historical A4 styling.
# Plot with the saved GFP3125 models using mgcv.
# Set getwd() to the input project folder, or pass that folder to Rscript.
# Run from GAM using the reviewed full_GFP3125 and rescue outputs.
# Required: current GFP3125 input TSVs, exported probability grids and saved model RDS files.
# Updated High-GC GFP score guides. Run from GAM on Eddie.
# Rscript Figure4_GFP3125_score_maps_A4_OpenSpliceAI_zoom.R [GAM_DIR [NEW_OUTPUT_DIR]]
if (!requireNamespace("mgcv", quietly = TRUE)) stop("Missing R package mgcv")
args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: [GAM_DIR [NEW_OUTPUT_DIR]]")
ROOT_DIR <- normalizePath(if (length(args)) args[1] else getwd(),
  winslash = "/", mustWork = TRUE)
DONOR_INPUT <- file.path(ROOT_DIR,
  "Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv")
ACCEPTOR_INPUT <- file.path(ROOT_DIR,
  "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv")
USAGE_THRESHOLD <- 0.02
SCORE_COVERAGE <- 0.90
EXPORT_PNG <- TRUE
predictors <- c("Splicetransformer", "Alphagenome-RAW", "Alphagenome-USAGE",
  "SpliceAI", "Pangolin-RAW", "Pangolin-USAGE", "OpenspliceAI", "GeneSplicer",
  "NNSplice", "PSSM", "Splicefinder", "Spliceator", "MaxEntScan")
pretty_names <- c("SpliceTransformer", "AlphaGenome (Raw)", "AlphaGenome (Usage)",
  "SpliceAI", "Pangolin (Raw)", "Pangolin (Usage)", "OpenSpliceAI", "GeneSplicer",
  "NNSplice", "PSSM", "SpliceFinder", "Spliceator", "MaxEntScan")

read_checked <- function(path) {
  if (!file.exists(path)) stop("Missing source: ", path)
  d <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (anyDuplicated(names(d))) stop("Duplicated columns in ", path)
  d
}

probability_path <- function(site, suffix) {
  predictor <- paste(site, suffix, sep = "_")
  if (site == "Acceptor" && suffix == "Alphagenome-USAGE") {
    root <- file.path(ROOT_DIR, "rescue_GFP3125_Acceptor_AGU")
    if (!identical(readLines(file.path(root, "DECISION.txt"), n = 1L, warn = FALSE),
                   "FALLBACK SELECT: newton_from_bfgs")) stop("Unexpected GFP rescue decision")
    folder <- file.path(root, "newton_from_bfgs")
    audit <- read_checked(file.path(folder, "audit.tsv"))
    if (nrow(audit) != 1L || audit$Status != "CANDIDATE_OK" ||
        audit$Dataset != "GFP3125") stop("Unexpected rescue audit")
    return(file.path(folder, "probabilities.tsv"))
  }
  folder <- file.path(ROOT_DIR, paste0("full_GFP3125_", site))
  audit <- read_checked(file.path(folder, paste0(site, "_fullrow_standardized_audit.tsv")))
  row <- audit[which(audit$Predictor == predictor), , drop = FALSE]
  if (nrow(row) != 1L || row$Status != "CANDIDATE_OK" ||
      row$Dataset != "GFP3125") stop("Unexpected audit for ", predictor)
  file.path(folder, paste0(predictor, "_probabilities.tsv"))
}

evaluate_saved_model <- function(bundle, scores) {
  nonnegative <- identical(bundle$transformation, "log10(x+0.001), then standardize")
  base <- if (nonnegative) log10(scores + 0.001) else
    (scores - bundle$raw_center) / bundle$raw_scale
  transformed <- (base - bundle$transformed_center) / bundle$transformed_scale
  probabilities <- as.matrix(predict(bundle$model,
    newdata = data.frame(score_trans = transformed), type = "response"))
  if (!identical(dim(probabilities), c(length(scores), 5L)) ||
      any(!is.finite(probabilities)) || any(probabilities < -1e-8 | probabilities > 1+1e-8) ||
      any(abs(rowSums(probabilities)-1) > 1e-8)) stop("Invalid model probabilities")
  colnames(probabilities) <- category_columns
  probabilities
}

category_columns <- c("cat_none", "cat_verylow", "cat_low", "cat_mid", "cat_high")
category_labels <- c("No detected usage", ">0 to 2%", ">2 to 10%", ">10 to 30%", ">30%")
category_colors <- c("#C6F6CE", "#FFD20A", "#FFA514", "#DF0B0B", "#5B2A91")
# Darker green/yellow/orange borders remain visible on a light label background.
category_tag_colors <- c("#368447", "#A07A00", "#BD6A00", "#DF0B0B", "#5B2A91")
out <- if (length(args) == 2L) args[2L] else
  file.path(ROOT_DIR, "Figure4_GFP3125_score_maps_A4_OpenSpliceAI_zoom")
if (file.exists(out) || dir.exists(out)) stop("Output already exists: ", out)

numeric_checked <- function(x, label) {
  y <- suppressWarnings(as.numeric(x))
  bad <- !is.na(x) & nzchar(trimws(as.character(x))) & is.na(y)
  if (any(bad)) stop("Non-numeric values in ", label)
  y
}
read_sites <- function(path, site) {
  d <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE,
    stringsAsFactors = FALSE, comment.char = "", quote = "\"",
    na.strings = c("NA", "NaN", "", "NULL"), fileEncoding = "UTF-8-BOM")
  names(d) <- trimws(names(d))
  compatible <- if (site == "Donor") "Donor_GT" else "Acceptor_AG"
  required <- c("Sample", "Position", "Splicing", compatible,
    paste0(site, "_", predictors))
  if (!all(required %in% names(d))) stop("Missing columns in ", site, ": ",
    paste(setdiff(required, names(d)), collapse = ", "))
  if (anyDuplicated(d[c("Sample", "Position")]))
    stop("Duplicate Sample-Position rows in ", site, ".")
  d$Splicing <- numeric_checked(d$Splicing, paste0(site, " Splicing"))
  if (any(is.finite(d$Splicing) & (d$Splicing < 0 | d$Splicing > 1)))
    stop("Splicing must be a fraction from 0 to 1.")
  flag <- toupper(trimws(as.character(d[[compatible]])))
  d[!is.na(flag) & flag %in% c("YES", "TRUE", "1"), , drop = FALSE]
}
read_probabilities <- function(path) {
  if (!file.exists(path)) stop("Missing GAM probabilities: ", path)
  d <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE,
    stringsAsFactors = FALSE, comment.char = "", quote = "\"",
    na.strings = c("NA", "NaN", "", "NULL"))
  if ("Score_real" %in% names(d) && !"score_real" %in% names(d))
    names(d)[names(d) == "Score_real"] <- "score_real"
  req <- c("score_real", category_columns)
  if (!all(req %in% names(d))) stop("Missing probability columns: ", path)
  d <- d[req]
  for (nm in req) d[[nm]] <- numeric_checked(d[[nm]], nm)
  d <- d[apply(as.matrix(d), 1, function(z) all(is.finite(z))), , drop = FALSE]
  if (nrow(d) < 2L || length(unique(d$score_real)) < 2L)
    stop("Insufficient probability grid: ", path)
  d <- aggregate(d[category_columns], list(score_real = d$score_real), mean)
  d <- d[order(d$score_real), , drop = FALSE]
  p <- as.matrix(d[category_columns])
  if (any(p < -1e-8 | p > 1+1e-8)) stop("Invalid probabilities: ", path)
  p[p < 0] <- 0; p[p > 1] <- 1
  totals <- rowSums(p)
  if (any(totals <= 0) || max(abs(totals-1)) > 1e-4)
    stop("Probabilities do not sum to one: ", path)
  d[category_columns] <- as.data.frame(p/totals)
  d
}
# Show the low-score transition on the original score scale.
INCLUDE_OPENSPLICEAI <- TRUE
OPEN_ZOOM_MAX <- c(Donor = 0.005, Acceptor = 0.005)
# Optional exact lookup scores, separately for each predictor/site.
# Manual table sequences must be supported, equally spaced, and have 8-12 values.
# Lookup scores are selected automatically within each supported zoom interval.
LOOKUP_SCORES <- list()
# Optional manual in-plot scores (5 to 8 equally spaced scores per panel).
# Example: PLOT_SCORES[["Donor_Splicetransformer"]] <- seq(.05, .30, .05)
PLOT_SCORES <- list()
TABLE_MIN_COLUMNS <- 8L
TABLE_MAX_COLUMNS <- 12L

dir.create(out, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
input_paths <- c(Donor = DONOR_INPUT, Acceptor = ACCEPTOR_INPUT)
for (site in names(input_paths)) {
  metadata <- read_checked(file.path(ROOT_DIR, paste0("full_GFP3125_", site),
                                    "run_metadata.tsv"))
  if (nrow(metadata) != 1L || metadata$Dataset != "GFP3125" ||
      metadata$Site != site ||
      metadata$MD5 != unname(tools::md5sum(input_paths[[site]]))) {
    stop("Input differs from the fitted GAM source for ", site)
  }
}
site_data <- list(Donor = read_sites(input_paths[["Donor"]], "Donor"),
  Acceptor = read_sites(input_paths[["Acceptor"]], "Acceptor"))
score_label <- function(x) vapply(x, function(z)
  format(signif(z, 4), trim = TRUE, scientific = FALSE), character(1))
percent_label <- function(x) ifelse(x > 0 & x < .001, "<0.1%", sprintf("%.1f%%", 100*x))
prob_at <- function(prob, xx) {
  bundle <- attr(prob, "model_bundle")
  if (!is.null(bundle)) return(evaluate_saved_model(bundle, xx))
  ans <- vapply(category_columns, function(nm)
    approx(prob$score_real, prob[[nm]], xout = xx, rule = 1)$y,
    numeric(length(xx)))
  matrix(ans, nrow = length(xx), ncol = length(category_columns),
    dimnames = list(NULL, category_columns))
}
plot_scores_positive <- function(upper, lower, key) {
  custom <- PLOT_SCORES[[key]]
  if (!is.null(custom)) {
    z <- sort(unique(as.numeric(custom)))
    if (length(z) < 5L || length(z) > 8L ||
        any(!is.finite(z) | z < lower | z > upper))
      stop("Use 5-8 supported plot scores for ", key)
    if (max(abs(diff(z)-mean(diff(z)))) > 1e-8*max(1, upper))
      stop("Plot scores must be equally spaced: ", key)
    return(z)
  }
  # Prefer conventional, evenly spaced score values away from the right edge.
  steps <- sort(unique(as.vector(outer(c(1, 2, 2.5, 5),
    10^seq(floor(log10(upper))-3, ceiling(log10(upper))), "*"))))
  options <- lapply(steps, function(step) {
    if (step > upper || upper/step > 1000) return(numeric())
    z <- seq(step, upper, by = step)
    z[z >= max(lower, .04*upper) & z <= .95*upper]
  })
  good <- which(lengths(options) >= 5L & lengths(options) <= 8L)
  if (length(good)) return(options[[good[which.min(abs(lengths(options)[good]-6L))]]])
  seq(lower+.12*(upper-lower), lower+.92*(upper-lower), length.out = 6)
}
reference_scores_positive <- function(upper, lower, key, plotted) {
  custom <- LOOKUP_SCORES[[key]]
  if (!is.null(custom)) {
    z <- sort(unique(as.numeric(custom)))
    if (length(z) < TABLE_MIN_COLUMNS || length(z) > TABLE_MAX_COLUMNS ||
        any(!is.finite(z) | z < lower | z > upper))
      stop("Use 8-12 supported lookup scores for ", key)
    if (max(abs(diff(z)-mean(diff(z)))) > 1e-8*max(upper, .Machine$double.eps))
      stop("Lookup scores must be equally spaced: ", key)
    return(z)
  }
  # Conventional steps; retain a regular sequence even when graph scores coincide.
  steps <- sort(unique(as.vector(outer(c(1, 1.5, 2, 2.5, 3, 5),
    10^seq(floor(log10(upper))-3, ceiling(log10(upper))), "*"))))
  options <- lapply(steps, function(step) {
    if (step > upper || upper/step > 1000) return(numeric())
    z <- seq(step, upper, by = step)
    head(z[z >= lower], TABLE_MAX_COLUMNS)
  })
  good <- which(lengths(options) >= TABLE_MIN_COLUMNS)
  if (length(good)) {
    cost <- vapply(options[good], function(z)
      (upper-tail(z, 1))/(upper-lower)+.015*abs(length(z)-11L), numeric(1))
    return(options[[good[which.min(cost)]]])
  }
  # Narrow supported ranges: use a regular sequence wholly inside support.
  seq(lower+.05*(upper-lower), lower+.95*(upper-lower), length.out = 10)
}
# Use the same regular spacing strategy on signed score ranges.
# Positive-score predictors retain the exact version 2 lookup selection.
plot_scores <- function(upper, lower, key) {
  if (lower >= 0) return(plot_scores_positive(upper, lower, key))
  custom <- PLOT_SCORES[[key]]
  if (!is.null(custom)) {
    z <- sort(unique(as.numeric(custom)))
    if (length(z) < 5L || length(z) > 8L ||
      any(!is.finite(z) | z < lower | z > upper) ||
      max(abs(diff(z)-mean(diff(z)))) > 1e-8*(upper-lower))
      stop("Use 5-8 equally spaced supported plot scores: ", key)
    return(z)
  }
  lower+plot_scores_positive(upper-lower, 0, key)
}
reference_scores <- function(upper, lower, key, plotted) {
  if (lower >= 0) return(reference_scores_positive(upper, lower, key, plotted))
  custom <- LOOKUP_SCORES[[key]]
  if (!is.null(custom)) {
    z <- sort(unique(as.numeric(custom)))
    if (length(z) < TABLE_MIN_COLUMNS || length(z) > TABLE_MAX_COLUMNS ||
      any(!is.finite(z) | z < lower | z > upper) ||
      max(abs(diff(z)-mean(diff(z)))) > 1e-8*(upper-lower))
      stop("Use 8-12 equally spaced supported table scores: ", key)
    return(z)
  }
  lower+reference_scores_positive(upper-lower, 0, key, plotted-lower)
}
# Stack-order label placement: preserve order with minimum vertical separation.
# Leader lines connect moved labels to the true midpoint of each category.
spread_labels <- function(target, gap = .047, low = .03, high = .97) {
  y <- pmin(high, pmax(low, target))
  for (i in 2:length(y)) y[i] <- max(y[i], y[i-1]+gap)
  if (tail(y, 1) > high) y <- y-(tail(y, 1)-high)
  for (i in rev(seq_len(length(y)-1L))) y[i] <- min(y[i], y[i+1]-gap)
  if (y[1] < low) y <- y+(low-y[1])
  y
}
pages <- list(); audit <- list(); lookups <- list(); model_status <- list()
used_models <- character()
for (j in seq_along(predictors)) {
  if (predictors[j] == "OpenspliceAI" && !INCLUDE_OPENSPLICEAI) next
  panels <- list()
  for (site in c("Donor", "Acceptor")) {
    d <- site_data[[site]]
    key <- paste0(site, "_", predictors[j])
    scores <- numeric_checked(d[[key]], key)
    valid <- is.finite(scores) & is.finite(d$Splicing)
    positive <- scores[valid & d$Splicing > USAGE_THRESHOLD]
    if (!length(positive)) stop("No sites with usage >2%: ", key)
    q90 <- unname(quantile(positive, SCORE_COVERAGE, type = 1))
    prob_path <- probability_path(site, predictors[j])
    prob <- read_probabilities(prob_path)
    model_path <- file.path(dirname(prob_path), paste0(key, "_model.rds"))
    bundle <- readRDS(model_path)
    if (!identical(bundle$dataset, "GFP3125") ||
        !identical(bundle$site, site) || !identical(bundle$predictor, key))
      stop("Model identity mismatch: ", model_path)
    reproduced <- evaluate_saved_model(bundle, prob$score_real)
    if (max(abs(reproduced - as.matrix(prob[category_columns]))) > 1e-7)
      stop("Saved model does not reproduce the exported probabilities: ", key)
    attr(prob, "model_bundle") <- bundle
    used_models <- unique(c(used_models, model_path))
    # Signed predictors start at the empirical minimum score (or zero if positive).
    left <- min(0, min(scores[valid]))
    lower <- max(left, min(prob$score_real))
    # PSSM starts at its first supported score, avoiding a blank axis interval.
    if (predictors[j] == "PSSM") left <- lower
    upper <- q90
    tol <- 1e-10*max(1, abs(q90))
    if (q90 > max(prob$score_real)+tol)
      stop("90th percentile exceeds exported GAM support for ", key,
        ": q90=", signif(q90, 6),
        "; grid range=", paste(signif(range(prob$score_real), 6), collapse=" to "),
        ". A wider prediction export from the original model is required.")
    open_zoom <- predictors[j] == "OpenspliceAI"
    range_adjusted <- !open_zoom && q90 <= lower
    if (open_zoom) {
      upper <- OPEN_ZOOM_MAX[[site]]
      if (upper <= lower || upper > max(prob$score_real))
        stop("OpenSpliceAI zoom exceeds the supported score range for ", key)
    } else if (range_adjusted) {
      available <- prob$score_real[prob$score_real > lower]
      if (!length(available))
        stop("No non-degenerate supported GAM interval for ", key,
          ": q90=", q90, "; supported lower=", lower)
      upper <- available[min(20L, length(available))]
      warning(key, ": original q90=", signif(q90, 6),
        "; supported lower=", signif(lower, 6),
        ". Display range extended to ", signif(upper, 6),
        " to obtain a non-degenerate panel. Original q90 retained in audit.")
    }
    upper <- min(upper, max(prob$score_real))
    xx <- seq(lower, upper, length.out = 2001L)
    pp <- prob_at(prob, xx)
    if (any(!is.finite(pp))) stop("Unsupported interpolation: ", key)
    native <- sum(prob$score_real >= lower & prob$score_real <= upper)
    if (native < 20L) message(key, ": ", native,
      " exported grid points in zoom; predicting 2,001 points from the saved model.")
    annotation_scores <- plot_scores(upper, lower, key)
    annotation_probs <- prob_at(prob, annotation_scores)
    dense_export <- data.frame(score_real = xx, pp)
    write.table(dense_export, file.path(out, paste0(key, "_zoom_probabilities.tsv")),
      sep = "\t", quote = FALSE, row.names = FALSE)
    refs <- reference_scores(upper, lower, key, annotation_scores)
    rp <- prob_at(prob, refs)
    panels[[site]] <- list(site = site, name = pretty_names[j], x = xx,
      probabilities = pp, left = left, upper = upper, q90 = q90, refs = refs, rp = rp,
      not_fitted = FALSE,
      annotation_scores = annotation_scores, annotation_probs = annotation_probs)
    model_status[[length(model_status)+1L]] <- data.frame(
      Site = site, Predictor = key, Status = "FITTED", Probability_source = prob_path)
    audit[[length(audit)+1L]] <- data.frame(Site = site, Predictor = key,
      N_usage_gt_2pct = length(positive), Score_quantile90 = q90,
      Displayed_lower_score = left, Displayed_upper_score = upper, Supported_lower_score = lower,
      Degenerate_range_extended = range_adjusted,
      Fraction_usage_gt_2pct_inside_range = mean(positive >= left-tol & positive <= upper+tol),
      Native_GAM_grid_points = native, Zoom_points = length(xx), Low_score_zoom = open_zoom,
      Input_source = input_paths[[site]], Probability_source = prob_path)
    lookup <- data.frame(Site = site, Predictor = key, Score = refs,
      Supported = apply(rp, 1, function(z) all(is.finite(z))))
    lookup[category_columns] <- as.data.frame(100*rp)
    lookup$Location <- "Table"
    inplot <- data.frame(Site = site, Predictor = key, Score = annotation_scores,
      Supported = TRUE)
    inplot[category_columns] <- as.data.frame(100*annotation_probs)
    inplot$Location <- "Graph"
    lookups[[length(lookups)+1L]] <- rbind(lookup, inplot)
  }
  pages[[predictors[j]]] <- panels
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)

draw_table <- function(p) {
  par(mar = c(.1, .1, .1, .1))
  plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  if (isTRUE(p$not_fitted)) {
    text(.5, .55, "Category probabilities unavailable: model not fitted.", cex = .8)
    return(invisible(NULL))
  }
  text(.02, .94, "Category probabilities at reference scores (%)", adj = 0,
    font = 2, cex = .78)
  n <- length(p$refs); xs <- seq(.275, .975, length.out = n)
  text(.02, .78, "Score", adj = 0, cex = .72, font = 2)
  header <- score_label(p$refs)
  header_cex <- min(.60, .86*min(diff(xs))/max(strwidth(header, cex = 1, font = 2)))
  text(xs, .78, header, cex = header_cex, font = 2)
  ys <- seq(.63, .11, length.out = 5)
  for (k in seq_along(category_columns)) {
    rect(.02, ys[k]-.025, .04, ys[k]+.025, col = category_colors[k], border = "#777777")
    text(.055, ys[k], category_labels[k], adj = 0, cex = .7)
    labels <- ifelse(is.finite(p$rp[,k]), sub("%$", "", percent_label(p$rp[,k])), "--")
    value_cex <- min(.60, .86*min(diff(xs))/max(strwidth(labels, cex = 1)))
    text(xs, ys[k], labels, cex = value_cex)
  }
}
# Regular decimal-friendly ticks, anchored at zero even for signed scores.
# Steps 1 or 5 times a power of ten yield simple fifth-step subdivisions:
# e.g. 0.05/0.01, 0.01/0.002, 0.005/0.001, 5/1.
score_axis_ticks <- function(left, upper, step_override = NULL) {
  span <- upper-left
  if (!is.finite(span) || span <= 0) stop("Invalid score axis range.")
  powers <- 10^seq(floor(log10(span))-2, ceiling(log10(span))+1)
  candidates <- sort(unique(c(powers, 5*powers)))
  make_major <- function(step) {
    idx <- seq(ceiling(left/step-1e-10), floor(upper/step+1e-10))
    z <- idx*step
    z[abs(z) < step*1e-10] <- 0
    z
  }
  counts <- vapply(candidates, function(step) {
    max(0, floor(upper/step+1e-10)-ceiling(left/step-1e-10)+1)
  }, numeric(1))
  suitable <- which(counts >= 2 & counts <= 17)
  if (!length(suitable)) stop("Cannot construct regular score-axis ticks.")
  step <- if (is.null(step_override)) candidates[suitable[1]] else step_override
  if (length(step) != 1L || !is.finite(step) || step <= 0)
    stop("Invalid manual score-axis step.")
  major <- make_major(step)
  # Exclude multiples of five: four short ticks per main interval.
  idx <- seq(ceiling(5*left/step-1e-10), floor(5*upper/step+1e-10))
  minor <- idx[idx %% 5 != 0]*step/5
  list(major = major, minor = minor, step = step)
}
draw_panel <- function(p) {
  par(mar = c(4.6, 4.5, 2.5, .8), mgp = c(2.4, .7, 0))
  if (isTRUE(p$not_fitted)) {
    plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
    title(main = p$site, cex.main = 1.1)
    box(col = "#AAAAAA")
    text(.5, .55, "Model not fitted", font = 2, cex = 1.1)
    text(.5, .4, "Insufficient distinct finite acceptor scores in the original analysis.", cex = .8)
    return(invisible(NULL))
  }
  span <- p$upper-p$left
  plot(NA, xlim = c(p$left, p$upper), ylim = c(0, 1), xaxs = "i", yaxs = "i",
    xaxt = "n", yaxt = "n", xlab = paste(p$name, tolower(p$site), "score"),
    ylab = "Predicted category probability (%)", main = p$site,
    cex.main = 1.1, cex.lab = .88)
  bottom <- rep(0, length(p$x)); boundaries <- list()
  for (k in rev(seq_along(category_columns))) {
    top <- bottom+p$probabilities[,k]
    polygon(c(p$x, rev(p$x)), c(bottom, rev(top)), col = category_colors[k], border = NA)
    boundaries[[length(boundaries)+1L]] <- top
    bottom <- top
  }
  # Fine guides remain straight: they do not imply extra model resolution.
  step_override <- if (p$name == "AlphaGenome (Raw)" && p$site == "Acceptor")
    .005 else NULL
  ticks <- score_axis_ticks(p$left, p$upper, step_override)
  major <- ticks$major
  minor <- ticks$minor
  abline(v = minor, h = seq(0, 1, .02), col = "#FFFFFF70", lwd = .35)
  abline(v = major, h = seq(0, 1, .1), col = "#33333355", lwd = .6, lty = 3)
  for (boundary in boundaries[-length(boundaries)])
    lines(p$x, boundary, col = "#33333370", lwd = .6)
  # Keep a strictly regular labelled axis; graph annotations do not insert
  # extra labels or remove neighbouring main tick labels.
  axis(1, at = major, labels = score_label(major), cex.axis = .68)
  axis(1, at = minor, labels = FALSE, tcl = -.15)
  axis(2, at = seq(0, 1, .1), labels = seq(0, 100, 10), las = 1, cex.axis = .8)
  minor_y <- seq(0, 1, .02)
  minor_y <- minor_y[abs(minor_y*10-round(minor_y*10)) > 1e-8]
  axis(2, at = minor_y, labels = FALSE, tcl = -.15)
  # Every annotated column shows ALL five category probabilities.
  for (i in seq_along(p$annotation_scores)) {
    x <- p$annotation_scores[i]
    values <- rev(p$annotation_probs[i,])
    midpoint <- cumsum(values)-values/2
    yy <- spread_labels(midpoint)
    labels <- percent_label(values)
    abline(v = x, lty = 2, col = "#22222290", lwd = .8)
    moved <- abs(yy-midpoint) > .002
    dx <- .012*span
    tag_colors <- rev(category_tag_colors)
    if (any(moved)) segments(x-dx, midpoint[moved], x, yy[moved],
      col = tag_colors[moved], lwd = .85)
    # Small neutral backing keeps labels readable even when shifted across a boundary.
    widths <- strwidth(labels, cex = .58, font = 2)/2+.002*span
    heights <- strheight(labels, cex = .58, font = 2)/2+.003
    rect(x-widths, yy-heights, x+widths, yy+heights,
      col = "#FFFFFFF2", border = tag_colors, lwd = .8)
    text(x, yy, labels, cex = .58, col = "#222222", font = 2)
  }
  box()
}
draw_page <- function(panels) {
  layout(matrix(1:4, ncol = 1), heights = c(3.55, 1.35, 3.55, 1.35))
  par(oma = c(5.1, .3, 2.5, .3), cex = .95, family = "sans")
  for (p in panels) { draw_panel(p); draw_table(p) }
  p <- panels[[1]]
  mtext(paste(p$name, "- splice-site score guide"), side = 3,
    outer = TRUE, line = .9, font = 2, cex = 1.05)
}
# One combined multipage PDF, plus an individual PDF and PNG for each predictor.
pdf(file.path(out, "Figure4_GAM_score_maps_A4_all.pdf"),
  width = 210/25.4, height = 297/25.4, useDingbats = FALSE)
tryCatch(for (page in pages) draw_page(page), finally = dev.off())
for (nm in names(pages)) {
  stem <- paste0("Figure4_GAM_score_map_", gsub("[^A-Za-z0-9]+", "_", nm))
  pdf(file.path(out, paste0(stem, ".pdf")), width = 210/25.4,
    height = 297/25.4, useDingbats = FALSE)
  tryCatch(draw_page(pages[[nm]]), finally = dev.off())
  if (EXPORT_PNG) {
    png(file.path(out, paste0(stem, ".png")), width = 2480, height = 3508, res = 300)
    tryCatch(draw_page(pages[[nm]]), finally = dev.off())
  }
}
write.csv(do.call(rbind, model_status), file.path(out, "Predictor_model_status.csv"), row.names = FALSE)
write.csv(do.call(rbind, audit), file.path(out, "Score_map_range_audit.csv"), row.names = FALSE)
write.csv(do.call(rbind, lookups), file.path(out, "Reference_score_probabilities_percent.csv"), row.names = FALSE)
writeLines(c(
  "High-GC GFP3125 score guides for thirteen predictors, in the agreed donor Pearson family order.",
  "Each A4 page shows Donor above Acceptor, with the five observed usage categories.",
  "Models and score transformations are read from the reviewed full_GFP3125 runs and the selected Acceptor AlphaGenome Usage rescue.",
  "GFP3125 Acceptor AlphaGenome Usage uses fallback newton_from_bfgs, maximum gradient approximately 0.0103.",
  "The model must reproduce its original 200 exported grid probabilities within 1e-7 before creating the zoom.",
  "Zoom curves use 2,001 direct predictions from the saved GAM. Lookup values are also direct predictions.",
  "Upper limits normally use the empirical 90th score percentile (quantile type 1) at sites with usage >2%.",
  "Signed scores start at their observed minimum. PSSM starts at its first supported score so the unsupported low-score interval is omitted.",
  "Other nonnegative predictors start at zero, with the tiny interval below model support left blank when applicable.",
  "Degenerate ranges extend to the 20th supported score above the lower bound. OpenSpliceAI instead uses the specified supported low-score zoom, which may cover fewer than 90% of sites with usage >2%.",
  "The fraction of positive scores inside the displayed range is a low-score coverage measure.",
  "Category probability is the band thickness. Tags and tables give all five category probabilities separately.",
  "No uncertainty intervals accompany these full-data curves. Sparse score tails can have unstable estimates."
), file.path(out, "Supplementary_score_map_notes.txt"))
# Fingerprint the exact input bytes used in this run.
source_files <- unique(c(unname(input_paths), used_models,
  vapply(model_status, function(z) z$Probability_source[[1]], character(1))))
source_files <- source_files[!is.na(source_files)]
source_manifest <- data.frame(Path = source_files,
  MD5 = unname(tools::md5sum(source_files)), stringsAsFactors = FALSE)
write.table(source_manifest, file.path(out, "Input_file_checksums.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE)
message("Done. Predictor-specific A4 pages and lookup audit: ", normalizePath(out, winslash = "/"))
