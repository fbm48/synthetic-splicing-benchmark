# Run with source("Plot_GFP6138_ACCEPTOR_flagged.R") in R GUI.
# Complete reproducible analysis and exports. Base R only.
# First set the working directory to the folder containing your input TSV.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 0L && length(args) != 2L)
    stop("Usage: Rscript SCRIPT INPUT_TSV NEW_OUTPUT_DIR")
INPUT_FILE <- file.path(getwd(), "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv")
SEPARATOR <- "\t"
SITE_TYPE <- "Acceptor"
COMPATIBLE_COLUMN <- "Acceptor_AG"
FILTER_COMPATIBLE <- TRUE
USAGE_THRESHOLDS <- 0.10
RECOVERY_TARGETS <- 0.90
DENSITY_LOG10 <- FALSE       # Keep linear density for comparison with previous plots.
OUTPUT_DIR <- file.path(getwd(), "Flagged")
EXPORT_PNG <- TRUE
SHOW_PREVIEW <- interactive() # Display in R-GUI after successful exports.
BROKEN_Y_AXIS <- TRUE
BREAK_LOW_PEAK_FACTOR <- 1.20
BREAK_HIGH_PEAK_FRACTION <- 0.65
BREAK_LOWER_HEIGHT <- 0.64
BREAK_GAP_HEIGHT <- 0.08
PRETTY_NAMES <- c(
    "Acceptor_Pangolin-RAW" = "Pangolin (Raw)",
    "Acceptor_Splicetransformer" = "SpliceTransformer",
    "Acceptor_Alphagenome-RAW" = "AlphaGenome (Raw)",
    "Acceptor_SpliceAI" = "SpliceAI",
    "Acceptor_Alphagenome-USAGE" = "AlphaGenome (Usage)",
    "Acceptor_NNSplice" = "NNSplice",
    "Acceptor_Splicefinder" = "SpliceFinder",
    "Acceptor_PSSM" = "PSSM",
    "Acceptor_Spliceator" = "Spliceator",
    "Acceptor_MaxEntScan" = "MaxEntScan",
    "Acceptor_GeneSplicer" = "GeneSplicer",
    "Acceptor_OpenspliceAI" = "OpenSpliceAI"
)
PREDICTOR_COLUMNS <- c("Acceptor_Pangolin-RAW", "Acceptor_Alphagenome-RAW", "Acceptor_PSSM")
input <- if (length(args)) args[[1L]] else INPUT_FILE
if (!file.exists(input)) stop("Input file not found: ", input,
                              "\nSet the R working directory to the project folder containing the TSV file.")
sep <- SEPARATOR
if (sep == "auto") {
    header <- readLines(input, n = 1L, warn = FALSE)
    if (!length(header)) stop("Empty input file.")
    sep <- if (grepl("\t", header, fixed = TRUE)) "\t" else
        if (grepl(";", header, fixed = TRUE)) ";" else ","
}
dat <- read.table(input, header = TRUE, sep = sep, check.names = FALSE,
                  stringsAsFactors = FALSE, comment.char = "", quote = "\"",
                  na.strings = c("NA", "NaN", "", "NULL"), fileEncoding = "UTF-8-BOM")
names(dat) <- trimws(names(dat))
if (anyDuplicated(names(dat))) stop("Duplicate column names in input.")
required <- c("Sample", "Position", "Splicing")
if (!all(required %in% names(dat)))
    stop("Missing columns: ", paste(setdiff(required, names(dat)), collapse = ", "))
numeric_column <- function(x, label) {
    y <- suppressWarnings(as.numeric(x))
    bad <- !is.na(x) & nzchar(trimws(as.character(x))) & is.na(y)
    if (any(bad)) stop("Non-numeric values in ", label, ". Check delimiter/decimal format.")
    y
}
dat$Position <- numeric_column(dat$Position, "Position")
if (anyNA(dat$Sample) || any(!nzchar(trimws(dat$Sample))) ||
    any(!is.finite(dat$Position)) || any(dat$Position %% 1 != 0))
    stop("Sample identifiers and integer positions must be complete.")
dat$Splicing <- numeric_column(dat$Splicing, "Splicing")
if (any(!is.finite(dat$Splicing))) stop("Splicing values must be complete and finite.")
if (any(is.finite(dat$Splicing) & (dat$Splicing < 0 | dat$Splicing > 1)))
    stop("Splicing must be a fraction between 0 and 1, not a percentage.")
if (anyDuplicated(dat[c("Sample", "Position")]))
    stop("Duplicate Sample-Position rows. Resolve duplicates before plotting.")
if (FILTER_COMPATIBLE) {
    if (!COMPATIBLE_COLUMN %in% names(dat)) stop("Missing ", COMPATIBLE_COLUMN)
    yes <- toupper(trimws(as.character(dat[[COMPATIBLE_COLUMN]])))
    dat <- dat[!is.na(yes) & yes %in% c("YES", "TRUE", "1"), , drop = FALSE]
}
if (!nrow(dat)) stop("No rows after compatibility filtering.")
if (length(USAGE_THRESHOLDS) != 1L || USAGE_THRESHOLDS != 0.10)
    stop("This figure has fixed 10% usage labels; keep USAGE_THRESHOLDS = 0.10.")
if (length(RECOVERY_TARGETS) != 1L || RECOVERY_TARGETS != 0.90)
    stop("This figure has fixed 90% recovery labels; keep RECOVERY_TARGETS = 0.90.")
if (any(!is.finite(USAGE_THRESHOLDS)) || any(USAGE_THRESHOLDS < 0 | USAGE_THRESHOLDS >= 1))
    stop("Usage thresholds must be >=0 and <1.")
if (any(!is.finite(RECOVERY_TARGETS)) || any(RECOVERY_TARGETS <= 0 | RECOVERY_TARGETS > 1))
    stop("Recovery targets must be >0 and <=1.")
columns <- PREDICTOR_COLUMNS
if (!all(columns %in% names(dat))) stop("Missing predictor columns: ",
                                        paste(setdiff(columns, names(dat)), collapse = ", "))
out <- if (length(args)) args[[2L]] else OUTPUT_DIR
if (length(args) && file.exists(out)) stop("Output already exists: ", out)
if (!dir.exists(out) && !dir.create(out, recursive = TRUE))
    stop("Cannot create output directory: ", out)
if (!dir.exists(out) || file.access(out, 2) != 0)
    stop("Cannot create or write to output folder: ", out)
pink <- "#D8759B"; blue <- "#56718D"; grey <- "#555555"
target_color <- "#7B3294"
format_score <- function(x) {
    if (!is.finite(x)) return("N/A")
    if (x != 0 && (abs(x) < 1e-3 || abs(x) >= 1e4))
        return(formatC(x, format = "e", digits = 5))
    format(signif(x, 6), scientific = FALSE, trim = TRUE)
}
tail_count <- function(scores, grid) {
    if (!length(scores)) return(rep(0, length(grid)))
    length(scores) - findInterval(grid, sort(scores), left.open = TRUE)
}
panels <- list(); metrics <- list(); audit <- list()
for (column in columns) {
    score <- numeric_column(dat[[column]], column)
    if (column == "Acceptor_Pangolin-RAW" &&
        (any(!is.finite(score)) || any(score < 0 | score > 1)))
        stop("Pangolin Raw requires complete assigned scores in [0,1]; check the input file.")
    # Assigned-out Pangolin zeros remain valid observations and enter every tie.
    ok <- is.finite(score) & is.finite(dat$Splicing)
    s <- score[ok]; usage <- dat$Splicing[ok]
    if (!length(s)) stop("No valid observations for ", column)
    positive <- usage > USAGE_THRESHOLDS
    pos <- s[positive]; neg <- s[!positive]
    cutoff <- if (length(pos)) sort(pos, decreasing = TRUE)[
        ceiling(RECOVERY_TARGETS * length(pos))] else NA_real_
    span <- diff(range(s))
    bw <- if (span > 0) max(bw.nrd0(s), span/1000) else max(abs(s[1])*0.01, 0.001)
    xr <- range(s) + c(-3, 3)*bw
    make_density <- function(x) {
        if (length(x) >= 2 && length(unique(x)) > 1)
            density(x, bw = bw, from = xr[1], to = xr[2], n = 1024) else NULL
    }
    grid <- sort(unique(c(xr, s, cutoff[is.finite(cutoff)])))
    tp <- tail_count(pos, grid); fp <- tail_count(neg, grid)
    nselected <- tp + fp
    recovery <- if (length(pos)) tp/length(pos) else rep(NA_real_, length(grid))
    fpr <- if (length(neg)) fp/length(neg) else rep(NA_real_, length(grid))
    precision <- rep(NA_real_, length(grid))
    precision[nselected > 0] <- tp[nselected > 0]/nselected[nselected > 0]
    curve <- data.frame(Score_cutoff = grid, N_retained = nselected, TP = tp, FP = fp,
                        Recovery = recovery, FPR = fpr, Retained_fraction = nselected/length(s),
                        Precision = precision, FDR = 1-precision)
    if (is.finite(cutoff)) {
        idx <- match(cutoff, grid)
        m <- data.frame(Predictor = column, Usage_threshold = USAGE_THRESHOLDS,
                        Target_recovery = RECOVERY_TARGETS, Cutoff = cutoff,
                        N_positive = length(pos), N_negative = length(neg),
                        TP = tp[idx], FP = fp[idx], Recovery = recovery[idx], FPR = fpr[idx],
                        Retained_fraction = nselected[idx]/length(s),
                        Precision = precision[idx], FDR = 1-precision[idx])
    } else {
        m <- data.frame(Predictor = column, Usage_threshold = USAGE_THRESHOLDS,
                        Target_recovery = RECOVERY_TARGETS, Cutoff = NA_real_,
                        N_positive = length(pos), N_negative = length(neg), TP = NA, FP = NA,
                        Recovery = NA_real_, FPR = NA_real_, Retained_fraction = NA_real_,
                        Precision = NA_real_, FDR = NA_real_)
    }
    # Invert empirical recovery: highest cutoff attaining AT LEAST the target.
    # Include every positive rank boundary and the exact highlighted 90% target.
    if (length(pos)) {
        target_grid <- sort(unique(c(0, 0.75, seq_len(length(pos))/length(pos), RECOVERY_TARGETS)))
        target_cutoff <- rep(NA_real_, length(target_grid))
        nonzero <- target_grid > 0
        ranks <- pmax(1L, ceiling(target_grid[nonzero]*length(pos)-1e-10))
        target_cutoff[nonzero] <- sort(pos, decreasing = TRUE)[ranks]
        retained <- achieved <- rep(0, length(target_grid))
        selected_idx <- match(target_cutoff[nonzero], grid)
        retained[nonzero] <- curve$Retained_fraction[selected_idx]
        achieved[nonzero] <- curve$Recovery[selected_idx]
        target_curve <- data.frame(Target_recovery = target_grid,
                                   Cutoff = target_cutoff, Achieved_recovery = achieved,
                                   Retained_fraction = retained)
    } else {
        target_curve <- data.frame(Target_recovery = 0, Cutoff = NA_real_,
                                   Achieved_recovery = 0, Retained_fraction = 0)
    }
    write.table(target_curve, file.path(out, paste0(column, "_target_recovery.tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
    panels[[length(panels)+1L]] <- list(name = unname(PRETTY_NAMES[column]),
                                        pos = pos, neg = neg, dpos = make_density(pos), dneg = make_density(neg),
                                        xr = xr, cutoff = cutoff, curve = curve, metrics = m, target_curve = target_curve)
    metrics[[length(metrics)+1L]] <- m
    audit[[length(audit)+1L]] <- data.frame(Predictor = column,
                                            Compatible_rows = nrow(dat), Valid_rows = sum(ok), Excluded_rows = sum(!ok))
    write.table(curve, file.path(out, paste0(column, "_empirical_curves.tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
}
draw <- function() {
    # Blank layout rows separate block A (rows 1-3), B (row 4), and C (row 5).
    layout(rbind(c(1, 2, 3), c(4, 5, 6), c(7, 8, 9),
                 c(0, 0, 0), c(10, 11, 12), c(0, 0, 0), c(13, 14, 15)),
           heights = c(1.5, 1.5, 1.5, 0.18, 1.5, 0.18, 1.5))
    par(oma = c(7.5, 3, 3, 2), cex = 0.9, cex.lab = 1,
        mgp = c(2.3, 0.65, 0))
    ylabel <- function(label, i, line = 2.2) {
        if (i == 1L) mtext(label, side = 2, line = line,
                           cex = par("cex")*par("cex.lab"), xpd = NA)
    }
    xlabel <- function(p) paste0(p$name, " acceptor score")
    cutoff_line <- function(p) {
        if (is.finite(p$cutoff)) abline(v = p$cutoff, col = target_color,
                                        lty = 2, lwd = 1.3)
    }
    # The two Y ranges share one set of density values and population colors.
    # Intermediate density values are omitted; each displayed range is linear.
    for (i in seq_along(panels)) {
        p <- panels[[i]]
        par(mar = c(4.2, 2.8, 2.7, 0.4))
        ymax <- max(c(1, p$dpos$y, p$dneg$y))*1.15
        low_max <- if (!is.null(p$dpos)) BREAK_LOW_PEAK_FACTOR*max(p$dpos$y) else NA_real_
        high_min <- if (!is.null(p$dneg)) BREAK_HIGH_PEAK_FRACTION*max(p$dneg$y) else NA_real_
        use_break <- BROKEN_Y_AXIS && !DENSITY_LOG10 &&
            p$name %in% c("Pangolin (Raw)", "AlphaGenome (Raw)") &&
            is.finite(low_max) && is.finite(high_min) &&
            low_max > 0 && high_min > low_max*1.2 && high_min < ymax
        if (use_break) {
            lower_top <- BREAK_LOWER_HEIGHT
            upper_bottom <- lower_top + BREAK_GAP_HEIGHT
            if (lower_top <= 0 || upper_bottom >= 1 || BREAK_GAP_HEIGHT <= 0)
                stop("Broken-axis height settings must define two positive ranges and a gap.")
            map_low <- function(y) y/low_max*lower_top
            map_high <- function(y) upper_bottom +
                (y-high_min)/(ymax-high_min)*(1-upper_bottom)
            plot(NA, xlim = p$xr, ylim = c(0, 1), yaxs = "i", yaxt = "n",
                 xlab = xlabel(p), ylab = "",
                 main = paste0(p$name, " (Acceptor sites)"), cex.main = 1.1)
            ylabel("Site score probability density", i)
            lo_ticks <- pretty(c(0, low_max), n = 3)
            lo_ticks <- lo_ticks[lo_ticks >= 0 & lo_ticks <= low_max]
            hi_ticks <- pretty(c(high_min, ymax), n = 2)
            hi_ticks <- hi_ticks[hi_ticks >= high_min & hi_ticks <= ymax]
            axis(2, at = map_low(lo_ticks),
                 labels = format(signif(lo_ticks, 3), trim = TRUE), las = 1, cex.axis = 0.8)
            axis(2, at = map_high(hi_ticks),
                 labels = format(signif(hi_ticks, 3), trim = TRUE), las = 1, cex.axis = 0.8)
            for (group in c("neg", "pos")) {
                d <- p[[paste0("d", group)]]
                col <- if (group == "pos") pink else blue
                if (!is.null(d)) {
                    # Interpolate intersections with range boundaries, then split the
                    # line into visible pieces. Never draw a false plateau at a clip edge.
                    crossing_x <- function(level) {
                        hit <- which((head(d$y, -1)-level)*(tail(d$y, -1)-level) < 0)
                        if (!length(hit)) return(numeric(0))
                        d$x[hit]+(level-d$y[hit])/(d$y[hit+1]-d$y[hit])*(d$x[hit+1]-d$x[hit])
                    }
                    xx <- sort(unique(c(d$x, crossing_x(low_max), crossing_x(high_min))))
                    yy <- approx(d$x, d$y, xout = xx, ties = "ordered")$y
                    yl <- map_low(pmin(yy, low_max))
                    polygon(c(xx, rev(xx)), c(yl, rep(0, length(yl))),
                            col = adjustcolor(col, 0.4), border = NA)
                    line_low <- map_low(yy)
                    line_low[yy > low_max*(1+1e-10)] <- NA_real_
                    lines(xx, line_low, col = col, lwd = 1.5)
                    yh <- map_high(pmax(yy, high_min))
                    polygon(c(xx, rev(xx)), c(yh, rep(upper_bottom, length(yh))),
                            col = adjustcolor(col, 0.4), border = NA)
                    line_high <- map_high(yy)
                    line_high[yy < high_min*(1-1e-10)] <- NA_real_
                    lines(xx, line_high, col = col, lwd = 1.5)
                } else if (length(p[[group]])) {
                    xx <- p[[group]][1]
                    segments(xx, 0, xx, lower_top, col = col, lwd = 2)
                    segments(xx, upper_bottom, xx, 1, col = col, lwd = 2)
                }
            }
            if (is.finite(p$cutoff)) {
                segments(p$cutoff, 0, p$cutoff, lower_top,
                         col = target_color, lty = 2, lwd = 1.3)
                segments(p$cutoff, upper_bottom, p$cutoff, 1,
                         col = target_color, lty = 2, lwd = 1.3)
            }
            # White band removes the plot borders across the omitted interval.
            u <- par("usr"); dx <- diff(u[1:2])
            rect(u[1]-0.002*dx, lower_top, u[2]+0.002*dx, upper_bottom,
                 col = "white", border = NA, xpd = NA)
            for (edge in u[1:2]) {
                for (yy in c(lower_top+0.023, upper_bottom-0.023)) {
                    segments(edge-0.010*dx, yy-0.010, edge+0.010*dx, yy+0.010,
                             xpd = NA, lwd = 1.2)
                }
            }
        } else {
            baseline <- if (DENSITY_LOG10) ymax*1e-4 else 0
            plot(NA, xlim = p$xr, ylim = c(baseline, ymax),
                 log = if (DENSITY_LOG10) "y" else "", xlab = xlabel(p), ylab = "",
                 main = paste0(p$name, " (Acceptor sites)"), cex.main = 1.1)
            ylabel(if (DENSITY_LOG10) "Site score probability density (log scale)" else
                "Site score probability density", i)
            for (group in c("neg", "pos")) {
                d <- p[[paste0("d", group)]]; values <- p[[group]]
                col <- if (group == "pos") pink else blue
                if (!is.null(d)) {
                    yy <- if (DENSITY_LOG10) pmax(d$y, baseline) else d$y
                    polygon(c(d$x, rev(d$x)), c(yy, rep(baseline, length(yy))),
                            col = adjustcolor(col, 0.4), border = NA)
                    lines(d$x, yy, col = col, lwd = 1.5)
                } else if (length(values)) abline(v = values[1], col = col, lwd = 2)
            }
            cutoff_line(p)
        }
        legend(if (p$name == "PSSM") "topleft" else "topright",
               c(paste0("Sites with usage >10%: n = ", length(p$pos)),
                 paste0("Sites with usage <=10%: n = ", length(p$neg))),
               col = c(pink, blue), lty = 1, lwd = 2, bty = "n", cex = 0.73)
    }
    for (i in seq_along(panels)) {
        p <- panels[[i]]; z <- p$curve
        par(mar = c(4.3, 2.8, 0.8, 0.4))
        plot(NA, xlim = p$xr, ylim = c(0, 100), xlab = xlabel(p), ylab = "")
        ylabel("Cumulative sites flagged (%)", i)
        abline(h = seq(0, 100, 25), col = "#EEEEEE")
        lines(z$Score_cutoff, 100*z$Recovery, type = "S", col = pink, lwd = 2)
        lines(z$Score_cutoff, 100*z$FPR, type = "S", col = blue, lwd = 2)
        lines(z$Score_cutoff, 100*z$Retained_fraction, type = "S",
              col = grey, lty = 2, lwd = 1.5)
        cutoff_line(p)
        if (is.finite(p$cutoff)) points(p$cutoff, 100*p$metrics$Recovery,
                                        pch = 21, bg = target_color, col = target_color)
        legend(if (p$name == "PSSM") "bottomleft" else "topright",
               c("Sites with usage >10%", "Sites with usage <=10%",
                 "All candidate sites", paste0("90% recovery target: cutoff = ", format_score(p$cutoff))),
               col = c(pink, blue, grey, target_color), lty = c(1, 1, 2, 2),
               lwd = c(2, 2, 1.5, 1.3), pch = c(NA, NA, NA, 21),
               pt.bg = c(NA, NA, NA, target_color), bty = "n", cex = 0.68)
    }
    count_max <- max(vapply(panels, function(p)
        max(c(p$curve$TP, p$curve$FP)), numeric(1)))
    ticks <- unique(c(0, 1, 10^(seq_len(max(1, ceiling(log10(max(1, count_max))))))))
    ticks <- ticks[ticks <= max(1, count_max)]
    for (i in seq_along(panels)) {
        p <- panels[[i]]; z <- p$curve
        par(mar = c(4.3, 2.8, 0.8, 0.4))
        plot(NA, xlim = p$xr, ylim = c(0, log10(max(1, count_max)+1)*1.08),
             xlab = xlabel(p), ylab = "", yaxt = "n")
        axis(2, at = log10(ticks+1), labels = format(ticks, scientific = FALSE, trim = TRUE),
             las = 1, cex.axis = 0.78)
        ylabel("Cumulative sites flagged (n)", i, line = 4.5)
        abline(h = log10(ticks+1), col = "#EEEEEE")
        lines(z$Score_cutoff, log10(z$TP+1), type = "S", col = pink, lwd = 2)
        lines(z$Score_cutoff, log10(z$FP+1), type = "S", col = blue, lwd = 2)
        cutoff_line(p)
        if (is.finite(p$cutoff)) {
            points(rep(p$cutoff, 2), log10(c(p$metrics$TP, p$metrics$FP)+1),
                   pch = 21, bg = c(pink, blue), col = target_color)
        }
        labels <- c("Sites with usage >10%", "Sites with usage <=10%")
        if (is.finite(p$cutoff)) labels <- paste0(labels, ": n = ",
                                                  format(c(p$metrics$TP, p$metrics$FP), scientific = FALSE, trim = TRUE), " at cutoff")
        legend(if (p$name == "PSSM") "bottomleft" else "topright",
               labels, col = c(pink, blue), lty = 1, lwd = 2,
               bty = "n", cex = 0.68)
    }
    for (i in seq_along(panels)) {
        p <- panels[[i]]; z <- p$curve
        par(mar = c(4.3, 2.8, 0.8, 0.4))
        plot(NA, xlim = p$xr, ylim = c(0, 100), xlab = xlabel(p), ylab = "")
        ylabel("Composition of flagged sites (%)", i)
        for (j in c(FALSE, TRUE)) {
            keep <- which(z$N_retained > 0)
            g <- z$Score_cutoff[keep]; pr <- 100*z$Precision[keep]
            if (length(g) >= 2) {
                gx <- rep(g, each = 2)[-c(1, 2*length(g))]
                gy <- rep(pr[-1], each = 2)
                polygon(c(gx, rev(gx)),
                        if (!j) c(gy, rep(0, length(gy))) else c(gy, rep(100, length(gy))),
                        col = if (!j) pink else blue, border = NA)
            }
        }
        abline(h = seq(0, 100, 25), col = adjustcolor("white", 0.5))
        lines(z$Score_cutoff, 100*z$Precision, type = "S", col = "white", lwd = 1)
        cutoff_line(p)
        if (is.finite(p$cutoff)) points(p$cutoff, 100*p$metrics$Precision,
                                        pch = 21, col = target_color, bg = target_color)
        box()
    }
    # Row 5: desired recovery -> selected fraction (left) and cutoff (right).
    # The secondary axis is an explicit linear mapping, without a new plot layer
    # or par(new=TRUE), so the layout and decreasing target axis remain intact.
    score_color <- "#007C83"
    flagged_color <- "#F4BE85"
    excluded_color <- "#DADADA"
    for (i in seq_along(panels)) {
        p <- panels[[i]]
        z <- p$target_curve[p$target_curve$Target_recovery >= 0.75, , drop = FALSE]
        # Reserve space for long decimal tick labels and the two-line score title.
        par(mar = c(4.8, 2.8, 0.8, 3.6))
        plot(NA, xlim = c(100, 75), xaxs = "i", ylim = c(0, 100), xaxt = "n",
             xlab = "Target recovery of sites with usage >10% (%)", ylab = "",
             cex.lab = 0.83)
        axis(1, at = seq(75, 100, 5))
        ylabel("Total candidate sites flagged (%)", i, line = 3.5)
        if (length(p$pos)) {
            rect(75, 0, 100, 100, col = excluded_color, border = NA)
            xx <- 100*z$Target_recovery
            yy <- 100*z$Retained_fraction
            # Between rank boundaries, the next target boundary defines the cutoff.
            # Exact boundary values are retained in the exported table; ties stay whole.
            gx <- rep(xx, each = 2)[-c(1, 2*length(xx))]
            gy <- rep(yy[-1], each = 2)
            polygon(c(gx, rev(gx)), c(gy, rep(0, length(gy))),
                    col = flagged_color, border = NA)
            lines(xx, yy, type = "S", col = grey, lwd = 2)
            abline(h = seq(0, 100, 25), col = adjustcolor("white", 0.55))
            valid <- is.finite(z$Cutoff)
            score_range <- range(z$Cutoff[valid])
            score_span <- diff(score_range)
            padding <- if (score_span > 0) 0.05*score_span else
                max(abs(score_range[1])*0.05, 0.001)
            score_range <- score_range + c(-max(padding, 0.15*score_span), padding)
            map_score <- function(v) 100*(v-score_range[1])/diff(score_range)
            lines(xx[valid], map_score(z$Cutoff[valid]), type = "S",
                  col = score_color, lwd = 1.7)
            st <- pretty(score_range, n = 4)
            st <- st[st >= score_range[1] & st <= score_range[2]]
            axis(4, at = map_score(st), labels = format(signif(st, 4), trim = TRUE),
                 col = score_color, col.axis = score_color, las = 1, cex.axis = 0.7)
            # Move the right-axis title 4 typographic points toward the plot.
            score_title_line <- 3.5 - 4/(72*par("csi")*par("mex"))
            mtext(paste0(p$name, "\nacceptor score cutoff"), side = 4, line = score_title_line,
                  col = score_color, cex = 0.68, xpd = NA)
            abline(v = 100*RECOVERY_TARGETS, col = target_color, lty = 2, lwd = 1.3)
            fraction <- p$metrics$Retained_fraction
            points(100*RECOVERY_TARGETS, 100*fraction, pch = 21,
                   col = target_color, bg = target_color)
            points(100*RECOVERY_TARGETS, map_score(p$cutoff), pch = 21,
                   col = target_color, bg = target_color)
            label <- if (fraction > 0 && fraction < 0.001) "<0.1%" else
                sprintf("%.1f%%", 100*fraction)
            # Direct annotations replace the final-row legend.
            # X runs from 100 (left) to 75 (right).
            target_x <- 100*RECOVERY_TARGETS
            cutoff_y <- map_score(p$cutoff)
            segments(target_x, cutoff_y, 75, cutoff_y,
                     col = score_color, lty = 3, lwd = 1.2)
            text((target_x+75)/2, cutoff_y-3,
                 paste0("Cutoff score = ", format_score(p$cutoff)),
                 col = score_color, cex = 0.72, adj = c(0.5, 1))
            flagged_label <- paste0("Flagged = ", label, " of total sites")
            flagged_x <- target_x-0.8
            flagged_cex <- 0.76
            # Keep the complete label to the right of the 90% line, inside the panel.
            label_width <- abs(strwidth(flagged_label, cex = flagged_cex))
            available_width <- flagged_x-75-0.5
            if (label_width > available_width)
                flagged_cex <- flagged_cex*available_width/label_width
            text(flagged_x, min(94, 100*fraction+6),
                 flagged_label, col = target_color,
                 cex = flagged_cex, adj = c(0, 0))
            box()
        } else text(87.5, 50, "N/A: no sites with usage >10%", cex = 0.8)
    }
    mtext("Acceptor score distributions and selection trade-offs at the 10% splice-usage threshold",
          outer = TRUE, side = 3, line = 1, font = 2, cex = 1.05)
    footer <- paste0("Sites with score >= cutoff are retained, including ties. Purple: 90% site recovery target.\n",
                     "Composition: pink = usage >10%; blue = usage <=10% among retained sites.\n",
                     "Densities normalized within each population; descending cumulative curves show score >= x.\n",
                     "Counts use log10(n + 1); tick labels show original counts. Final row: target recovery on X.\n",
                     "Broken Y axes omit intermediate density values; filled areas are not probability masses.")
    footer_lines <- strsplit(footer, "\n", fixed = TRUE)[[1]]
    for (j in seq_along(footer_lines)) {
        mtext(footer_lines[j], outer = TRUE, side = 1,
              line = 1.8 + (j-1)*0.95, cex = 0.74)
    }
}
pdf(file.path(out, "Figure.pdf"),
    width = 13.5, height = 16, useDingbats = FALSE)
tryCatch(draw(), finally = dev.off())
if (EXPORT_PNG) {
    png(file.path(out, "Figure.png"),
        width = 4050, height = 4800, res = 300)
    tryCatch(draw(), finally = dev.off())
}
write.csv(do.call(rbind, metrics), file.path(out, "Cutoff_metrics.csv"), row.names = FALSE)
write.csv(do.call(rbind, audit), file.path(out, "Valid_rows_by_predictor.csv"), row.names = FALSE)
writeLines(c(
    "Reproduction: run the complete R script with Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv in the current working directory.",
    "Outputs: Flagged/Figure.pdf, Flagged/Figure.png (if enabled), metrics, audit and empirical curve tables.",
    "Columns (left to right): Pangolin (Raw), AlphaGenome (Raw), PSSM. Acceptor sites only.",
    "Candidate site means a AG-compatible position within a construct with valid usage and predictor score.",
    "Positive population: usage >0.10; negative population: usage <=0.10.",
    "Score >= cutoff is retained. Exact ties are retained together.",
    "90% recovery is highlighted in all rows; row 5 evaluates all positive rank boundaries.",
    "Cutoff is the highest empirical score threshold recovering at least 90% of positive sites.",
    "Row 1: separately normalized probability densities with a shared bandwidth within each predictor.",
    "Gaussian KDE tails may extend outside observed scores; these tails are not used in rates or cutoffs.",
    "Row 2: descending empirical survival distributions, not ascending CDFs.",
    "Row 3: actual flagged positive/negative counts, displayed using a common log10(n+1) transformation; tick labels report original counts, including zero.",
    "Row 4: composition of ALL sites with score >= x, not local score bins.",
    "Row 5: target recovery (100% to 75%) vs total retained fraction (left axis) and highest admissible score cutoff (right axis).",
    "Broken Y axes: lower and upper linear ranges use original density values, with the middle range omitted.",
    "The break is applied only to Pangolin (Raw) and AlphaGenome (Raw) when ranges are sufficiently separated.",
    "The omitted density interval is marked by double-slash symbols; filled visual areas must not be interpreted as probability masses.",
    "Site score probability density refers to separately normalized KDEs; cumulative sites flagged (%) refers to descending complementary CDFs normalized within each population.",
    "Layout: predictor names are column headings; row descriptions are given by Y-axis labels, with no repeated row titles.",
    "Pink = TP/(TP+FP); blue = FP/(TP+FP). No retained sites -> composition undefined (blank).",
    "Empirical curves evaluate every unique observed score; no smoothing, binning or class balancing.",
    "Total retained fraction: (TP+FP)/(all compatible rows with valid score and usage for that predictor).",
    "At target 0%, no sites are selected and the cutoff is undefined (NA).",
    "For positive targets, cutoffs are empirical positive-score order statistics; achieved recovery may exceed target due to ties.",
    "At 100% target recovery, total retained fraction need not equal 100%.",
    "Row 5: solid light orange is the flagged fraction; solid grey is the excluded complement (100% minus flagged).",
    "Row 5 right score axis is scaled to the cutoffs in the displayed 75-100% recovery range.",
    "Row 5 has no legend: direct labels report the flagged percentage and cutoff score at the 90% recovery target.",
    "Row 5 Y axes use different units; curve intersections have no interpretation.",
    "Missing/non-finite scores excluded separately per predictor; Pangolin requires complete scores. No replacement with zero.",
    "Existing Pangolin zeros, including positions assigned to the donor role upstream, are retained as valid scores.",
    "Pangolin scores and GT/AG/PSSM role assignments are read from the input; no role assignment is recalculated.",
    "CSV/TSV rates use a 0-1 scale. Plot percentages use a 0-100 scale.",
    "Metrics are derived and evaluated on the full dataset, not held-out validation data.",
    paste0("Input: ", normalizePath(input, winslash = "/"))),
    file.path(out, "Analysis_notes.txt"))
expected_figures <- file.path(out, c("Figure.pdf", if (EXPORT_PNG) "Figure.png"))
figure_info <- file.info(expected_figures)
if (any(!file.exists(expected_figures)) || any(is.na(figure_info$size)) ||
    any(figure_info$size <= 0))
    stop("One or more figure exports are missing or empty. Check earlier errors.")
message("Figures created: ", paste(basename(expected_figures), collapse = ", "))
message("Done. Output folder: ", normalizePath(out, winslash = "/"))
print(data.frame(
    File = normalizePath(expected_figures, winslash = "/", mustWork = TRUE),
    Bytes = figure_info$size
), row.names = FALSE)
if (SHOW_PREVIEW) {
    tryCatch({
        if (.Platform$OS.type == "windows") {
            grDevices::windows(width = 13.5, height = 16, record = TRUE)
        } else {
            grDevices::dev.new(width = 13.5, height = 16)
        }
        draw()
        message("Preview displayed. PDF and PNG exports are already saved.")
    }, error = function(e) {
        warning("Exports were saved, but preview could not be displayed: ",
                conditionMessage(e), call. = FALSE)
    })
}
invisible(out)
