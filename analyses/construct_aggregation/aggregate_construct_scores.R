#!/usr/bin/env Rscript
# Run with source("Aggregate_GFP6138_construct_scores.R") from the input folder.
# Base R only. No inference, coordinate shifts, role assignment, or score rounding.
DONOR_FILE <- "Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv"
ACCEPTOR_FILE <- "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv"
SPLICING_FILE <- "GFP_Splicing.tsv"
OUTPUT_DIR <- "GFP_construct_aggregation"
EXPECTED_CONSTRUCTS <- 3125L
TOP_DONORS <- 5L
MIN_POSITION_DIFFERENCE <- 50L
PREDICTORS <- c("NNSplice", "Alphagenome-RAW", "Alphagenome-USAGE",
                "GeneSplicer", "MaxEntScan", "OpenspliceAI", "PSSM", "SpliceAI",
                "Spliceator", "Splicefinder", "Splicetransformer",
                "Pangolin-RAW", "Pangolin-USAGE")
METHODS <- c("MaxDonor", "MaxAcceptor", "SumAllDonors",
             "SumAllAcceptors", "SumAllD&As", "SumBestD&A",
             "ArithmPaired", "GeomPaired")

read_input <- function(path, required) {
    if (!file.exists(path)) stop("Input not found: ", path)
    x <- read.delim(path, check.names = FALSE, colClasses = "character",
                    na.strings = c("", "NA", "NaN"), quote = "", comment.char = "")
    if (!nrow(x) || anyDuplicated(names(x)) || !all(required %in% names(x)))
        stop("Empty table, duplicate headers, or missing required columns: ", path)
    if (anyNA(x$Sample) || any(!nzchar(trimws(x$Sample))))
        stop("Missing Sample IDs: ", path)
    x
}
number <- function(x, label, allow_na = TRUE) {
    y <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & is.na(y)) || any(is.infinite(y)) ||
        (!allow_na && anyNA(y))) stop("Invalid numeric values: ", label)
    y
}
read_sites <- function(path, site, motif, lower, upper) {
    cols <- paste0(site, "_", PREDICTORS)
    x <- read_input(path, c("Sample", "Position", "Splicing", motif, cols))
    x$Position <- number(x$Position, paste(path, "Position"), FALSE)
    x$Splicing <- number(x$Splicing, paste(path, "Splicing"), FALSE)
    if (any(x$Position %% 1 != 0 | x$Position < lower | x$Position > upper) ||
        anyDuplicated(x[c("Sample", "Position")]))
        stop("Invalid/duplicate positions: ", path)
    if (any(x$Splicing < 0 | x$Splicing > 1) ||
        anyNA(x[[motif]]) || any(x[[motif]] != "YES"))
        stop("Invalid site usage or incompatible motif flags: ", path)
    for (col in cols) {
        x[[col]] <- number(x[[col]], col)
        if (col != paste0(site, "_MaxEntScan") && any(x[[col]] < 0, na.rm = TRUE))
            stop("Negative scores outside MaxEntScan: ", col)
    }
    x
}
max_na <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
sum_na <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
pretty_predictor <- function(x) {
    x <- sub("Alphagenome", "AlphaGenome", x, fixed = TRUE)
    x <- sub("Splicetransformer", "SpliceTransformer", x, fixed = TRUE)
    x <- sub("Splicefinder", "SpliceFinder", x, fixed = TRUE)
    x <- sub("-RAW", " (Raw)", x, fixed = TRUE)
    sub("-USAGE", " (Usage)", x, fixed = TRUE)
}

run_aggregation <- function() {
    donor <- read_sites(DONOR_FILE, "Donor", "Donor_GT", 21, 977)
    acceptor <- read_sites(ACCEPTOR_FILE, "Acceptor", "Acceptor_AG", 71, 1027)
    outcome <- read_input(SPLICING_FILE, c("Sample", "Splicing"))
    outcome <- outcome[c("Sample", "Splicing")]
    outcome$Splicing <- number(outcome$Splicing, "construct Splicing", FALSE)
    if (anyDuplicated(outcome$Sample) || any(outcome$Splicing < 0 | outcome$Splicing > 1))
        stop("Invalid construct-level outcome IDs/values.")
    samples <- outcome$Sample
    if (length(samples) != EXPECTED_CONSTRUCTS ||
        !setequal(samples, donor$Sample) || !setequal(samples, acceptor$Sample))
        stop("All inputs must contain exactly the same ", EXPECTED_CONSTRUCTS, " constructs.")
    # Site-level Splicing is validated but NEVER used in score aggregation.
    dgroups <- split(seq_len(nrow(donor)), factor(donor$Sample, levels = samples))
    agroups <- split(seq_len(nrow(acceptor)), factor(acceptor$Sample, levels = samples))
    mes <- c(donor$Donor_MaxEntScan, acceptor$Acceptor_MaxEntScan)
    if (all(is.na(mes))) stop("No finite MaxEntScan scores.")
    mes_min <- min(mes, na.rm = TRUE)
    mes_offset <- max(0, -mes_min)
    scores_wide <- outcome
    long <- vector("list", length(PREDICTORS))
    audit <- vector("list", length(PREDICTORS))
    pair_audit <- vector("list", length(PREDICTORS))
    for (j in seq_along(PREDICTORS)) {
        pred <- PREDICTORS[j]
        message("Aggregating ", j, "/", length(PREDICTORS), ": ", pred)
        ds <- donor[[paste0("Donor_", pred)]]
        ats <- acceptor[[paste0("Acceptor_", pred)]]
        offset <- if (pred == "MaxEntScan") mes_offset else 0
        values <- matrix(NA_real_, nrow = length(samples), ncol = length(METHODS),
                         dimnames = list(NULL, METHODS))
        coverage <- vector("list", length(samples))
        pairs <- vector("list", length(samples))
        for (i in seq_along(samples)) {
            di <- dgroups[[i]]; ai <- agroups[[i]]
            d <- ds[di]; a <- ats[ai]
            md <- max_na(d); ma <- max_na(a)
            sd <- sum_na(d); sa <- sum_na(a)
            # Combined sums require at least one score in BOTH roles.
            values[i, c("MaxDonor", "MaxAcceptor", "SumAllDonors",
                        "SumAllAcceptors", "SumAllD&As", "SumBestD&A")] <-
                c(md, ma, sd, sa, sd + sa, md + ma)
            finite_d <- which(!is.na(d))
            # Descending score, then original donor row order for exact ties.
            ranked <- finite_d[order(-d[finite_d], finite_d)]
            top <- head(ranked, TOP_DONORS)
            ps <- pg <- numeric(0)
            for (k in top) {
                candidates <- which(acceptor$Position[ai] >= donor$Position[di[k]] +
                                     MIN_POSITION_DIFFERENCE & !is.na(a))
                if (!length(candidates)) next
                best_a <- max(a[candidates])
                ps <- c(ps, d[k] + best_a)
                pg <- c(pg, sqrt((d[k] + offset) * (best_a + offset)))
            }
            values[i, "ArithmPaired"] <- max_na(ps)
            values[i, "GeomPaired"] <- max_na(pg)
            coverage[[i]] <- data.frame(Sample = samples[i], Predictor = pred,
                N_donor_candidates = length(d), N_donor_scored = sum(!is.na(d)),
                N_acceptor_candidates = length(a), N_acceptor_scored = sum(!is.na(a)))
            pairs[[i]] <- data.frame(Sample = samples[i], Predictor = pred,
                N_top_donors_considered = length(top),
                N_top_donors_with_compatible_scored_acceptor = length(ps),
                Geometric_score_offset = offset)
        }
        if (any(is.infinite(values)) || any(is.nan(values)))
            stop("Nonfinite aggregation result: ", pred)
        label <- pretty_predictor(pred)
        for (method in METHODS) scores_wide[[paste(label, method, sep = " | ")]] <- values[, method]
        long[[j]] <- data.frame(Sample = rep(samples, each = length(METHODS)),
            Predictor = label, Method = rep(METHODS, times = length(samples)),
            Score = as.vector(t(values)))
        audit[[j]] <- do.call(rbind, coverage)
        pair_audit[[j]] <- do.call(rbind, pairs)
    }
    scores_long <- do.call(rbind, long)
    stopifnot(nrow(scores_wide) == EXPECTED_CONSTRUCTS,
              ncol(scores_wide) == 2 + length(PREDICTORS) * length(METHODS),
              nrow(scores_long) == EXPECTED_CONSTRUCTS * length(PREDICTORS) * length(METHODS),
              !anyDuplicated(scores_long[c("Sample", "Predictor", "Method")]))
    dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(OUTPUT_DIR)) stop("Cannot create output directory.")
    write_tsv <- function(x, name) write.table(x, file.path(OUTPUT_DIR, name),
        sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
    # Retain double precision on export. No explicit score rounding.
    old_options <- options(digits = 17)
    on.exit(options(old_options), add = TRUE)
    write_tsv(scores_wide, "Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv")
    write_tsv(scores_long, "GFP_construct_scores_LONG.tsv")
    write_tsv(do.call(rbind, audit), "Score_coverage_audit.tsv")
    write_tsv(do.call(rbind, pair_audit), "Pairing_audit.tsv")
    write_tsv(data.frame(Predictor = "MaxEntScan", Minimum_original_score = mes_min,
        Offset_added = mes_offset, Application = "GeomPaired only"), "MaxEntScan_score_shift.tsv")
    files <- c(DONOR_FILE, ACCEPTOR_FILE, SPLICING_FILE)
    write_tsv(data.frame(Input = normalizePath(files, winslash = "/"),
                        MD5 = unname(tools::md5sum(files))), "Input_files.tsv")
    writeLines(c(
        "GFP6138 construct aggregation: 3125 constructs, 13 predictor tracks, 8 strategies (104 scores).",
        "Experimental outcome comes exclusively from GFP_Splicing.tsv; site-level usage is never used to select or aggregate scores.",
        "Candidates are the upstream GT/AG-compatible, best-barcode, reads>=50 tables, with donor 21..977 and acceptor 71..1027.",
        "All predictors, including Pangolin RAW and USAGE, use exactly the same aggregation functions.",
        "MaxDonor/MaxAcceptor: maximum over the respective candidate table.",
        "SumAllDonors/SumAllAcceptors: sums over the respective candidate table.",
        "SumAllD&As: sum of the donor and acceptor sums; a coordinate present in both tables contributes once per role.",
        "SumBestD&A: maximum donor + maximum acceptor, without a distance constraint.",
        "ArithmPaired: sum, NOT arithmetic mean; GeomPaired: sqrt(product). Take the best donor-specific pair score.",
        "Paired search: top 5 finite-score donors; exact donor-score ties use original donor row order, without expanding the top 5.",
        "For each selected donor use the best finite-score acceptor with acceptor Position >= donor Position + 50.",
        "This top-5 search is not an exhaustive maximum across all possible donor-acceptor pairs.",
        "Genuine zeros retained; missing scores never converted to zero. All-missing role aggregates are NA.",
        "Combined sums require scores in both roles. No valid top-5 pair yields NA.",
        "MaxEntScan offset = max(0, -global minimum of donor+acceptor input scores), added to BOTH scores only in GeomPaired.",
        "This MaxEntScan transform depends on these inputs; retain the offset audit if applying the same transform to another dataset.",
        "All other MaxEntScan methods retain original signed scores. Other predictors must have nonnegative scores.",
        "The old Pangolin feed/union policy is not reproduced; current assigned role scores are used directly.",
        "Method labels ArithmPaired and GeomPaired correspond to historical PairedSum and Paired respectively.",
        "Only the eight shared strategies are computed; MaxScore is excluded for all predictors.",
        "No inference, normalization, new coordinate shifts, role reassignment, or experimental calibration.",
        "Outputs follow the construct order in GFP_Splicing.tsv. Existing output files with the same names are replaced."
    ), file.path(OUTPUT_DIR, "Aggregation_notes.txt"))
    message("COMPLETE: ", nrow(scores_wide), " constructs; ", ncol(scores_wide)-2L,
            " score columns. Output: ", normalizePath(OUTPUT_DIR, winslash = "/"))
    invisible(scores_wide)
}
construct_scores <- run_aggregation()
