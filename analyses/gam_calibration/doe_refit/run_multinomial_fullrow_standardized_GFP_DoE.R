#!/usr/bin/env Rscript

# Full-row multinomial GAMs for GFP3125 and DoE.
# Usage: Rscript run_multinomial_fullrow_standardized_GFP_DoE.R
#          DATASET SITE INPUT_TSV OUTPUT_DIR [--preflight | PREDICTOR ...]
# Supply predictor suffixes such as Splicetransformer or Alphagenome-USAGE.
# With no suffixes, fit all thirteen score columns.

suppressPackageStartupMessages({
  library(mgcv)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
})

run_fullrow_standardized <- function(dataset, site, infile, output_directory,
                                     selection = character(), preflight = FALSE) {
  stopifnot(dataset %in% c("GFP3125", "DoE"), site %in% c("Donor", "Acceptor"))
  infile <- normalizePath(infile, mustWork = TRUE)
  message(dataset, " / ", site, " / ", infile)

  methods <- c(
    "Splicetransformer", "SpliceAI", "Alphagenome-RAW",
    "Alphagenome-USAGE", "OpenspliceAI", "MaxEntScan", "NNSplice",
    "PSSM", "Spliceator", "Splicefinder", "GeneSplicer",
    "Pangolin-RAW", "Pangolin-USAGE"
  )
  predictors <- paste0(site, "_", methods)
  pretty <- setNames(
    c(
      "SpliceTransformer", "SpliceAI", "AlphaGenome (Raw)",
      "AlphaGenome (Usage)", "OpenSpliceAI", "MaxEntScan", "NNSplice",
      "PSSM", "Spliceator", "SpliceFinder", "GeneSplicer",
      "Pangolin (Raw)", "Pangolin (Usage)"
    ),
    predictors
  )
  if (length(selection)) {
    if (anyDuplicated(selection) || !all(selection %in% methods)) {
      stop("Invalid or duplicated predictor suffixes: ", paste(selection, collapse = ", "))
    }
    predictors <- paste0(site, "_", selection)
  }
  compatibility <- if (site == "Donor") "Donor_GT" else "Acceptor_AG"
  category_names <- c(
    "No splicing", "0–0.02", "0.02–0.10", "0.10–0.30", ">0.30"
  )
  category_colors <- setNames(
    c("#c7f9cc", "gold", "orange", "red3", "purple4"),
    category_names
  )
  probability_names <- c(
    "cat_none", "cat_verylow", "cat_low", "cat_mid", "cat_high"
  )
  probability_tolerance <- 1e-8

  # Strict parsing avoids silently turning malformed scores into missing values.
  df <- read_tsv(
    infile,
    col_types = cols(.default = col_character()),
    na = c("", "NA", "NaN"),
    progress = FALSE,
    name_repair = "check_unique"
  )
  if (nrow(problems(df))) {
    stop("TSV parsing problems detected; inspect readr::problems().")
  }

  required <- c(
    "Sample", "Position", "Splicing", compatibility, predictors
  )
  missing_columns <- setdiff(required, names(df))
  if (length(missing_columns)) {
    stop("Missing columns: ", paste(missing_columns, collapse = ", "))
  }
  if (anyNA(df$Sample) || any(!nzchar(df$Sample)) || anyNA(df$Position)) {
    stop("Missing Sample/Position keys.")
  }
  positions <- suppressWarnings(as.numeric(df$Position))
  bounds <- if (site == "Donor") c(21, 977) else c(71, 1027)
  if (any(!is.finite(positions) | positions != trunc(positions) |
          positions < bounds[1] | positions > bounds[2])) {
    stop("Positions must be integers in ", paste(bounds, collapse = ".."))
  }
  df$Position <- positions
  if (any(duplicated(df[c("Sample", "Position")]))) {
    stop("Duplicate Sample/Position keys.")
  }

  for (column in c("Splicing", predictors)) {
    original <- df[[column]]
    numeric_values <- suppressWarnings(as.numeric(original))
    malformed <- !is.na(original) & is.na(numeric_values)
    if (any(malformed)) {
      stop(
        "Non-numeric value in ", column, ": ",
        original[which(malformed)[1]]
      )
    }
    df[[column]] <- numeric_values
  }

  if (!nrow(df) || any(!is.finite(df$Splicing) | df$Splicing < 0 | df$Splicing > 1)) {
    stop("Expected a nonempty table with finite Splicing values in [0,1].")
  }
  if (anyNA(df[[compatibility]]) || any(df[[compatibility]] != "YES")) {
    stop("Expected ", compatibility, " = YES on every input row.")
  }

  rows_input <- nrow(df)
  constructs <- n_distinct(df$Sample)
  if (dataset == "GFP3125") {
    expected_rows <- if (site == "Donor") 147014L else 229387L
    if (constructs != 3125L || rows_input != expected_rows) {
      stop("Unexpected GFP3125 input dimensions for ", site)
    }
  }
  df$category <- as.integer(cut(
    df$Splicing,
    breaks = c(-Inf, 0, 0.02, 0.10, 0.30, Inf),
    right = TRUE,
    labels = FALSE
  )) - 1L

  if (preflight) {
    checks <- lapply(predictors, function(predictor) {
      keep <- is.finite(df[[predictor]])
      counts <- tabulate(df$category[keep] + 1L, nbins = 5)
      distinct <- n_distinct(df[[predictor]][keep])
      tibble(
        Dataset = dataset, Site = site, Predictor = predictor,
        N = sum(keep), Excluded_scores = sum(!keep),
        Constructs = n_distinct(df$Sample[keep]), Unique_scores = distinct,
        N_category_0 = counts[1], N_category_1 = counts[2],
        N_category_2 = counts[3], N_category_3 = counts[4], N_category_4 = counts[5],
        Eligible_for_fit = distinct >= 10L && all(counts > 0)
      )
    })
    write_tsv(bind_rows(checks), stdout())
    return(invisible(NULL))
  }

  if (file.exists(output_directory) || dir.exists(output_directory)) {
    stop("Output already exists. Supply a new directory: ", output_directory)
  }
  if (!dir.create(output_directory, recursive = TRUE)) {
    stop("Cannot create output directory: ", output_directory)
  }
  output_directory <- normalizePath(output_directory, mustWork = TRUE)

  writeLines(
    capture.output(sessionInfo()),
    file.path(output_directory, "sessionInfo.txt")
  )
  write_tsv(
    tibble(
      Dataset = dataset,
      Site = site,
      Constructs = constructs,
      Input = infile,
      MD5 = unname(tools::md5sum(infile)),
      Rows_input = rows_input,
      Rows_eligible = nrow(df),
      Data_representation = "all eligible rows; no aggregation; no weights",
      Model = paste0(
        "mgcv multinom(K=4); four s(score_trans,k=10); ",
        "score transformed then standardized"
      ),
      Smoothing = "REML",
      Grid_points = 200L,
      Response = paste0(
        "0; (0,0.02]; (0.02,0.10]; ",
        "(0.10,0.30]; (0.30,1]"
      )
    ),
    file.path(output_directory, "run_metadata.tsv")
  )

  audits <- list()
  plots <- list()

  placeholder <- function(predictor, status) {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = status, size = 3) +
      xlim(0, 1) +
      ylim(0, 1) +
      labs(title = pretty[[predictor]]) +
      theme_void() +
      theme(
        plot.title = element_text(
          size = 11, face = "bold", hjust = 0.5
        )
      )
  }

  for (predictor in predictors) {
    message("Processing ", predictor)
    warnings_seen <- character()
    grid <- NULL
    audit <- list(
      Dataset = dataset,
      Site = site,
      Predictor = predictor,
      Status = "ERROR",
      Reason = "",
      N = sum(is.finite(df[[predictor]])),
      Excluded_scores = sum(!is.finite(df[[predictor]])),
      Data_representation = "FULL_ROWS_UNWEIGHTED",
      Warnings = ""
    )

    tryCatch(
      withCallingHandlers({
        dat <- data.frame(
          score_real = df[[predictor]],
          category = df$category
        )
        dat <- dat[is.finite(dat$score_real), ]
        audit$Unique_scores <- length(unique(dat$score_real))
        if (audit$Unique_scores < 10) {
          stop("SKIP: fewer than 10 unique finite scores")
        }

        category_counts <- tabulate(dat$category + 1L, nbins = 5)
        for (index in 1:5) {
          audit[[paste0("N_category_", index - 1L)]] <-
            category_counts[index]
        }
        if (any(category_counts == 0)) {
          stop("SKIP: missing outcome category; multinom requires all five")
        }

        audit$Score_min <- min(dat$score_real)
        audit$Score_max <- max(dat$score_real)
        score_is_nonnegative <- all(dat$score_real >= 0)
        raw_center <- mean(dat$score_real)
        raw_scale <- sd(dat$score_real)
        if (!score_is_nonnegative &&
            (!is.finite(raw_scale) || raw_scale == 0)) {
          stop("Invalid raw-score standard deviation")
        }

        base_transform <- function(x) {
          if (score_is_nonnegative) {
            log10(x + 1e-3)
          } else {
            (x - raw_center) / raw_scale
          }
        }

        transformed_score <- base_transform(dat$score_real)
        transformed_center <- mean(transformed_score)
        transformed_scale <- sd(transformed_score)
        if (!is.finite(transformed_scale) || transformed_scale == 0) {
          stop("Invalid transformed-score standard deviation")
        }

        transform <- function(x) {
          (base_transform(x) - transformed_center) /
            transformed_scale
        }

        audit$Transformation <- if (score_is_nonnegative) {
          "log10(x+0.001), then standardize"
        } else {
          "standardize"
        }
        audit$Raw_center <- raw_center
        audit$Raw_scale <- raw_scale
        audit$Transformed_center <- transformed_center
        audit$Transformed_scale <- transformed_scale

        dat$score_trans <- transform(dat$score_real)
        if (any(!is.finite(dat$score_trans))) {
          stop("Invalid transformed scores")
        }

        started <- proc.time()[[3]]
        fit <- mgcv::gam(
          list(
            category ~ s(score_trans, k = 10),
            ~ s(score_trans, k = 10),
            ~ s(score_trans, k = 10),
            ~ s(score_trans, k = 10)
          ),
          family = mgcv::multinom(K = 4),
          method = "REML",
          data = dat,
          control = mgcv::gam.control(maxit = 200)
        )
        audit$Elapsed_seconds <- proc.time()[[3]] - started
        audit$Converged <- if (is.null(fit$converged)) {
          NA
        } else {
          isTRUE(fit$converged)
        }
        outer_convergence <- fit$outer.info$conv
        audit$Outer_convergence <- if (is.null(outer_convergence)) {
          NA_character_
        } else {
          paste(outer_convergence, collapse = "; ")
        }
        audit$Maximum_absolute_gradient <-
          if (is.null(fit$outer.info$grad)) {
            NA_real_
          } else {
            max(abs(fit$outer.info$grad))
          }
        audit$Total_EDF <- sum(fit$edf)
        audit$Smoothing_parameters <-
          paste(signif(fit$sp, 10), collapse = ";")
        audit$Coefficients_finite <- all(is.finite(coef(fit)))

        saveRDS(
          list(
            model = fit,
            dataset = dataset,
            site = site,
            predictor = predictor,
            score_range = range(dat$score_real),
            score_is_nonnegative = score_is_nonnegative,
            transformation = audit$Transformation,
            raw_center = raw_center,
            raw_scale = raw_scale,
            transformed_center = transformed_center,
            transformed_scale = transformed_scale,
            categories = category_names,
            data_representation = "FULL_ROWS_UNWEIGHTED"
          ),
          file.path(
            output_directory,
            paste0(predictor, "_model.rds")
          )
        )
        writeLines(
          capture.output(summary(fit)),
          file.path(
            output_directory,
            paste0(predictor, "_summary.txt")
          )
        )

        grid <- data.frame(
          Score_real = seq(
            min(dat$score_real),
            max(dat$score_real),
            length.out = 200
          )
        )
        grid$score_trans <- transform(grid$Score_real)
        probabilities <- as.matrix(predict(
          fit,
          newdata = grid,
          type = "response"
        ))
        if (!identical(dim(probabilities), c(200L, 5L))) {
          stop("Unexpected probability dimensions")
        }
        if (any(!is.finite(probabilities))) {
          stop("Non-finite probabilities")
        }

        audit$Max_sum_error <-
          max(abs(rowSums(probabilities) - 1))
        audit$Min_probability <- min(probabilities)
        audit$Max_probability <- max(probabilities)
        if (audit$Max_sum_error > probability_tolerance ||
            min(probabilities) < -probability_tolerance ||
            max(probabilities) > 1 + probability_tolerance) {
          stop("Invalid category probabilities")
        }

        colnames(probabilities) <- probability_names
        grid <- cbind(grid, probabilities)
        grid$p0 <- rowSums(probabilities[, 2:5, drop = FALSE])
        grid$p002 <- rowSums(probabilities[, 3:5, drop = FALSE])
        grid$p010 <- rowSums(probabilities[, 4:5, drop = FALSE])
        grid$p030 <- probabilities[, 5]

        grid_midpoints <-
          (grid$Score_real[-1] + head(grid$Score_real, -1)) / 2
        nearest_cell <- findInterval(
          dat$score_real,
          c(-Inf, grid_midpoints, Inf)
        )
        grid$N_nearest_cell <- tabulate(nearest_cell, nbins = 200)
        eligible_samples <- df$Sample[is.finite(df[[predictor]])]
        grid$N_constructs_nearest_cell <- vapply(
          1:200,
          function(index) {
            length(unique(eligible_samples[nearest_cell == index]))
          },
          integer(1)
        )
        grid$Site <- site
        grid$Predictor <- predictor
        grid$Grid_point <- 1:200
        write_tsv(
          as_tibble(grid),
          file.path(
            output_directory,
            paste0(predictor, "_probabilities.tsv")
          )
        )

        outer_ok <- !is.na(audit$Outer_convergence) &&
          identical(audit$Outer_convergence, "full convergence")
        inner_ok <- is.na(audit$Converged) ||
          isTRUE(audit$Converged)
        if (!inner_ok || !outer_ok ||
            !audit$Coefficients_finite || length(warnings_seen)) {
          audit$Status <- "REVIEW_REQUIRED"
          audit$Reason <- paste0(
            "Inspect warnings, outer convergence and model summary ",
            "before interpretation"
          )
        } else {
          audit$Status <- "CANDIDATE_OK"
        }
      }, warning = function(warning_condition) {
        warnings_seen <<- unique(c(
          warnings_seen,
          conditionMessage(warning_condition)
        ))
        message(
          "  WARNING [", predictor, "]: ",
          conditionMessage(warning_condition)
        )
        invokeRestart("muffleWarning")
      }),
      error = function(error_condition) {
        audit$Status <<- if (startsWith(
          conditionMessage(error_condition), "SKIP:"
        )) {
          "SKIPPED"
        } else {
          "ERROR"
        }
        audit$Reason <<- conditionMessage(error_condition)
      }
    )

    audit$Warnings <- paste(warnings_seen, collapse = " | ")
    audits[[predictor]] <- as_tibble(audit)
    write_tsv(
      bind_rows(audits),
      file.path(
        output_directory,
        paste0(site, "_fullrow_standardized_audit.tsv")
      ),
      na = "NA"
    )

    if (audit$Status %in% c("CANDIDATE_OK", "REVIEW_REQUIRED") &&
        !is.null(grid)) {
      long_grid <- pivot_longer(
        as_tibble(grid),
        all_of(probability_names),
        names_to = "category",
        values_to = "probability"
      )
      long_grid$category <- factor(
        long_grid$category,
        levels = probability_names,
        labels = category_names
      )
      plots[[predictor]] <- ggplot(
        long_grid,
        aes(Score_real, probability, fill = category)
      ) +
        geom_area(position = "stack", alpha = 0.95) +
        scale_fill_manual(values = category_colors, drop = FALSE) +
        labs(
          title = paste0(
            pretty[[predictor]],
            if (audit$Status == "REVIEW_REQUIRED") " [REVIEW]" else ""
          ),
          x = NULL,
          y = NULL
        ) +
        theme_classic(base_size = 10) +
        theme(
          plot.title = element_text(
            size = 11, face = "bold", hjust = 0.5
          ),
          axis.text = element_text(size = 9),
          legend.position = "none"
        )
    } else {
      plots[[predictor]] <- placeholder(
        predictor,
        paste(audit$Status, audit$Reason, sep = "\n")
      )
    }
    message("  ", audit$Status)
  }

  panel <- wrap_plots(plots, ncol = 4) +
    plot_annotation(
      title = paste(
        "Splicing composition across",
        tolower(site),
        paste0("predictors — ", dataset, " full-row standardized multinomial")
      ),
      theme = theme(
        plot.title = element_text(
          size = 16, face = "bold", hjust = 0.5
        )
      )
    )

  final_plot <- ggdraw() +
    draw_plot(
      panel,
      x = 0.08,
      y = 0.08,
      width = 0.90,
      height = 0.88
    ) +
    draw_label(
      paste(site, "predictor score"),
      x = 0.55,
      y = 0.025,
      size = 14,
      fontface = "bold"
    ) +
    draw_label(
      "Predicted category probability",
      x = 0.02,
      y = 0.52,
      angle = 90,
      size = 14,
      fontface = "bold"
    )

  for (extension in c("png", "tiff")) {
    save_arguments <- list(
      filename = file.path(
        output_directory,
        paste0(
          site,
          "_multinomial_fullrow_standardized.",
          extension
        )
      ),
      plot = final_plot,
      width = 12.8,
      height = 8,
      units = "in",
      dpi = 300,
      bg = "white"
    )
    if (extension == "tiff") {
      save_arguments$compression <- "lzw"
    }
    do.call(ggsave, save_arguments)
  }

  print(
    bind_rows(audits)[, c(
      "Predictor", "Status", "Reason", "Warnings"
    )],
    n = Inf,
    width = Inf
  )
  message("Outputs: ", output_directory)
  invisible(output_directory)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 4L) {
    stop("Usage: DATASET SITE INPUT_TSV OUTPUT_DIR [--preflight | PREDICTOR ...]")
  }
  options <- args[-seq_len(4L)]
  preflight <- identical(options, "--preflight")
  if ("--preflight" %in% options && !preflight) {
    stop("Use --preflight by itself to check all predictor columns.")
  }
  run_fullrow_standardized(
    args[1], args[2], args[3], args[4],
    selection = if (preflight) character() else options,
    preflight = preflight
  )
}
