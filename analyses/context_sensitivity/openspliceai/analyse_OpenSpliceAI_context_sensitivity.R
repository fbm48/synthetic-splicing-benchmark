#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
  library(PRROC)
  library(pROC)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[[1]] else "OPEN_SPLICEAI_CONTEXT_SENSITIVITY"
output_dir <- if (length(args) >= 2) args[[2]] else input_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

contexts <- c(80, 400, 2000, 10000)
fixed_thresholds <- c(0.02, 0.05, 0.10, 0.50)
threshold_grid <- seq(0, 1, by = 0.01)

site_config <- list(
  DONOR = list(
    file = file.path(input_dir, "OpenSpliceAI_context_sensitivity_DONOR.tsv"),
    prefix = "Donor",
    expected_rows = 147014,
    fixed_predictors = c(
      "Donor_Splicetransformer", "Donor_SpliceAI",
      "Donor_Alphagenome-RAW", "Donor_Alphagenome-USAGE",
      "Donor_MaxEntScan", "Donor_NNSplice", "Donor_PSSM",
      "Donor_Spliceator", "Donor_Splicefinder"
    )
  ),
  ACCEPTOR = list(
    file = file.path(input_dir, "OpenSpliceAI_context_sensitivity_ACCEPTOR.tsv"),
    prefix = "Acceptor",
    expected_rows = 229387,
    fixed_predictors = c(
      "Acceptor_Splicetransformer", "Acceptor_SpliceAI",
      "Acceptor_Alphagenome-RAW", "Acceptor_Alphagenome-USAGE",
      "Acceptor_MaxEntScan", "Acceptor_NNSplice", "Acceptor_PSSM",
      "Acceptor_Spliceator", "Acceptor_Splicefinder"
    )
  )
)

pretty_predictor <- function(x) {
  x %>%
    str_remove("^(Donor|Acceptor)_") %>%
    str_replace("Splicetransformer", "SpliceTransformer") %>%
    str_replace("Splicefinder", "SpliceFinder") %>%
    str_replace("Alphagenome", "AlphaGenome") %>%
    str_replace("OpenspliceAI", "OpenSpliceAI")
}

clean_pair <- function(labels, scores) {
  labels <- suppressWarnings(as.logical(labels))
  scores <- suppressWarnings(as.numeric(scores))
  ok <- complete.cases(labels, scores) & is.finite(scores)
  list(labels = labels[ok], scores = scores[ok])
}

compute_roc_auc_autoorient <- function(labels, scores) {
  z <- clean_pair(labels, scores)
  labels <- z$labels
  scores <- z$scores
  if (length(labels) < 5 || length(unique(labels)) < 2 ||
      length(unique(scores)) < 2) return(NA_real_)
  r <- pROC::roc(labels, scores, quiet = TRUE)
  value <- as.numeric(pROC::auc(r))
  if (!is.na(value) && value < 0.5) {
    r <- pROC::roc(labels, -scores, quiet = TRUE)
    value <- as.numeric(pROC::auc(r))
  }
  value
}

compute_pr_auc_autoorient <- function(labels, scores) {
  z <- clean_pair(labels, scores)
  labels <- z$labels
  scores <- z$scores
  if (length(labels) < 5 || length(unique(labels)) < 2 ||
      length(unique(scores)) < 2) return(NA_real_)
  pos_scores <- scores[labels]
  neg_scores <- scores[!labels]
  if (length(pos_scores) < 2 || length(neg_scores) < 2) return(NA_real_)
  pr <- PRROC::pr.curve(
    scores.class0 = pos_scores,
    scores.class1 = neg_scores,
    curve = FALSE
  )
  value <- pr$auc.integral
  prevalence <- mean(labels)
  if (!is.na(value) && value < prevalence) {
    pr <- PRROC::pr.curve(
      scores.class0 = -pos_scores,
      scores.class1 = -neg_scores,
      curve = FALSE
    )
    value <- pr$auc.integral
  }
  value
}

safe_cor <- function(x, y, method) {
  x <- suppressWarnings(as.numeric(x))
  y <- suppressWarnings(as.numeric(y))
  ok <- complete.cases(x, y) & is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || length(unique(x[ok])) < 2 ||
      length(unique(y[ok])) < 2) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = method))
}

score_summary <- function(site, context, score, reference, splicing, set_name) {
  keep <- if (set_name == "All candidate sites") rep(TRUE, length(score)) else splicing > 0
  x <- score[keep]
  y <- reference[keep]
  ok <- complete.cases(x, y) & is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  delta <- x - y
  tibble(
    site_type = site,
    evaluation_set = set_name,
    context_nt = context,
    n_positions = length(x),
    pearson_vs_10000 = safe_cor(x, y, "pearson"),
    spearman_vs_10000 = safe_cor(x, y, "spearman"),
    mean_absolute_difference = mean(abs(delta)),
    median_absolute_difference = median(abs(delta)),
    p95_absolute_difference = as.numeric(quantile(abs(delta), 0.95, names = FALSE)),
    root_mean_squared_difference = sqrt(mean(delta^2)),
    maximum_absolute_difference = max(abs(delta))
  )
}

context_concordance <- list()
context_fixed_metrics <- list()
context_threshold_metrics <- list()
all_predictor_threshold_metrics <- list()

for (site in names(site_config)) {
  cfg <- site_config[[site]]
  df <- read_tsv(cfg$file, show_col_types = FALSE)
  stopifnot(nrow(df) == cfg$expected_rows)
  stopifnot(n_distinct(df$Sample) == 3125)
  stopifnot(sum(duplicated(df[c("Sample", "Position")])) == 0)
  df <- df %>% mutate(Splicing = suppressWarnings(as.numeric(Splicing)))

  context_columns <- setNames(
    paste0(cfg$prefix, "_OpenSpliceAI_", contexts, "nt"),
    contexts
  )
  required <- c("Splicing", cfg$fixed_predictors, unname(context_columns))
  stopifnot(all(required %in% names(df)))
  df <- df %>% mutate(across(all_of(required), ~ suppressWarnings(as.numeric(.))))
  reference <- df[[context_columns[["10000"]]]]

  for (ctx in contexts) {
    score <- df[[context_columns[[as.character(ctx)]]]]
    context_concordance[[length(context_concordance) + 1]] <- bind_rows(
      score_summary(site, ctx, score, reference, df$Splicing, "All candidate sites"),
      score_summary(site, ctx, score, reference, df$Splicing, "Experimentally used sites")
    )

    context_fixed_metrics[[length(context_fixed_metrics) + 1]] <- map_dfr(
      fixed_thresholds,
      function(th) {
        labels <- df$Splicing > th
        ok <- complete.cases(labels, score) & is.finite(score)
        tibble(
          site_type = site,
          context_nt = ctx,
          threshold = th,
          n_positions = sum(ok),
          n_positive = sum(labels[ok]),
          n_negative = sum(!labels[ok]),
          prevalence = mean(labels[ok]),
          pearson_score_vs_usage = safe_cor(score, df$Splicing, "pearson"),
          roc_auc = compute_roc_auc_autoorient(labels, score),
          pr_auc = compute_pr_auc_autoorient(labels, score)
        )
      }
    )

    context_threshold_metrics[[length(context_threshold_metrics) + 1]] <- map_dfr(
      threshold_grid,
      function(th) {
        labels <- df$Splicing > th
        tibble(
          site_type = site,
          context_nt = ctx,
          threshold = th,
          pr_auc = compute_pr_auc_autoorient(labels, score)
        )
      }
    )
  }

  # Compute fixed predictors once, then the four context variants.
  predictor_columns <- c(cfg$fixed_predictors, unname(context_columns))
  all_predictor_threshold_metrics[[site]] <- map_dfr(
    predictor_columns,
    function(p) {
      score <- df[[p]]
      map_dfr(threshold_grid, function(th) {
        tibble(
          site_type = site,
          predictor_column = p,
          predictor = pretty_predictor(p),
          threshold = th,
          pr_auc = compute_pr_auc_autoorient(df$Splicing > th, score)
        )
      })
    }
  )
}

context_concordance <- bind_rows(context_concordance)
context_fixed_metrics <- bind_rows(context_fixed_metrics)
context_threshold_metrics <- bind_rows(context_threshold_metrics)
predictor_threshold_metrics <- bind_rows(all_predictor_threshold_metrics)

predictor_mean_metrics <- predictor_threshold_metrics %>%
  group_by(site_type, predictor_column, predictor) %>%
  summarise(
    valid_thresholds = sum(!is.na(pr_auc)),
    mean_pr_auc = if_else(valid_thresholds > 0, mean(pr_auc, na.rm = TRUE), NA_real_),
    .groups = "drop"
  )

rankings <- map_dfr(names(site_config), function(site) {
  cfg <- site_config[[site]]
  fixed <- predictor_mean_metrics %>%
    filter(site_type == site, predictor_column %in% cfg$fixed_predictors)
  map_dfr(contexts, function(ctx) {
    context_col <- paste0(cfg$prefix, "_OpenSpliceAI_", ctx, "nt")
    open <- predictor_mean_metrics %>%
      filter(site_type == site, predictor_column == context_col) %>%
      mutate(predictor = "OpenSpliceAI")
    bind_rows(fixed, open) %>%
      mutate(
        open_spliceai_context_nt = ctx,
        rank = min_rank(desc(mean_pr_auc))
      ) %>%
      arrange(rank, predictor)
  })
})

rank_stability <- map_dfr(unique(rankings$site_type), function(site) {
  ref <- rankings %>%
    filter(site_type == site, open_spliceai_context_nt == 10000) %>%
    select(predictor, reference_rank = rank)
  rankings %>%
    filter(site_type == site) %>%
    group_by(site_type, open_spliceai_context_nt) %>%
    group_modify(~ {
      joined <- left_join(.x, ref, by = "predictor")
      tibble(
        spearman_rank_correlation_vs_10000 =
          safe_cor(joined$rank, joined$reference_rank, "spearman"),
        open_spliceai_rank = joined$rank[joined$predictor == "OpenSpliceAI"],
        open_spliceai_mean_pr_auc = joined$mean_pr_auc[joined$predictor == "OpenSpliceAI"]
      )
    }) %>%
    ungroup()
})

write_tsv(context_concordance,
          file.path(output_dir, "OpenSpliceAI_context_score_concordance.tsv"))
write_tsv(context_fixed_metrics,
          file.path(output_dir, "OpenSpliceAI_context_fixed_threshold_metrics.tsv"))
write_tsv(context_threshold_metrics,
          file.path(output_dir, "OpenSpliceAI_context_PR_AUC_by_threshold.tsv"))
write_tsv(predictor_threshold_metrics,
          file.path(output_dir, "Predictor_PR_AUC_by_threshold.tsv"))
write_tsv(predictor_mean_metrics,
          file.path(output_dir, "Predictor_mean_PR_AUC.tsv"))
write_tsv(rankings,
          file.path(output_dir, "Predictor_ranking_by_OpenSpliceAI_context.tsv"))
write_tsv(rank_stability,
          file.path(output_dir, "Predictor_rank_stability.tsv"))

context_labels <- c(`80` = "80", `400` = "400", `2000` = "2,000", `10000` = "10,000")
site_labels <- c(DONOR = "Donor", ACCEPTOR = "Acceptor")

p_a_data <- context_concordance %>%
  filter(evaluation_set == "All candidate sites") %>%
  select(site_type, context_nt, Pearson = pearson_vs_10000,
         Spearman = spearman_vs_10000) %>%
  pivot_longer(c(Pearson, Spearman), names_to = "measure", values_to = "correlation")

p_a <- ggplot(p_a_data,
              aes(factor(context_nt, levels = contexts), correlation,
                  color = measure, group = measure)) +
  geom_hline(yintercept = 1, color = "grey70", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  facet_wrap(~site_type, labeller = as_labeller(site_labels)) +
  scale_x_discrete(labels = context_labels) +
  scale_color_manual(values = c(Pearson = "#0072B2", Spearman = "#D55E00")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "OpenSpliceAI model context (nt)", y = "Correlation with 10,000-nt scores",
       color = NULL, title = "A  Positional score concordance") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        legend.position = "top")

p_b <- ggplot(context_threshold_metrics,
              aes(threshold, pr_auc, color = factor(context_nt),
                  group = factor(context_nt))) +
  geom_line(linewidth = 0.85, na.rm = TRUE) +
  facet_wrap(~site_type, labeller = as_labeller(site_labels)) +
  scale_color_manual(
    values = c(`80` = "#56B4E9", `400` = "#009E73", `2000` = "#E69F00", `10000` = "#7B3294"),
    labels = context_labels
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Splice-site usage threshold", y = "PR-AUC", color = "Context (nt)",
       title = "B  Performance across activity thresholds") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        legend.position = "top")

p_c <- ggplot(rank_stability,
              aes(factor(open_spliceai_context_nt, levels = contexts),
                  spearman_rank_correlation_vs_10000, group = site_type,
                  color = site_type)) +
  geom_hline(yintercept = 1, color = "grey70", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  geom_point(aes(shape = factor(open_spliceai_rank)), size = 2.8) +
  scale_x_discrete(labels = context_labels) +
  scale_color_manual(values = c(DONOR = "#0072B2", ACCEPTOR = "#D55E00"),
                     labels = site_labels) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "OpenSpliceAI model context (nt)",
       y = "Correlation of predictor ranks\nwith the 10,000-nt analysis",
       color = NULL, shape = "OpenSpliceAI rank",
       title = "C  Stability of the predictor ranking") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        legend.position = "top")

final_plot <- (p_a | p_c) / p_b + plot_layout(heights = c(1, 1.15))
ggsave(file.path(output_dir, "OpenSpliceAI_context_sensitivity_publication.png"),
       final_plot, width = 12, height = 8, units = "in", dpi = 300, bg = "white")
ggsave(file.path(output_dir, "OpenSpliceAI_context_sensitivity_publication.pdf"),
       final_plot, width = 12, height = 8, units = "in", bg = "white")

capture.output(
  {
    cat("OpenSpliceAI context-sensitivity analysis validation\n\n")
    cat("Input directory:", normalizePath(input_dir), "\n")
    cat("Output directory:", normalizePath(output_dir), "\n")
    cat("Contexts:", paste(contexts, collapse = ", "), "nt\n")
    cat("Candidate positions: donor 147,014; acceptor 229,387\n")
    cat("Constructs: 3,125\n")
    cat("GeneSplicer excluded from comparative rankings.\n")
    cat("Score auto-orientation matches the original ROC/continuous PR-AUC scripts.\n\n")
    cat("Rank stability:\n")
    print(rank_stability)
    cat("\nSTATUS: PASS\n")
    cat("\nSession information:\n")
    print(sessionInfo())
  },
  file = file.path(output_dir, "OpenSpliceAI_context_sensitivity_validation.txt")
)

cat("OpenSpliceAI context-sensitivity analysis completed.\n")
cat("Output directory:", output_dir, "\n")
cat("STATUS: PASS\n")
