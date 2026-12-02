# Real flanking sequence versus N padding

Supplementary Figure 6 compares AlphaGenome (Raw) and SpliceTransformer
scores obtained with the original N-padded input and with adjacent Ns
replaced by real transcribed flanking sequence. The original 1,047-nt
biological interval and its position within the model input are the same
in both conditions. The additional sequence consists of 60 nt upstream
and 175–177 nt downstream, including the barcode and vector sequence.
Total input length is 1,048,576 nt for AlphaGenome and 9,047 nt for
SpliceTransformer.

The evaluation covers the same 3,125 GFP_optimized constructs with at
least 50 reads in both conditions, with 147,014 donor positions and
229,387 acceptor positions within the original interval.

## Reproduce the figure components

Use Bash, R and ggplot2. Run from the repository root:

```bash
bash analyses/flank_sensitivity/reproduce_flank_sensitivity.sh \
  data/GFP_optimized/flank_sensitivity "$(mktemp -d)"
```

| Supplementary Figure 6 | Inputs and reproduction |
| --- | --- |
| A. Score concordance | Redraws the sampled scatterplots from `Scatter_plot_sample.tsv` and annotates them with the full-position correlations from `Score_comparison_summary.tsv`. |
| B. Correlation with measured usage | Recalculates Pearson r from the four paired score tables, on positions with finite usage and both scores. Checks all eight coefficients against `Pearson_score_vs_usage.tsv` and requires exact position counts. Bars show the change from N padding to real flanks. |
| C. Predictive performance | Redraws the PR-AUC curves from `PR_AUC_all_thresholds.tsv` and annotates the mean for each condition over thresholds with finite PR-AUC in both conditions. The archive also includes `PR_AUC_summary.tsv`. |

The PR-AUC grid runs from 0.00 to 0.99 in steps of 0.01. At each threshold,
positives have measured usage strictly above the threshold. The archived
results use the PRROC integral with higher scores indicating positives.
This workflow uses the original archived predictions and PR-AUC values.
It exports the figure components as separate files, with panels A and C
together for each predictor and the two sections of panel B exported
individually.
