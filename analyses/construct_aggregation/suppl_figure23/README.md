# Supplementary Figure 23 — Effect of aggregation on construct-level ROC-AUC

Both panels use the same WIDE table from the
[construct aggregation workflow](../README.md). The threshold grid is
0.00–0.99 in steps of 0.01. Mean ROC-AUC uses thresholds valid for all
104 predictor-output/strategy combinations. For each output, the delta
subtracts its mean across the eight strategies. AlphaGenome and Pangolin
retain separate Raw and Usage outputs.

- **23A** compares mean ROC-AUC deltas across outputs for each aggregation
  strategy. The gold diamonds show each strategy's mean delta.
- **23B** compares deltas across strategies within each predictor output.
  It shows three individual cutoffs (>0, >0.10 and >0.30) and the full-grid
  mean. Facets are ordered by mean absolute delta in the Mean column.

Run from the repository root with Bash, Python 3 and R with dplyr, readr,
tidyr, ggplot2, pROC, stringr and forcats installed.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/suppl_figure23/reproduce_suppl_figure23.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

The original scripts export the panel components as separate PDF, PNG and
TIFF files. Use `Aggregation_strategy_delta_mean_ROC_AUC_by_strategy` for
23A and `Score_type_dispersion_by_predictor_range_colored_points` for 23B.
The launcher checks complete score coverage, the shared threshold sets, and
agreement between the two methods for all 104 mean AUCs and deltas within
`1e-12`. This check compares the two regenerated analyses.
