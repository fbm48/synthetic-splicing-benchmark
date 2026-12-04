# Figure 5D — ROC-AUC at low construct-level splicing thresholds

The analysis uses the WIDE table from the
[construct aggregation workflow](../README.md), covering 3,125 GFP_optimized
constructs and eight aggregation strategies for each of the 13 predictor
outputs. At each of 11 cutoffs (0.00–0.10, step 0.01), a construct is positive
when its observed splicing strictly exceeds the cutoff. The ROC direction
is fixed so higher scores indicate positives.

For each predictor group the highest unrounded mean ROC-AUC over its valid
cutoffs selects a single output and strategy. AlphaGenome and Pangolin each
select one combination from 16 Raw and Usage candidates. The selected
combination is held fixed across the full curve. The plot uses the 11 exact
cutoffs. The separate binned table summarizes the cutoff grid.

Run from the repository root with Bash, Python 3 and R with dplyr, readr,
ggplot2, pROC, tidyr and stringr installed.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/figure5d/reproduce_figure5d.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

This writes the Figure 5D plot in PNG and TIFF, the 1,144 candidate AUCs,
the selected strategies, their curves, and the ancillary audits. The launcher
compares the seven archived TSVs. Counts, selection and colour assignments
must match exactly. Numeric values use an absolute tolerance of `1e-12`.
The two-line legend uses base R plotmath for the bold predictor name and
the strategy underneath.
