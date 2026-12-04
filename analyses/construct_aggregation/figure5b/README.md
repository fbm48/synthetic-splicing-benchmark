# Figure 5B — GFP_optimized constructs ranked by predicted splicing

Figure 5B selects one predictor-output/aggregation-strategy combination per
predictor group using the highest Kendall tau-b with observed construct-level
splicing. For AlphaGenome and Pangolin, Raw and Usage are evaluated together,
so each group chooses one of 16 combinations. The other nine groups each
choose one of eight strategies. The plot shows 11 selected predictor panels
in descending Kendall tau-b order and the Optimal panel based on observed
splicing.

Use the WIDE table from the [construct aggregation workflow](../README.md).
Within each predictor panel, constructs are ordered by score from low to high.
Exact score ties use a random secondary key with seed 123. The red and green
fractions show the measured spliced and unspliced proportions, respectively.

Run from the repository root with Bash, Python 3 and R with tidyverse,
patchwork, scales and cowplot installed.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/figure5b/reproduce_figure5b.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

The launcher writes Figure 5B as PNG and TIFF, the numerical audits, and
`Selected_construct_rankings.tsv` with the order used in the predictor panels.
The archived reference tables verify all 104 Kendall tau-b values and the 11
winning combinations and their panel order. Non-tau fields, including counts,
must match exactly. Tau values use an absolute tolerance of `1e-12`.
The reference checks cover the strategy tables and panel order.
