# Splice-site classification in GFP_optimized

## Supplementary Figure 4A

The donor and acceptor ROC curves reuse the archived position tables in
[data/GFP_optimized/construct_aggregation](../../data/GFP_optimized/construct_aggregation/).
These tables contain canonical GT donor and AG acceptor positions for the
representative barcodes that passed the 50-read cutoff.

At each threshold (0.02, 0.05, 0.10 and 0.50), a position is positive if its
measured splice-site usage strictly exceeds that threshold. ROC direction
is fixed so that larger scores indicate positives. Each evaluation uses
positions with finite scores and measured usage. Pangolin zeros are retained.

Run from the repository root with Bash, gzip and R with dplyr, purrr, tibble,
readr, ggplot2, pROC and patchwork installed.

```bash
run_dir=$(mktemp -d)
bash analyses/site_classification/reproduce_site_roc.sh "$run_dir/figure"
```

The script verifies the input checksums and writes separate donor and acceptor
panels (TIFF, PNG and PDF). Each `ROC_AUC_values_*_WITH_PANGOLIN.tsv` reports the
AUC and the number of evaluated positive, negative and excluded positions for
all 13 predictor outputs at the four thresholds.
