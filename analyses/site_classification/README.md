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

## Supplementary Figure 4B

The donor and acceptor precision–recall curves use the same input tables and
four thresholds. PR-AUC is the integral (`auc.integral`) returned by
`PRROC::pr.curve`. Each predictor uses positions with finite scores and
measured usage. Higher scores indicate stronger evidence, and Pangolin zeros
are retained. The four-threshold panels correspond to Supplementary Figure 4B.
Figure 3A shows the 0.05 and 0.50 thresholds.

With Bash, gzip, Python 3 and R with PRROC, tidyverse and patchwork installed, run from
the repository root.

```bash
repo="$PWD"
run_dir=$(mktemp -d)
bash analyses/site_classification/reproduce_site_pr.sh "$run_dir/figure"
(cd "$run_dir/figure" &&
  awk '$2 ~ /_input_audit[.]tsv$/ { print }' \
    "$repo/analyses/site_classification/PR_AUDIT_SHA256SUMS.txt" | sha256sum -c)
python3 analyses/site_classification/verify_site_pr_auc.py "$run_dir/figure"
```

Each panel is exported as TIFF, PNG and PDF. The input audit records the
number of positions and constructs. The PR-AUC audit records the area, class
counts and prevalence for all 52 predictor–threshold combinations per site.
The checksum file records the four original numerical audit TSVs. The
reproduction check verifies the input audits byte for byte and compares the
PR-AUCs with the archived 50-read results using an absolute tolerance of
`1e-12`. Predictor–threshold keys, total and class counts, unique score
counts, direction and status must match exactly. The Eddie run reproduced
the donor and acceptor PR-AUCs with maximum absolute differences of
`1.8159e-14` and `6e-16`, respectively.
