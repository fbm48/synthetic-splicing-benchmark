# Supplementary Figures 16 and 17 — Score cutoff matrices

These figures use GT-compatible donor and AG-compatible acceptor positions
from GFP_optimized. Each of the 13 predictor outputs has seven observed
usage thresholds (>2%, >5%, >10%, >20%, >30%, >50% and >75%) and six
recovery targets (75%, 80%, 85%, 90%, 95% and 97.5%).

The number of positive sites and the fraction flagged are calculated
among positions with finite scores for each predictor. A cell shows the
highest score cutoff that achieves at least the target recovery.
Every position with a score at or above the cutoff is retained,
including ties and finite zero scores. The colour scale saturates at
25% flagged. Panels are ordered separately for each site type by the
mean uncapped fraction flagged across valid cells, with equal weight
per cell. Labels display cutoffs rounded to six decimal places.

## Reproduce the heatmaps

Run from the repository root with R and the `tidyverse`, `readr`,
`patchwork` and `cowplot` packages, Python 3, gzip and md5sum.

```bash
run_dir=$(mktemp -d)
bash analyses/score_cutoff_matrices/reproduce_suppl_figures_16_17.sh "$run_dir/figures"
```

The launcher verifies the two decompressed GFP_optimized inputs and
writes the plots in PDF, PNG and TIFF. It compares all 546 cells per
figure, the predictor audits and the panel rankings with the archived
exports. Counts, labels and row order must match exactly. Numeric
cutoffs, fractions and means use an absolute tolerance of 1e-12.
