# Supplementary Figure 3D — Splice-site score correlations in GFP DoE

Both panels use the archived [GFP DoE input tables](../../data/GFP_DOE/gam_inputs/)
at the 50-read cutoff, with GFP02.47 excluded. The 189 constructs
contribute 8,413 donor GT positions (21–977) and 12,671 acceptor AG
positions (71–1027).

For each site type the triangle displays Pearson correlations with measured
splice-site usage (red scale) and between the 13 predictor outputs (blue
scale). Correlations use pairwise complete observations. Zeros from the
upstream Pangolin role assignment are included. The colour scales show
nonpositive correlations as white and the labels retain the sign.
Each panel independently orders predictors by decreasing signed Pearson
correlation with the corresponding measured usage.

Run from the repository root with Bash, gzip, Python 3 and R with tidyverse,
readr and ggnewscale:

```bash
run_dir=$(mktemp -d)
bash analyses/doe_site_score_correlations/reproduce_suppl_figure3d.sh "$run_dir/figure"
```

The launcher verifies the two input checksums and generates PDF, PNG and
TIFF versions of each panel. For each site type, it compares the 14 × 14
correlation and pairwise count matrices and the 13-row predictor-order
table against the archived outputs. Labels, order and counts must match
exactly. Pearson coefficients use an absolute tolerance of 1e-12.

The standalone exports include colour bars. The colour bars were removed during assembly of the manuscript panel.
