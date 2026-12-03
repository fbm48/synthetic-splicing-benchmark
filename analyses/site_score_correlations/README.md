# Splice-site score correlations (Figure 2B)

The donor and acceptor triangles use the same archived GFP_optimized
position-level tables as Figure 2A. The inputs in
[data/GFP_optimized/construct_aggregation](../../data/GFP_optimized/construct_aggregation/)
contain the representative barcodes passing the 50-read cutoff and the
canonical GT or AG positions in the respective evaluation windows.

Each matrix includes experimental splice-site usage and the 13 predictor
outputs. Pearson correlation is calculated using positions with values
available for both variables in each pair. Pangolin zeros are retained.
Each triangle orders predictors by decreasing signed Pearson correlation
with measured usage for that site type. Red cells compare predicted scores
with usage. Blue cells compare pairs of predictor outputs. The colour
scale renders nonpositive correlations white and labels keep their signs.

Run from the repository root with Bash, gzip, and R with tidyverse, readr,
and ggnewscale installed.

```bash
run_dir=$(mktemp -d)
bash analyses/site_score_correlations/reproduce_figure_2b.sh "$run_dir/figure"
```

The launcher verifies the input checksums and writes PDF, PNG and TIFF
panels. The two sets of TSV exports contain the full signed correlation
matrix, the number of positions per pair, and the order of the predictors.
