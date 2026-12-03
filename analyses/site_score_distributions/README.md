# Predictor scores by measured splice-site usage (Figure 2A)

These scripts plot the distributions of splice-site scores for donor and
acceptor positions in the 3,125-construct GFP_optimized benchmark.
They use the archived GT-compatible and AG-compatible position tables
under [data/GFP_optimized/construct_aggregation](../../data/GFP_optimized/construct_aggregation/).

Measured usage is grouped into a separate zero-usage category and ten
disjoint positive bins, each right-closed with width 0.1. Donor panels
are ordered by signed Pearson correlation between score and usage.
The acceptor script uses the recorded donor ordering for both plots
to be read in the same order. It also reports acceptor correlations.

Use Bash, gzip and R with tidyverse and readr. From the repository root:

```bash
run_dir=$(mktemp -d)
bash analyses/site_score_distributions/reproduce_figure_2a.sh "$run_dir/figure"
```

The script checks the input checksums and writes separate donor and
acceptor figures and TSVs with bin summaries, correlations and audits
in the output directory.
