# Supplementary Figure 3C — Score distributions in GFP DoE

The donor and acceptor panels use the existing
[GFP DoE input tables](../../data/GFP_DOE/gam_inputs/) at the 50-read cutoff.
Both tables contain the same 189 constructs after removing GFP02.47.
The donor panel uses GT positions 21–977 and the acceptor panel uses AG
positions 71–1027. The inputs include 8,413 donor and 12,671 acceptor
positions.

For each of the 13 predictor outputs, the scripts group finite scores
by observed splice-site usage into zero, (0, 0.10], (0.10, 0.90], and (0.90, 1].
The donor panel order is descending donor score–usage Pearson correlation.
The acceptor panel uses the same order and reports its own Pearson
correlations in the audit.

The scripts also export two-sided paired Wilcoxon tests. Each construct
contributes its median score within a category. Each nonzero category
is paired with category zero, using only constructs with a median in both
categories. The archived method drops zero differences before ranking and
uses the normal approximation with tie and continuity corrections. The
scripts evaluate the small normal tail directly to retain very small
p-values across R versions. Benjamini–Hochberg correction is applied
within predictor and site type. The test results are exported as tables.

With Bash, Python 3 and R with tidyverse and readr, run from the repository root:

```bash
run_dir=$(mktemp -d)
bash analyses/doe_site_score_distributions/reproduce_suppl_figure3c.sh "$run_dir/figure"
```

The launcher verifies the two input checksums and writes two 600 dpi TIFFs.
For each site type, it compares the 52-row bin summary, 39-row Wilcoxon
table and 13-row predictor audit with the archived outputs, including
the shared panel order. Counts, categories, significance indicators and
ranks must match exactly. Numeric values use absolute or relative
tolerance of 1e-12. P-values use a relative tolerance of 1e-8 with
no absolute tolerance.
