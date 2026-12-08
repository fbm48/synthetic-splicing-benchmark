# Supplementary Figure 19 — Cross-library score cutoffs

The donor and acceptor panels compare GFP_optimized (GFP3125 in the data
files), GFP DoE and ORFeome. For each library and predictor, the cutoff
is the highest score at which at least 90% of positions with observed
splice-site usage strictly above 2% are flagged. Scores equal to the
cutoff are included. Positives with a missing score count in the
recovery denominator. The fraction flagged is computed over positions
with finite scores.

The figure shows ten predictor outputs on their shared 0–1 score scale,
linear from zero to 10⁻⁶ and log base 10 from 10⁻⁶ to 1. Each panel orders
predictors by the mean flagged percentage, with equal weight for each
library.

## Reproduce the panels

Run from the repository root with Python 3, base R, Bash, GNU tar and gzip.

```bash
run_dir=$(mktemp -d)
bash analyses/cross_library_score_cutoffs/reproduce_suppl_figure19.sh "$run_dir/figures"
```

The launcher uses the six harmonized position tables and their historical
checksums from the Supplementary Figure 12 input manifest. It validates
the position and construct counts after filtering out GFP02.47 from the
DoE inputs. The panels are written as PDFs and, when Cairo or pdftoppm is
available, PNGs. The ranked TSVs contain the plot values and panel order.
The library cutoff TSVs also include predictor outputs outside 0–1.

The verifier compares both ranked TSVs against the archived panel data.
Ranks, positive-site counts, library and predictor labels, and row order
must match exactly. Cutoffs and mean flagged percentages use an absolute
tolerance of 1e-12.
