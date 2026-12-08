# Supplementary Figure 12 — Mean splice-site usage across libraries

The panel compares GFP_optimized (GFP3125 in the saved files), GFP DoE
and ORFeome. Donor and acceptor positions are grouped into 12 score
bins per predictor, using bin edges shared across the three libraries.
Observed means retain zero-usage positions. Points appear at the median
score in each bin. Open symbols indicate fewer than 10 positions or
fewer than five constructs. The GAM curves and pointwise 95% intervals
use the archived 1,000-replicate construct-bootstrap run.

## Reproduce the figure

Run from the repository root with GNU tar, gzip, Python 3 and R with
data.table and ggplot2. The curves archive contains
`Donor_all_curves.tsv` and `Acceptor_all_curves.tsv` in each of the
`GFP3125/`, `DoE/` and `ORFeome/` directories from the reviewed
`full_B1000_resumed` run. The six position tables already reside in
this repository. Both sets of inputs are verified against the historical
MD5s in [inputs.tsv](reference/inputs.tsv). GFP02.47 is removed from the
DoE position tables before computing the bins.

```bash
run_dir=$(mktemp -d)
bash analyses/cross_library_mean_usage/reproduce_suppl_figure12.sh \
  data/cross_library_mean_usage/suppl_figure12_bootstrap_curves.tar.gz "$run_dir/figure"
```

The launcher produces the donor, acceptor and combined plots in PDF and
PNG, the combined curves and the observed-bin table. The verifier checks
all 936 observed bins against the archived export. Counts and bin labels
must match exactly. Bin boundaries, median scores and mean usage use a
tolerance of 1e-12.

The historical fitting script, `fit_mean_usage_bootstrap.R`, is included
to document how the model curves and intervals were estimated. For the verified GFP DoE refit, use
`--library DoE --mode fit --predictors all --nboot 1000 --seed 20261030 --k 10`
with the original donor and acceptor inputs listed in the manifest and a new
output directory. Run the script with `--help` for the input and output arguments. The
figure launcher uses the saved curves and recomputes the observed bins.
