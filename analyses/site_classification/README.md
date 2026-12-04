# Splice-site classification in GFP_optimized and GFP DoE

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

## Figure 3A and Supplementary Figure 4B — precision–recall curves

The donor and acceptor precision–recall curves use the same input tables and
four thresholds. PR-AUC is the integral (`auc.integral`) returned by
`PRROC::pr.curve`. Each predictor uses positions with finite scores and
measured usage. Higher scores indicate stronger evidence, and Pangolin zeros
are retained. The four-threshold panels correspond to Supplementary Figure 4B.
Figure 3A uses the curves at 0.05 and 0.50 from the same analysis.
The launcher exports the four-threshold layout.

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

## Figure 3B — PR-AUC across splice-site usage thresholds

The original script calculates donor and acceptor PR-AUC on the same
position tables from 0.00 to 0.99 in increments of 0.01. It uses observed
usage strictly above the threshold to define positives and computes
each predictor's mean over its valid thresholds. It writes the separate
donor and acceptor plot components used in Figure 3B, together with the
full threshold audits, predictor summaries and input audits.

Run from the repository root with Bash, gzip, Python 3.9 or later, and R
with PRROC, tidyverse and readr installed.

```bash
run_dir=$(mktemp -d)
bash analyses/site_classification/reproduce_figure_3b.sh "$run_dir/figure"
python3 analyses/site_classification/verify_figure_3b.py "$run_dir/figure"
```

The original Figure 3B threshold audits match the archived 50-read subset
of [the read-depth analysis](../read_depth_sensitivity/PR_AUC_all_thresholds.tsv).
The verifier uses that table for the full grid and the included originals
for the predictor summaries and input audits. Input audit fields are
compared exactly after reducing the source path to its basename. Numeric
results are compared with absolute or relative tolerance of `1e-12`.
The absolute PR-AUC tolerance is divided by prevalence for the
PR-AUC-to-prevalence ratio and averaged across valid thresholds for the
mean ratio. This accounts for the amplification of small PR-AUC differences
when prevalence is low.

## Supplementary Figure 7A — ROC curves in GFP DoE

Both libraries use the same ROC scripts, predictor colours and four thresholds.
The DoE launcher adds site-motif and coordinate checks and uses the archived
[GFP DoE tables](../../data/GFP_DOE/gam_inputs/) with the 50-read cutoff and
GFP02.47 excluded. The input has 189 constructs, with 8,413 donor positions
and 12,671 acceptor positions.

Use the same R packages as for Supplementary Figure 4A, plus Python 3:

```bash
run_dir=$(mktemp -d)
bash analyses/site_classification/reproduce_suppl_figure7a.sh "$run_dir/doe"
```

The launcher compares 52 predictor–threshold combinations per site against
the original DoE audits. Counts, predictor names, direction and status must
match exactly. ROC-AUC values use an absolute tolerance of 1e-12. You can
verify a GFP_optimized run generated with `reproduce_site_roc.sh` using
`python3 analyses/site_classification/verify_site_roc_auc.py optimized /path/to/results`.

## Supplementary Figure 7B — precision–recall curves in GFP DoE

The donor and acceptor scripts used for Figure 3A and Supplementary
Figure 4B also generate the DoE panels. The DoE launcher selects the same
189-construct input tables as Supplementary Figure 7A and validates their
motif and coordinate fields. The four thresholds, fixed score directions,
pairwise handling of missing values, PRROC integral and figure layout are
shared across libraries.

Use the same R packages as for Supplementary Figure 4B:

```bash
run_dir=$(mktemp -d)
bash analyses/site_classification/reproduce_suppl_figure7b.sh "$run_dir/doe"
```

The launcher verifies the archived input audits and the 52 predictor–threshold
combinations per site. Counts, predictor names, status and score direction
must match exactly. PR-AUC and prevalence use absolute tolerance of 1e-12.
For the PR-AUC-to-prevalence ratio the tolerance is scaled by prevalence.

## Supplementary Figure 7C — PR-AUC across usage thresholds in GFP DoE

The shared Figure 3B sweep also generates the GFP DoE panels. The DoE launcher
uses the same 189-construct input tables as Supplementary Figures 7A and 7B.
It adds motif and coordinate validation while retaining the same positive
class definition, validity rules, PRROC integral and figure layout.
Each predictor's mean PR-AUC is computed over its own valid thresholds.

From the repository root, using the same dependencies as Figure 3B:

```bash
run_dir=$(mktemp -d)
bash analyses/site_classification/reproduce_suppl_figure7c.sh "$run_dir/doe"
```

The launcher checks the input hashes and generates one PNG, PDF and TIFF per
site. The verifier checks 1,300 predictor–threshold rows per site, both input
audits, the 13-row predictor summaries and the combined 26-row summary against
the archived DoE outputs. Numeric checks use the same tolerance rules as Figure
3B.
