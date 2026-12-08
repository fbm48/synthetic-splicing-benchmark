# Supplementary Figures 14 and 15 — Score cutoff examples

These examples use compatible GT donor and AG acceptor positions from
GFP_optimized. Figure 14 shows AlphaGenome (Raw), SpliceTransformer and
PSSM. Figure 15 shows Pangolin (Raw), AlphaGenome (Raw) and PSSM.

The 90% target refers to positions with observed usage strictly greater
than 10%. Each predictor uses the highest empirical score cutoff that
reaches the target. All positions scoring at or above that cutoff are
flagged, including ties. The flagged fraction uses all compatible
positions with finite score and usage for that predictor as its
denominator.

Panel A shows score densities and cumulative percentages and counts.
Panel B shows the composition of the cumulative selection. Panel C shows
the fraction flagged and the cutoff across recovery targets from 75%
to 100%. Densities are normalized within each usage group. A broken
density axis omits intermediate density values.

## Reproduce the plots

Run from the repository root with base R and a PNG-capable graphics
device, Python 3, gzip and md5sum.

```bash
run_dir=$(mktemp -d)
bash analyses/score_cutoff_examples/reproduce_suppl_figures_14_15.sh "$run_dir/figures"
```

The launcher checks the decompressed input tables against the MD5s used
for GFP_optimized. It writes a PDF, PNG and numerical tables for each
figure. It compares the cutoff metrics, row-availability audits and all
three recovery-target curves per site type with the archived figure
exports. The empirical cutoff curves are also regenerated.
