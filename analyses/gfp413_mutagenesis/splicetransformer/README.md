# Figure 6 — SpliceTransformer score plots for GFP413

The six scatterplots use the saved SpliceTransformer output for GFP413.
They cover the fixed-position scores in Figure 6A, the maximum scores across
all scored positions in Figure 6B, and the plots with changes in the
top-scoring site in Figure 6C. Score-file positions identify the reference
donor (236) and acceptor (455). Their unmutated scores are 0.424255 and
0.243608, respectively.

| Panel | PNG filename stems |
| --- | --- |
| 6A score plots | `GFP413_Donor236_absolute_scores`, `GFP413_Acceptor455_absolute_scores` |
| 6B | `GFP413_MaxDonor_absolute_scores`, `GFP413_MaxAcceptor_absolute_scores` |
| 6C | `GFP413_DonorAbsolute_plot_noleg`, `GFP413_AcceptorAbsolute_plot_nolegend` |

## Reproduce the score plots

The [input archive](../../../data/GFP_optimized/gfp413_mutagenesis/splicetransformer_figure6_scores.tar.gz)
contains the wild-type and substitution score tables and the summary used
for plotting. Run from the repository root with Bash, tar and R with
tidyverse and ggrepel installed.

```bash
run_dir=$(mktemp -d)
mkdir "$run_dir/inputs"
tar -xzf data/GFP_optimized/gfp413_mutagenesis/splicetransformer_figure6_scores.tar.gz \
  -C "$run_dir/inputs"
bash analyses/gfp413_mutagenesis/splicetransformer/reproduce_figure6_scores.sh \
  "$run_dir/inputs" "$run_dir/plots"
```

The launcher checks all three input SHA-256 digests before plotting. The
summary has 3,141 substitutions. The plots use all scored positions for
the maximum and top-site analyses.

## Verification and scope

The three input files matched byte for byte between the local R-GUI
project and the Eddie archive. The six regenerated PNGs were compared with
the original component PNGs, and the panel mapping was checked against
the manuscript layout. The originals and regenerated images had the same
dimensions. The fraction of differing pixels ranged from 0.25% to 5.62%.
The plotting code retains the original unseeded point jitter and label
placement.

This workflow regenerates the six score plots. The sequence logos,
experimental isoform schematic and final multipanel assembly are separate.

## Score generation and Figure 6A logos

See [score generation](score_generation/README.md) for the historical
inference settings and the verified conversion from archived NPZ files
to the figure tables.

Use the [shared logo script](../logos/README.md) with the
[verified SpliceTransformer matrices](../../../data/GFP_optimized/gfp413_mutagenesis/splicetransformer_logos).
