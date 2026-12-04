# GFP413 AlphaGenome (Raw) saturation mutagenesis — Supplementary Figure 26

Run from the repository root with R, tidyverse, ggrepel and ggseqlogo.
The archive contains the five score tables listed in
[figure26_inputs.sha256](figure26_inputs.sha256).

    run_dir=$(mktemp -d)
    mkdir "$run_dir/inputs"
    tar -xzf data/GFP_optimized/gfp413_mutagenesis/alphagenome_suppl_figure26_scores.tar.gz -C "$run_dir/inputs"
    bash analyses/gfp413_mutagenesis/alphagenome/reproduce_supplementary_figure26.sh "$run_dir/inputs" "$run_dir/plots"
    Rscript --vanilla analyses/gfp413_mutagenesis/logos/plot_gfp413_final_logos.R "$run_dir/inputs" "$run_dir/logos"

In the Eddie reproduction, all four regenerated logo PDFs rendered
pixel for pixel identically to the originals at 300 and 600 dpi.

| Panel | Score plots |
| --- | --- |
| A | Fixed donor 236 and acceptor 455 scores |
| B | Maximum donor and acceptor scores across all 1,047 scored positions |
| C | Absolute scores of alternative dominant donor and acceptor sites |

The script recalculates the all-position maxima for the 3,141 substitutions
from the per-position table and compares them to the archived summary.
Panel C includes a substitute site when it scores strictly above the original
dominant site in that mutant. Point size indicates that score difference.
The dotted lines in A and C mark the corresponding wild-type scores, and
those in B mark the wild-type maxima. The two alternative-site TSVs report
the underlying values before jitter and label placement. Point jitter uses
a fixed seed along the mutation-position axis and keeps the score unchanged.

For the panel A logos, use the [shared GFP413 logo script](../logos/README.md)
with the same input directory. Isoform schematics and multipanel assembly
were produced manually.

See [score generation](score_generation.md) for the FASTA-to-CSV workflow and the verified conversion from the archived CSV to the five figure tables.
