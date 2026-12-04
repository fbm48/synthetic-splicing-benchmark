# Supplementary Figure 21 — GFP_optimized constructs ranked by the top three strategies

The analysis uses the WIDE table from the
[construct aggregation workflow](../README.md). It selects the three
combinations with the highest Kendall tau-b per predictor group. For
AlphaGenome and Pangolin, three combinations are selected from 16
candidates across Raw and Usage. For the other nine groups, three are
selected from eight aggregation strategies.

The Optimal panel orders the 3,125 constructs by observed splicing. The 33
selected panels follow in descending order of unrounded Kendall tau-b.
Within each selected panel, constructs are sorted by score, with a random
secondary key for exact ties (seed 123). Red and green show the observed
spliced and unspliced fractions.

Run from the repository root with Bash, Python 3 and R with tidyverse,
patchwork, scales and cowplot installed.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/suppl_figure21/reproduce_suppl_figure21.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

The launcher writes the 34-panel figure as PNG and TIFF, the numerical audit
tables and `Selected_construct_rankings.tsv`. It verifies the 104 candidate
combinations, all 33 selections and their global panel order, and the
Pangolin-specific audits. Tau values use an absolute tolerance of `1e-12`.
The archived two-line panel labels are quoted in the reference and
regenerated TSVs so each label is read as a single field.
