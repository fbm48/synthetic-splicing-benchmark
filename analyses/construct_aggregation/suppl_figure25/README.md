# Supplementary Figure 25 — Splicing among the 25 lowest-scoring GFP constructs

This analysis starts from the WIDE table produced by the
[construct aggregation workflow](../README.md). For each predictor output
and aggregation strategy, it ranks constructs by ascending score and takes
the lowest 25. For the tiles, exact ties are broken with R seed 123. Dashed
outlines mark displayed constructs drawn from a tie that spans the cutoff.

The expected mean spliced fraction averages over all possible selections at
the cutoff. It is computed by adding the observed spliced fractions below
the cutoff to the mean spliced fraction among tied constructs multiplied by
the number of remaining slots, then dividing by 25. The expected mean is
independent of the random draw shown in the tiles.

The three combinations with the smallest expected means are selected per
predictor group. AlphaGenome and Pangolin each combine their eight Raw and
eight Usage candidates. The 33 selected columns are arranged globally by
increasing expected mean. This is a descriptive analysis on the same
constructs used to pick the strategies.

Use Bash, Python 3 and R with dplyr, ggplot2, stringr, purrr, scales, readr and tidyr.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/suppl_figure25/reproduce_suppl_figure25.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

The launcher writes PNG and TIFF plots and numerical tables. It checks the
104 candidate summaries, the order of all 33 selected strategies, the 825
displayed construct IDs and ranks, and the Pangolin audit. Counts and tie
flags must match exactly. Score and splicing values use an absolute tolerance
of `1e-12`. The exported plot renders its two-line labels using base R plotmath.
