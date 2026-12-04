# Figure 5E and Supplementary Figure 24 — Cumulative construct prioritisation

The three manuscript panels read the WIDE score table from the
[construct aggregation workflow](../README.md).

| Manuscript panel | Score column | Output stem after `density_full_tile_` |
| --- | --- | --- |
| Figure 5E | AlphaGenome (Raw) · GeomPaired | `AlphaGenome_RAW_GeomPaired` |
| Supplementary Figure 24A | Pangolin (Raw) · GeomPaired | `Pangolin_RAW_GeomPaired` |
| Supplementary Figure 24B | SpliceTransformer · ArithmPaired | `SpliceTransformer_ArithmPaired` |

For each distinct score, the cumulative subset contains every construct
at or below that score. Ties are included together. The coloured area shows
the observed spliced-fraction distribution in the cumulative subset and the
blue line shows its mean. The triangle marks the lowest mean among subsets of
at least ten constructs, choosing the lower score cutoff in an exact tie.

Use Bash, Python 3 and R with dplyr, readr, ggplot2 and scales.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/cumulative_prioritisation/reproduce_cumulative_prioritisation.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

The launcher writes separate PNG and TIFF panels and TSVs with the cumulative
thresholds and minima. It verifies the cumulative counts and means from the
WIDE input and checks that the minimum for Figure 5E rounds to the 0.48%
reported in the manuscript.
