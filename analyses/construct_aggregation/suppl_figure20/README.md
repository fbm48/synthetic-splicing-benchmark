# Supplementary Figure 20 — Construct-level Pearson correlations across aggregation strategies

The heatmap compares each construct-level score with the experimentally
measured spliced fraction in GFP_optimized. It uses the WIDE table from the
[construct aggregation workflow](../README.md), with 13 predictor outputs and
eight aggregation strategies each. AlphaGenome and Pangolin Raw and Usage are
separate outputs. Correlations use finite score–outcome pairs and include
constructs with zero observed splicing.

The heatmap orders rows and columns by decreasing mean Pearson r. A black
outline marks the first-ranked strategy for each predictor output, including
ties. The script also exports the top-three ranking chart and ancillary
within-predictor Pearson and ROC-AUC delta plots.

Run from the repository root with Bash, Python 3 and R with tidyverse installed.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/suppl_figure20/reproduce_suppl_figure20.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

Use `Construct_Pearson_ALL_strategies_heatmap` for Supplementary Figure 20.
The plots are exported in PDF, PNG and TIFF. The launcher compares all six
archived numerical tables, including the 104 correlations and 39 top-three
selections. Counts, ranks and other non-numeric fields must match exactly.
Correlations and derived statistics use an absolute tolerance of `1e-12`.
