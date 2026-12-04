# Figure 5C and Supplementary Figure 22 — Construct-level ROC-AUC in GFP_optimized

Figure 5C compares the three highest-ranked aggregation strategies for each
of the 13 predictor outputs. The left panel uses mean ROC-AUC over the valid
thresholds in the 0.00–0.99 grid (step 0.01). The right panel uses ROC-AUC for
measured construct-level splicing >0.30. The three strategies are selected
independently for each output and panel using full-precision AUCs. Exact ties
retain the existing strategy order. Both Raw and Usage outputs for AlphaGenome
and Pangolin are evaluated separately.

The analysis uses one WIDE construct-score table for all predictors, with
3,125 constructs and eight aggregation strategies per output (104 score
columns). Produce that table using the
[construct aggregation workflow](../README.md). The ROC direction is fixed so
higher scores predict greater splicing. Non-finite scores are removed per
predictor and strategy, and at least 11 finite scores are required. Only valid
AUCs enter each combination's mean. These are evaluations on the benchmark
constructs.

Run from the repository root with Bash, Python 3 and R with dplyr, readr, pROC,
ggplot2, tidyr and stringr installed.

```bash
run_dir=$(mktemp -d)
bash analyses/construct_aggregation/figure5c/reproduce_figure5c.sh \
  /path/to/Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv \
  "$run_dir/run"
```

The same run generates both figures in PDF, PNG and TIFF.

| Manuscript figure | Output filename stem | Panels |
| --- | --- | --- |
| Figure 5C | `Figure5C_construct_ROC_AUC` | Mean ROC-AUC and splicing >0.30 |
| Supplementary Figure 22 | `Splicing_predictor_TOP3_scoretypes_Pangolin_same_as_rest` | Mean ROC-AUC and splicing >0.30, >0.10 and >0 |

The launcher checks the four archived numerical TSVs. Selection ranks and
counts must agree exactly, and AUCs must match within an absolute tolerance of
`1e-12`.
