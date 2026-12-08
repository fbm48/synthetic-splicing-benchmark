# synthetic-splicing-benchmark
Comprehensive benchmarking of splice-site prediction methods and sequence determinants of cryptic splicing in synthetic coding sequences.

## Available reproduction workflows

The figure index links to the required inputs, commands and expected outputs.
Some workflows start from archived scores or fitted model outputs. The linked
scripts generate the computational panels and their source tables. The manuscript
figures also include manual schematics and assembled panels.

### Main figures

| Figure | Analysis | Reproduction instructions |
| --- | --- | --- |
| 1B | GFP023 donor and acceptor score tracks and their Pearson ranking in the GFP DoE library. Region shading was added during manual assembly. | [GFP023 score tracks](analyses/gfp023_score_tracks/README.md) |
| 2A | Distribution of predictor scores across observed splice-site usage bins | [Score distributions](analyses/site_score_distributions/README.md) |
| 2B | Pearson correlations with measured usage and between predictors | [Score correlations](analyses/site_score_correlations/README.md) |
| 3A; Supplementary 4B | Precision–recall curves at four usage cutoffs. Figure 3A uses the curves at 0.05 and 0.50 | [Precision–recall curves](analyses/site_classification/README.md#figure-3a-and-supplementary-figure-4b--precisionrecall-curves) |
| 3B | Splice-site PR-AUC across observed usage thresholds from 0.00 to 0.99 | [PR-AUC sweep](analyses/site_classification/README.md#figure-3b--pr-auc-across-splice-site-usage-thresholds) |
| 4 | Donor and acceptor GAM calibration panels rendered from saved probability grids | [GFP_optimized GAM calibration](analyses/gam_calibration/figure4/README.md) |
| 5B | Constructs ranked by the highest-Kendall-tau aggregation strategy per predictor | [Construct ranking](analyses/construct_aggregation/figure5b/README.md) |
| 5C; Supplementary 22 | Top-three aggregation strategies by construct-level ROC-AUC. Figure 5C shows two of the four panels | [Top-three aggregation strategies](analyses/construct_aggregation/figure5c/README.md) |
| 5D | Construct-level ROC-AUC over low splicing thresholds from 0.00 to 0.10 | [Low-splicing ROC-AUC](analyses/construct_aggregation/figure5d/README.md) |
| 5E; Supplementary 24 | Cumulative prioritisation of GFP constructs by predicted splicing | [Cumulative prioritisation](analyses/construct_aggregation/cumulative_prioritisation/README.md) |
| 6A–C | SpliceTransformer saturation mutagenesis score plots for GFP413, with sequence logos in panel A | [Figure 6 score components](analyses/gfp413_mutagenesis/splicetransformer/README.md) and [shared logos](analyses/gfp413_mutagenesis/logos/README.md) |

The [construct aggregation workflow](analyses/construct_aggregation/README.md)
describes the eight strategies illustrated in Figure 5A and supplies the
construct-level score matrix used by the ranking, classification and
prioritisation analyses.

### Other supplementary figures

| Supplementary figure | Analysis | Reproduction instructions |
| --- | --- | --- |
| 2 | Input context sensitivity for OpenSpliceAI and AlphaGenome | [Context sensitivity](analyses/context_sensitivity/README.md) |
| 3C | Donor and acceptor predictor score distributions across four observed usage categories in GFP DoE | [GFP DoE score distributions](analyses/doe_site_score_distributions/README.md) |
| 3D | Pearson correlations with measured splice-site usage and between predictors in GFP DoE | [GFP DoE score correlations](analyses/doe_site_score_correlations/README.md) |
| 4A | Splice-site ROC curves at four observed usage cutoffs | [ROC curves](analyses/site_classification/README.md#supplementary-figure-4a) |
| 5 | Sensitivity to minimum read coverage (20, 50 and 100 reads) | [Read-depth sensitivity](analyses/read_depth_sensitivity/README.md) |
| 6 | Real flanking sequence versus N padding for AlphaGenome and SpliceTransformer | [Flank sensitivity](analyses/flank_sensitivity/README.md) |
| 7A | Donor and acceptor ROC curves at four observed usage thresholds in GFP DoE | [GFP DoE ROC curves](analyses/site_classification/README.md#supplementary-figure-7a--roc-curves-in-gfp-doe) |
| 7B | Donor and acceptor precision–recall curves at four observed usage thresholds in GFP DoE | [GFP DoE precision–recall curves](analyses/site_classification/README.md#supplementary-figure-7b--precisionrecall-curves-in-gfp-doe) |
| 7C | Donor and acceptor PR-AUC across 100 observed usage thresholds in GFP DoE | [GFP DoE PR-AUC sweep](analyses/site_classification/README.md#supplementary-figure-7c--pr-auc-across-usage-thresholds-in-gfp-doe) |
| 8–9 and Additional file 1 | GFP_optimized donor and acceptor GAM score guides, including the SpliceTransformer and AlphaGenome (Raw) examples and the final OpenSpliceAI zoom | [GAM score guides](analyses/gam_calibration/score_guides/README.md) |
| 10–11 | Donor and acceptor GAM comparisons across GFP_optimized and GFP_DOE using saved run outputs | [GAM calibration comparisons](analyses/gam_calibration/README.md) |
| 12 | Mean observed splice-site usage across shared score bins and construct-bootstrap GAM curves in GFP_optimized, GFP DoE and ORFeome | [Cross-library mean usage](analyses/cross_library_mean_usage/README.md) |
| 13 | Splice-site score distributions across GFP_optimized, GFP_DOE, ORFeome and mKate | [Four-library score comparison](analyses/four_library_score_comparison/README.md) |
| 14–15 | Donor and acceptor score cutoff examples at 90% recovery of sites with usage >10% | [Score cutoff examples](analyses/score_cutoff_examples/README.md) |
| 16–17 | Empirical score cutoffs and fractions flagged across usage thresholds and recovery targets | [Score cutoff matrices](analyses/score_cutoff_matrices/README.md) |
| 18 and Additional file 2 | Construct-grouped cross-validation of reference score cutoffs and the source workbook export | [Reference score cutoffs](analyses/reference_cutoffs/README.md) |
| 19 | Library-specific score cutoffs for 90% recovery of sites with observed usage >2% | [Cross-library score cutoffs](analyses/cross_library_score_cutoffs/README.md) |
| 20 | Construct-level Pearson correlations across eight aggregation strategies | [Pearson correlation heatmap](analyses/construct_aggregation/suppl_figure20/README.md) |
| 21 | Construct rankings for the three highest-Kendall-tau combinations per predictor | [Top-three construct rankings](analyses/construct_aggregation/suppl_figure21/README.md) |
| 22 | Four construct-level ROC-AUC panels, including the two shown in Figure 5C | [ROC-AUC panels](analyses/construct_aggregation/figure5c/README.md) |
| 23 | Effect of aggregation strategy on construct-level ROC-AUC | [Aggregation strategy sensitivity](analyses/construct_aggregation/suppl_figure23/README.md) |
| 24 | Cumulative construct prioritisation, accompanying Figure 5E | [Cumulative prioritisation](analyses/construct_aggregation/cumulative_prioritisation/README.md) |
| 25 | Observed splicing among the 25 lowest-scoring GFP constructs | [Top-25 construct prioritisation](analyses/construct_aggregation/suppl_figure25/README.md) |
| 26A–C | AlphaGenome (Raw) saturation mutagenesis score plots for GFP413, with sequence logos in panel A | [Supplementary Figure 26 score components](analyses/gfp413_mutagenesis/alphagenome/README.md) and [shared logos](analyses/gfp413_mutagenesis/logos/README.md) |

### Shared analyses across GFP libraries

The [splice-site classification workflows](analyses/site_classification/README.md)
share the calculation and plotting scripts across GFP_optimized and GFP DoE.
The ROC pair is Supplementary Figures 4A and 7A. The precision–recall pair
is Figure 3A and Supplementary Figure 4B for GFP_optimized, and Supplementary
Figure 7B for GFP DoE. The PR-AUC sweep is Figure 3B and Supplementary
Figure 7C. Each library has its own launch command and archived numerical
checks. Supplementary Figures 3C–D and 7A–C use the 189-construct GFP DoE
position tables.

### Predictor scoring and library inputs

- [Predictor scoring and harmonisation resources](resources/) describe the individual tools.
- [GFP DoE position tables](analyses/doe_position_tables/README.md) and
  [ORFeome position tables](analyses/orfeome_position_tables/README.md) document the
  library-specific preparation of harmonised evaluation inputs.
- For GFP413, see the score-generation records for
  [SpliceTransformer](analyses/gfp413_mutagenesis/splicetransformer/score_generation/README.md)
  and [AlphaGenome (Raw)](analyses/gfp413_mutagenesis/alphagenome/score_generation.md).
