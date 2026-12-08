# GFP_optimized GAM score guides

The same script produces the example guides shown in Supplementary Figures 8–9
and the full set of guides in Additional File 1.

| Manuscript output | Generated PDF |
| --- | --- |
| Supplementary Figure 8, SpliceTransformer | `Figure4_GAM_score_map_Splicetransformer.pdf` |
| Supplementary Figure 9, AlphaGenome (Raw) | `Figure4_GAM_score_map_Alphagenome_RAW.pdf` |
| Additional File 1, all 13 predictor outputs | `Figure4_GAM_score_maps_A4_all.pdf` |

Each page contains donor and acceptor panels and tables of category
probabilities at reference scores. The OpenSpliceAI page uses the final
upper display limit of 0.005 for both site types. The predicted
probabilities and annotated and tabulated reference scores are computed
directly from the saved GAMs.

## Reproduce from the reviewed run

Use the reviewed GFP3125 GAM directory. It contains the two harmonised
`BESTBC_ONLY` site tables, `full_GFP3125_Donor/`,
`full_GFP3125_Acceptor/` and the selected AlphaGenome (Usage) acceptor
rescue in `rescue_GFP3125_Acceptor_AGU/newton_from_bfgs/`. Keep the
run metadata, audits, rescue decision and original directory names.
The [Figure 4 input archive](../figure4/README.md) contains the probability
grids and associated audits. This workflow also requires the saved model
bundles (`*_model.rds`), the run metadata used to verify the source tables,
and the two original site tables.

Run with R and mgcv installed, from the repository root:

```bash
run_dir=$(mktemp -d)
Rscript --vanilla \
  analyses/gam_calibration/score_guides/Figure4_GFP3125_score_maps_A4_OpenSpliceAI_zoom.R \
  /path/to/reviewed/GAM "$run_dir/score_guides"
```

Before plotting, the script checks the input-table MD5s against the metadata
from fit time and requires each model to reproduce its archived probability
grid within 1e-7. The run also exports individual PNGs, 26 zoom grids of
2,001 points, reference-score probabilities, range and model audits,
fitted-source checksums and R session information.
