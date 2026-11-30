# GAM calibration figures

This script reproduces Supplementary Figures 10 and 11 from the reviewed
multinomial GAM predictions for GFP_optimized (3,125 constructs) and GFP_DOE
(189 constructs). It uses saved probability grids and does not refit the GAMs.

## Inputs

- **GFP_optimized GAM directory.** Include `full_GFP3125_Donor/`,
  `full_GFP3125_Acceptor/` and `rescue_GFP3125_Acceptor_AGU/`.
- **GFP_DOE run directory.** Include `full_DoE_Donor/`, `full_DoE_Acceptor/`,
  `rescue_DoE_Acceptor_AGU/` and `DoE189_input_manifest.tsv`.
- **Corrected GFP_DOE input tables.** If you have relocated the tables listed in
  the run manifest, put them under `DONOR/` and `ACCEPTOR/` within one input
  directory, keeping their original filenames. The script verifies their MD5
  checksums against the manifest.

Keep the probability grids, fit metadata and audit files in the corresponding
run directories. The rescue directories also need their selection records,
selected variant subdirectories and the GFP_DOE pairwise comparison table.
The run directories and input tables are required separately from this script.
Download links for these inputs are pending.

## Run

Use R with `ggplot2`, `patchwork`, `readr` and `scales` installed.
From this directory, run the following command with a new output path.

```bash
Rscript assemble_multinomial_GFP3125_vs_DoE189_readableAxes.R \
  /path/to/doe189_run \
  /path/to/gfp3125_gam_directory \
  /path/to/new_figure_directory \
  /path/to/doe189_input_directory
```

The fourth argument is optional when the input paths in the run manifest are
accessible. The output contains separate donor and acceptor figures in PDF,
PNG and TIFF formats and a TSV manifest listing the 52 probability sources.

## Verification

The donor and acceptor PNGs reproduced in R 4.6 matched the final manuscript
exports byte for byte. The source manifest also matched for that run. When
running from another location, the manifest records the resolved local source
paths. Compare its MD5 column to verify the probability grids across locations.
