# GAM calibration figures

This script reproduces Supplementary Figures 10 and 11 from the reviewed
multinomial GAM predictions for GFP_optimized (3,125 constructs) and GFP_DOE
(189 constructs). It uses saved probability grids and does not refit the GAMs.

For a new GFP_DOE fit, see the [DoE model refit workflow](doe_refit/README.md).

## Inputs

- **GFP_optimized GAM directory.** Include `full_GFP3125_Donor/`,
  `full_GFP3125_Acceptor/` and `rescue_GFP3125_Acceptor_AGU/`.
- **GFP_DOE run directory.** Include `full_DoE_Donor/`, `full_DoE_Acceptor/`,
  `rescue_DoE_Acceptor_AGU/` and `DoE189_input_manifest.tsv`.
- **Corrected GFP_DOE input tables.** The exact files used by the
  189-construct run are archived in
  [`data/GFP_DOE/gam_inputs/`](../../data/GFP_DOE/gam_inputs/).
  The [GFP_DOE data README](../../data/GFP_DOE/README.md) documents the
  read-count filter and the exclusion of `GFP02.47`.

Keep the probability grids, fit metadata and audit files in the corresponding
run directories. The rescue directories also need their selection records,
selected variant subdirectories and the GFP_DOE pairwise comparison table.
The saved run directories, including `DoE189_input_manifest.tsv`, are
required separately.

## Run

Use R with `ggplot2`, `patchwork`, `readr` and `scales` installed.
Run from the repository root. Replace the three example paths with the saved
run directories and a new output path.

```bash
(
  set -euo pipefail
  repo_dir="$PWD"
  data_dir="$repo_dir/data/GFP_DOE"
  doe_inputs=$(mktemp -d)

  (cd "$data_dir" && sha256sum -c SHA256SUMS.txt)
  for site in Donor Acceptor; do
    mkdir -p "$doe_inputs/${site^^}"
    for file in "$data_dir/gam_inputs"/"${site}"_*.tsv.gz; do
      name=${file##*/}
      gzip -dc -- "$file" > "$doe_inputs/${site^^}/${name%.gz}"
    done
  done

  Rscript --vanilla \
    "$repo_dir/analyses/gam_calibration/assemble_multinomial_GFP3125_vs_DoE189_readableAxes.R" \
    /path/to/doe189_run \
    /path/to/gfp3125_gam_directory \
    /path/to/new_figure_directory \
    "$doe_inputs"
)
```

The fourth argument is optional when the input paths in the run manifest are
accessible. The output contains separate donor and acceptor figures in PDF,
PNG and TIFF formats and a TSV manifest listing the 52 probability sources.

## Verification

The donor and acceptor PNGs reproduced in R 4.6 matched the final manuscript
exports byte for byte. The source manifest also matched for that run. When
running from another location, the manifest records the resolved local source
paths. Compare its MD5 column to verify the probability grids across locations.

## Supplementary Figures 8–9 and Additional File 1

The [GFP_optimized GAM score guides](score_guides/README.md) generate the
SpliceTransformer and AlphaGenome (Raw) example guides and the full 13-page
collection, including the final OpenSpliceAI zoom.
