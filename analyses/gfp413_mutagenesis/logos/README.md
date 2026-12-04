# GFP413 functional logos — Figure 6A and Supplementary Figure 26A

The same script reads the saved score matrices for one predictor at a time,
either SpliceTransformer or AlphaGenome (Raw). The input directory contains
`summed_up_Donor_236_scores.tsv` and `summed_up_Acceptor_455.tsv`.

The original functional-logo script normalizes the four scores at each
position to sum to one when their sum is positive. It exports four logos
in PNG and PDF, using both original position windows for each score table.

| Score table | Donor-region output | Acceptor-region output |
| --- | --- | --- |
| Donor 236 | `Donor236_logo_226_246` | `Donor236_logo_425_465` |
| Acceptor 455 | `Acceptor455_logo_226_246` | `Acceptor455_logo_425_465` |

Use R with tidyverse and ggseqlogo. From the repository root, run:

```bash
run_dir=$(mktemp -d)
Rscript --vanilla analyses/gfp413_mutagenesis/logos/plot_gfp413_final_logos.R \
  /path/to/one_predictor_score_tables "$run_dir/logos"
```

In R-GUI, open the project with the two score tables and source the script.
It writes to a new `GFP413_logos_*` subdirectory.
