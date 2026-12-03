# Refit the GFP_DOE multinomial GAMs

This workflow fits the multinomial GAMs for the 189-construct GFP_DOE
cohort used in Supplementary Figures 10 and 11. The input tables have
8,413 donor rows and 12,671 acceptor rows. Eligibility includes at
least 50 reads and excludes construct `GFP02.47`. Missing or nonfinite
scores are excluded separately for each predictor.

The ordinary wrapper fits 13 donor models and 12 acceptor models. The
shared engine uses `mgcv::gam` with a five-category multinomial response,
four smooths of the transformed score with basis size 10, and REML.
The usage categories are 0, (0, 0.02], (0.02, 0.10], (0.10, 0.30], and
(0.30, 1]. The engine writes fitted model objects, probability grids
and numerical audits.

The acceptor AlphaGenome Usage model is fitted separately using Newton
and BFGS with two historical GFP smoothing-parameter starts. Both
vectors are stored in `fit_AGU_crossstart.original.R`. The four fits
re-estimate smoothing parameters on GFP_DOE. The collector checks
agreement between fits, gradients and REML before selecting a
candidate. The archived run selected `bfgs_from_newton`. A new run
computes its own decision.

## Preflight and refit

Use Bash and R with mgcv, readr, dplyr, tidyr, tibble, ggplot2, patchwork
and cowplot. Run from the repository root. Use a compute allocation for
the full refit.

```bash
set -euo pipefail
scripts="$PWD/analyses/gam_calibration/doe_refit"
data="$PWD/data/GFP_DOE"
work_dir=$(mktemp -d)
run="$work_dir/doe189"
printf 'Working directory: %s\n' "$work_dir"

(cd "$data" && sha256sum -c SHA256SUMS.txt)
donor=$(find "$data/gam_inputs" -maxdepth 1 -name 'Donor_*.tsv.gz')
acceptor=$(find "$data/gam_inputs" -maxdepth 1 -name 'Acceptor_*.tsv.gz')
gzip -dc -- "$donor" > "$work_dir/$(basename "${donor%.gz}")"
gzip -dc -- "$acceptor" > "$work_dir/$(basename "${acceptor%.gz}")"
donor="$work_dir/$(basename "${donor%.gz}")"
acceptor="$work_dir/$(basename "${acceptor%.gz}")"

Rscript --vanilla "$scripts/refit_DoE189_ordinary.R" \
  "$run" "$donor" "$acceptor" --preflight
```

To fit after preflight, use the same shell session:

```bash
Rscript --vanilla "$scripts/refit_DoE189_ordinary.R" \
  "$run" "$donor" "$acceptor"
Rscript --vanilla "$scripts/run_DoE189_AGU_rescue.R" "$run"
```

Review the ordinary audits, and `DECISION.txt`, `combined_audit.tsv`
and `pairwise_comparison.tsv` in `rescue_DoE_Acceptor_AGU/`. The
[figure assembly workflow](../README.md) can use the resulting DoE run
alongside the saved GFP_optimized run. Keep the input tables at the
recorded paths while fitting and assembling figures.

## Check against the archived figures

`reference_probability_md5.txt` records the 26 DoE probability tables
used in the final figure assembly. To check exact file reproduction
with the original numerical environment, run:

```bash
(cd "$run" && md5sum -c "$scripts/reference_probability_md5.txt")
```

A different R, package or numerical-library version may change fitted
values or their serialization. Review any differences alongside the
fit audits and the selected variant.

## Verified refit on Eddie

The refit used donor and acceptor inputs with the same MD5 checksums as
the archived run and selected the same acceptor AlphaGenome Usage
variant, \`bfgs_from_newton\`. All 26 score grids and per-cell position
counts matched exactly. The maximum absolute probability difference
was 0.000312 (0.0312 percentage points), for donor SpliceTransformer.
The refitted TSVs differed at the byte level. The archived MD5
checksums identify the exact probability tables used in the manuscript.
