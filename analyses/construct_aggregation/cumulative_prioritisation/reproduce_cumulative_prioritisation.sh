#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  printf 'Usage: %s <construct-score-WIDE.tsv> <new-run-directory>\n' "$0" >&2
  exit 2
fi

scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
wide="$(realpath -e -- "$1")"
test -f "$wide"
Rscript --vanilla -e '
  packages <- c("dplyr", "readr", "ggplot2", "scales")
  installed <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (any(!installed)) stop("Missing R packages: ", paste(packages[!installed], collapse = ", "))
'

mkdir -- "$2"
cd -- "$2"
ln -s -- "$wide" Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv
for panel in 5E S24A S24B; do
  Rscript --vanilla "$scripts/plot_cumulative_prioritisation.R" "$panel"
done
python3 "$scripts/verify_cumulative_prioritisation.py" "$wide" "$PWD"
printf 'Figure 5E and Supplementary Figure 24 components written to %s\n' "$PWD"
