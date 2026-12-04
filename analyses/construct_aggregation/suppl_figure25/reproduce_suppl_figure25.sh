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
  packages <- c("dplyr", "ggplot2", "stringr", "purrr", "scales", "readr", "tidyr")
  installed <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (any(!installed)) stop("Missing R packages: ", paste(packages[!installed], collapse = ", "))
'

mkdir -- "$2"
cd -- "$2"
ln -s -- "$wide" Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv
Rscript --vanilla "$scripts/plot_suppl_figure25_top25.R"
results="$PWD/TOP25_8strategies_expected"
python3 "$scripts/verify_suppl_figure25.py" "$results"
printf 'Supplementary Figure 25 written to %s\n' "$results"
