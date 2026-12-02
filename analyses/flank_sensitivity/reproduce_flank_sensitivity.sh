#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  printf 'Usage: %s <data-directory> <output-directory>\n' "$0" >&2
  exit 2
fi

scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
data="$(cd -- "$1" && pwd -P)"
output="$2"

(cd -- "$data" && sha256sum -c SHA256SUMS.txt)
Rscript --vanilla "$scripts/plot_pearson_heatmap.R" "$data" "$output"
Rscript --vanilla "$scripts/plot_pearson_delta.R" "$output"
for predictor in alphagenome splicetransformer; do
  Rscript --vanilla "$scripts/plot_${predictor}_flanks_AC.R" \
    "$data/$predictor" "$output"
done
printf 'Figure components written to %s\n' "$output"
