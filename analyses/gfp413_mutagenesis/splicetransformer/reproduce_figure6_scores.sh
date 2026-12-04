#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 2 ]]; then
  printf 'Usage: %s <saved-GFP413-score-directory> <new-output-directory>\n' "$0" >&2
  exit 2
fi
scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
inputs="$(cd -- "$1" && pwd -P)"
(cd -- "$inputs" && sha256sum -c "$scripts/figure6_inputs.sha256")
Rscript --vanilla -e '
  packages <- c("tidyverse", "ggrepel")
  installed <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (any(!installed)) stop("Missing R packages: ", paste(packages[!installed], collapse = ", "))
'
mkdir -- "$2"
cd -- "$2"
for name in GFP413_splicingScores_change.txt wtGFP413_scores.tsv mutGFP413_scores.tsv; do
  ln -s -- "$inputs/$name" "$name"
done
Rscript --vanilla "$scripts/plot_figure6_scores.R"
for plot in Donor236_absolute_scores Acceptor455_absolute_scores \
            MaxDonor_absolute_scores MaxAcceptor_absolute_scores \
            DonorAbsolute_plot_noleg AcceptorAbsolute_plot_nolegend; do
  test -s "GFP413_$plot.png"
done
printf 'Six Figure 6 score components written to %s\n' "$PWD"
