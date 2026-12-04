#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  printf 'Usage: %s <saved-GAM-directory> <new-run-directory>\n' "$0" >&2
  exit 2
fi

scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
source_dir="$(cd -- "$1" && pwd -P)"
manifest="$scripts/probability_grids.md5"

Rscript --vanilla -e '
  packages <- c("tidyverse", "patchwork", "cowplot")
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
'
(cd -- "$source_dir" && md5sum -c "$manifest")

mkdir -- "$2"
cd -- "$2"
while read -r checksum relative_path; do
  mkdir -p -- "$(dirname -- "$relative_path")"
  cp -- "$source_dir/$relative_path" "$relative_path"
done < "$manifest"

for audit in \
  full_GFP3125_Donor/Donor_fullrow_standardized_audit.tsv \
  full_GFP3125_Acceptor/Acceptor_fullrow_standardized_audit.tsv \
  rescue_GFP3125_Acceptor_AGU/DECISION.txt \
  rescue_GFP3125_Acceptor_AGU/newton_from_bfgs/audit.tsv
do
  cp -- "$source_dir/$audit" "$audit"
done

md5sum -c "$manifest" --quiet
Rscript --vanilla "$scripts/assemble_Figure4_GFP3125.R"
printf 'Figure 4 components written to %s\n' "$PWD/Figure4_GFP3125_updated"
