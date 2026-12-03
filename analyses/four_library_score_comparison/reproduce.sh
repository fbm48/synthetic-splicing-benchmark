#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  printf 'Usage: %s <new-output-directory>\n' "$0" >&2
  exit 2
fi
scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
repo="$(cd -- "$scripts/../.." && pwd -P)"
output="$1"
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
manifest="$work/input_manifest.tsv"

sed -n '1p' "$scripts/input_manifest.tsv" > "$manifest"
while IFS=$'\t' read -r site library role path expected; do
  file="${path##*/}"
  unpacked="$work/${file%.gz}"
  gzip -dc -- "$repo/$path" > "$unpacked"
  printf '%s  %s\n' "$expected" "$unpacked" | md5sum -c
  printf '%s\t%s\t%s\t%s\t%s\n' "$site" "$library" "$role" "$unpacked" "$expected" >> "$manifest"
done < <(tail -n +2 "$scripts/input_manifest.tsv")

Rscript --vanilla "$scripts/plot_four_libraries.R" "$manifest" "$output"
Rscript --vanilla - "$scripts/reference_score_distribution.tsv" "$output/score_distribution_summary.tsv" <<'RS'
paths <- commandArgs(trailingOnly = TRUE)
reference <- read.delim(paths[1], stringsAsFactors = FALSE)
reproduced <- read.delim(paths[2], stringsAsFactors = FALSE)
check <- all.equal(reference, reproduced, tolerance = 1e-12)
if (!isTRUE(check)) stop(paste(check, collapse = "\n"))
cat("PASS: score distribution summary matches the archived reference.\n")
RS
