#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]] || [[ -e "$1" || -L "$1" ]]; then
    printf 'Usage: %s NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

scripts="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scripts/../.." && pwd)"
data="$repo/data/GFP_optimized/construct_aggregation"
work="$(mktemp -d)"
trap 'rm -rf -- "$work"' EXIT
mkdir -p -- "$1"
out="$(cd "$1" && pwd)"

Rscript --vanilla -e '
packages <- c("tidyverse", "readr", "patchwork", "cowplot")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
'

render() {
    local figure="$1" site="$2" name="$3" md5="$4"
    gzip -dc -- "$data/$name.gz" > "$work/$name"
    printf '%s  %s\n' "$md5" "$work/$name" | md5sum -c -
    mkdir -- "$out/$figure"
    (
        cd "$out/$figure"
        Rscript --vanilla "$scripts/plot_capture_matrices.R" "$site" "$work/$name"
        python3 "$scripts/verify_capture_matrices.py" "$scripts/reference/$figure" "$PWD"
    )
}

render figure16 Donor \
    Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv \
    2b39aaaebc91f751abe23e0701d9ba98
render figure17 Acceptor \
    Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv \
    eccf4bc44a785a808bee7880673d9210
