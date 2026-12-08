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

render() {
    local figure="$1" site="$2" name="$3" md5="$4"
    gzip -dc -- "$data/$name.gz" > "$work/$name"
    printf '%s  %s\n' "$md5" "$work/$name" | md5sum -c -
    Rscript --vanilla "$scripts/plot_${site}_cutoff_example.R" "$work/$name" "$5/$figure"
    python3 "$scripts/verify_cutoff_example.py" "$scripts/reference/$figure" "$5/$figure"
}

render figure14 donor \
    Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv \
    2b39aaaebc91f751abe23e0701d9ba98 "$1"
render figure15 acceptor \
    Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv \
    eccf4bc44a785a808bee7880673d9210 "$1"
