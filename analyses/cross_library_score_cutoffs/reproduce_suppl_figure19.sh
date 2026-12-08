#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]] || [[ -e "$1" || -L "$1" ]]; then
    printf 'Usage: %s NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

scripts="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scripts/../.." && pwd)"
manifest="$scripts/../cross_library_mean_usage/reference/inputs.tsv"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
mkdir -p -- "$1"

{
    read -r header
    while IFS=$'\t' read -r library site archive member raw_md5 curve_md5 rows constructs; do
        folder="$work/$library"
        mkdir -p "$folder"
        input="$folder/${site}_positions.tsv"
        if [[ "$member" == "-" ]]; then
            gzip -dc -- "$repo/$archive" > "$input"
        else
            tar -xOzf "$repo/$archive" -- "$member" > "$input"
        fi
        if [[ ! -e "$folder/input_manifest.tsv" ]]; then
            printf 'Library\tSite\tInput\tMD5\tRows_used\tConstructs_used\n' > "$folder/input_manifest.tsv"
        fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$library" "$site" "$input" "$raw_md5" "$rows" "$constructs" \
            >> "$folder/input_manifest.tsv"
    done
} < "$manifest"

for site in Donor Acceptor; do
    python3 "$scripts/compute_cutoffs.py" "$work" "$site" "$1/${site,,}_usage_gt02_library_cutoffs.tsv"
    Rscript --vanilla "$scripts/plot_ranked_cutoffs.R" "$1" "$site" 2
    table="${site,,}_usage_gt02_ranked_cutoffs.tsv"
    python3 "$scripts/verify_ranked_cutoffs.py" "$scripts/reference/$table" "$1/$table"
done
