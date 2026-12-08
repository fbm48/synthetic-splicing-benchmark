#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    printf 'Usage: %s CURVES_ARCHIVE NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

scripts="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scripts/../.." && pwd)"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT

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

        curve="${site}_all_curves.tsv"
        tar -xOzf "$1" -- "$library/$curve" > "$folder/$curve"
        (
            cd "$folder"
            printf '%s  %s\n' "$raw_md5" "${site}_positions.tsv" "$curve_md5" "$curve" |
                md5sum -c -
        )

        if [[ ! -e "$folder/input_manifest.tsv" ]]; then
            printf 'Library\tSite\tInput\tMD5\tRows_used\tConstructs_used\n' > "$folder/input_manifest.tsv"
        fi
        printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$library" "$site" "$input" "$raw_md5" "$rows" "$constructs" \
            >> "$folder/input_manifest.tsv"
    done
} < "$scripts/reference/inputs.tsv"

Rscript --vanilla "$scripts/plot_mean_usage_binned.R" \
    --gfp-dir "$work/GFP3125" --doe-dir "$work/DoE" --orf-dir "$work/ORFeome" \
    --out "$2" --predictors all --bins 12
python3 "$scripts/verify_observed_score_bins.py" "$2"
