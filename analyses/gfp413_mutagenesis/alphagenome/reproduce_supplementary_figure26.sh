#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
    printf 'Usage: %s INPUT_DIR NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

scripts_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
input_dir="$(cd "$1" && pwd)"
output_dir="$2"

if [[ -e "$output_dir" || -L "$output_dir" ]]; then
    printf 'Output path already exists: %s\n' "$output_dir" >&2
    exit 1
fi

(cd "$input_dir" && sha256sum -c "$scripts_dir/figure26_inputs.sha256")
Rscript --vanilla "$scripts_dir/plot_supplementary_figure26.R" "$input_dir" "$output_dir"
printf 'Supplementary Figure 26 score plots written to %s\n' "$output_dir"
