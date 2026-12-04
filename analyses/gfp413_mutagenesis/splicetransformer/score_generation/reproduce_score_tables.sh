#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    printf 'Usage: %s WT_NPZ_DIR MUTANT_NPZ_DIR NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

scripts_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
wt_dir="$(cd "$1" && pwd)"
mutant_dir="$(cd "$2" && pwd)"
python3 -c 'import numpy, pandas'

mkdir -- "$3"
output_dir="$(cd "$3" && pwd)"

extract_scores() {
    local sample_dir="$1"
    local stage_dir="$2"
    local homogenizer="$3"
    local score_file="$4"
    local npz target

    mkdir -- "$stage_dir"
    find "$sample_dir" -type f -name '*.tissue.npz' -print0 > "$stage_dir/files"
    if [[ ! -s "$stage_dir/files" ]]; then
        printf 'No tissue scores under %s\n' "$sample_dir" >&2
        return 1
    fi
    while IFS= read -r -d '' npz; do
        target="$stage_dir/${npz#"$sample_dir/"}"
        mkdir -p -- "$(dirname "$target")"
        ln -s -- "$npz" "$target"
    done < "$stage_dir/files"
    (
        cd "$stage_dir"
        python3 "$scripts_dir/extract_donor_acceptor.py"
        bash "$scripts_dir/$homogenizer"
        mv -- "$score_file" "$output_dir/"
    )
}

extract_scores "$wt_dir" "$output_dir/wt" homogenize_wt.sh wtGFP413_scores.tsv
extract_scores "$mutant_dir" "$output_dir/mutants" homogenize_mutants.sh mutGFP413_scores.tsv
(
    cd "$output_dir"
    python3 "$scripts_dir/SaturationMutagenesis_SpliceTransformer_GFPs.py" \
        wtGFP413_scores.tsv mutGFP413_scores.tsv
    python3 "$scripts_dir/calculate_Don236_Acc455_forWT_3mut.py"
)
