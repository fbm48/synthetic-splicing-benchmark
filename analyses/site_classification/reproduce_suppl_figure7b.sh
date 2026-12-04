#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
    printf 'Usage: %s NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

scripts="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
data="$(cd "$scripts/../../data/GFP_DOE" && pwd)"
donor="Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.no_GFP02.47.tsv"
acceptor="Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.no_GFP02.47.tsv"

(
    cd "$data"
    awk -v donor="gam_inputs/$donor.gz" -v acceptor="gam_inputs/$acceptor.gz" '
        $2 == donor || $2 == acceptor { print; count++ }
        END { if (count != 2) exit 1 }
    ' SHA256SUMS.txt | sha256sum -c -
)

mkdir -- "$1"
(
    cd "$1"
    gzip -dc -- "$data/gam_inputs/$donor.gz" > "$donor"
    gzip -dc -- "$data/gam_inputs/$acceptor.gz" > "$acceptor"
    Rscript --vanilla "$scripts/plot_donor_pr_curves.R" --doe
    Rscript --vanilla "$scripts/plot_acceptor_pr_curves.R" --doe
    python3 "$scripts/verify_suppl_figure7b.py" .
)
printf 'Supplementary Figure 7B components written to %s\n' "$1"
