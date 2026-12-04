#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
    printf 'Usage: %s NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

analysis="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
data="$(cd "$analysis/../../data/GFP_DOE" && pwd)"
donor="gam_inputs/Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.no_GFP02.47.tsv.gz"
acceptor="gam_inputs/Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.no_GFP02.47.tsv.gz"

(
    cd "$data"
    awk -v donor="$donor" -v acceptor="$acceptor" '
        $2 == donor || $2 == acceptor { print; count++ }
        END { if (count != 2) exit 1 }
    ' SHA256SUMS.txt | sha256sum -c -
)

mkdir -- "$1"
(
    cd "$1"
    Rscript --vanilla "$analysis/Plot_MOH194_Donor_4_usage_bins.R" "$data/$donor"
    Rscript --vanilla "$analysis/Plot_MOH194_Acceptor_4_usage_bins.R" "$data/$acceptor"
    python3 "$analysis/verify_suppl_figure3c.py" .
)
printf 'Supplementary Figure 3C components written to %s\n' "$1"
