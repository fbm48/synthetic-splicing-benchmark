#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  printf 'Usage: %s <new-output-directory>\n' "$0" >&2
  exit 2
fi

scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
repo="$(cd -- "$scripts/../.." && pwd -P)"
data="$repo/data/GFP_optimized/construct_aggregation"
(cd -- "$data" && sha256sum -c SHA256SUMS.txt)

mkdir -- "$1"
cd -- "$1"
donor=Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv
acceptor=Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv

gzip -dc -- "$data/$donor.gz" > "$donor"
gzip -dc -- "$data/$acceptor.gz" > "$acceptor"
Rscript --vanilla "$scripts/plot_donor_usage_bins.R"
Rscript --vanilla "$scripts/plot_acceptor_usage_bins.R"
printf 'Figure 2A components written to %s\n' "$PWD"
