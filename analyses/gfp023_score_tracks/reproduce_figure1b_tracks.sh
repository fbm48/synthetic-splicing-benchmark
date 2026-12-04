#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    printf 'Usage: %s DONOR_TSV ACCEPTOR_TSV NEW_OUTPUT_DIR\n' "$0" >&2
    exit 2
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
donor="$(realpath -e -- "$1")"
acceptor="$(realpath -e -- "$2")"
test -s "$donor"
test -s "$acceptor"
mkdir -- "$3"

ranking="GFP023_Donor_Acceptor_mean_Pearson_ranking_with_Pangolin.tsv"
(
    cd "$3"
    ln -s -- "$donor" Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.tsv
    Rscript --vanilla "$script_dir/GFP023_Pearson_WideRange_Pangolin.R" "$acceptor"

    Rscript --vanilla - "$script_dir/$ranking" "$ranking" <<'RS'
paths <- commandArgs(trailingOnly = TRUE)
expected <- read.delim(paths[1])
actual <- read.delim(paths[2])
keys <- c("RankNumber", "Method", "CorrelationsAvailable")
scores <- c("DonorPearson", "AcceptorPearson", "MeanPearson")

stopifnot(identical(names(actual), names(expected)),
          nrow(expected) == 13L,
          identical(actual[keys], expected[keys]))
difference <- max(abs(as.matrix(actual[scores]) - as.matrix(expected[scores])))
stopifnot(is.finite(difference), difference <= 1e-12)
cat(sprintf("PASS: 13 predictors in the same order; maximum Pearson difference %.3g\n",
            difference))
RS

    for site in donor acceptor; do
        prefix="GFP023_${site}_tracks_sorted_by_mean_DA_Pearson_with_Pangolin"
        test -s "$prefix.png"
        test -s "$prefix.tiff"
    done
)
printf 'Figure 1B tracks written to %s\n' "$3"
