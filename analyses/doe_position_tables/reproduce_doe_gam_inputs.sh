#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  printf 'Usage: %s <GFP_DOE-data-directory> <new-output-directory>\n' "$0" >&2
  exit 2
fi

scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
data="$(cd -- "$1" && pwd -P)"
mkdir -- "$2"
output="$(cd -- "$2" && pwd -P)"
position_tables="$data/position_tables"

(cd -- "$data" && sha256sum -c SHA256SUMS.txt)
(cd -- "$position_tables" && sha256sum -c SHA256SUMS.txt)

mkdir -- "$output/SpliceTransformer" "$output/MERGED_PREDICTORS" \
  "$output/POSITION_DON_ACC_ACTIVITY_CORR"
ln -s -- "$data/GFP_DOE.fasta" "$output/SpliceTransformer/MOH195.fa"
gzip -dc -- "$position_tables/MOH195_GT_AG_table.tsv.gz" > "$output/MOH195_GT_AG_table.tsv"

for site in Donor Acceptor; do
  gzip -dc -- "$position_tables/${site}_merged_splicing.tsv.gz" \
    > "$output/MERGED_PREDICTORS/${site}_merged_splicing.tsv"
done

for site in DONOR ACCEPTOR; do
  case "$site" in
    DONOR)
      generator=Generate_DoE_DONOR_scores_GT_21_977_50reads.py
      table=Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.tsv
      ;;
    ACCEPTOR)
      generator=Generate_DoE_ACCEPTOR_scores_AG_71_1027_50reads.py
      table=Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.tsv
      ;;
  esac

  site_dir="$output/POSITION_DON_ACC_ACTIVITY_CORR/$site"
  mkdir -- "$site_dir"
  (
    cd -- "$site_dir"
    ln -s -- "$data/BC_reads.tsv" "$output/MOH195_GT_AG_table.tsv" .
    python3 "$scripts/$generator"

    corrected="${table%.tsv}.no_GFP02.47.tsv"
    awk -F '\t' 'NR == 1 || $1 != "GFP02.47"' "$table" > "$corrected"
    gzip -dc -- "$data/gam_inputs/$corrected.gz" | cmp -- - "$corrected"
    printf 'PASS: %s matches the archived GAM input byte for byte.\n' "$site"
  )
done
printf 'Reproduced tables: %s/POSITION_DON_ACC_ACTIVITY_CORR\n' "$output"
