#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  printf 'Usage: %s <ORFeome-data-directory> <new-output-directory>\n' "$0" >&2
  exit 2
fi

scripts="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
data="$(cd -- "$1" && pwd -P)"
positions="$data/position_tables"

(cd -- "$data" && sha256sum -c SHA256SUMS.txt)
(cd -- "$positions" && sha256sum -c SHA256SUMS.txt)

mkdir -- "$2"
output="$(cd -- "$2" && pwd -P)"
filters="$output/POSITION_DON_ACC_ACTIVITY_CORR"
mkdir -p -- "$output/MERGED_PREDICTORS" "$filters/GENERATE_GT_AG"
ln -s -- "$data/ORFeome.fasta" "$filters/GENERATE_GT_AG/689ORF_CONTEXT_5ORF3bfbc.fasta"
gzip -dc -- "$positions/689ORF_GT_AG_table.tsv.gz" > "$filters/689ORF_GT_AG_table.tsv"

for site in Donor Acceptor; do
  gzip -dc -- "$positions/${site}_merged_splicing.tsv.gz" \
    > "$output/MERGED_PREDICTORS/${site}_merged_splicing.tsv"
  case "$site" in
    Donor)
      generator=Generate_ORFeome_DONOR_scores_GT_21_Lminus70_50reads.py
      table=Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-Lminus70_reads50.tsv
      ;;
    Acceptor)
      generator=Generate_ORFeome_ACCEPTOR_scores_AG_71_Lminus20_50reads.py
      table=Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-Lminus20_reads50.tsv
      ;;
  esac

  site_dir="$filters/${site^^}"
  mkdir -- "$site_dir"
  (
    cd -- "$site_dir"
    ln -s -- "$data/Reads_per_ORF_after_merging_more_20reads.txt" "$filters/689ORF_GT_AG_table.tsv" .
    python3 "$scripts/$generator"
    gzip -dc -- "$positions/evaluation/$table.gz" | cmp -- - "$table"
    printf 'PASS: %s matches the archived evaluation table byte for byte.\n' "$site"
  )
done

printf 'Reproduced tables: %s\n' "$filters"
