# Splice-site PSSM scoring

- `5primeSS.GT.PSSM` contains nucleotide counts for the 9-position donor window.
- `3primeSS.AG.PSSM` contains nucleotide counts for the 15-position acceptor window.

Rows follow the order of positions in each window. Columns are A, C, G and T.
`scan_motif_PSSM.awk` (Kudla Lab) sums the counts for the bases in each
window and normalises the score using the minimum and maximum possible sums.

Run this example from this directory with GNU awk. The input table contains
the sequence identifier in column 1 and the nucleotide sequence in column 2.

```bash
gawk -f scan_motif_PSSM.awk POS=1 CUTOFF=0 'FILTER=.........' \
  5primeSS.GT.PSSM input_sequences.tsv
```

`POS` is the 1-based start of the scoring window. The output columns are
sequence identifier, window start, motif sequence and normalised score.
Canonical GT/AG site eligibility is applied downstream in the benchmark.
The scanner's original loop omits the last possible window in each sequence.

## Reproduce the GFP_optimized benchmark scores

Use GNU awk and Python 3. Create a working directory containing
`BC_GFP.fasta` (6,138 constructs) and the experimental grids
`Don.combined_output.tsv` and `Acc.combined_output.tsv`. Each grid has three
headerless columns for sequence identifier, position and observed splice-site
usage. The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

The reference FASTA SHA-256 is
`a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.

Run the commands below from the working directory. Set `resources` to the
repository's `resources/pssm` directory. The scanner copy includes the final
complete window of each construct, as required to reproduce the benchmark.
All complete windows are scored before canonical-site eligibility is applied.

```bash
(
  set -euo pipefail
  export LC_ALL=C
  resources="/path/to/synthetic-splicing-benchmark/resources/pssm"
  test ! -e Donor_RAW_scores_pos_long.tsv
  test ! -e Acceptor_RAW_scores_pos_long.tsv
  test ! -e PSSM_GFP_harmonized
  work_dir=$(mktemp -d)

  sed 's/i<=len-PSSM_len;/i<=len-PSSM_len+1;/' \
    "$resources/scan_motif_PSSM.awk" > "$work_dir/scan_complete_windows.awk"

  awk 'BEGIN {OFS="\t"}
       /^>/ {if (id != "") print id, seq; id=substr($1,2); seq=""; next}
       {gsub(/[[:space:]]/,""); seq=seq toupper($0)}
       END {if (id != "") print id, seq}' \
    BC_GFP.fasta > "$work_dir/sequences.tsv"

  gawk -f "$work_dir/scan_complete_windows.awk" \
    "$resources/5primeSS.GT.PSSM" "$work_dir/sequences.tsv" |
    cut -f1,2,4 > Donor_RAW_scores_pos_long.tsv

  gawk -f "$work_dir/scan_complete_windows.awk" \
    "$resources/3primeSS.AG.PSSM" "$work_dir/sequences.tsv" |
    cut -f1,2,4 > Acceptor_RAW_scores_pos_long.tsv

  python3 "$resources/harmonize_PSSM_GFP.py" \
    --fasta BC_GFP.fasta --experimental-offsets 1 -1 \
    --outdir PSSM_GFP_harmonized
)
```

The raw TSVs contain 6,377,382 donor scores and 6,340,554 acceptor scores.
The harmonized output directory contains `Donor_PSSM_Splicing.tsv`,
`Acceptor_PSSM_Splicing.tsv` and `PSSM_GFP_summary.json`. Each harmonized TSV
contains 6,426,486 data rows on the original experimental grid. Incomplete
boundary windows are represented by `NA`, and numeric zeros are retained.

Both reconstructed raw score tables matched the benchmark files byte for byte
in the verification run. Rerunning the harmonizer on the benchmark raw scores
also reproduced both harmonized TSVs and the summary byte for byte.
