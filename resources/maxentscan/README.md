# MaxEntScan scoring for GFP_optimized

This workflow produces position-level MaxEntScan scores for the 6,138 GFP
constructs and aligns them to the experimental donor and acceptor grids.
It uses every complete 9-nt donor window and 23-nt acceptor window.

## Inputs and environment

Use an empty working directory with these three input files:

- `BC_GFP.fasta` with 6,138 sequences of 1,047 nt. Its SHA-256 is
  `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the headerless
  experimental grids with columns for sequence ID, 1-based position and
  measured splice-site usage.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids. Use Python 3 with Biopython and
the MaxEntScan commands `maxentscan_score5.pl` and `maxentscan_score3.pl` on
`PATH`. The verified run used Bioconda MaxEntScan version `0_2004.04.21`,
build `pl5321hdfd78af_4`.

## Score the FASTA

Run from the working directory. Window starts are zero-based. The cleanup
step expects the benchmark FASTA IDs to be barcodes delimited by underscores.

```bash
(
  set -euo pipefail
  export LC_ALL=C

  python3 - <<'PYTHON'
from Bio import SeqIO

def write_windows(width, path):
    with open(path, "w") as output:
        for record in SeqIO.parse("BC_GFP.fasta", "fasta"):
            sequence = str(record.seq).upper()
            for start in range(len(sequence) - width + 1):
                output.write(f"{record.id}_{start}\t{sequence[start:start + width]}\n")

write_windows(9, "donor_windows.txt")
write_windows(23, "acceptor_windows.txt")
PYTHON

  cut -f2 donor_windows.txt > donor_only_seqs.txt
  cut -f2 acceptor_windows.txt > acceptor_only_seqs.txt
  maxentscan_score5.pl donor_only_seqs.txt > donor_scores.txt
  maxentscan_score3.pl acceptor_only_seqs.txt > acceptor_scores.txt

  for site in donor acceptor; do
    test "$(wc -l < "${site}_windows.txt")" -eq "$(wc -l < "${site}_scores.txt")"
    paste "${site}_windows.txt" "${site}_scores.txt" |
      awk -F '\t' '{
        split($1, fields, "__")
        sub(/^_*/, "", fields[1])
        sub(/_*$/, "", fields[1])
        print "_" fields[1] "_", fields[2], $4
      }' OFS='\t' > "${site}_scored_clean.txt"
  done
)
```

The cleaned tables contain sequence ID, zero-based window start and raw score.
Expect 6,377,382 donor rows and 6,291,450 acceptor rows.

## Harmonize the scores

From the same working directory, set `resources` to the repository's
`resources/maxentscan` directory and run:

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/maxentscan"
python3 -u "$resources/harmonize_MaxEntScan_GFP.py" --experimental-offsets 1 -1
```

For zero-based window start `s`, the joins use experimental position
`s + 3` for donor and `s + 21` for acceptor. The harmonizer preserves
experimental row order, usage and score strings, including negative scores
and zeros. Incomplete boundary windows receive `NA`.

The new `MaxEntScan_GFP_harmonized/` directory contains
`Donor_MaxEntScan_Splicing.tsv`, `Acceptor_MaxEntScan_Splicing.tsv` and
`MaxEntScan_GFP_summary.json`. Each TSV has 6,426,486 data rows plus its header.

## Verification

The reconstructed clean scores, both harmonized TSVs and the JSON summary
matched the benchmark files byte for byte in the verification run.
