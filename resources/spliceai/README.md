# SpliceAI scoring for GFP_optimized

The benchmark uses the SpliceAI predictions for the 1,047-nt sequence from
the forward primer up to the start of the barcode for each of the 6,138 GFP
constructs.

## Inputs

- `BC_GFP.fasta`, with 6,138 records of 1,047 nt each. SHA-256:
  `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the experimental
  donor and acceptor position grids.
- `GFP_6138_seqs.nt_1-1047.out`, the archived per-position predictions. The
  benchmark run stored this same file as `GFP_6138_seqs.nt11047.out`.
  SHA-256: `3e4b93110900da6cc44fb59b019ee7d532898eb71173e9b170a9a335a9aa468d`.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

## Score the FASTA

Use a Python environment with SpliceAI, NumPy and a Keras backend compatible
with the five packaged SpliceAI models. The exact package versions for the original prediction run are unconfirmed.

From a working directory containing the reference FASTA, create a headerless
TSV with the FASTA identifier and the full 1,047-nt sequence on each row.

```bash
awk 'BEGIN {OFS="\t"}
     /^>/ {
       if (id != "") print id, seq
       id = substr($1, 2)
       seq = ""
       next
     }
     {gsub(/[[:space:]]/, ""); seq = seq $0}
     END {if (id != "") print id, seq}' \
  BC_GFP.fasta > GFP_6138_seqs.nt_1-1047.tab
```

Set `resources` to this directory in the repository. Use a fresh output path.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/spliceai"
python "$resources/run_spliceai_multiSeq.py" \
  GFP_6138_seqs.nt_1-1047.tab GFP_6138_seqs.nt_1-1047.out
```

The predictor adds 5,000 Ns at each end, averages the five models and
exports the acceptor and donor probabilities at each original 1-based
position. The output contains 6,426,486 data rows with columns
`Sequence_ID`, `Position`, `Nucleotide`, `Acceptor_Probability` and
`Donor_Probability`.

## Harmonize the scores

Run with Python 3 from the directory containing the FASTA, experimental grids
and per-position scores. Use the archived predictions to start at this step.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/spliceai"
python3 -u "$resources/homogenize_SpliceAI_GFP6138.py" \
  --fasta BC_GFP.fasta \
  --scores GFP_6138_seqs.nt_1-1047.out \
  --donor-grid Don.combined_output.tsv \
  --acceptor-grid Acc.combined_output.tsv \
  --outdir SpliceAI_GFP6138_harmonized
```

Both channels join on the original SpliceAI position, with no score offset.
The script validates sequence IDs, positions and nucleotides against the
FASTA and preserves the original scores, usage values and experimental row
order. Each harmonized TSV contains 6,426,486 data rows and a header.
