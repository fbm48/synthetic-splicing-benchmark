# OpenSpliceAI scoring for GFP_optimized

This workflow scores the 6,138 GFP constructs with the OpenSpliceAI MANE
10,000-nt model and aligns the predictions to the experimental position grids.

## Inputs

- `BC_GFP.fasta`, with 6,138 records of 1,047 nt each. SHA-256:
  `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- The OpenSpliceAI MANE model directory `models/openspliceai-mane/10000nt`.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, headerless
  experimental grids with sequence ID, 1-based position and observed usage.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

## Score the FASTA

Use OpenSpliceAI 0.0.4. From a working directory with the FASTA and
experimental grids, set `model_dir` to the location of the MANE model weights.

```bash
model_dir="/path/to/OpenSpliceAI/models/openspliceai-mane/10000nt"
openspliceai predict \
  -i BC_GFP.fasta -m "$model_dir" -f 10000 \
  -o results_all_6138GFP -t 0.0
```

The run writes `donor_predictions.bed` and `acceptor_predictions.bed` under
`results_all_6138GFP/SpliceAI_5000_10000/`. Each export has 5,000 rows per
construct and 30,690,000 rows for the full FASTA.

## Align to the experimental grids

With Python 3, set `resources` to the repository's OpenSpliceAI resource
directory and `scores_dir` to the archived or newly generated predictions.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/openspliceai"
scores_dir="results_all_6138GFP/SpliceAI_5000_10000"

python3 -u "$resources/homogenize_OpenSpliceAI_GFP6138.py" \
  --fasta BC_GFP.fasta \
  --donor-grid Don.combined_output.tsv \
  --acceptor-grid Acc.combined_output.tsv \
  --donor-bed "$scores_dir/donor_predictions.bed" \
  --acceptor-bed "$scores_dir/acceptor_predictions.bed" \
  --outdir OpenSpliceAI_GFP6138_harmonized
```

The output directory must be new. For this dataset, donor experimental
positions are BED column 2 plus one and acceptor positions are column 3 plus
two. Predictions outside the experimental grid are omitted. The harmonizer
preserves the exported score text, the experimental position and usage values,
and the experimental row order. Each TSV contains 6,426,486 data rows and a
header, with a mapped score at every position.

The output files are `Donor_splicing_OpenspliceAI_Splicing.tsv`,
`Acceptor_splicing_OpenspliceAI_Splicing.tsv` and
`OpenSpliceAI_GFP6138_merge_summary.json`.

To inspect the coordinate offsets and canonical motifs, run the read-only
`diagnose_OpenSpliceAI_GFP6138.py` script with the same five input flags
(`--fasta`, `--donor-grid`, `--acceptor-grid`, `--donor-bed` and
`--acceptor-bed`).
