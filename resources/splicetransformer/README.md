# SpliceTransformer scoring for GFP_optimized

This workflow scores 6,138 GFP constructs and aligns the donor and acceptor
channels to the experimental position grids.

## Inputs and environment

- `BC_GFP.fasta`, with 6,138 records of 1,047 nt each. SHA-256:
  `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- The SpliceTransformer source checkout and a compatible
  `model/weights/SpTransformer_pytorch.ckpt` checkpoint.
  Checkpoint SHA-256:
  `cfc6046c458314786c2fb67935d26a89aa568365a1cfc71d5b03d5492d3a5bfb`.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the donor and
  acceptor experimental usage grids.

Use an environment that can run inference with the SpliceTransformer
checkout and checkpoint. The harmonizer requires Python 3 and NumPy.
The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

## Score the FASTA

Run from the SpliceTransformer source checkout so it can load the checkpoint.
Set `resources` and `input_dir` to absolute paths.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/splicetransformer"
input_dir="/path/to/benchmark_inputs"

PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}" \
  python "$resources/scan_fasta_sptransformer_full.py" \
    -i "$input_dir/BC_GFP.fasta" -o gfp_all_sites --out_dir gfp_scores \
    --pad 4000 --thresh 0.0 --aggregate max --peak_win 5 \
    --write_sites --write_pos_agg --write_pos_tissue --scores_format npz
```

The scorer adds 4,000 Ns at each end and writes per-position matrices as
`*.tissue.npz` files. Each matrix has shape `(18, 1047)` and dtype
`float32` for this FASTA. The site calls and aggregate NPZs are auxiliary
outputs. Harmonization reads the per-channel matrices.

## Harmonize the scores

From the same working directory, run:

```bash
python3 -u "$resources/homogenize_SpliceTransformer_GFP6138.py" \
  --npz-dir gfp_scores \
  --fasta "$input_dir/BC_GFP.fasta" \
  --donor-grid "$input_dir/Don.combined_output.tsv" \
  --acceptor-grid "$input_dir/Acc.combined_output.tsv" \
  --outdir SpliceTransformer_GFP6138_harmonized
```

The harmonizer selects zero-based channel 1 for acceptors and channel 2
for donors. The experimental position is the zero-based NPZ position plus
one. It preserves the original probabilities, experimental usage strings
and row order. The donor and acceptor TSVs each contain 6,426,486 data rows
and a header.
