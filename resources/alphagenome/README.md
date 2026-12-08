# AlphaGenome scoring for GFP_optimized

This workflow scores 6,138 GFP constructs at the selected AlphaGenome context
of 1,048,576 nt. It produces donor and acceptor RAW scores and assigns
HeLa-S3 USAGE scores to donor or acceptor roles.

## Inputs and environment

- `BC_GFP.fasta`, with 6,138 records of 1,047 nt each. SHA-256:
  `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the experimental
  donor and acceptor position grids.
- For offline re-export, the run's `manifest.json` and `checkpoints/`.
  To start directly at harmonization, use the archived
  `scores_first_6138.csv.gz`.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids. Use Linux, Python 3.11, AlphaGenome
SDK 0.9.0 and NumPy for scoring or re-export. The usage postprocessor also
requires pandas. The diagnostic and harmonization scripts use the Python
standard library.

## Score the FASTA

Set `resources` to this repository directory and run the following commands
from a working directory containing the FASTA and experimental grids.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/alphagenome"
results_root="results/alphagenome"
outdir="$results_root/1048576/hela_s3"

python3 -u "$resources/alphagenome_resumable.py" \
  --fasta BC_GFP.fasta --context 1048576 --outdir "$outdir"
```

For new predictions, set `ALPHAGENOME_API_KEY` in the environment. The runner
centres each construct within the requested input length using N padding. It
requests splice-site and splice-site usage outputs and crops the scores back
to the original sequence. It records one checkpoint per construct and writes
`scores_first_6138.csv.gz` with 6,426,486 data rows. The SDK version is pinned.
The hosted model uses the API default, so use the archived predictions or
checkpoints to recover the benchmark scores exactly.

## Export the saved checkpoints

In a new run directory with the archived `manifest.json` and `checkpoints/`,
run the same command with `--export-only`:

```bash
python3 -u "$resources/alphagenome_resumable.py" \
  --fasta BC_GFP.fasta --context 1048576 --outdir "$outdir" --export-only
```

The export validates the FASTA, script and checkpoint metadata against the
original run. It uses no API calls and requires the complete set of
checkpoints. Use the original prediction script and reference FASTA bytes.
Leave `--typed-usage` unset for the benchmark export.

## Harmonize the scores

Use the archived or generated `scores_first_6138.csv.gz`:

```bash
python3 -u "$resources/harmonize_AlphaGenome_GFP6138.py" \
  --fasta BC_GFP.fasta --raw "$outdir/scores_first_6138.csv.gz" \
  --donor-grid Don.combined_output.tsv --acceptor-grid Acc.combined_output.tsv \
  --outdir AlphaGenome_GFP6138_harmonized
```

The experimental position is the zero-based AlphaGenome position plus one.
RAW retains the plus-strand donor and acceptor scores. Method A assigns
`HeLa_usage_plus` to the role with the larger RAW score at the same position
and assigns zero to the other role. Exact RAW ties receive zero in both
USAGE tracks. The four output TSVs each contain 6,426,486 data rows and retain
the original experimental usage values, positions and row order.

The read-only `diagnose_AlphaGenome_GFP6138.py` script accepts the same
`--fasta`, `--raw`, `--donor-grid` and `--acceptor-grid` input flags.

## Export the typed usage table

The selected-context workflow also uses `usage_typed_AB.csv.gz`, which
contains the method-A scores and the motif-based method-B comparison. To
regenerate it from the exported CSV, run:

```bash
python3 -u "$resources/alphagenome_usage_postprocess.py" \
  --fasta BC_GFP.fasta --context 1048576 --results-root "$results_root"
```

The selected-context table build uses the method-A columns
`Donor_usage_A_rawtype` and `Acceptor_usage_A_rawtype` from this table.
