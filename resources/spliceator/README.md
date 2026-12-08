# Spliceator scoring for GFP_optimized

This workflow exports the full-precision donor and acceptor scores for 6,138 GFP
constructs and aligns them to the experimental position grids.

## Inputs

- `BC_GFP.fasta`, with 6,138 sequences of 1,047 nt each.
- `Models/donor_200.h5` and `Models/acceptor_200.h5`, the models used by
  the original Spliceator run.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the experimental
  donor and acceptor usage grids.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

| File | SHA-256 |
|---|---|
| `BC_GFP.fasta` | `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4` |
| `Spliceator_full_precision.py` | `993ed10d0edf44131f558eb479a3f3c5ed4b6bc5c3e4fb42c8801616f7170ed9` |
| `Models/donor_200.h5` | `bca0dd223831571e63d757dfeac2a2bdf46661ceecaaf05db815227bb6b87b42` |
| `Models/acceptor_200.h5` | `6ceec52d3ce950f33eaa4d182298060d899d317008c838d6fc798b48190d5757` |

## Score the FASTA

The original run used the `SPLICEATOR` Conda environment and a Grid Engine
array. The launcher, scoring script, FASTA and local `Models/` directory
were in the same working directory. With the environment activated, run:

```bash
bash submit_Spliceator_GFP_all_scores.sh
```

The launcher splits the FASTA into batches of 30 sequences and submits one
task per batch. Each task uses the 200-nt donor and acceptor models with
`--all True`. The original padding of 100 Ns per end allows one score per
position in each channel. The modified exporter retains the original
probability strings without the standard three-decimal rounding.

## Combine the chunks

Use the run directory printed by the launcher. From a fresh directory for
the combined CSV and harmonized results:

```bash
(
  set -euo pipefail
  export LC_ALL=C
  shopt -s nullglob
  run_dir="/path/to/completed_spliceator_run"
  chunks=("$run_dir"/scores/chunk_*.csv)
  expected=$(<"$run_dir/task_count.txt")
  (( ${#chunks[@]} > 0 ))
  test "${#chunks[@]}" -eq "$expected"
  test ! -e Spliceator_all_scores_GFP6138.csv
  awk 'FNR == 1 && NR != 1 {next} {print}' "${chunks[@]}" \
    > Spliceator_all_scores_GFP6138.csv
)
```

The full run produced 205 chunk CSVs and 12,852,972 data rows in the combined
CSV, with one header.

## Harmonize the scores

Provide the FASTA and the two experimental grids in the working directory.
Set `resources` to the repository's `resources/spliceator` directory.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/spliceator"
python3 -u "$resources/harmonize_Spliceator_GFP6138.py" \
  --fasta BC_GFP.fasta \
  --donor-grid Don.combined_output.tsv \
  --acceptor-grid Acc.combined_output.tsv \
  --scores Spliceator_all_scores_GFP6138.csv \
  --outdir Spliceator_GFP6138_harmonized
```

The GFP experimental position is score position minus one for donors and
plus two for acceptors. The join preserves the score and usage strings and
the experimental row order. Unmapped positions receive `NA`. Each output
TSV contains 6,426,486 data rows. All experimentally active sites have a
mapped score.
