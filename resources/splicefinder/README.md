# SpliceFinder scoring for GFP_optimized

This workflow scores 6,138 GFP constructs with the SpliceFinder CNN and aligns
the donor and acceptor probabilities to the experimental position grids.

## Inputs

- `BC_GFP.fasta`, with 6,138 records of 1,047 nt each.
- `CNN.h5`, the trained SpliceFinder three-class CNN weights from
  `SpliceFinder_sourcecode/test/CNN.h5` in the original run.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the headerless
  experimental grids with sequence ID, 1-based position and observed usage.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids. Use the Python environment
with NumPy and a Keras installation that can load the original CNN model.

| File | SHA-256 |
|---|---|
| `BC_GFP.fasta` | `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4` |
| `CNN.h5` | `43bbd1e24c32db9b855b61b55e24fa68cf8d3b1bde6bba418a0c30615199c8f7` |
| `scan_SpliceFinder_ORFeome_all_scores.py` | `f26273ede94f1980d88e80842e587483712552334a6509dbbe9607304826b57f` |

## Score the FASTA

The scanner retains its historical `ORFeome` filename and the `ORFs` and
`Windows_per_ORF` keys in the run summary. It scores the records supplied via
`--fasta`. For this benchmark, those records are the GFP_optimized constructs.

Set `resources` to this directory in the repository and `model` to the
location of the original weights. Run from a working directory containing the
FASTA and experimental grids.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/splicefinder"
model="/path/to/CNN.h5"

python -u "$resources/scan_SpliceFinder_ORFeome_all_scores.py" \
  --fasta BC_GFP.fasta \
  --model "$model" \
  --outdir results_all_scores_GFP6138
```

The scanner moves a 400-nt window one base at a time with 200 Ns at each end.
Unknown bases are encoded as zeros. Donor scores use CNN channel 1 and acceptor
scores use channel 0 from the next window. Scores are exported for every
position without additional rounding, a cutoff or a motif filter. Score
positions are 1-based. The donor anchor is the first intronic base and the
acceptor anchor is the last intronic base.

The scanner requires a new output directory. Its TSV contains 6,426,486 data
rows with columns `Sequence_ID`, `Position`, `Donor_score` and
`Acceptor_score`.

## Harmonize the scores

```bash
python3 -u "$resources/homogenize_SpliceFinder_GFP6138.py" \
  --fasta BC_GFP.fasta \
  --scores results_all_scores_GFP6138/SpliceFinder_per_position_scores.tsv \
  --donor-grid Don.combined_output.tsv \
  --acceptor-grid Acc.combined_output.tsv \
  --outdir SpliceFinder_GFP6138_harmonized
```

The experimental position is score position minus one for donors and plus
one for acceptors. The aligner preserves the original score and usage strings,
and the experimental row order. Each output has 6,426,486 data rows.
After the coordinate conversion, 6,138 positions per channel have no mapped
score and receive `NA`. All experimentally active sites have a mapped score.
Outputs are `Donor_Splicefinder_Splicing.tsv`,
`Acceptor_Splicefinder_Splicing.tsv` and
`SpliceFinder_GFP6138_merge_summary.json`.

On Eddie, the regenerated score TSV and both regenerated harmonized TSVs
matched the corresponding benchmark files byte for byte.
