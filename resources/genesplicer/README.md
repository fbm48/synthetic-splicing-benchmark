# GeneSplicer scoring for GFP_optimized

This workflow scores the 6,138 GFP constructs with the GeneSplicer human
model and aligns forward-strand predictions to the experimental grids.

## Inputs

Use a fresh working directory containing:

- `BC_GFP.fasta`, with 6,138 records of 1,047 nt each.
  SHA-256: `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- `sources/genesplicer`, the GeneSplicer executable, and `human/`, the human
  model directory. The tested executable had SHA-256
  `b0618d4352e634981689f780c7326fca924ec90a89b4f4335695240cf504b610`.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the headerless
  experimental grids with sequence ID, 1-based position and observed usage.

Use Python 3. The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

## Score the FASTA

From the working directory, set `resources` to the repository's GeneSplicer
resource directory and run:

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/genesplicer"
python3 -u "$resources/run_GeneSplicer_GFP.py" > run_GeneSplicer.log 2>&1
```

The runner writes one FASTA per construct, with the sequence on one line and
CRLF line endings. This preserves the full sequence with the tested executable.
The runner uses short relative paths, sets both reporting thresholds to zero
(`-a 0 -d 0`) and verifies the processed length for every construct.

It extracts forward-strand GT donor and AG acceptor predictions into
`Donor_scores_GFP.txt` and `Acceptor_scores_GFP.txt`. Each table contains
`BC`, `Start` and `Score`. `Start` is the 1-based first base of the
dinucleotide. The verified run produced 14,643 donor and 4,366 acceptor scores.

## Harmonize the scores

From the same working directory, run:

```bash
python3 -u "$resources/harmonize_GeneSplicer_GFP.py" \
  --experimental-offsets 1 -1 \
  --outdir GeneSplicer_GFP_harmonized
```

The join uses experimental position `Start - 1` for donors and `Start + 2`
for acceptors. For a 1,047-nt construct, the evaluable experimental ranges
are 80–965 and 83–968, respectively. Positions without a prediction within
those ranges receive zero. Positions outside those ranges receive `NA`.
Reported scores and experimental usage values are preserved as written.

The output directory contains `Donor_GeneSplicer_Splicing.tsv`,
`Acceptor_GeneSplicer_Splicing.tsv` and `GeneSplicer_GFP_summary.json`. Each
TSV has 6,426,486 data rows. The two regenerated score tables matched the
benchmark inputs byte for byte. Rerunning harmonization also reproduced both
benchmark TSVs and the summary JSON byte for byte.
