# NNSplice scores for GFP_optimized

This workflow aligns the saved NNSplice predictions with the experimental
position grids for 6,138 GFP constructs.

## Inputs

- `BC_GFP.fasta`, with 6,138 sequences of 1,047 nt. SHA-256:
  `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- `donor.raw` and `acceptor.raw`, the original NNSplice prediction files.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the experimental
  donor and acceptor position grids.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

## Original prediction commands

The run notes record these invocations for each single-record FASTA file.

```bash
./fa2Donorpred.linux -p -t 0.0000000000001 "$f" >> donor.raw
./fa2Accpred.linux   -p -t 0.0000000000001 "$f" >> acceptor.raw
```

Here `f` is one of the original `seq_*.fa` inputs. Use fresh output files
when running these commands. The exact binary versions, preparation of the
single-record FASTA files and regeneration of the raw predictions remain
to be verified.

## Harmonize the saved scores

Use Python 3. Run from the directory with the five input files above, and
choose a new output directory.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/nnsplice"
python3 "$resources/homogenize_NNSplice_GFP6138.py" \
  --outdir NNSplice_GFP6138_harmonized_corrected
```

The raw Hit window start is 1-based. Experimental position is
`Start + 6` for donor and `Start + 21` for acceptor. The script checks raw
hit windows, motifs and exon boundaries against the FASTA. The benchmark raw
headers report 1,048 bases per record. Coordinate validation uses the
1,047-base reference and verified hit windows.

Within the complete-window region, positions without a reported Hit receive
numeric zero. Outside that region, scores are `NA`. Reported score strings,
experimental usage and experimental row order are preserved.

The output directory contains `Donor_NNSplice_Splicing.tsv`,
`Acceptor_NNSplice_Splicing.tsv` and `NNSplice_GFP6138_merge_summary.json`.
Each TSV contains 6,426,486 data rows. The donor and acceptor tables incorporate
313,044 and 474,997 reported Hit scores, respectively. Rerunning harmonization
from the saved raw predictions reproduced both benchmark TSVs byte for byte.

The JSON summary records input and output paths from the current run.
