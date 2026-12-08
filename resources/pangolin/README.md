# Pangolin scoring for GFP_optimized

This workflow produces per-position Pangolin RAW and USAGE tracks for the 6,138
GFP constructs, then aligns them to the experimental donor and acceptor grids.

## Inputs

- `BC_GFP.fasta`, with 6,138 records of 1,047 nt each. SHA-256:
  `a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4`.
- `Don.combined_output.tsv` and `Acc.combined_output.tsv`, the donor and
  acceptor experimental usage grids.
- `Donor_PSSM_Splicing.tsv` and `Acceptor_PSSM_Splicing.tsv`, produced by the
  [PSSM workflow](../pssm/README.md) on the same experimental grids.

The [GFP_optimized input guide](../../data/GFP_optimized/README.md) gives commands to verify the FASTA and decompress both experimental grids.

## Score the FASTA

Use Python 3 with NumPy, PyTorch, Setuptools (providing `pkg_resources`), and
Pangolin with its packaged model weights. Use pandas 1.2.4 for the tissue
aggregation to reproduce the benchmark score formatting.

From a fresh working directory containing the input files, set `resources`
to the absolute path of the repository's `resources/pangolin` directory.

```bash
resources="/path/to/synthetic-splicing-benchmark/resources/pangolin"

python3 "$resources/pangolin_perbase_from_fasta.py" \
  --fasta BC_GFP.fasta --out_dir raw --models 0,2,4,6 --strand + --pad 5000
python3 "$resources/pangolin_perbase_from_fasta.py" \
  --fasta BC_GFP.fasta --out_dir usage --models 1,3,5,7 --strand + --pad 5000
```

The scorer adds 5,000 Ns at each end. It averages five models for each head
and exports four tissue scores per position, with six decimal places. RAW
uses the splice-site probability heads and USAGE uses the usage heads for
heart, liver, brain and testis.

## Aggregate the tissue scores

The aggregation scripts read the uncompressed per-construct CSVs in their
current directory. They average the four tissue scores at each position
and sort the result by construct ID and zero-based position.

```bash
(
  cd raw &&
  gzip -dk -- *.pangolin_perbase.csv.gz &&
  python3 "$resources/extract_scores_RAW.py"
) &&
(
  cd usage &&
  gzip -dk -- *.pangolin_perbase.csv.gz &&
  python3 "$resources/extract_scores_USAGE.py"
)
```

The resulting `Pangolin_RAW_splicing_score.txt` and
`Pangolin_USAGE_splicing_score.txt` each have 6,426,486 data rows with
columns `Sample`, `Position` and `Score`.

## Assign donor and acceptor roles and harmonize

From the same working directory as the scoring commands, run:

```bash
python3 -u "$resources/homogenize_Pangolin_GFP6138.py" \
  --fasta BC_GFP.fasta \
  --raw raw/Pangolin_RAW_splicing_score.txt \
  --usage usage/Pangolin_USAGE_splicing_score.txt \
  --donor-grid Don.combined_output.tsv \
  --acceptor-grid Acc.combined_output.tsv \
  --donor-pssm Donor_PSSM_Splicing.tsv \
  --acceptor-pssm Acceptor_PSSM_Splicing.tsv \
  --outdir Pangolin_GFP6138_harmonized
```

The experimental position `P` is the zero-based Pangolin position plus one.
A donor GT begins at `P + 1` and an acceptor AG ends at `P - 1`. The same
role assignment applies to both tracks. Positions compatible with one motif
are assigned that role. When both motifs are compatible, the higher PSSM
score determines the role. Equal or missing PSSM scores at these positions
stop the run. Positions compatible with neither motif receive zero in both
derived roles. An assigned position retains its original score for the
selected role and receives zero for the other.

The output directory must be new. It contains four TSVs, one for each
donor/acceptor and RAW/USAGE combination, each with 6,426,486 data rows.
The harmonizer preserves experimental usage and row order and also writes a
compressed role-assignment audit and a JSON summary.
