# GFP_DOE position tables and GAM inputs

The position-level merge combines 13 harmonized predictor score tracks
with measured donor and acceptor splice-site usage. Each complete table
contains 204,165 rows (195 constructs × 1,047 positions). The join uses
construct ID and 1-based experimental position and checks that usage
agrees across inputs. Missing scores are represented as `NA` and zeros
are retained.

## Reproduce the GAM inputs from archived position tables

The [GFP_DOE data directory](../../data/GFP_DOE/) contains the reference
FASTA, experimental grids and read counts, the archived merged tables and
GT/AG motif annotations under `position_tables/`, and the exact GAM inputs
under `gam_inputs/`.

Use Bash, Python 3, awk and gzip. From the repository root, run:

```bash
run_dir=$(mktemp -d)
bash analyses/doe_position_tables/reproduce_doe_gam_inputs.sh \
  data/GFP_DOE "$run_dir/reproduced"
```

The script checks both checksum manifests, regenerates the 190-construct
tables and excludes `GFP02.47` by exact ID. It compares both resulting
189-construct tables byte for byte with the archived GAM inputs.

| Site | Inclusive window | Motif relative to experimental position | Rows at ≥50 reads | GAM rows |
| --- | --- | --- | ---: | ---: |
| Donor | 21–977 | GT starts at `p + 1` | 8,449 | 8,413 |
| Acceptor | 71–1027 | AG occupies `p - 2` and `p - 1` | 12,724 | 12,671 |

Coverage is applied directly to GFP_DOE construct IDs. Experimental
positions and score strings are preserved in the filtered tables, including
zero usage. The acceptor script checks the motif-coordinate convention
against the reference sequence before selecting AG sites. See the
[GAM figure workflow](../gam_calibration/README.md) for the next step.

## Rebuild the full merge from harmonized predictor TSVs

If the 26 harmonized predictor TSVs are available, reconstruct the complete
merge with `merge_harmonized_predictors.py`. The `SOURCES` table in that
script lists the directory and filename for each track. The input tree
also needs `SpliceTransformer/MOH195.fa` (the archived `GFP_DOE.fasta` under
its original filename) and the decompressed donor and acceptor experimental
grids in that same directory.

```bash
root="/path/to/harmonized/doe/input/tree"
run_dir=$(mktemp -d)
python3 analyses/doe_position_tables/merge_harmonized_predictors.py \
  --dataset DoE --root "$root" --inventory
python3 analyses/doe_position_tables/merge_harmonized_predictors.py \
  --dataset DoE --root "$root" --outdir "$run_dir/merged"
```

The resulting files are `Donor_merged_splicing.tsv`,
`Acceptor_merged_splicing.tsv` and `merge_summary.json`. The first two
can be compared with the decompressed `position_tables/` archives.
