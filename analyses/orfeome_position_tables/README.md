# ORFeome position-level benchmark tables

The merge joins 13 harmonized score tracks to measured usage by ORF ID
and 1-based experimental position. Both site types cover 758,965 positions
across 689 ORFs before coverage and motif filtering. Sequence lengths
include the reference context and range from 355 to 2,275 nt.
The merge validates complete coordinate coverage and agreement in usage.
It preserves row order, score strings, zeros and missing scores.

## Reproduce the filtered evaluation tables

Use Bash, Python 3, gzip and sha256sum. The [ORFeome data directory](../../data/ORFeome/)
contains the reference FASTA and coverage table. Its `position_tables/`
subdirectory holds the merged score tables and motif annotations. The
exact filtered tables are archived under `position_tables/evaluation/`.

Run from the repository root:

```bash
work_dir=$(mktemp -d)
bash analyses/orfeome_position_tables/reproduce_orfeome_position_tables.sh \
  data/ORFeome "$work_dir/reproduced"
```

The script checks the input checksums, reconstructs the evaluation tables
from the archived merge and compares both results against the archive
byte for byte.

The coverage table contains 692 ORFs, of which 615 meet the threshold of
50 reads. Intersecting their IDs with the curated FASTA leaves 612 ORFs
for both site types. The 1-based windows below are inclusive, and `L`
is the length of the full reference sequence for the ORF.

| Site | Window | Motif lookup | Filtered rows |
| --- | --- | --- | ---: |
| Donor | `21..L-70` | GT starts at experimental position `p`, which is also its motif-table position. | 28,336 |
| Acceptor | `71..L-20` | AG ends at experimental position `p`. The motif table labels its first base, at `p-1`. | 47,240 |

The filters check the motifs against the FASTA and preserve experimental
positions, usage and predictor scores from the merge.

## Rebuild the merge from harmonized inputs

The original merge also runs from the 26 harmonized predictor TSVs. Use the
ORFeome paths in `merge_harmonized_predictors.py`. In that input tree, place
the published FASTA as `SpliceAI/689ORF_CONTEXT_5ORF3bfbc.fasta` and the
decompressed experimental grids under `PER_POSITION_D_A/`.

```bash
root="/path/to/harmonized/orfeome/input/tree"
work_dir=$(mktemp -d)
python3 analyses/orfeome_position_tables/merge_harmonized_predictors.py \
  --dataset ORFeome --root "$root" --inventory
python3 analyses/orfeome_position_tables/merge_harmonized_predictors.py \
  --dataset ORFeome --root "$root" --outdir "$work_dir/merged"
```

The merge writes both position tables and a run manifest. The generated
tables can be compared with the decompressed archives.
