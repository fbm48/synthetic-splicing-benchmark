# SpliceTransformer score generation for GFP413

## From FASTA to per-position scores

The Eddie jobs `spt_full_GFP413.wt.qsub` and `spt_full_GFP413.qsub`
ran the scanner on `wtGFP413.fa` and `mutants_GFP413.fa`, respectively,
in the `splicetransformer` Conda environment. The archived run configs
record 4,000 Ns on each side, threshold 0 and peak window 5 for the
optional site calls, and maximum aggregation for the aggregate output.
The job requested BED and CSV site calls, aggregate NPZs and per-channel
NPZs. The figure tables come from the latter (`*.tissue.npz`).

Use the [shared SpliceTransformer scanner](../../../../resources/splicetransformer/README.md)
with the original GFP413 FASTAs and the SpliceTransformer model checkout.
Run from the model checkout with its checkpoint available. For the
reference construct, the corresponding invocation is:

```bash
python scan_fasta_sptransformer_full.py \
  -i wtGFP413.fa -o wtGFP413.fa --out_dir wtGFP413 \
  --pad 4000 --thresh 0.0 --peak_win 5 --aggregate max \
  --write_sites --write_pos_agg --write_pos_tissue --scores_format npz
```

For the mutant run, replace the input, prefix and output directory with
`mutants_GFP413.fa`, `mGFP413.fa` and `mGFP413`. The historical
wild-type job called its output directory `wtFP413`; the Eddie archive
was processed from a directory named `wtGFP413`.

## From archived NPZs to the figure tables

The wild-type and mutant extractors were byte-identical. The shared copy
reads the archived GFP413 per-channel arrays, extracts donor channel 2 and
acceptor channel 1 (zero-based channel indices), and writes six decimal
places. The homogenizers convert positions from zero- to one-based
coordinates. The summary computes mutation maxima across all 1,047
positions and the scores at donor 236 and acceptor 455. The two logo
matrices store the three mutant scores and the wild-type score at each
mutation position for those reference sites.

From the benchmark repository root, with Bash, NumPy and pandas:

```bash
run_dir=$(mktemp -d)
bash analyses/gfp413_mutagenesis/splicetransformer/score_generation/reproduce_score_tables.sh \
  /path/to/wtGFP413 /path/to/mGFP413 "$run_dir/tables"
```

In the Eddie audit, the extractor processed one wild-type array and all
3,141 mutant arrays without skips. All three Figure 6 TSVs matched the
[published archive](../README.md) byte for byte. Both logo matrices matched
the historical matrices byte for byte. This audit started with the archived
NPZs. The commands above record the inference settings used by the original
jobs.
