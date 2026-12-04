# AlphaGenome (Raw) score generation for GFP413

The Eddie job `qsub_alphagenome_GFP413_SAT_MUT_1048576.sh` ran the shared
[AlphaGenome runner](../../../resources/alphagenome/alphagenome_resumable.py)
with a merged FASTA named `GFP413_WT_and_saturation_mutants_1047nt.fa`.
The job expected 3,142 records of length 1,047 nt (one wild-type construct
and 3,141 single-nucleotide substitutions). The separate wild-type and
mutant FASTAs in the AlphaGenome and SpliceTransformer directories were
confirmed to be byte-identical across the two directories.

## From the FASTA to per-position predictions

The Eddie launcher selected the AlphaGenome SDK 0.9.0 environment. The
shared runner was identical to the run copy (SHA-256
`603e407a0bde6c1d5c739823dac9315b2abc9fe2b77bba8d08ebfae293c1b0fe`).
It centers each sequence in a 1,048,576-nt input with N padding, predicts
human splice sites and splice-site usage using HeLa-S3 (`EFO:0002791`),
and retains the 1,047 construct positions. The CSV exports zero-based
positions. The output folder contains a run manifest and per-construct
checkpoints. The SDK version and request settings identify the client run.
The hosted model was the API default at execution time.

To run the same configuration using the original merged FASTA, make the
API key available through the `ALPHAGENOME_API_KEY` environment variable
and run from the repository root in the SDK environment:

```bash
python resources/alphagenome/alphagenome_resumable.py \
  --fasta /path/to/GFP413_WT_and_saturation_mutants_1047nt.fa \
  --outdir /path/to/alphagenome_run \
  --context 1048576 --expected-count 3142 --length 1047 --attempts 5 --interval 1
```

The expected output is `scores_first_3142.csv.gz`. On Eddie the
original export is under
`CONTEXT_AWARE_SPLICE_PREDICTORS_2026_SAT_MUT/results/alphagenome/1048576/hela_s3/`.

## From the per-position predictions to the figure tables

The converter uses `Donor_raw_plus` and `Acceptor_raw_plus` and shifts
zero-based CSV positions to one-based construct positions. It computes
the maxima over all 1,047 positions, the scores at donor 236 and acceptor
455, and the score matrices for the two logos. It also writes a historical
duplicate of the donor matrix, `summed_up_scores.tsv`.

To verify this step with the original CSV export, run:

```bash
analysis=analyses/gfp413_mutagenesis/alphagenome
run_dir=$(mktemp -d)
python3 "$analysis/convert_raw_scores.py" \
  /path/to/scores_first_3142.csv.gz "$run_dir/tables"
manifest="$PWD/$analysis/figure26_inputs.sha256"
(cd "$run_dir/tables" && sha256sum -c "$manifest")
```

The checksums identify the five tables in the
[Supplementary Figure 26 archive](README.md).
