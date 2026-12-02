# AlphaGenome input-length comparison

This analysis compares AlphaGenome input lengths of 16,384, 131,072, 524,288
and 1,048,576 nt on the same GFP_optimized constructs. The prediction runner
centres each construct in the requested input length with N padding and
retains scores at the original construct positions. See the
[AlphaGenome scoring workflow](../../../resources/alphagenome/README.md) for the
prediction and usage postprocessing commands.

## Reproduce the comparison from archived predictions

Use R with PRROC and Python 3 with NumPy, pandas, Matplotlib and Pillow.
Run these commands from the repository root.

```bash
(
  set -euo pipefail
  analysis_dir="$PWD/analyses/context_sensitivity/alphagenome"
  data_dir="$PWD/data/GFP_optimized/context_sensitivity/alphagenome"
  run_dir=$(mktemp -d)

  (cd "$data_dir" && sha256sum -c SHA256SUMS.txt)

  Rscript --vanilla "$analysis_dir/alphagenome_context_sensitivity_exact.R" \
    "$data_dir" "$run_dir/sensitivity"

  MPLBACKEND=Agg python3 "$analysis_dir/plot_alphagenome_context_sensitivity.py" \
    "$run_dir/sensitivity"

  Rscript --vanilla "$analysis_dir/bootstrap_alphagenome_context_selection.R" \
    "$data_dir" "$run_dir/bootstrap" 2000 20260910

  printf 'Results directory: %s\n' "$run_dir"
)
```

The four context directories under `data/GFP_optimized/context_sensitivity/alphagenome/`
each contain two aligned score tables and one reference PR-AUC table in
`position_pr_auc/`. The aligned tables contain 147,014 donor and 229,387
acceptor positions from the same 3,125 constructs at each input length.
`Experimental_Position` is 1-based and equals AlphaGenome `Pos + 1`.
`Splicing` is measured splice-site usage, `Raw` is the plus-strand score
for the corresponding site type, and `Usage_A` is the typed usage score.

## Metrics and context selection

At each threshold, sites with experimental usage strictly above that
threshold are positive. Higher RAW scores indicate stronger predictions.
The sensitivity analysis reports ROC-AUC at usage thresholds of 2%, 5%,
10% and 50%, and PR-AUC from 0 to 1 in steps of 0.01. PR-AUC is the
integral from PRROC. The plot script writes PNG, PDF and TIFF versions of
`AlphaGenome_context_model_performance_RAW`.

Context selection uses the unweighted mean of eight RAW PR-AUC values per
input length. These are donor and acceptor PR-AUC at usage thresholds of
0%, 1%, 2% and 5%. The bootstrap samples constructs with replacement and
uses the same sample for both site types and all four input lengths in
each replicate. The archived analysis selected 1,048,576 nt in all 2,000
replicates. The bootstrap produces point estimates, winner frequencies,
replicate-level values and percentile intervals for the difference between
1,048,576 and 524,288 nt.

## Rebuild the aligned tables from saved score exports

If the four full `usage_typed_AB.csv.gz` exports are available, the
alignment and reference metrics can also be rebuilt. Set `scores_root`
to the directory containing the context-specific score exports at
`<context>/hela_s3/usage_typed_AB.csv.gz`. The two evaluation tables are
the same 50-read donor and acceptor inputs used for
[construct aggregation](../../construct_aggregation/README.md).

```bash
(
  set -euo pipefail
  analysis_dir="$PWD/analyses/context_sensitivity/alphagenome"
  gfp_data="$PWD/data/GFP_optimized"
  scores_root="/path/to/alphagenome/exports"
  rebuilt=$(mktemp -d)
  donor="Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv.gz"
  acceptor="Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv.gz"

  for context in 16384 131072 524288 1048576; do
    out="$rebuilt/$context/position_pr_auc"
    python3 "$analysis_dir/prepare_alphagenome_position_evaluation.py" \
      --context "$context" \
      --scores "$scores_root/$context/hela_s3/usage_typed_AB.csv.gz" \
      --donor-universe "$gfp_data/construct_aggregation/$donor" \
      --acceptor-universe "$gfp_data/construct_aggregation/$acceptor" \
      --fasta "$gfp_data/BC_GFP.fasta" \
      --outdir "$out"

    Rscript --vanilla "$analysis_dir/evaluate_alphagenome_prroc.R" \
      "$context" "$out/donor_aligned_context_${context}.tsv.gz" \
      "$out/acceptor_aligned_context_${context}.tsv.gz" \
      "$out/pr_auc_context_${context}.tsv"
  done
  printf 'Rebuilt data directory: %s\n' "$rebuilt"
)
```
