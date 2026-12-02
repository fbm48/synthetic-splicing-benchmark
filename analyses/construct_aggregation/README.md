# GFP_optimized construct-level score aggregation

This analysis applies eight aggregation strategies to 13 predictor outputs
for 3,125 GFP_optimized constructs. The inputs are the donor and acceptor
score tables filtered at a minimum of 50 reads and the measured
construct-level splicing values in `GFP_Splicing.tsv`.

Run these commands from the repository root with Bash and base R:

    (
      set -e
      repo_dir="$PWD"
      data_dir="$repo_dir/data/GFP_optimized/construct_aggregation"
      run_dir=$(mktemp -d)

      cd "$data_dir"
      sha256sum -c SHA256SUMS.txt
      cp -- GFP_Splicing.tsv "$run_dir/"
      for file in *.tsv.gz; do
        gzip -dc -- "$file" > "$run_dir/${file%.gz}"
      done

      cd "$run_dir"
      Rscript --vanilla \
        "$repo_dir/analyses/construct_aggregation/aggregate_construct_scores.R"
      printf 'Output directory: %s\n' "$run_dir/GFP_construct_aggregation"
    )

The output directory contains
`Variant_level_splicing_scores_WIDE_all_methods_MaxEntScan_GeomPairOK_Pangolin_same_as_rest.tsv`
with 3,125 rows and 104 score columns, plus the construct ID and measured
splicing columns. The script also writes long-format scores and audit tables.
