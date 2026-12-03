# Splice-site score distributions across four libraries

Reproduce Supplementary Figure 13 using the archived AlphaGenome (Raw),
AlphaGenome (Usage) and SpliceTransformer scores for GFP_optimized,
GFP_DOE, ORFeome and mKate.

The input manifest identifies the exact files and records the MD5 of each
uncompressed TSV. The GFP score tables here are the figure-specific
inputs and have different checksums from the construct aggregation and
GAM tables. ORFeome uses the repository's existing evaluation tables.
For mKate, the workflow checks that joining SpliceTransformer scores
preserved the original positions and column values. Measured mKate
usage was averaged across barcodes with at least 50 reads.

Use Bash, gzip, md5sum and R with readr, dplyr, ggplot2 and patchwork.
From the repository root, run:

```bash
run_dir=$(mktemp -d)
bash analyses/four_library_score_comparison/reproduce.sh "$run_dir/figure"
```

The workflow checks the ten input MD5s, writes PDF, PNG and TIFF
figures and exports the source data and score summaries. It also
compares the regenerated score distribution summary with the archived
reference. Positive sites have observed usage strictly above 2%.
