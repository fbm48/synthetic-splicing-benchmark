# Sensitivity of position-level PR-AUC to minimum read count

This workflow reproduces the PR-AUC analysis for the read-depth sensitivity
figure. The three cohorts use one representative barcode per GFP variant
and minimum read counts of 20, 50 or 100. Donor candidates have a GT starting
at experimental position + 1 within positions 21–977. Acceptor candidates
have an AG ending at experimental position − 1 within positions 71–1027.
The position windows are inclusive.

| Minimum reads | Constructs | Donor positions | Acceptor positions |
| --- | ---: | ---: | ---: |
| 20 | 4,675 | 219,897 | 343,073 |
| 50 | 3,125 | 147,014 | 229,387 |
| 100 | 1,383 | 65,035 | 101,524 |

The archived 20-read tables and `BC_reads.tsv` supply the inputs. The
50- and 100-read tables are recovered by retaining rows whose representative
barcode meets the corresponding cutoff. This preserves the original score
values and row order.

## Run the analysis

Use Bash, gzip, awk and R with tidyverse, readr and PRROC. The archived
reference was generated with R 4.4.1, tidyverse 2.0.0, readr 2.2.0 and
PRROC 1.4. Run these commands from the repository root.

```bash
(
  set -euo pipefail
  repo="$PWD"
  gfp="$repo/data/GFP_optimized"
  data="$gfp/read_depth_sensitivity"
  analysis="$repo/analyses/read_depth_sensitivity"
  run_dir=$(mktemp -d)
  printf 'Run directory: %s\n' "$run_dir"

  (cd "$data" && sha256sum -c SHA256SUMS.txt)
  cd "$run_dir"
  for file in "$data"/*.tsv.gz; do
    name=${file##*/}
    input=${name%.gz}
    gzip -dc -- "$file" > "$input"
    for minimum in 50 100; do
      output=${input/reads20_/reads${minimum}_}
      awk -F '\t' -v minimum="$minimum" '
        NR == FNR { if (FNR > 1 && $2 >= minimum) keep[$1] = 1; next }
        FNR == 1 || ($1 in keep) { print }
      ' "$gfp/BC_reads.tsv" "$input" > "$output"
    done
  done

  Rscript --vanilla "$analysis/compare_read_depth_pr_auc.R"

  generated="$run_dir/PR_AUC_COVERAGE_20_50_100_GT_AG_PANGOLIN"
  Rscript --vanilla - "$analysis/PR_AUC_all_thresholds.tsv" \
    "$generated/PR_AUC_all_thresholds.tsv" <<'RS'
paths <- commandArgs(trailingOnly = TRUE)
reference <- read.delim(paths[1], check.names = FALSE)
generated <- read.delim(paths[2], check.names = FALSE)
comparison <- all.equal(reference, generated, tolerance = 1e-12)
if (!isTRUE(comparison)) stop(paste(comparison, collapse = "\n"))
cat("PR-AUC matches the archived reference within tolerance.\n")
RS
  printf 'Results directory: %s\n' "$generated"
)
```

The script evaluates each predictor over splice-site usage thresholds from
0.00 to 0.99 in steps of 0.01. A site is positive when observed usage is
strictly above the threshold. The score direction is fixed. Missing scores
are excluded separately for each predictor. The mean PR-AUC comparison uses
thresholds valid under all three read filters for that site and predictor.

Outputs include the full PR-AUC table, rankings, input and threshold audits,
and PDF and PNG panels.

## Pearson correlation panel

The [Pearson workflow](compare_read_depth_pearson.py) uses the same data.
It pools compatible positions within each site type and read cutoff,
including positions with zero measured usage. Each predictor's Pearson
correlation uses its own finite score–usage pairs and the original signed
scores. Ranks use unrounded correlations in descending order, with
minimum ranks for exact ties. Heatmap rows follow the 50-read ranking
separately for donors and acceptors.

Run from the repository root with Python 3, NumPy, pandas and Matplotlib.

```bash
(
  set -euo pipefail
  run_dir=$(mktemp -d)
  mkdir -p "$run_dir/mpl-cache"
  MPLCONFIGDIR="$run_dir/mpl-cache" MPLBACKEND=Agg \
    python3 analyses/read_depth_sensitivity/compare_read_depth_pearson.py \
    data/GFP_optimized "$run_dir"
)
```

The script compares all 78 correlations against the archived reference
with an absolute tolerance of 1e-12 and checks ranks and counts exactly.
It writes a TSV and a redrawn PDF and PNG of the panel.
