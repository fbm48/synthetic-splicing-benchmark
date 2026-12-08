# OpenSpliceAI model-context comparison

The four MANE models use 80, 400, 2,000 and 10,000 nt of model-defined
context. All four score the same 1,047-nt GFP constructs. The archived
tables contain the scores aligned to the same 147,014 donor positions and
229,387 acceptor positions across 3,125 GFP_optimized constructs. The
10,000-nt model provides the reference scores used in the benchmark.

## Reproduce the metrics and panel

Use R with tidyverse, readr, PRROC, pROC and patchwork, and Python 3 with
Matplotlib, pandas and Pillow. From the repository root, run:

```bash
(
  set -euo pipefail
  scripts="$PWD/analyses/context_sensitivity/openspliceai"
  data_dir="$PWD/data/GFP_optimized/context_sensitivity/openspliceai"
  run_dir=$(mktemp -d)
  mkdir -p "$run_dir/inputs" "$run_dir/mpl-cache"

  (
    cd "$data_dir"
    sha256sum -c SHA256SUMS.txt
    for site in DONOR ACCEPTOR; do
      file="OpenSpliceAI_context_sensitivity_${site}.tsv"
      gzip -dc -- "$file.gz" > "$run_dir/inputs/$file"
    done
  )

  Rscript --vanilla "$scripts/analyse_OpenSpliceAI_context_sensitivity.R" \
    "$run_dir/inputs" "$run_dir/metrics"

  MPLCONFIGDIR="$run_dir/mpl-cache" MPLBACKEND=Agg \
    python3 "$scripts/make_OpenSpliceAI_context_performance_figure_retouched.py" \
    "$run_dir/metrics" "$run_dir/panel"

  printf 'Results directory: %s\n' "$run_dir"
)
```

Positive sites have experimental usage strictly above the threshold. The R
script uses the OpenSpliceAI analysis's ROC-AUC and PR-AUC orientation rules.
ROC-AUC uses pROC's automatic direction. PR-AUC uses PRROC's integral and
recalculates with negated scores when the original PR-AUC is below the
positive-site prevalence. The Python panel script uses the fixed-threshold
metrics and continuous PR-AUC tables exported by R. Its outputs are
`OpenSpliceAI_context_model_performance` in PNG, PDF and TIFF formats.

## Rebuild the aligned inputs

`build_OpenSpliceAI_context_tables.py` records the original alignment workflow.
It reads the original per-position donor and acceptor scores for all four
models, the canonical benchmark tables and the frozen fold assignment table.
The `--root` and `--analysis-dir` arguments point to the two input trees
described by `resolve_paths` in the script. The compressed aligned tables in
this repository are sufficient to run the analysis above.

With the original input trees available, run from the repository root.
Set the two input variables to the directories containing the archived
model outputs and analysis tables, respectively.

```bash
python3 analyses/context_sensitivity/openspliceai/build_OpenSpliceAI_context_tables.py \
  --root "${MODEL_OUTPUT_ROOT:?Set MODEL_OUTPUT_ROOT}" \
  --analysis-dir "${ANALYSIS_INPUT_DIR:?Set ANALYSIS_INPUT_DIR}" \
  --output-dir openspliceai_aligned_inputs
```
