# Reference score cutoffs

This directory contains the code for estimating reference splice-site
score cutoffs and evaluating recovery in held-out constructs
(Supplementary Fig. 18 and Additional file 2).

## Requirements and usage

Install the R packages `dplyr`, `tidyr`, `purrr`, `stringr`, `ggplot2`
and `readr`. Keep `CV_fold_assignments.tsv` beside the script. It contains
the original five folds for the 3,125 GFP_optimized constructs.

Set `DATA_ROOT` to the directory containing the
`POSITION_DON_ACC_ACTIVITY_CORR/` input tree with the harmonised donor and
acceptor score tables.

From the `analyses/reference_cutoffs/` directory, run:

```bash
export DATA_ROOT="/path/to/harmonised_inputs"
Rscript run_fold_recovery_13.R --preflight
Rscript run_fold_recovery_13.R results/fold_recovery_13
```

Preflight validates the inputs and writes no results. For the full analysis,
choose a new or empty output directory.

## Export Additional file 2

Install `openpyxl` in your Python environment. From this directory, run:

```bash
python3 -m pip install openpyxl
python3 build_Additional_file_2_FigS18_13outputs.py \
  --results-dir "/path/to/completed_cv_run" \
  --folds CV_fold_assignments.tsv \
  --output Additional_file_2_FigS18_13outputs.xlsx
```

Use the directory containing the fold-level and summary TSVs from the
completed R analysis.
