#!/usr/bin/env python3
"""Rebuild the GFP3125 held-out recovery source workbook from the Eddie run."""

import argparse
import csv
import math
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from statistics import mean, median, stdev
from tempfile import NamedTemporaryFile

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


SITES = ("DONOR", "ACCEPTOR")
USAGE = (0.02, 0.05, 0.10, 0.20, 0.30, 0.50)
TARGETS = (0.75, 0.80, 0.85, 0.90, 0.95, 0.975)
FOLD_IDS = (1, 2, 3, 4, 5)
PANEL_ORDER = (
    "SpliceTransformer", "AlphaGenome (Raw)", "AlphaGenome (Usage)", "SpliceAI",
    "Pangolin (Raw)", "Pangolin (Usage)", "OpenSpliceAI", "NNSplice",
    "PSSM", "SpliceFinder", "Spliceator", "MaxEntScan", "GeneSplicer",
)
TEXT_FIELDS = {"site_type", "predictor", "predictor_name", "status"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        require(fields and len(fields) == len(set(fields)), f"{path}: invalid header")
        rows = list(reader)
    require(all(None not in r and None not in r.values() for r in rows),
            f"{path}: malformed TSV row")
    return fields, rows


def convert(fields, row):
    return {
        k: row[k] if k in TEXT_FIELDS else
        int(row[k]) if k.startswith("n_") or k in
        {"held_out_fold", "valid_folds", "folds_meeting_or_exceeding_target"} else
        float(row[k])
        for k in fields
    }


def key(row):
    return tuple(row[k] for k in
                 ("site_type", "predictor_name", "splice_cut", "capture_target"))


def close(actual, expected):
    return math.isclose(actual, expected, rel_tol=1e-11, abs_tol=1e-13)


def validate_cell(cell, rows):
    require(tuple(r["held_out_fold"] for r in rows) == FOLD_IDS and
            all(r["status"] == "ok" and r["predictor"] == cell["predictor"] for r in rows),
            f"{key(cell)}: expected five valid folds for one predictor")
    for row in rows:
        for partition, capture in (("training", "training_achieved_capture"),
                                   ("test", "test_achieved_capture")):
            selected = row[f"n_{partition}_selected"]
            positions = row[f"n_{partition}_positions"]
            positives = row[f"n_{partition}_true"]
            selected_positives = row[f"n_{partition}_selected_true"]
            require(0 < positives <= positions and 0 <= selected <= positions and
                    0 <= selected_positives <= min(selected, positives) and
                    close(row[capture], selected_positives / positives) and
                    close(row[f"{partition}_positions_required"], selected / positions),
                    f"{key(cell)}: inconsistent counts in {partition} fold {row['held_out_fold']}")
        error = row["test_achieved_capture"] - row["capture_target"]
        require(close(row["test_capture_minus_target"], error) and
                close(row["absolute_test_capture_error"], abs(error)),
                f"{key(cell)}: inconsistent recovery error")
    scores = [r["score_threshold_training"] for r in rows]
    recovery = [r["test_achieved_capture"] for r in rows]
    expected = {
        "valid_folds": len(rows),
        "mean_training_score_threshold": mean(scores),
        "sd_training_score_threshold": stdev(scores),
        "min_training_score_threshold": min(scores),
        "max_training_score_threshold": max(scores),
        "mean_training_achieved_capture": mean(r["training_achieved_capture"] for r in rows),
        "mean_test_achieved_capture": mean(recovery),
        "sd_test_achieved_capture": stdev(recovery),
        "min_test_achieved_capture": min(recovery),
        "max_test_achieved_capture": max(recovery),
        "mean_test_capture_minus_target": mean(r["test_capture_minus_target"] for r in rows),
        "mean_absolute_test_capture_error": mean(r["absolute_test_capture_error"] for r in rows),
        "folds_meeting_or_exceeding_target": sum(v >= cell["capture_target"] for v in recovery),
        "mean_training_positions_required": mean(r["training_positions_required"] for r in rows),
        "mean_test_positions_required": mean(r["test_positions_required"] for r in rows),
    }
    for field, value in expected.items():
        require(close(cell[field], value),
                f"{key(cell)}: {field} differs between summary and fold rows")


def append_sheet(book, name, header, records):
    sheet = book.create_sheet(name)
    sheet.append(header)
    for record in records:
        sheet.append(record)
    sheet.freeze_panes = "A2"
    sheet.auto_filter.ref = sheet.dimensions
    sheet.sheet_view.showGridLines = False
    sheet.row_dimensions[1].height = 21
    for column, label in enumerate(header, 1):
        cell = sheet.cell(1, column)
        cell.fill = PatternFill("solid", fgColor="23405D")
        cell.font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
        width = max(14, len(label) + 3)
        width = max(width, {"Sample": 44, "predictor": 32, "predictor_name": 25}.get(label, 0))
        if name == "README":
            width = 26 if column == 1 else 110
        sheet.column_dimensions[get_column_letter(column)].width = width
        if "score_threshold" in label:
            number_format = "0.000000E+00"
        elif any(term in label for term in
                 ("splice_cut", "capture", "positions_required", "fraction", "error", "max_splicing")):
            number_format = "0.00%"
        else:
            continue
        for (value,) in sheet.iter_rows(min_row=2, min_col=column, max_col=column):
            value.number_format = number_format
    if name == "README":
        for row in range(2, sheet.max_row + 1):
            sheet.cell(row, 2).alignment = Alignment(wrap_text=True, vertical="center")
            sheet.row_dimensions[row].height = 31
    return sheet


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path,
                        default=Path("results/fold_recovery_13_REPLACE_WITH_RUN_TIMESTAMP"))
    parser.add_argument("--folds", type=Path, default=Path("CV_fold_assignments.tsv"))
    parser.add_argument("--output", type=Path,
                        default=Path("Additional_file_2_FigS18_13outputs.xlsx"))
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    require(args.output.suffix.lower() == ".xlsx", "Output must have an .xlsx extension")
    require(args.overwrite or not args.output.exists(),
            f"{args.output} already exists. Use --overwrite to replace it.")

    fold_header, fold_rows = read_tsv(args.folds)
    require(fold_header == ["stratum", "Sample", "max_splicing", "fold"],
            "Unexpected fold assignment columns")
    folds = [(r["stratum"], r["Sample"], float(r["max_splicing"]), int(r["fold"])) for r in fold_rows]
    require(len(folds) == len({r[1] for r in folds}) == 3125 and all(r[1].strip() for r in folds),
            "Expected 3,125 distinct construct IDs")
    require(Counter(r[3] for r in folds) == {1: 627, 2: 627, 3: 626, 4: 623, 5: 622},
            "Fold counts differ from the frozen GFP3125 assignments")
    balance = [(fold, stratum, n)
               for (fold, stratum), n in sorted(Counter((r[3], r[0]) for r in folds).items())]

    by_fold = args.results_dir / "reference_score_threshold_CV_by_fold.tsv"
    summary = args.results_dir / "reference_score_threshold_CV_summary.tsv"
    detail_header, detail_rows = read_tsv(by_fold)
    summary_header, summary_rows = read_tsv(summary)
    groups = defaultdict(list)
    for row in detail_rows:
        if float(row["splice_cut"]) in USAGE:
            typed = convert(detail_header, row)
            groups[key(typed)].append(typed)
    cells = {}
    for row in summary_rows:
        if float(row["splice_cut"]) in USAGE:
            typed = convert(summary_header, row)
            k = key(typed)
            require(k not in cells, f"Duplicate summary cell {k}")
            cells[k] = typed

    keys = list(product(SITES, PANEL_ORDER, USAGE, TARGETS))
    require(set(keys) == set(groups) == set(cells),
            "Results do not cover the exact figure grid of sites, predictors, usage and targets")

    details, summaries = [], []
    for k in keys:
        rows = sorted(groups[k], key=lambda r: r["held_out_fold"])
        cell = cells[k]
        validate_cell(cell, rows)
        details.extend([[r[h] for h in detail_header] for r in rows])
        summaries.append([cell[h] for h in summary_header])

    predictor_header = [
        "site_type", "predictor", "predictor_name", "evaluated_cells", "mean_capture_bias",
        "mean_absolute_capture_error", "median_absolute_capture_error",
        "maximum_mean_absolute_capture_error", "mean_fraction_folds_meeting_target",
    ]
    predictors = []
    for site, name in product(SITES, PANEL_ORDER):
        selected = [cells[site, name, usage, target] for usage, target in product(USAGE, TARGETS)]
        errors = [r["mean_absolute_test_capture_error"] for r in selected]
        predictors.append([
            site, selected[0]["predictor"], name, len(selected),
            mean(r["mean_test_capture_minus_target"] for r in selected),
            mean(errors), median(errors), max(errors),
            mean(r["folds_meeting_or_exceeding_target"] / r["valid_folds"] for r in selected),
        ])

    notes = [
        ("Title", "Source data for Supplementary Figure 18. Held-out recovery across 3,125 GFP constructs."),
        ("Cross-validation", "Five frozen construct-level folds. Each round derives cutoffs on four folds and applies them to the fifth."),
        ("Training cutoff", "Higher scores rank first. The cutoff first meets or exceeds the recovery target in training. All ties at the cutoff are retained."),
        ("Usage thresholds", "A site is positive when measured usage exceeds 2%, 5%, 10%, 20%, 30% or 50%."),
        ("Recovery targets", "75%, 80%, 85%, 90%, 95% and 97.5%."),
        ("Held-out recovery", "Selected positives divided by all positives with a finite predictor score in the held-out fold."),
        ("Fraction selected", "Selected positions divided by all positions with a finite predictor score in the held-out fold."),
        ("Figure error bars", "Mean ± 1 sample SD across five folds. The plots clip bars to 0–100%. The workbook stores the underlying values."),
        ("Panel order", "The previous twelve-panel order is retained, with GeneSplicer appended. Raw precedes Usage within AlphaGenome and Pangolin."),
        ("Predictors", "Thirteen score outputs per site type, including GeneSplicer and both Pangolin outputs."),
        ("FigS18_By_fold", f"{len(details):,} evaluations at the six displayed usage thresholds. All have status ok."),
        ("FigS18_Summary", f"{len(summaries):,} summary cells copied from the figure input TSV and checked against the fold-level results."),
        ("FigS18_Predictors", f"{len(predictors)} predictor/site summaries across the 36 displayed combinations per predictor and site."),
        ("Fold_assignments", "Original construct assignments. max_splicing and stratum are the historical stratification fields."),
        ("Fold_balance", "Counts by fold and historical stratum, derived from the original assignments."),
        ("Fold results", str(by_fold)),
        ("Figure summary", str(summary)),
        ("Fold source", str(args.folds)),
        ("Numeric units", "Proportions are stored on a 0–1 scale. Score cutoffs use each predictor's native scale."),
    ]
    book = Workbook()
    book.remove(book.active)
    append_sheet(book, "README", ["Item", "Description"], notes)
    append_sheet(book, "Fold_assignments", fold_header, folds)
    append_sheet(book, "Fold_balance", ["fold", "stratum", "n_samples"], balance)
    append_sheet(book, "FigS18_By_fold", detail_header, details)
    append_sheet(book, "FigS18_Summary", summary_header, summaries)
    append_sheet(book, "FigS18_Predictors", predictor_header, predictors)

    with NamedTemporaryFile(dir=args.output.parent, suffix=".xlsx", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        book.save(temporary)
        temporary.replace(args.output)
    finally:
        if temporary.exists():
            temporary.unlink()
    print(f"Wrote {args.output}")
    print(f"{len(details):,} fold evaluations, {len(summaries):,} summary cells, "
          f"{len(predictors)} predictor/site rows and {len(folds):,} construct assignments.")


if __name__ == "__main__":
    main()
