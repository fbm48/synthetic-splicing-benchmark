#!/usr/bin/env python3
"""Verify Figure 5C results against the archived numerical tables."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

TOLERANCE = Decimal("1e-12")
TABLES = {
    "Input_score_availability.tsv": (("Predictor", "Method"), 104),
    "TOP3_selection_audit.tsv": (("Panel", "Predictor_pretty"), 52),
    "AUC_all_predictors_all_score_types_Pangolin_same_as_rest.tsv": (
        ("Panel", "Predictor", "Method"), 416
    ),
    "AUC_TOP3_score_types_per_predictor_Pangolin_same_as_rest.tsv": (
        ("Panel", "Predictor", "Method"), 156
    ),
}


def read_index(path, keys, count):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        rows = list(reader)
        columns = reader.fieldnames
    index = {tuple(row[key] for key in keys): row for row in rows}
    if len(rows) != count or len(index) != count:
        raise SystemExit(f"{path}: expected {count} unique rows")
    return columns, index


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    reference = Path(__file__).resolve().parent / "reference"

    for name, (keys, count) in TABLES.items():
        columns, expected = read_index(reference / name, keys, count)
        observed_columns, observed = read_index(args.output_directory / name, keys, count)
        if columns != observed_columns or expected.keys() != observed.keys():
            raise SystemExit(f"{name}: columns or row keys differ")
        maximum = Decimal(0)
        for key, row in expected.items():
            for column, value in row.items():
                actual = observed[key][column]
                if column == "AUC":
                    archived_auc, actual_auc = Decimal(value), Decimal(actual)
                    if not (archived_auc.is_finite() and actual_auc.is_finite()):
                        raise SystemExit(f"{name} {key}: expected finite AUCs")
                    difference = abs(archived_auc - actual_auc)
                    if difference > TOLERANCE:
                        raise SystemExit(f"{name} {key}: AUC differs by {difference}")
                    maximum = max(maximum, difference)
                elif value != actual:
                    raise SystemExit(f"{name} {key}: {column} differs ({value!r} vs {actual!r})")
        note = f"; max ROC-AUC difference {maximum}" if "AUC" in columns else ""
        print(f"PASS: {name} ({count} rows{note})")


if __name__ == "__main__":
    main()
