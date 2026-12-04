#!/usr/bin/env python3
"""Verify the construct-level Pearson heatmap and auxiliary audits."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

TABLES = {
    "Pearson_ALL_strategies.tsv": 104,
    "Pearson_TOP3_per_predictor.tsv": 39,
    "Pearson_Pangolin_ALL_eight_strategies_per_output.tsv": 16,
    "Score_column_mapping.tsv": 104,
    "Aggregation_strategy_deltas.tsv": 208,
    "Aggregation_strategy_delta_summary.tsv": 16,
}
NUMERIC_FIELDS = {
    "Pearson_r", "Value", "Predictor_mean", "Delta", "Mean_delta",
    "Median_delta", "SD_delta", "Fraction_above_mean",
}
TOLERANCE = Decimal("1e-12")


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return reader.fieldnames, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    output = parser.parse_args().output_directory
    reference = Path(__file__).resolve().parent / "reference"

    for name, count in TABLES.items():
        columns, expected = read_table(reference / name)
        actual_columns, actual = read_table(output / name)
        if actual_columns != columns or len(actual) != count or len(expected) != count:
            raise SystemExit(f"{name}: expected matching columns and {count} rows")
        maximum = Decimal(0)
        for line, (archived, regenerated) in enumerate(zip(expected, actual), start=2):
            for column in columns:
                a, b = archived[column], regenerated[column]
                if column in NUMERIC_FIELDS:
                    a, b = Decimal(a), Decimal(b)
                    if not (a.is_finite() and b.is_finite()) or abs(a - b) > TOLERANCE:
                        raise SystemExit(f"{name}:{line}: {column} differs ({a} vs {b})")
                    maximum = max(maximum, abs(a - b))
                elif a != b:
                    raise SystemExit(f"{name}:{line}: {column} differs ({a!r} vs {b!r})")
        summary = f"; max numerical difference {maximum}" if NUMERIC_FIELDS.intersection(columns) else ""
        print(f"PASS: {name} ({count} rows{summary})")


if __name__ == "__main__":
    main()
