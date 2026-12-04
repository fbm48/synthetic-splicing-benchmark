#!/usr/bin/env python3
"""Compare the Figure 5B Kendall and strategy tables with archived results."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

TABLES = {
    "Kendall_tau_all_predictors_all_score_types_GROUPED_same_as_rest.tsv": 104,
    "Kendall_tau_best_score_type_per_predictor_GROUPED_same_as_rest.tsv": 11,
    "Pangolin_16_candidates_Kendall.tsv": 16,
    "Pangolin_selected_strategy.tsv": 1,
}
TAU_COLUMNS = {"Kendall_tau", "Kendall_tau_clean"}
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
                if column in TAU_COLUMNS:
                    a, b = Decimal(a), Decimal(b)
                    if not (a.is_finite() and b.is_finite()) or abs(a - b) > TOLERANCE:
                        raise SystemExit(f"{name}:{line}: {column} differs ({a} vs {b})")
                    maximum = max(maximum, abs(a - b))
                elif a != b:
                    raise SystemExit(f"{name}:{line}: {column} differs ({a!r} vs {b!r})")
        print(f"PASS: {name} ({count} rows; max Kendall tau-b difference {maximum})")


if __name__ == "__main__":
    main()
