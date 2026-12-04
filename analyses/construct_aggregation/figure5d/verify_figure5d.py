#!/usr/bin/env python3
"""Verify Figure 5D against the archived ROC-AUC and selection tables."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

TABLES = {
    "All_scoretypes_ROCAUC_continuous_0_0.1_8strategies.tsv": 1144,
    "Best_scoretype_per_predictor_Average_ROCAUC_0_0.1_8strategies.tsv": 11,
    "Best_models_AUC_by_exact_threshold.tsv": 11,
    "Best_scoretype_ROCAUC_binned_0_0.1_8strategies.tsv": 11,
    "Selected_output_colours.tsv": 11,
    "Pangolin_16_candidates_ROCAUC_0_0.1.tsv": 176,
    "Pangolin_selected_strategy.tsv": 1,
}
NUMERIC = {"AUC", "Mean_AUC_0_0.1", "Threshold"}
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
        observed_columns, observed = read_table(output / name)
        if columns != observed_columns or len(expected) != count or len(observed) != count:
            raise SystemExit(f"{name}: expected matching columns and {count} rows")
        numeric_fields = NUMERIC | {c for c in columns if c.startswith(("0.", "["))}
        maximum = Decimal(0)
        for line, (archived, regenerated) in enumerate(zip(expected, observed), start=2):
            for column in columns:
                a, b = archived[column], regenerated[column]
                if a == b:
                    continue
                if column not in numeric_fields or a in {"", "NA"} or b in {"", "NA"}:
                    raise SystemExit(f"{name}:{line}: {column} differs ({a!r} vs {b!r})")
                a, b = Decimal(a), Decimal(b)
                if not (a.is_finite() and b.is_finite()) or abs(a - b) > TOLERANCE:
                    raise SystemExit(f"{name}:{line}: {column} differs ({a} vs {b})")
                maximum = max(maximum, abs(a - b))
        note = f"; max numerical difference {maximum}" if numeric_fields.intersection(columns) else ""
        print(f"PASS: {name} ({count} rows{note})")


if __name__ == "__main__":
    main()
