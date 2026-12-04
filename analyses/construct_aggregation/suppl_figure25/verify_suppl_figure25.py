#!/usr/bin/env python3
"""Verify the Supplementary Figure 25 selections and archived numerical results."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

TABLES = {
    "Top25_summary_ALL_scoretypes_8strategies.tsv": 104,
    "Top25_scoretype_ranking_by_mean_splicing_TOP3_per_predictor_8strategies.tsv": 33,
    "Top25_variants_SELECTED_TOP3_8strategies.tsv": 825,
    "Pangolin_16_candidates_Top25_summary.tsv": 16,
}
NUMERIC_FIELDS = {
    "Score", "Splicing", "Score_cutoff_Top25", "Expected_Mean_Splicing_Top25",
    "Mean_Splicing_Top25", "Median_Splicing_Top25", "Max_Splicing_Top25",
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
        observed_columns, observed = read_table(output / name)
        if columns != observed_columns or len(expected) != count or len(observed) != count:
            raise SystemExit(f"{name}: expected matching columns and {count} rows")
        maximum = Decimal(0)
        for line, (archived, regenerated) in enumerate(zip(expected, observed), start=2):
            for column in columns:
                a, b = archived[column], regenerated[column]
                if column in NUMERIC_FIELDS:
                    a, b = Decimal(a), Decimal(b)
                    if not (a.is_finite() and b.is_finite()) or abs(a - b) > TOLERANCE:
                        raise SystemExit(f"{name}:{line}: {column} differs ({a} vs {b})")
                    maximum = max(maximum, abs(a - b))
                elif a != b:
                    raise SystemExit(f"{name}:{line}: {column} differs ({a!r} vs {b!r})")
        print(f"PASS: {name} ({count} rows; max numerical difference {maximum})")


if __name__ == "__main__":
    main()
