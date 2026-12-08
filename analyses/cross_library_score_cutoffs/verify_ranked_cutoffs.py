#!/usr/bin/env python3
"""Check the ranked cutoffs and supporting counts against the archived panels."""

import csv
import math
import sys
from pathlib import Path


def read_table(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    return rows[0], rows[1:]


def main():
    reference, output = map(Path, sys.argv[1:])
    columns, expected = read_table(reference)
    actual_columns, actual = read_table(output)
    if columns != actual_columns or len(expected) != len(actual):
        raise SystemExit(f"{output}: header or row count differs")

    max_difference = 0.0
    for index, (wanted, found) in enumerate(zip(expected, actual), start=2):
        if len(wanted) != len(columns) or len(found) != len(columns):
            raise SystemExit(f"{output}:{index}: invalid row width")
        for field, a, b in zip(columns, wanted, found):
            numeric = field.endswith("_score_cutoff") or field in {
                "Mean_flagged_pct", "Observed_cutoff_min", "Observed_cutoff_max"
            }
            if numeric and "NA" not in (a, b):
                x, y = float(a), float(b)
                matches = math.isclose(x, y, rel_tol=0, abs_tol=1e-12)
                max_difference = max(max_difference, abs(x - y))
            else:
                matches = a == b
            if not matches:
                raise SystemExit(f"{output}:{index}: {field} differs ({a} vs {b})")
    print(f"PASS: {output.name} ({len(actual)} predictors; "
          f"max numerical difference {max_difference:.3g})")


if __name__ == "__main__":
    main()
