#!/usr/bin/env python3
"""Compare cutoff metrics, row audits and recovery curves to the archived exports."""

import csv
import math
from pathlib import Path
import sys


def read_table(path):
    delimiter = "," if path.suffix == ".csv" else "\t"
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter=delimiter))
    return rows[0], rows[1:]


def verify(reference, output):
    columns, expected = read_table(reference)
    actual_columns, actual = read_table(output)
    if columns != actual_columns or len(expected) != len(actual):
        raise SystemExit(f"{output}: header or row count differs")

    max_difference = 0.0
    for index, (wanted, found) in enumerate(zip(expected, actual), start=2):
        if len(wanted) != len(columns) or len(found) != len(columns):
            raise SystemExit(f"{output}:{index}: invalid row width")
        for field, a, b in zip(columns, wanted, found):
            if field == "Predictor" or "NA" in (a, b):
                if a != b:
                    raise SystemExit(f"{output}:{index}: {field} differs ({a} vs {b})")
            else:
                x, y = float(a), float(b)
                if not math.isclose(x, y, rel_tol=0, abs_tol=1e-12):
                    raise SystemExit(f"{output}:{index}: {field} differs ({a} vs {b})")
                max_difference = max(max_difference, abs(x - y))
    print(f"PASS: {output.parent.name}/{output.name} "
          f"({len(actual)} rows; max numerical difference {max_difference:.3g})")


if __name__ == "__main__":
    reference_dir, output_dir = map(Path, sys.argv[1:])
    references = sorted(reference_dir.iterdir())
    if len(references) != 5:
        raise SystemExit(f"{reference_dir}: expected five reference tables")
    for path in references:
        verify(path, output_dir / path.name)
