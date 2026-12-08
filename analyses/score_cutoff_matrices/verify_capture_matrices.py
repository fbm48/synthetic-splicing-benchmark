#!/usr/bin/env python3
"""Check heatmap data, panel order and predictor audits against the submission exports."""

import csv
import math
import sys
from pathlib import Path


NUMERIC = {
    "splice_cut", "capture_target", "score_threshold", "positions_required",
    "Mean_positions_required", "Mean_percent_positions_required",
}


def read_table(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    return rows[0], rows[1:]


def verify(reference, output):
    columns, expected = read_table(reference)
    actual_columns, actual = read_table(output)
    if columns != actual_columns or len(expected) != len(actual):
        raise SystemExit(f"{output}: header or row count differs")

    max_diff = 0.0
    for index, (wanted, found) in enumerate(zip(expected, actual), start=2):
        if len(wanted) != len(columns) or len(found) != len(columns):
            raise SystemExit(f"{output}:{index}: invalid row width")
        for field, a, b in zip(columns, wanted, found):
            if field in NUMERIC and "NA" not in (a, b):
                x, y = float(a), float(b)
                matches = math.isclose(x, y, rel_tol=0, abs_tol=1e-12)
                max_diff = max(max_diff, abs(x - y))
            else:
                matches = a == b
            if not matches:
                raise SystemExit(f"{output}:{index}: {field} differs ({a} vs {b})")
    print(f"PASS: {output.parent.name}/{reference.name} "
          f"({len(actual)} rows; max numerical difference {max_diff:.3g})")


def main():
    reference, output = map(Path, sys.argv[1:])
    for table in ("capture_matrices.tsv", "panel_ranking.tsv", "predictor_audit.tsv"):
        (path,) = output.glob(f"Matrix_ALL_*_{table}")
        verify(reference / table, path)


if __name__ == "__main__":
    main()
