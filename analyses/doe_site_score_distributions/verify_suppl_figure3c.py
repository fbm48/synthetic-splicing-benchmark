#!/usr/bin/env python3
"""Compare Supplementary Figure 3C results with the archived numerical tables."""

import argparse
import csv
import math
from pathlib import Path


TABLES = {
    "bin_summary": (52, {"median", "q1", "q3"}),
    "construct_paired_wilcoxon": (39, {"median_paired_difference", "p_raw", "p_adj"}),
    "predictor_audit": (13, {"Pearson_r"}),
}
MISSING = {"", "NA"}


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def compare(actual_path, reference_path, expected_count, numeric_columns):
    actual_header, actual_rows = read_tsv(actual_path)
    reference_header, reference_rows = read_tsv(reference_path)
    if actual_header != reference_header or not numeric_columns <= set(reference_header):
        raise SystemExit(f"{actual_path.name}: unexpected columns")
    if len(actual_rows) != expected_count or len(reference_rows) != expected_count:
        raise SystemExit(f"{actual_path.name}: expected {expected_count} rows in both tables")

    max_difference = 0.0
    for line, (actual, reference) in enumerate(zip(actual_rows, reference_rows), start=2):
        for field in reference_header:
            found, expected = actual[field], reference[field]
            if found == expected or (found in MISSING and expected in MISSING):
                continue
            if field in numeric_columns and found not in MISSING and expected not in MISSING:
                found_number, expected_number = float(found), float(expected)
                error = abs(found_number - expected_number)
                if field in {"p_raw", "p_adj"}:
                    close = math.isclose(found_number, expected_number, rel_tol=1e-8)
                else:
                    close = math.isclose(found_number, expected_number, rel_tol=1e-12, abs_tol=1e-12)
                if close:
                    max_difference = max(max_difference, error)
                    continue
            raise SystemExit(
                f"{actual_path.name}:{line}: {field} is {found!r}, expected {expected!r}"
            )
    print(f"PASS: {actual_path.name} ({expected_count} rows; max absolute difference {max_difference:.3g})")
    return actual_rows


def panel_order(rows):
    return [
        row["Predictor"].split("_", 1)[1]
        for row in sorted(rows, key=lambda row: int(row["Panel_order"]))
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure_dir", type=Path)
    args = parser.parse_args()
    reference_dir = Path(__file__).resolve().parent / "reference"
    orders = []
    for site in ("Donor", "Acceptor"):
        prefix = f"{site}_MOH194_four_usage_categories_13_predictors"
        for kind, (count, numeric) in TABLES.items():
            filename = f"{prefix}_{kind}.tsv"
            rows = compare(args.figure_dir / filename, reference_dir / filename, count, numeric)
            if kind == "predictor_audit":
                orders.append(panel_order(rows))
        figure = args.figure_dir / f"{prefix}_600ppi.tiff"
        if not figure.is_file() or figure.stat().st_size == 0:
            raise SystemExit(f"Missing TIFF: {figure}")

    if orders[0] != orders[1]:
        raise SystemExit("Donor and acceptor panel orders differ")
    print("PASS: donor and acceptor share the same 13-predictor panel order")


if __name__ == "__main__":
    main()
