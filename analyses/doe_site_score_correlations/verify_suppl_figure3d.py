#!/usr/bin/env python3
"""Check the six numerical outputs for Supplementary Figure 3D."""

import argparse
import csv
import math
from pathlib import Path


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def compare(result, reference, kind):
    header, rows = read_tsv(result)
    expected_header, expected_rows = read_tsv(reference)
    expected_size = 13 if kind == "Pearson_panel_order" else 14
    if header != expected_header or len(rows) != expected_size or len(expected_rows) != expected_size:
        raise SystemExit(f"{result.name}: unexpected columns or number of rows")
    if kind == "correlations":
        numeric_fields = set(header) - {"Predictor"}
    elif kind == "Pearson_panel_order":
        numeric_fields = {"Pearson_r"}
    else:
        numeric_fields = set()
    largest = 0.0
    for line, (row, expected) in enumerate(zip(rows, expected_rows), start=2):
        for field in header:
            value, target = row[field], expected[field]
            if value == target or (value in {"", "NA"} and target in {"", "NA"}):
                continue
            if field in numeric_fields and value not in {"", "NA"} and target not in {"", "NA"}:
                difference = abs(float(value) - float(target))
                if math.isfinite(difference) and difference <= 1e-12:
                    largest = max(largest, difference)
                    continue
            raise SystemExit(f"{result.name}:{line}: {field} is {value!r}, expected {target!r}")
    if numeric_fields:
        print(f"PASS: {result.name} ({expected_size} rows; max absolute Pearson difference {largest:.3g})")
    else:
        print(f"PASS: {result.name} ({expected_size} rows; all counts match)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure_dir", type=Path)
    output = parser.parse_args().figure_dir
    reference = Path(__file__).resolve().parent / "reference"
    for site in ("Donor", "Acceptor"):
        prefix = f"{site}_MOH194_Pearson_Correlation_Matrix_WITH_PANGOLIN"
        for kind in ("correlations", "pairwise_n", "Pearson_panel_order"):
            name = f"{prefix}_{kind}.tsv"
            compare(output / name, reference / name, kind)
        for extension in ("pdf", "png", "tiff"):
            path = output / f"{prefix}.{extension}"
            if not path.is_file() or path.stat().st_size == 0:
                raise SystemExit(f"Missing figure: {path}")


if __name__ == "__main__":
    main()
