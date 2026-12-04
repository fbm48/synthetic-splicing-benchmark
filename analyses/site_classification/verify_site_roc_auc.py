#!/usr/bin/env python3
"""Compare the ROC-AUC audits for one library with its archived results."""

import argparse
import csv
import math
from pathlib import Path


def read_table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = {}
        for row in reader:
            key = (row["Threshold"], row["Predictor_raw"])
            if key in rows:
                raise SystemExit(f"{path.name}: duplicate predictor and threshold {key}")
            rows[key] = row
        return reader.fieldnames, rows


def verify(output, reference):
    fields, actual = read_table(output)
    expected_fields, expected = read_table(reference)
    if fields != expected_fields or actual.keys() != expected.keys() or len(actual) != 52:
        raise SystemExit(f"{output.name}: mismatched columns or predictor/threshold keys")
    largest_difference = 0.0
    for key, row in expected.items():
        for col, target in row.items():
            observed = actual[key][col]
            if observed == target:
                continue
            if col == "ROC_AUC" and observed not in {"", "NA"} and target not in {"", "NA"}:
                difference = abs(float(observed) - float(target))
                if math.isfinite(difference) and difference <= 1e-12:
                    largest_difference = max(largest_difference, difference)
                    continue
            raise SystemExit(f"{output.name}: {key} {col}: got {observed!r}, expected {target!r}")
    print(f"PASS: {output.name} ({len(actual)} rows; max ROC-AUC difference {largest_difference:.3g})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", choices=("optimized", "doe"))
    parser.add_argument("figure_dir", type=Path)
    args = parser.parse_args()

    reference = Path(__file__).resolve().parent / "roc_reference"
    for site in ("DONOR", "ACCEPTOR"):
        stem = f"MOH194_{site}" if args.library == "doe" else site
        name = f"ROC_AUC_values_{stem}_WITH_PANGOLIN.tsv"
        verify(args.figure_dir / name, reference / name)
        for extension in ("pdf", "png", "tiff"):
            figure = args.figure_dir / f"ROC_curves_2x2_fixed_colors_{stem}_WITH_PANGOLIN.{extension}"
            if not figure.is_file() or figure.stat().st_size == 0:
                raise SystemExit(f"Missing figure: {figure}")


if __name__ == "__main__":
    main()
