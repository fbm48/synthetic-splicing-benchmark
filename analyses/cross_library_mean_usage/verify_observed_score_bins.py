#!/usr/bin/env python3
"""Compare the Supplementary Figure 12 observed bins with the reference export."""

import argparse
import csv
import math
from pathlib import Path

KEY = ("Site", "Predictor", "Library", "Bin")
NUMERIC = {"Bin_lower", "Bin_upper", "Median_score", "Observed_mean_usage"}


def read_table(path):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            key = tuple(row[name] for name in KEY)
            if key in rows:
                raise SystemExit(f"{path.name}: duplicate bin {key}")
            rows[key] = row
        return reader.fieldnames, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    out = parser.parse_args().output_dir
    reference = Path(__file__).resolve().parent / "reference" / "observed_score_bins.tsv"
    fields, expected = read_table(reference)
    columns, actual = read_table(out / reference.name)
    if columns != fields or actual.keys() != expected.keys() or len(expected) != 936:
        raise SystemExit("Observed score bins differ in schema, count or keys")

    max_error = 0.0
    for key, row in expected.items():
        for field in fields:
            value, target = actual[key][field], row[field]
            if value == target:
                continue
            if field in NUMERIC and value not in ("NA", "") and target not in ("NA", ""):
                match = math.isclose(float(value), float(target), rel_tol=1e-12, abs_tol=1e-12)
                if match:
                    max_error = max(max_error, abs(float(value) - float(target)))
                    continue
            raise SystemExit(f"{key}, {field}: got {value!r}, expected {target!r}")
    for stem in ("Donor", "Acceptor", "Combined"):
        for ext in ("pdf", "png"):
            path = out / f"{stem}_GFP3125_DoE_ORFeome_mean_usage_binned.{ext}"
            if not path.is_file() or path.stat().st_size == 0:
                raise SystemExit(f"Missing figure: {path}")
    print(f"PASS: {len(expected)} bins; exact counts; max numeric difference {max_error:.3g}")


if __name__ == "__main__":
    main()
