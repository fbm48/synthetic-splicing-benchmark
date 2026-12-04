#!/usr/bin/env python3
"""Check that panels 23A and 23B agree on their common ROC-AUC results."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

TOLERANCE = Decimal("1e-12")


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def index(rows, fields, count):
    keyed = {tuple(row[field].lower() for field in fields): row for row in rows}
    if len(rows) != count or len(keyed) != count:
        raise SystemExit(f"Expected {count} distinct rows keyed by {fields}")
    return keyed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    output = parser.parse_args().output_directory
    panel_a = output / "AUC_score_type_dispersion_by_predictor_full_sweep"
    panel_b = output / "AUC_score_type_dispersion_fullMean_8strategies"

    sweep = read_tsv(panel_a / "ROC_AUC_threshold_sweep.tsv")
    coverage = read_tsv(panel_b / "ROC_AUC_construct_coverage.tsv")
    if len(sweep) != 10400 or len(coverage) != 10400:
        raise SystemExit("Expected 10,400 threshold rows in each analysis")
    if any(row["N_common_constructs"] != "3125" for row in sweep):
        raise SystemExit("Panel A: expected complete scores for all 3,125 constructs")
    if any(row["N_scored"] != "3125" or row["N_missing_or_nonfinite"] != "0" for row in coverage):
        raise SystemExit("Panel B: expected complete scores for all 3,125 constructs")
    used_a = {round(Decimal(row["Threshold"]), 2) for row in sweep if row["Used_in_mean"] == "TRUE"}
    used_b = {
        round(Decimal(row["Threshold_value"]), 2)
        for row in read_tsv(panel_b / "ROC_AUC_common_valid_thresholds.tsv")
        if row["Used_for_global_mean"] == "TRUE"
    }
    if not used_a or used_a != used_b:
        raise SystemExit("The shared threshold sets differ")

    a = index(read_tsv(panel_a / "ROC_AUC_sweep_deltas_by_predictor.tsv"),
              ("Predictor", "Method"), 104)
    b = index(
        [row for row in read_tsv(panel_b / "AUC_score_type_residuals_by_predictor_threshold.tsv")
         if row["Threshold"] == "Average"],
        ("Predictor_pretty", "Method_pretty"), 104,
    )
    if a.keys() != b.keys():
        raise SystemExit("The predictor–strategy keys differ")
    maximum = Decimal(0)
    for key, row in a.items():
        if int(row["N_thresholds"]) != len(used_a):
            raise SystemExit(f"{key}: unexpected number of thresholds")
        for field_a, field_b in (("Mean_ROC_AUC", "AUC"), ("Delta_ROC_AUC", "Residual_AUC")):
            difference = abs(Decimal(row[field_a]) - Decimal(b[key][field_b]))
            if not difference.is_finite() or difference > TOLERANCE:
                raise SystemExit(f"{key}: {field_a} differs by {difference}")
            maximum = max(maximum, difference)

    print(f"PASS: complete coverage of 3,125 constructs for all 104 combinations")
    print(f"PASS: both panels agree across {len(used_a)} shared thresholds "
          f"(max mean ROC-AUC or delta difference: {maximum})")


if __name__ == "__main__":
    main()
