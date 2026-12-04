#!/usr/bin/env python3
"""Verify the GFP DoE PR-AUC sweep against the archived data."""

import argparse
from decimal import Decimal
from pathlib import Path

from verify_figure_3b import (
    AUDIT_NUMERIC,
    GRID,
    SUMMARY_EXACT,
    compare,
    keyed,
    read_tsv,
    threshold_key,
)


def compare_summary(reference_path, result_path, count, mean_inverse_prevalence):
    reference = read_tsv(reference_path)
    result = read_tsv(result_path)
    if len(reference) != count or len(result) != count or set(reference[0]) != set(result[0]):
        raise SystemExit(f"{result_path.name}: unexpected summary rows or columns")
    fields = set(reference[0])
    return compare(
        keyed(reference, lambda row: row["Predictor"]),
        keyed(result, lambda row: row["Predictor"]),
        fields,
        fields - SUMMARY_EXACT,
        mean_inverse_prevalence,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure_dir", type=Path)
    output = parser.parse_args().figure_dir
    reference = Path(__file__).resolve().parent / "suppl_figure7c_reference"

    mean_inverse_prevalence = {}
    for site in ("Donor", "Acceptor"):
        prefix = f"PR_AUC_vs_threshold_MOH194_{site}Predictors_WITH_PANGOLIN"
        audit_name = f"{prefix}_input_audit.tsv"
        expected_input = read_tsv(reference / audit_name)
        actual_input = read_tsv(output / audit_name)
        for row in actual_input:
            row["Input_file"] = row["Input_file"].replace("\\", "/").rsplit("/", 1)[-1]
        if actual_input != expected_input:
            raise SystemExit(f"{site}: input audit differs")

        threshold_name = f"{prefix}_threshold_audit.tsv"
        expected = read_tsv(reference / threshold_name)
        actual = read_tsv(output / threshold_name)
        if len(expected) != 1300 or len(actual) != 1300 or set(expected[0]) != set(actual[0]):
            raise SystemExit(f"{site}: expected 1,300 threshold rows and archived fields")
        if {threshold_key(row["Threshold"]) for row in expected} != GRID:
            raise SystemExit(f"{site}: unexpected archived threshold grid")

        def threshold_predictor(row):
            return (threshold_key(row["Threshold"]), row["Predictor"])

        fields = set(expected[0]) - {"Predictor", "Threshold"}
        difference = compare(
            keyed(expected, threshold_predictor),
            keyed(actual, threshold_predictor),
            fields,
            AUDIT_NUMERIC,
        )

        terms_by_predictor = {}
        for row in expected:
            if row["Status"] == "VALID":
                terms_by_predictor.setdefault(row["Predictor"], []).append(1 / Decimal(row["Prevalence"]))
        mean_inverse_prevalence.update({
            name: sum(terms) / len(terms) for name, terms in terms_by_predictor.items()
        })

        name = f"{prefix}_summary.tsv"
        summary_difference = compare_summary(
            reference / name, output / name, 13, mean_inverse_prevalence
        )
        for suffix in (".pdf", ".png", "_600dpi.tiff"):
            path = output / f"{prefix}{suffix}"
            if not path.is_file() or path.stat().st_size == 0:
                raise SystemExit(f"Missing figure: {path}")
        print(f"PASS: {site}, 1,300 threshold rows and 13 summaries; "
              f"max PR-AUC difference {difference}, max summary PR-AUC difference {summary_difference}")

    name = "PR_AUC_continuous_MOH194_Donor_Acceptor_WITH_PANGOLIN_combined_summary.tsv"
    difference = compare_summary(reference / name, output / name, 26, mean_inverse_prevalence)
    print(f"PASS: combined summary, 26 rows; max PR-AUC difference {difference}")


if __name__ == "__main__":
    main()
