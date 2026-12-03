#!/usr/bin/env python3
"""Compare Figure 3B outputs with the archived 50-read results."""
import argparse
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

from verify_site_pr_auc import read_tsv

TOLERANCE = Decimal("1e-12")
SCRIPTS = Path(__file__).resolve().parent
GRID = {Decimal(i) / 100 for i in range(100)}
AUDIT_NUMERIC = {"PR_AUC", "Prevalence", "Fold_over_prevalence"}
SUMMARY_EXACT = {"Site_type", "Predictor", "Display_name", "N",
                 "Valid_thresholds_0_to_0.99", "Status", "Reason"}


def threshold_key(value):
    threshold = Decimal(value)
    rounded = round(threshold, 2)
    if rounded not in GRID or abs(threshold - rounded) > TOLERANCE:
        raise SystemExit(f"Threshold outside the expected grid: {value}")
    return rounded


def keyed(rows, key):
    index = {}
    for row in rows:
        value = key(row)
        if value in index:
            raise SystemExit(f"Duplicate key: {value}")
        index[value] = row
    return index


def compare(reference, result, columns, numeric, mean_inverse_prevalence=None):
    if reference.keys() != result.keys():
        raise SystemExit("Result keys differ from the reference")
    maximum_auc = Decimal(0)
    for key, archived in reference.items():
        observed = result[key]
        for field in columns:
            a, b = archived[field], observed[field]
            if a == b:
                continue
            if field not in numeric or a in {"NA", ""} or b in {"NA", ""}:
                raise SystemExit(f"{key}: {field} differs ({a!r} vs {b!r})")
            a, b = Decimal(a), Decimal(b)
            if not (a.is_finite() and b.is_finite()):
                raise SystemExit(f"{key}: non-finite {field}")
            difference = abs(a - b)
            scale = max(1, abs(a), abs(b))
            if field == "Fold_over_prevalence":
                scale = max(scale, 1 / Decimal(archived["Prevalence"]))
            elif field == "Mean_fold_over_prevalence":
                scale = max(scale, mean_inverse_prevalence[key])
            if difference > TOLERANCE * scale:
                raise SystemExit(f"{key}: {field} differs by {difference} (limit {TOLERANCE * scale})")
            if field == "PR_AUC" or field.startswith("PR_AUC_"):
                maximum_auc = max(maximum_auc, difference)
    return maximum_auc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    outdir = parser.parse_args().output_directory
    archived = read_tsv(SCRIPTS.parent / "read_depth_sensitivity" / "PR_AUC_all_thresholds.tsv")
    refdir = SCRIPTS / "figure_3b_reference"

    for site in ("Donor", "Acceptor"):
        prefix = f"PR_AUC_vs_threshold_{site}Predictors_WITH_PANGOLIN"
        input_name = f"{prefix}_input_audit.tsv"
        expected_input = read_tsv(refdir / input_name)
        actual_input = read_tsv(outdir / input_name)
        for row in actual_input:
            row["Input_file"] = row["Input_file"].replace("\\", "/").rsplit("/", 1)[-1]
        if actual_input != expected_input:
            raise SystemExit(f"{site}: input audit differs")

        threshold_rows = [row for row in archived
                          if row["Coverage"] == "50" and row["Site_type"] == site]
        observed_rows = read_tsv(outdir / f"{prefix}_threshold_audit.tsv")
        if len(threshold_rows) != 1300 or {threshold_key(row["Threshold"]) for row in threshold_rows} != GRID:
            raise SystemExit(f"{site}: unexpected archived threshold grid")
        reference = keyed(threshold_rows, lambda row: (threshold_key(row["Threshold"]), row["Predictor"]))
        regenerated = keyed(observed_rows, lambda row: (
            threshold_key(row["Threshold"]), row["Predictor"].removeprefix(f"{site}_")
        ))
        if len(observed_rows) != 1300:
            raise SystemExit(f"{site}: expected 1,300 result rows")
        fields = set(observed_rows[0]) - {"Predictor", "Threshold"}
        expected_fields = set(threshold_rows[0]) - {
            "Site_type", "Coverage", "Predictor", "Threshold", "Common_valid_threshold"
        }
        if fields != expected_fields:
            raise SystemExit(f"{site}: unexpected audit columns")
        difference = compare(reference, regenerated, fields, AUDIT_NUMERIC)

        inverse_prevalences = defaultdict(list)
        for row in threshold_rows:
            if row["Status"] == "VALID":
                predictor_name = f"{site}_{row['Predictor']}"
                inverse_prevalences[predictor_name].append(1 / Decimal(row["Prevalence"]))
        mean_inverse_prevalence = {
            name: sum(values) / len(values) for name, values in inverse_prevalences.items()
        }

        summary_name = f"{prefix}_summary.tsv"
        summary = read_tsv(refdir / summary_name)
        observed_summary = read_tsv(outdir / summary_name)
        fields = set(summary[0])
        if len(summary) != 13 or not observed_summary or set(observed_summary[0]) != fields:
            raise SystemExit(f"{site}: unexpected summary schema")
        predictor = lambda row: row["Predictor"]
        summary_difference = compare(
            keyed(summary, predictor), keyed(observed_summary, predictor), fields,
            fields - SUMMARY_EXACT, mean_inverse_prevalence
        )
        print(f"PASS: {site}, 1,300 threshold rows and 13 predictor summaries; "
              f"max PR-AUC difference {difference}, max summary PR-AUC difference {summary_difference}")


if __name__ == "__main__":
    main()
