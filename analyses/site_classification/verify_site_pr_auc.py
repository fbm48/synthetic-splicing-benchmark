#!/usr/bin/env python3
"""Compare the Supplementary Figure 4B audits with the archived results."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

THRESHOLDS = {Decimal(value) for value in ("0.02", "0.05", "0.10", "0.50")}
TOLERANCE = Decimal("1e-12")
EXACT_FIELDS = ("N", "Positives", "Negatives", "Unique_scores", "Direction", "Status")


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    reference_path = (
        Path(__file__).resolve().parents[1]
        / "read_depth_sensitivity" / "PR_AUC_all_thresholds.tsv"
    )
    reference = {}
    for row in read_tsv(reference_path):
        threshold = Decimal(row["Threshold"])
        if row["Coverage"] == "50" and threshold in THRESHOLDS:
            key = (row["Site_type"], row["Predictor"], threshold)
            if key in reference:
                raise SystemExit(f"Duplicate reference key: {key}")
            reference[key] = row

    for site in ("Donor", "Acceptor"):
        prefix = f"PR_curves_{site.lower()}_002_005_010_050_supplementary_WITH_PANGOLIN"
        rows = read_tsv(args.output_directory / f"{prefix}_PR_AUC_audit.tsv")
        expected = {key for key in reference if key[0] == site}
        seen = set()
        maximum_difference = Decimal(0)

        for row in rows:
            predictor_site, predictor = row["Predictor"].split("_", 1)
            key = (site, predictor, Decimal(row["Threshold"]))
            if predictor_site != site or key in seen or key not in expected:
                raise SystemExit(f"Duplicate or unexpected result key: {key}")
            seen.add(key)
            archived = reference[key]
            for field in EXACT_FIELDS:
                if row[field] != archived[field]:
                    raise SystemExit(f"{key}: {field} differs ({row[field]} vs {archived[field]})")
            observed_auc = Decimal(row["PR_AUC"])
            archived_auc = Decimal(archived["PR_AUC"])
            if not (observed_auc.is_finite() and archived_auc.is_finite()):
                raise SystemExit(f"{key}: PR-AUC must be finite")
            difference = abs(observed_auc - archived_auc)
            if difference > TOLERANCE:
                raise SystemExit(f"{key}: PR-AUC differs by {difference} (limit {TOLERANCE})")
            maximum_difference = max(maximum_difference, difference)

        if len(seen) != 52 or seen != expected:
            raise SystemExit(f"{site}: expected 52 matching predictor–threshold combinations")
        print(f"PASS: {site}, 52 results; maximum absolute PR-AUC difference {maximum_difference}")


if __name__ == "__main__":
    main()
