#!/usr/bin/env python3
"""Verify the GFP DoE precision-recall audits against the original tables."""

import argparse
import csv
from decimal import Decimal
from pathlib import Path


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def compare_pr_auc(actual_file, expected_file):
    header, actual = read_tsv(actual_file)
    expected_header, expected = read_tsv(expected_file)
    if header != expected_header or len(actual) != 52 or len(expected) != 52:
        raise SystemExit(f"{actual_file.name}: expected 52 rows and the archived columns")

    tolerance = Decimal("1e-12")
    max_difference = Decimal(0)
    for line, (result, ref) in enumerate(zip(actual, expected), start=2):
        for column in header:
            got, want = result[column], ref[column]
            if column in {"Prevalence", "PR_AUC", "Fold_over_prevalence"}:
                diff = abs(Decimal(got) - Decimal(want))
                limit = tolerance
                if column == "Fold_over_prevalence":
                    limit /= Decimal(ref["Prevalence"])
                if diff.is_finite() and diff <= limit:
                    if column == "PR_AUC":
                        max_difference = max(max_difference, diff)
                    continue
            elif got == want:
                continue
            raise SystemExit(f"{actual_file.name}:{line}: {column}: got {got!r}, expected {want!r}")
    print(f"PASS: {actual_file.name} (52 rows; max PR-AUC difference {max_difference})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure_dir", type=Path)
    args = parser.parse_args()

    reference = Path(__file__).resolve().parent / "suppl_figure7b_reference"
    for site in ("donor", "acceptor"):
        prefix = f"PR_curves_MOH194_{site}_002_005_010_050_supplementary_WITH_PANGOLIN"
        name = f"{prefix}_input_audit.tsv"
        if read_tsv(args.figure_dir / name) != read_tsv(reference / name):
            raise SystemExit(f"{name}: input audit differs")
        print(f"PASS: {name}")

        name = f"{prefix}_PR_AUC_audit.tsv"
        compare_pr_auc(args.figure_dir / name, reference / name)
        for extension in ("pdf", "png", "tiff"):
            figure = args.figure_dir / f"{prefix}.{extension}"
            if not figure.is_file() or figure.stat().st_size == 0:
                raise SystemExit(f"Missing figure: {figure}")


if __name__ == "__main__":
    main()
