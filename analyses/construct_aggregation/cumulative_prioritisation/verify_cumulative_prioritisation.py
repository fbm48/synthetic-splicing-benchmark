#!/usr/bin/env python3
"""Recalculate plotted cumulative means from the construct-score matrix."""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

PANELS = {
    "5E": ("AlphaGenome (Raw) | GeomPaired", "AlphaGenome_RAW_GeomPaired"),
    "24A": ("Pangolin (Raw) | GeomPaired", "Pangolin_RAW_GeomPaired"),
    "24B": ("SpliceTransformer | ArithmPaired", "SpliceTransformer_ArithmPaired"),
}
MINIMUM_SUBSET_SIZE = 10


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_number(observed, expected, label):
    if not math.isclose(float(observed), expected, rel_tol=1e-12, abs_tol=1e-12):
        raise SystemExit(f"{label}: expected {expected}, got {observed}")


def verify_panel(panel, score_column, stem, constructs, output):
    groups = defaultdict(list)
    for row in constructs:
        score, splicing = float(row[score_column]), float(row["Splicing"])
        if not math.isfinite(score) or score < 0 or not 0 <= splicing <= 1:
            raise SystemExit(f"Figure {panel}: invalid score or splicing")
        groups[score].append(splicing)

    thresholds = read_tsv(output / f"density_full_tile_{stem}_thresholds.tsv")
    if len(thresholds) != len(groups):
        raise SystemExit(f"Figure {panel}: unexpected number of score thresholds")

    count = 0
    total = 0.0
    for row, (score, fractions) in zip(thresholds, sorted(groups.items())):
        count += len(fractions)
        total += math.fsum(fractions)
        if int(row["Added"]) != len(fractions) or int(row["Bin"]) != count:
            raise SystemExit(f"Figure {panel}: cumulative counts differ at {score}")
        check_number(row["Score"], score, f"Figure {panel}: score")
        check_number(row["Avg_Splicing"], total / count, f"Figure {panel}: cumulative mean at {score}")

    # Use the first minimum in the reported order, which is ascending score.
    best = min((row for row in thresholds if int(row["Bin"]) >= MINIMUM_SUBSET_SIZE),
               key=lambda row: float(row["Avg_Splicing"]))
    summary_rows = read_tsv(output / f"density_full_tile_{stem}_summary.tsv")
    if len(summary_rows) != 1:
        raise SystemExit(f"Figure {panel}: expected one summary row")
    summary = summary_rows[0]
    if (summary["Score_column"] != score_column or int(summary["N_constructs"]) != count
            or int(summary["Minimum_subset_size"]) != MINIMUM_SUBSET_SIZE
            or int(summary["N_at_minimum"]) != int(best["Bin"])):
        raise SystemExit(f"Figure {panel}: summary identifiers or counts differ")
    minimum = float(best["Avg_Splicing"])
    check_number(summary["Minimum_average_splicing"], minimum, f"Figure {panel}: minimum")
    check_number(summary["Score_threshold"], float(best["Score"]), f"Figure {panel}: minimum score")
    check_number(summary["Global_average_splicing"], total / count, f"Figure {panel}: overall mean")
    if panel == "5E" and f"{minimum:.2%}" != "0.48%":
        raise SystemExit(f"Figure 5E: expected the manuscript minimum of 0.48%, got {minimum:.2%}")
    print(f"PASS: Figure {panel}, {len(groups)} thresholds; minimum {minimum:.4%} at N={best['Bin']}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wide_table", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    constructs = read_tsv(args.wide_table)
    ids = {row["Sample"] for row in constructs}
    if len(constructs) != 3125 or len(ids) != 3125 or "" in ids:
        raise SystemExit("Expected 3,125 uniquely identified GFP_optimized constructs")
    for panel, (score_column, stem) in PANELS.items():
        verify_panel(panel, score_column, stem, constructs, args.output_directory)


if __name__ == "__main__":
    main()
