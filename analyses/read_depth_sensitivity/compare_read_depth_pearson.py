#!/usr/bin/env python3
"""Recompute the position-level Pearson panel for GFP_optimized."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


INPUTS = {
    "Donor": "Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads20_GTshift.tsv.gz",
    "Acceptor": "Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads20_AGshift.tsv.gz",
}
CONSTRUCTS = {20: 4675, 50: 3125, 100: 1383}
PREDICTORS = {
    "NNSplice": "NNSplice",
    "Alphagenome-RAW": "AlphaGenome (Raw)",
    "Alphagenome-USAGE": "AlphaGenome (Usage)",
    "GeneSplicer": "GeneSplicer",
    "MaxEntScan": "MaxEntScan",
    "OpenspliceAI": "OpenSpliceAI",
    "PSSM": "PSSM",
    "SpliceAI": "SpliceAI",
    "Spliceator": "Spliceator",
    "Splicefinder": "SpliceFinder",
    "Splicetransformer": "SpliceTransformer",
    "Pangolin-RAW": "Pangolin (Raw)",
    "Pangolin-USAGE": "Pangolin (Usage)",
}
KEYS = ["Site_type", "Coverage", "Predictor"]


def calculate_correlations(data_dir):
    counts = pd.read_csv(data_dir / "BC_reads.tsv", sep="\t", dtype={"BC": str})
    counts = counts.set_index("BC", verify_integrity=True)["reads"]
    results = []
    for site, filename in INPUTS.items():
        path = data_dir / "read_depth_sensitivity" / filename
        columns = ["Sample", "Position", "Splicing"] + [
            f"{site}_{predictor}" for predictor in PREDICTORS
        ]
        positions = pd.read_csv(path, sep="\t", usecols=columns, float_precision="round_trip")
        if positions.duplicated(["Sample", "Position"]).any():
            raise ValueError(f"Duplicate sample-position keys in {path}")
        depth = positions["Sample"].map(counts)
        if depth.isna().any():
            raise ValueError(f"Missing barcode read counts for {path}")
        for minimum, expected in CONSTRUCTS.items():
            cohort = positions.loc[depth >= minimum]
            if cohort["Sample"].nunique() != expected:
                raise ValueError(f"Unexpected construct count for {site} at {minimum} reads")
            usage = cohort["Splicing"].to_numpy(dtype=float)
            for predictor, display_name in PREDICTORS.items():
                score = cohort[f"{site}_{predictor}"].to_numpy(dtype=float)
                keep = np.isfinite(score) & np.isfinite(usage)
                x, y = score[keep], usage[keep]
                if len(x) < 2 or np.ptp(x) == 0 or np.ptp(y) == 0:
                    raise ValueError(f"Undefined Pearson r for {site} {minimum} {predictor}")
                results.append({
                    "Site_type": site,
                    "Coverage": minimum,
                    "Predictor": predictor,
                    "Display_name": display_name,
                    "Correlation": np.corrcoef(x, y)[0, 1],
                    "N_pairs": len(x),
                    "N_excluded": len(cohort) - len(x),
                    "Zero_splicing_pairs": int(np.count_nonzero(y == 0)),
                })
    table = pd.DataFrame(results)
    table["Rank"] = (
        table.groupby(["Site_type", "Coverage"])["Correlation"]
        .rank(method="min", ascending=False)
        .astype(int)
    )
    return table.sort_values(["Site_type", "Coverage", "Rank", "Predictor"])


def validate_reference(table, path):
    expected = pd.read_csv(path, sep="\t").set_index(KEYS, verify_integrity=True).sort_index()
    observed = table.set_index(KEYS, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(observed.index, expected.index)
    np.testing.assert_allclose(
        observed["Correlation"], expected["Correlation"], rtol=0, atol=1e-12
    )
    for column in ("Rank", "N_pairs", "N_excluded", "Zero_splicing_pairs"):
        np.testing.assert_array_equal(observed[column], expected[column])
    return float((observed["Correlation"] - expected["Correlation"]).abs().max())


def save_panel(table, output_dir):
    fig, axes = plt.subplots(1, 2, figsize=(14, 9))
    fig.subplots_adjust(left=0.18, right=0.97, top=0.83, bottom=0.18, wspace=0.70)
    for axis, site in zip(axes, INPUTS):
        rows = table[table["Site_type"] == site]
        order = rows[rows["Coverage"] == 50].sort_values(["Rank", "Predictor"])
        values = (
            rows.pivot(index="Predictor", columns="Coverage", values="Correlation")
            .loc[order["Predictor"], list(CONSTRUCTS)]
            .to_numpy()
        )
        heatmap = axis.imshow(values, cmap="Reds", vmin=0, vmax=1, aspect="auto")
        axis.set_title(f"{site} splice-site scores vs usage", loc="left", pad=18, weight="bold")
        axis.set_xticks(range(len(CONSTRUCTS)), [
            f"≥{minimum} reads\nn = {count:,}" for minimum, count in CONSTRUCTS.items()
        ])
        axis.xaxis.tick_top()
        axis.set_yticks(range(len(order)), order["Display_name"])
        axis.tick_params(which="both", length=0, pad=6)
        for spine in axis.spines.values():
            spine.set_visible(False)
        axis.set_xticks(np.arange(values.shape[1] + 1) - 0.5, minor=True)
        axis.set_yticks(np.arange(values.shape[0] + 1) - 0.5, minor=True)
        axis.grid(which="minor", color="white", linewidth=1.2)
        for (row, column), value in np.ndenumerate(values):
            axis.text(column, row, f"{value:.2f}", ha="center", va="center",
                      color="white" if value > 0.65 else "black")
    legend = fig.add_axes([0.39, 0.086, 0.22, 0.018])
    colorbar = fig.colorbar(heatmap, cax=legend, orientation="horizontal")
    colorbar.set_label("Pearson r")
    rank_grid = table.pivot(index=["Site_type", "Predictor"], columns="Coverage", values="Rank")
    if rank_grid.nunique(axis=1).eq(1).all():
        fig.text(0.04, 0.026, "Predictor rankings were identical across all three read thresholds.")
    for extension in ("pdf", "png"):
        fig.savefig(output_dir / f"Donor_Acceptor_pearson_Scores_vs_usage.{extension}", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path, help="GFP_optimized data directory")
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()

    table = calculate_correlations(args.data_dir)
    reference_path = Path(__file__).with_name("pearson_reference.tsv")
    difference = validate_reference(table, reference_path)
    print(f"PASS: {len(table)} Pearson correlations, ranks and pair counts match "
          f"the archived reference (maximum absolute difference {difference:.3g}).")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output_dir / "Correlation_ranking_all.tsv", sep="\t", index=False)
    save_panel(table, args.output_dir)
    print(f"Panel and table written to {args.output_dir}")


if __name__ == "__main__":
    main()
