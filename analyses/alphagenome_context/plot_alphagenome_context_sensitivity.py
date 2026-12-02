#!/usr/bin/env python3
"""Plot AlphaGenome RAW context sensitivity using precomputed audited tables."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter, MultipleLocator
import numpy as np
import pandas as pd
from PIL import Image


CONTEXTS = [16384, 131072, 524288, 1048576]
CONTEXT_LABELS = {
    16384: "16,384",
    131072: "131,072",
    524288: "524,288",
    1048576: "1,048,576",
}
COLORS = {
    16384: "#56B4E9",
    131072: "#009E73",
    524288: "#E69F00",
    1048576: "#7B3294",
}
SITES = ["DONOR", "ACCEPTOR"]
SITE_LABELS = {"DONOR": "Donor", "ACCEPTOR": "Acceptor"}
FIXED_THRESHOLDS = [0.02, 0.05, 0.10, 0.50]
FIGSIZE = (7.1, 6.0)
RASTER_DPI = 600
EXPECTED_RASTER_SIZE = (
    round(FIGSIZE[0] * RASTER_DPI),
    round(FIGSIZE[1] * RASTER_DPI),
)


def load_tables(input_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fixed = pd.read_csv(
        input_dir / "AlphaGenome_context_fixed_threshold_metrics_RAW.tsv", sep="\t"
    )
    continuous = pd.read_csv(
        input_dir / "AlphaGenome_context_PR_AUC_by_threshold_RAW.tsv", sep="\t"
    )
    required = {
        "site_type", "context_nt", "threshold", "n_positive", "n_negative",
        "prevalence", "pr_auc", "score_direction", "score_reversed",
    }
    if not required.issubset(continuous.columns):
        raise ValueError("Continuous table lacks required columns")
    if not (required | {"roc_auc"}).issubset(fixed.columns):
        raise ValueError("Fixed-threshold table lacks required columns")
    for name, table, expected_rows in (
        ("fixed", fixed, 2 * 4 * 4),
        ("continuous", continuous, 2 * 4 * 101),
    ):
        if len(table) != expected_rows:
            raise ValueError(f"Unexpected {name} row count: {len(table)}")
        if set(table["site_type"]) != set(SITES):
            raise ValueError(f"Unexpected site types in {name}")
        if set(table["context_nt"]) != set(CONTEXTS):
            raise ValueError(f"Unexpected contexts in {name}")
        if table.duplicated(["site_type", "context_nt", "threshold"]).any():
            raise ValueError(f"Duplicate metric keys in {name}")
        if (table["score_direction"] != "higher_score_is_positive").any():
            raise ValueError(f"Unexpected score direction in {name}")
        reversed_values = table["score_reversed"]
        if reversed_values.dtype != bool:
            normalized = reversed_values.astype(str).str.strip().str.lower()
            if not normalized.isin({"true", "false"}).all():
                raise ValueError(f"Invalid score_reversed values in {name}")
            reversed_values = normalized.map({"true": True, "false": False})
        if reversed_values.any():
            raise ValueError(f"A reversed score was found in {name}")
    return fixed, continuous


def style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#4D4D4D")
    ax.spines["bottom"].set_color("#4D4D4D")
    ax.tick_params(colors="#333333", width=0.8, length=4)
    ax.grid(axis="y", color="#E6E6E6", linewidth=0.8)
    ax.set_axisbelow(True)


def panel_label(fig: plt.Figure, ax: plt.Axes, letter: str) -> None:
    box = ax.get_position()
    fig.text(
        box.x0 - 0.067, box.y1 + 0.018, letter,
        fontsize=11, fontweight="bold", ha="left", va="bottom",
    )


def make_figure(fixed: pd.DataFrame, continuous: pd.DataFrame) -> plt.Figure:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.labelsize": 9,
        "axes.titlesize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    fig = plt.figure(figsize=FIGSIZE, constrained_layout=False)
    grid = fig.add_gridspec(
        2, 2, left=0.105, right=0.985, bottom=0.095, top=0.895,
        hspace=0.48, wspace=0.27, height_ratios=[1.0, 1.25],
    )
    axes = [[fig.add_subplot(grid[row, col]) for col in range(2)] for row in range(2)]

    for col, site in enumerate(SITES):
        ax = axes[0][col]
        site_data = fixed[fixed["site_type"] == site]
        for context in CONTEXTS:
            values = (
                site_data[site_data["context_nt"] == context]
                .set_index("threshold")
                .loc[FIXED_THRESHOLDS]
            )
            ax.plot(
                range(len(FIXED_THRESHOLDS)), values["roc_auc"],
                color=COLORS[context], marker="o", markersize=4.2, linewidth=1.7,
            )
        ax.set_xticks(range(4), [">2%", ">5%", ">10%", ">50%"])
        ax.set_ylim(0.50, 1.005)
        ax.yaxis.set_major_locator(MultipleLocator(0.10))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_title(SITE_LABELS[site], pad=8, fontweight="bold")
        ax.set_xlabel("Minimum splice-site usage defining positives")
        if col == 0:
            ax.set_ylabel("ROC-AUC")
        style_axis(ax)

    valid_pr = continuous["pr_auc"].dropna()
    pr_upper = min(1.0, max(0.10, np.ceil((valid_pr.max() * 1.05) / 0.10) * 0.10))
    for col, site in enumerate(SITES):
        ax = axes[1][col]
        site_data = continuous[continuous["site_type"] == site]
        for context in CONTEXTS:
            values = site_data[site_data["context_nt"] == context].sort_values("threshold")
            ax.plot(
                values["threshold"], values["pr_auc"],
                color=COLORS[context], linewidth=1.8,
            )
        ax.set_xlim(0, 1.00)
        ax.set_ylim(0, pr_upper)
        ax.xaxis.set_major_locator(MultipleLocator(0.20))
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
        ax.yaxis.set_major_locator(MultipleLocator(0.10))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_title(SITE_LABELS[site], pad=8, fontweight="bold")
        ax.set_xlabel("Splice-site usage threshold")
        if col == 0:
            ax.set_ylabel("PR-AUC")
        style_axis(ax)

    panel_label(fig, axes[0][0], "A")
    panel_label(fig, axes[1][0], "B")
    handles = [
        Line2D(
            [0], [0], color=COLORS[context], marker="o", markersize=5,
            linewidth=1.8, label=CONTEXT_LABELS[context],
        )
        for context in CONTEXTS
    ]
    fig.text(0.445, 0.955, "AlphaGenome context (nt)", fontsize=8.5, ha="right", va="center")
    fig.legend(
        handles=handles, ncol=4, frameon=False, loc="upper center",
        bbox_to_anchor=(0.72, 0.977), handlelength=2.0, columnspacing=0.9,
    )
    return fig


def validate_raster(path: Path) -> None:
    with Image.open(path) as image:
        if image.size != EXPECTED_RASTER_SIZE:
            raise RuntimeError(f"Unexpected raster dimensions for {path}: {image.size}")
        image.load()


def validate_pdf(path: Path) -> None:
    content = path.read_bytes()
    if not content.startswith(b"%PDF-") or b"%%EOF" not in content[-1024:]:
        raise RuntimeError(f"Incomplete PDF output: {path}")


def save_outputs(fig: plt.Figure, output_dir: Path) -> None:
    stem = output_dir / "AlphaGenome_context_model_performance_RAW"
    temporary = {
        ".png": output_dir / f".{stem.name}.tmp.png",
        ".pdf": output_dir / f".{stem.name}.tmp.pdf",
        ".tiff": output_dir / f".{stem.name}.tmp.tiff",
    }
    try:
        fig.savefig(temporary[".png"], dpi=RASTER_DPI, facecolor="white")
        validate_raster(temporary[".png"])
        fig.savefig(
            temporary[".pdf"], facecolor="white",
            metadata={"CreationDate": None, "ModDate": None},
        )
        validate_pdf(temporary[".pdf"])
        fig.savefig(
            temporary[".tiff"], dpi=RASTER_DPI, facecolor="white",
            pil_kwargs={"compression": "tiff_lzw"},
        )
        validate_raster(temporary[".tiff"])
        for suffix, path in temporary.items():
            os.replace(path, stem.with_suffix(suffix))
    finally:
        for path in temporary.values():
            path.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("output_dir", type=Path, nargs="?", default=None)
    args = parser.parse_args()
    output_dir = args.output_dir or args.input_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    fixed, continuous = load_tables(args.input_dir)
    figure = make_figure(fixed, continuous)
    save_outputs(figure, output_dir)
    plt.close(figure)
    print(f"PASS: figures written to {output_dir}")


if __name__ == "__main__":
    main()
