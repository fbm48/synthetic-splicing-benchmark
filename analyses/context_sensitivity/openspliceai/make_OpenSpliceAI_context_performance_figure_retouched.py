#!/usr/bin/env python3
"""Generate the OpenSpliceAI model-context performance supplementary figure."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter, MultipleLocator
import pandas as pd
from PIL import Image


CONTEXTS = [80, 400, 2000, 10000]
FIGSIZE = (7.1, 6.0)
RASTER_DPI = 600
EXPECTED_RASTER_SIZE = (
    round(FIGSIZE[0] * RASTER_DPI),
    round(FIGSIZE[1] * RASTER_DPI),
)
CONTEXT_LABELS = {80: "80", 400: "400", 2000: "2,000", 10000: "10,000"}
COLORS = {
    80: "#56B4E9",
    400: "#009E73",
    2000: "#E69F00",
    10000: "#7B3294",
}
SITE_ORDER = ["DONOR", "ACCEPTOR"]
SITE_LABELS = {"DONOR": "Donor", "ACCEPTOR": "Acceptor"}


def load_inputs(input_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    fixed = pd.read_csv(
        input_dir / "OpenSpliceAI_context_fixed_threshold_metrics.tsv", sep="\t"
    )
    continuous = pd.read_csv(
        input_dir / "OpenSpliceAI_context_PR_AUC_by_threshold.tsv", sep="\t"
    )

    expected_fixed = {
        "site_type", "context_nt", "threshold", "pearson_score_vs_usage",
        "roc_auc", "pr_auc",
    }
    expected_continuous = {"site_type", "context_nt", "threshold", "pr_auc"}
    if not expected_fixed.issubset(fixed.columns):
        raise ValueError("Fixed-threshold metrics table is missing required columns")
    if not expected_continuous.issubset(continuous.columns):
        raise ValueError("Continuous PR-AUC table is missing required columns")
    if set(fixed["site_type"]) != set(SITE_ORDER):
        raise ValueError("Unexpected site types in fixed-threshold metrics")
    if set(continuous["site_type"]) != set(SITE_ORDER):
        raise ValueError("Unexpected site types in continuous PR-AUC metrics")
    if set(fixed["context_nt"]) != set(CONTEXTS):
        raise ValueError("Unexpected contexts in fixed-threshold metrics")
    if set(continuous["context_nt"]) != set(CONTEXTS):
        raise ValueError("Unexpected contexts in continuous PR-AUC metrics")
    return fixed, continuous


def style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#4D4D4D")
    ax.spines["bottom"].set_color("#4D4D4D")
    ax.tick_params(colors="#333333", width=0.8, length=4)
    ax.grid(axis="y", color="#E6E6E6", linewidth=0.8)
    ax.set_axisbelow(True)


def make_figure(fixed: pd.DataFrame, continuous: pd.DataFrame) -> plt.Figure:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.labelsize": 9,
            "axes.titlesize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig = plt.figure(figsize=FIGSIZE, constrained_layout=False)
    gs = fig.add_gridspec(
        2,
        2,
        left=0.105,
        right=0.985,
        bottom=0.095,
        top=0.895,
        hspace=0.48,
        wspace=0.27,
        height_ratios=[1.0, 1.25],
    )
    axes = [[fig.add_subplot(gs[r, c]) for c in range(2)] for r in range(2)]

    # ROC-AUC at the four predefined usage thresholds.
    fixed_thresholds = [0.02, 0.05, 0.10, 0.50]
    for col, site in enumerate(SITE_ORDER):
        ax = axes[0][col]
        z = fixed[fixed["site_type"] == site]
        for ctx in CONTEXTS:
            q = z[z["context_nt"] == ctx].set_index("threshold").loc[fixed_thresholds]
            ax.plot(
                range(len(fixed_thresholds)),
                q["roc_auc"],
                color=COLORS[ctx],
                marker="o",
                markersize=4.2,
                linewidth=1.7,
            )
        ax.set_xticks(range(len(fixed_thresholds)), [">2%", ">5%", ">10%", ">50%"])
        ax.set_ylim(0.90, 1.005)
        ax.yaxis.set_major_locator(MultipleLocator(0.02))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_title(SITE_LABELS[site], pad=8, fontweight="bold")
        ax.set_xlabel("Splice-site usage threshold")
        if col == 0:
            ax.set_ylabel("ROC-AUC")
        style_axis(ax)

    # PR-AUC across the continuous usage-threshold range.
    for col, site in enumerate(SITE_ORDER):
        ax = axes[1][col]
        z = continuous[continuous["site_type"] == site]
        for ctx in CONTEXTS:
            q = z[z["context_nt"] == ctx].sort_values("threshold")
            ax.plot(q["threshold"], q["pr_auc"], color=COLORS[ctx], linewidth=1.8)
        ax.set_xlim(0, 1.00)
        ax.set_ylim(0, 0.60)
        ax.xaxis.set_major_locator(MultipleLocator(0.20))
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
        ax.yaxis.set_major_locator(MultipleLocator(0.10))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.set_title(SITE_LABELS[site], pad=8, fontweight="bold")
        ax.set_xlabel("Splice-site usage threshold")
        if col == 0:
            ax.set_ylabel("PR-AUC")
        style_axis(ax)

    handles = [
        Line2D([0], [0], color=COLORS[c], marker="o", markersize=5,
               linewidth=1.8, label=CONTEXT_LABELS[c])
        for c in CONTEXTS
    ]
    fig.text(
        0.545,
        0.955,
        "OpenSpliceAI context (nt)",
        fontsize=8.5,
        ha="right",
        va="center",
    )
    fig.legend(
        handles=handles,
        ncol=4,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.77, 0.977),
        handlelength=2.0,
        columnspacing=1.1,
    )
    return fig


def validate_raster(path: Path) -> None:
    """Force a full decode so truncated PNG/TIFF files cannot pass silently."""
    with Image.open(path) as image:
        if image.size != EXPECTED_RASTER_SIZE:
            raise RuntimeError(f"Unexpected raster dimensions for {path}: {image.size}")
        image.load()


def validate_pdf(path: Path) -> None:
    """Perform dependency-free structural checks on the single-page PDF."""
    content = path.read_bytes()
    if not content.startswith(b"%PDF-") or b"%%EOF" not in content[-1024:]:
        raise RuntimeError(f"Incomplete PDF output: {path}")


def save_outputs(fig: plt.Figure, stem: Path) -> None:
    """Write, fully validate, and atomically install each deliverable."""
    outputs = {
        ".png": stem.parent / f".{stem.name}.tmp.png",
        ".pdf": stem.parent / f".{stem.name}.tmp.pdf",
        ".tiff": stem.parent / f".{stem.name}.tmp.tiff",
    }
    try:
        fig.savefig(outputs[".png"], dpi=RASTER_DPI, facecolor="white")
        validate_raster(outputs[".png"])

        fig.savefig(
            outputs[".pdf"],
            facecolor="white",
            metadata={"CreationDate": None, "ModDate": None},
        )
        validate_pdf(outputs[".pdf"])

        fig.savefig(
            outputs[".tiff"], dpi=RASTER_DPI, facecolor="white",
            pil_kwargs={"compression": "tiff_lzw"},
        )
        validate_raster(outputs[".tiff"])

        for suffix, temporary in outputs.items():
            os.replace(temporary, stem.with_suffix(suffix))
    finally:
        for temporary in outputs.values():
            temporary.unlink(missing_ok=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("output_dir", type=Path, nargs="?", default=None)
    args = parser.parse_args()
    output_dir = args.output_dir or args.input_dir / "Retouched_figure"
    output_dir.mkdir(parents=True, exist_ok=True)

    fixed, continuous = load_inputs(args.input_dir)
    fig = make_figure(fixed, continuous)
    stem = output_dir / "OpenSpliceAI_context_model_performance"
    save_outputs(fig, stem)
    plt.close(fig)
    print(f"Saved: {stem}.png")
    print(f"Saved: {stem}.pdf")
    print(f"Saved: {stem}.tiff")


if __name__ == "__main__":
    main()
