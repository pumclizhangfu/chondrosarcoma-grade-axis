#!/usr/bin/env python3
"""Render Gate 5's 113 workflows using Xu et al. 2026 Figure 5A grammar.

The published panel contains a four-column annotated AUC heatmap and a separate
horizontal merged-AUC bar column. Here the four columns are prespecified,
consecutive blocks of five outer repeats (R01-R05, ..., R16-R20); the bar column
is the locked patient-averaged repeated-OOF AUROC. No workflow is selected or
highlighted by the plotting code.
"""

from __future__ import annotations

import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = PROJECT_ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


MM_TO_INCH = 1 / 25.4
COHORT_STRIP = ["#62C7C3", "#78B95B", "#B979A7", "#F0CF62"]
AUC_CMAP = LinearSegmentedColormap.from_list(
    "xu_fig5a_auc",
    ["#2C7FB8", "#F5F5F5", "#D6604D"],
    N=256,
)
BAR_BLUE = "#377EB8"
GRID_WHITE = "#FFFFFF"
TEXT = "#111111"


def main() -> None:
    repeat_path = PROJECT_ROOT / "results" / "gate5_full_benchmark" / "gate5_113_repeat_auc_matrix.tsv"
    performance_path = (
        PROJECT_ROOT
        / "results"
        / "gate5_full_benchmark"
        / "gate5_113_workflow_performance_with_ci.tsv"
    )
    output_root = PROJECT_ROOT / "figures" / "gate5" / "published_template_wave1"
    source_root = PROJECT_ROOT / "results" / "figure_template_audit" / "wave1_sources"
    output_root.mkdir(parents=True, exist_ok=True)
    source_root.mkdir(parents=True, exist_ok=True)

    repeats = pd.read_csv(repeat_path, sep="\t")
    performance = pd.read_csv(performance_path, sep="\t")
    frame = performance[["rank", "workflow_id", "reference_equivalent_label", "auc"]].merge(
        repeats.drop(columns=["reference_equivalent_label"]),
        on="workflow_id",
        how="left",
        validate="one_to_one",
    )
    frame = frame.sort_values("rank", kind="stable").reset_index(drop=True)

    repeat_blocks = {
        "R01-R05": [f"R{i:02d}" for i in range(1, 6)],
        "R06-R10": [f"R{i:02d}" for i in range(6, 11)],
        "R11-R15": [f"R{i:02d}" for i in range(11, 16)],
        "R16-R20": [f"R{i:02d}" for i in range(16, 21)],
    }
    for block, columns in repeat_blocks.items():
        frame[block] = frame[columns].mean(axis=1, skipna=True)

    block_names = list(repeat_blocks)
    source_columns = [
        "rank",
        "workflow_id",
        "reference_equivalent_label",
        *block_names,
        "auc",
    ]
    frame[source_columns].rename(columns={"auc": "Merged AUC"}).to_csv(
        source_root / "G5_F13_Xu2026_Fig5A_113_workflow_source.tsv",
        sep="\t",
        index=False,
    )

    n_rows = len(frame)
    figure = plt.figure(figsize=(85 * MM_TO_INCH, 230 * MM_TO_INCH), facecolor="white")
    heat_axis = figure.add_axes([0.46, 0.045, 0.29, 0.91])
    bar_axis = figure.add_axes([0.755, 0.045, 0.225, 0.91], sharey=heat_axis)
    strip_axis = figure.add_axes([0.46, 0.958, 0.29, 0.018])
    color_axis = figure.add_axes([0.46, 0.012, 0.29, 0.010])

    values = frame[block_names].to_numpy(dtype=float)
    norm = Normalize(vmin=0.50, vmax=0.90, clip=True)
    heat_axis.imshow(
        values,
        aspect="auto",
        interpolation="none",
        cmap=AUC_CMAP,
        norm=norm,
        origin="upper",
    )

    heat_axis.set_xticks(np.arange(len(block_names)))
    heat_axis.set_xticklabels(block_names, fontsize=3.4, fontweight="bold", rotation=90)
    heat_axis.xaxis.tick_top()
    heat_axis.tick_params(axis="x", length=0, pad=1.5)
    heat_axis.set_yticks(np.arange(n_rows))
    heat_axis.set_yticklabels(frame["reference_equivalent_label"], fontsize=3.25, fontweight="bold")
    heat_axis.tick_params(axis="y", length=0, pad=1.5)
    heat_axis.set_xticks(np.arange(-0.5, len(block_names), 1), minor=True)
    heat_axis.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    heat_axis.grid(which="minor", color=GRID_WHITE, linewidth=0.28)
    heat_axis.tick_params(which="minor", bottom=False, left=False)
    for spine in heat_axis.spines.values():
        spine.set_visible(False)

    for row in range(n_rows):
        for column in range(len(block_names)):
            value = values[row, column]
            if np.isfinite(value):
                heat_axis.text(
                    column,
                    row,
                    f"{value:.3f}",
                    ha="center",
                    va="center",
                    fontsize=2.65,
                    fontweight="bold",
                    color=TEXT,
                )

    y = np.arange(n_rows)
    merged = frame["auc"].to_numpy(dtype=float)
    bar_axis.barh(y, merged, height=0.82, color=BAR_BLUE, edgecolor=GRID_WHITE, linewidth=0.25)
    bar_axis.set_xlim(0, 1)
    bar_axis.set_ylim(n_rows - 0.5, -0.5)
    bar_axis.set_xticks([0, 0.5, 1.0])
    bar_axis.set_xticklabels(["0", "0.5", "1"], fontsize=3.4)
    bar_axis.set_title("Merged AUC", fontsize=4.2, fontweight="bold", pad=4)
    bar_axis.tick_params(axis="y", left=False, labelleft=False)
    bar_axis.tick_params(axis="x", width=0.45, length=1.8, pad=1)
    bar_axis.spines["top"].set_visible(False)
    bar_axis.spines["right"].set_visible(False)
    bar_axis.spines["left"].set_visible(False)
    bar_axis.spines["bottom"].set_linewidth(0.45)
    for row, value in enumerate(merged):
        if np.isfinite(value):
            bar_axis.text(
                max(value - 0.015, 0.02),
                row,
                f"{value:.3f}",
                ha="right",
                va="center",
                fontsize=2.8,
                fontweight="bold",
                color="white" if value >= 0.58 else TEXT,
            )

    strip_axis.set_xlim(0, len(block_names))
    strip_axis.set_ylim(0, 1)
    for column, color in enumerate(COHORT_STRIP):
        strip_axis.add_patch(
            Rectangle(
                (column + 0.04, 0.08),
                0.92,
                0.84,
                facecolor=color,
                edgecolor="white",
                linewidth=0.35,
            )
        )
    strip_axis.axis("off")

    scalar = matplotlib.cm.ScalarMappable(norm=norm, cmap=AUC_CMAP)
    colorbar = figure.colorbar(scalar, cax=color_axis, orientation="horizontal")
    colorbar.set_ticks([0.5, 0.7, 0.9])
    colorbar.set_ticklabels(["0.5", "0.7", "0.9"])
    colorbar.ax.tick_params(labelsize=3.1, length=1.2, width=0.4, pad=0.5)
    colorbar.outline.set_linewidth(0.35)
    colorbar.set_label("AUC", fontsize=3.5, fontweight="bold", labelpad=-11, x=-0.12)

    output_base = output_root / "G5_F13_113_workflow_Xu2026_Fig5A"
    figure.savefig(output_base.with_suffix(".pdf"), facecolor="white")
    figure.savefig(output_base.with_suffix(".png"), dpi=600, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    main()
