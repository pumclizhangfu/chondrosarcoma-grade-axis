#!/usr/bin/env python3
"""Render the Wave64 paired CHROME supplementary candidate from locked prototypes."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave64_mplcache")

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "DejaVu Sans",
    "font.size": 6.2,
    "axes.linewidth": 0.55,
    "xtick.major.width": 0.50,
    "ytick.major.width": 0.50,
    "xtick.major.size": 2.3,
    "ytick.major.size": 2.3,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FixedFormatter
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "results/wave64_chrome_paired_analysis"
OUT = ROOT / "figures/jtm_supplement_wave64_chrome_candidate"
PANELS = OUT / "panels"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)

PAPER = "#FFFFFF"
INK = "#202020"
MID_INK = "#4A4A4A"
RULE = "#D9D9D9"
REFERENCE = "#737373"
G2 = "#C1C1C1"
G3 = "#A63C1C"
SLATE = "#55788E"
JUNG_LINE = "#6078C0"
LOW_BLUE = "#DCE6EB"
IDH_MUT = "#238B45"
IDH_WT = "#6A51A3"
EVENT = "#B2182B"
CONTINUOUS = LinearSegmentedColormap.from_list(
    "nicolle_signed", ["#2166AC", "#F7F7F7", "#B2182B"], N=256
)


def clean_axis(axis: plt.Axes) -> None:
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.spines["left"].set_color(MID_INK)
    axis.spines["bottom"].set_color(MID_INK)
    axis.tick_params(labelsize=5.5, colors=INK, pad=1.6)
    axis.xaxis.label.set_size(6.0)
    axis.yaxis.label.set_size(6.0)
    axis.xaxis.label.set_color(INK)
    axis.yaxis.label.set_color(INK)


def panel_label(axis: plt.Axes, letter: str) -> None:
    axis.text(-0.12, 1.02, letter, transform=axis.transAxes, ha="left", va="top",
              fontsize=8.2, fontweight="bold", color=INK, clip_on=False)


def plot_scatter(axis: plt.Axes, paired: pd.DataFrame, add_letter: bool = True) -> None:
    x = paired["calibrated_probability_G3"].to_numpy(float)
    y = paired["CHROME_NUMERICAL"].to_numpy(float)
    for grade, color, marker, zorder in [("G2", G2, "o", 3), ("G3", G3, "o", 4)]:
        subset = paired["grade_canonical"].eq(grade).to_numpy()
        axis.scatter(x[subset], y[subset], s=18, facecolor=color, edgecolor=PAPER,
                     linewidth=0.45, marker=marker, zorder=zorder, label=grade)
    coefficients = np.polyfit(x, y, deg=1)
    x_line = np.linspace(x.min(), x.max(), 100)
    axis.plot(x_line, coefficients[0] * x_line + coefficients[1], color=JUNG_LINE,
              linewidth=0.85, linestyle=(0, (3.2, 3.2)), zorder=2)
    axis.set_xlabel("Frozen model30 probability")
    axis.set_ylabel("CHROME methylation risk score")
    axis.set_xlim(-0.025, 0.91)
    axis.set_ylim(-2.45, 2.15)
    axis.text(0.98, 0.97, "$\\rho$ = 0.325\nPermutation $P$ = 0.033",
              transform=axis.transAxes, ha="right", va="top", fontsize=5.6,
              color=INK, linespacing=1.3)
    axis.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.01),
                fontsize=5.2, handletextpad=0.35, borderaxespad=0.2, ncol=2,
                columnspacing=0.8, markerscale=0.85)
    clean_axis(axis)
    if add_letter:
        panel_label(axis, "A")


def zscore(values: pd.Series) -> np.ndarray:
    array = values.to_numpy(float)
    return (array - array.mean()) / array.std(ddof=1)


def plot_patient_tracks(axis: plt.Axes, paired: pd.DataFrame) -> None:
    frame = paired.sort_values("CHROME_NUMERICAL", ascending=True).reset_index(drop=True)
    continuous_columns = [
        ("CHROME", "CHROME_NUMERICAL"),
        ("model30", "calibrated_probability_G3"),
        ("Core12", "core12_score"),
        ("P7-top30", "P7_top30_score"),
    ]
    row_labels = [x[0] for x in continuous_columns] + ["CHROME group", "Grade", "IDH", "DFS event"]
    rgba = np.ones((len(row_labels), len(frame), 4), dtype=float)
    norm = Normalize(vmin=-2.2, vmax=2.2, clip=True)
    for row, (_, column) in enumerate(continuous_columns):
        rgba[row, :, :] = CONTINUOUS(norm(zscore(frame[column])))

    categorical = [
        ("CHROME_CATEGORICAL", {"Low": LOW_BLUE, "High": G3}),
        ("grade_canonical", {"G2": G2, "G3": G3}),
        ("IDH_Status_General", {"MUT": IDH_MUT, "WT": IDH_WT}),
        ("dfs_event", {0: "#F2F2F2", 1: EVENT}),
    ]
    for offset, (column, palette) in enumerate(categorical, start=len(continuous_columns)):
        rgba[offset, :, :] = np.array([to_rgba(palette[value]) for value in frame[column]])

    axis.imshow(rgba, aspect="auto", interpolation="nearest", origin="upper")
    for boundary in np.arange(0.5, len(row_labels), 1):
        axis.axhline(boundary, color=PAPER, linewidth=0.65, zorder=3)
    for boundary in [3.5]:
        axis.axhline(boundary, color=INK, linewidth=0.75, zorder=4)
    category_change = np.where(frame["CHROME_CATEGORICAL"].to_numpy()[1:] !=
                               frame["CHROME_CATEGORICAL"].to_numpy()[:-1])[0]
    if len(category_change):
        axis.axvline(category_change[0] + 0.5, color=INK, linewidth=0.55, zorder=4)

    axis.set_yticks(np.arange(len(row_labels)), row_labels, fontsize=5.0)
    axis.set_xticks([])
    axis.tick_params(axis="y", length=0, pad=2.0)
    for spine in axis.spines.values():
        spine.set_visible(False)
    axis.text(0.0, -0.105, "Lower published CHROME risk", transform=axis.transAxes,
              ha="left", va="top", fontsize=4.8, color=MID_INK)
    axis.text(1.0, -0.105, "Higher published CHROME risk", transform=axis.transAxes,
              ha="right", va="top", fontsize=4.8, color=MID_INK)

    scalar = plt.cm.ScalarMappable(norm=norm, cmap=CONTINUOUS)
    scalar.set_array([])
    colorbar = axis.figure.colorbar(scalar, ax=axis, orientation="horizontal",
                                    fraction=0.042, pad=0.145, aspect=32)
    colorbar.set_ticks([-2, 0, 2])
    colorbar.set_ticklabels(["-2", "0", "+2"])
    colorbar.ax.tick_params(labelsize=4.3, length=1.5, pad=1)
    colorbar.set_label("Within-score z", fontsize=4.6, labelpad=1.0)
    colorbar.outline.set_linewidth(0.35)

    legend = [
        Patch(facecolor=LOW_BLUE, edgecolor="none", label="CHROME Low"),
        Patch(facecolor=G3, edgecolor="none", label="CHROME High / G3"),
        Patch(facecolor=G2, edgecolor="none", label="G2"),
        Patch(facecolor=IDH_MUT, edgecolor="none", label="IDH-mutant"),
        Patch(facecolor=IDH_WT, edgecolor="none", label="IDH-WT"),
        Patch(facecolor=EVENT, edgecolor="none", label="DFS event"),
    ]
    axis.legend(handles=legend, frameon=False, loc="upper center",
                bbox_to_anchor=(0.5, -0.31), fontsize=4.25, ncol=3,
                handlelength=0.85, handleheight=0.75, columnspacing=0.65,
                handletextpad=0.3, borderaxespad=0)
    panel_label(axis, "B")


def plot_crossomic_forest(axis: plt.Axes, cross: pd.DataFrame) -> None:
    order = ["model30_probability", "core12_post_external", "P7_top30"]
    labels = ["model30", "Core12", "P7-top30"]
    colors = [G3, SLATE, REFERENCE]
    y = np.arange(len(order))[::-1]
    lookup = cross.set_index("score")
    axis.axvline(0, color=REFERENCE, linestyle=(0, (2, 2)), linewidth=0.60, zorder=0)
    for index, (name, color) in enumerate(zip(order, colors)):
        row = lookup.loc[name]
        yy = y[index]
        axis.plot([row.bootstrap_ci_low, row.bootstrap_ci_high], [yy, yy],
                  color=color, linewidth=1.15, solid_capstyle="round", zorder=2)
        axis.scatter(row.spearman_rho, yy, s=23 if index == 0 else 19,
                     marker="s" if index == 0 else "o", color=color,
                     edgecolor=PAPER, linewidth=0.45, zorder=3)
        if index == 0:
            stat_text = f"P={row.permutation_p_two_sided:.3f}"
        else:
            stat_text = f"q={row.BH_q_within_secondary_family:.3f}"
        axis.text(0.79, yy, stat_text, ha="left", va="center", fontsize=4.9, color=INK)
    for line in [-0.5, 0.5, 1.5, 2.5]:
        axis.axhline(line, color=RULE, linewidth=0.35, zorder=0)
    axis.set_yticks(y, labels, fontsize=5.1)
    axis.tick_params(axis="y", length=0)
    axis.set_xlim(-0.34, 1.02)
    axis.set_ylim(-0.55, 2.55)
    axis.set_xlabel("Spearman $\\rho$ (patient-bootstrap 95% CI)")
    axis.xaxis.set_major_locator(FixedLocator([-0.2, 0.0, 0.2, 0.4, 0.6]))
    axis.xaxis.set_major_formatter(FixedFormatter(["-0.2", "0", "0.2", "0.4", "0.6"]))
    clean_axis(axis)
    axis.spines["left"].set_visible(False)
    panel_label(axis, "C")


def plot_survival_forest(axis: plt.Axes, survival: pd.DataFrame) -> None:
    order = ["model30_probability", "core12_post_external", "P7_top30", "grade_G3_vs_G2"]
    labels = ["model30 per SD", "Core12 per SD", "P7-top30 per SD", "G3 versus G2"]
    colors = [G3, SLATE, REFERENCE, INK]
    lookup = survival.set_index("score")
    y = np.arange(len(order))[::-1]
    axis.axvline(1, color=REFERENCE, linestyle=(0, (2, 2)), linewidth=0.60, zorder=0)
    for index, (name, color) in enumerate(zip(order, colors)):
        row = lookup.loc[name]
        yy = y[index]
        axis.plot([row.ci_low, row.ci_high], [yy, yy], color=color,
                  linewidth=1.15, solid_capstyle="round", zorder=2)
        axis.scatter(row.hazard_ratio_per_SD, yy, s=22 if index == 0 else 18,
                     marker="s" if index == 0 else "o", color=color,
                     edgecolor=PAPER, linewidth=0.45, zorder=3)
        axis.text(3.25, yy, f"{row.hazard_ratio_per_SD:.2f} ({row.ci_low:.2f}-{row.ci_high:.2f}); "
                            f"P={row.Wald_p_two_sided:.3f}",
                  ha="left", va="center", fontsize=4.4, color=INK)
    for line in [-0.5, 0.5, 1.5, 2.5, 3.5]:
        axis.axhline(line, color=RULE, linewidth=0.35, zorder=0)
    axis.set_yticks(y, labels, fontsize=5.0)
    axis.tick_params(axis="y", length=0)
    axis.set_xscale("log")
    axis.set_xlim(0.34, 8.5)
    axis.set_ylim(-0.55, 3.55)
    axis.xaxis.set_major_locator(FixedLocator([0.5, 1, 2, 4]))
    axis.xaxis.set_major_formatter(FixedFormatter(["0.5", "1", "2", "4"]))
    axis.xaxis.set_minor_locator(FixedLocator([]))
    axis.set_xlabel("Disease-free-survival hazard ratio (95% CI)")
    axis.text(0.99, 1.025, "n=44; 12 events", transform=axis.transAxes,
              ha="right", va="bottom", fontsize=4.9, color=MID_INK)
    clean_axis(axis)
    axis.spines["left"].set_visible(False)
    panel_label(axis, "D")


def save_figure(fig: plt.Figure, stem: Path, dpi: int = 600) -> None:
    fig.savefig(stem.with_suffix(".pdf"), facecolor=PAPER, bbox_inches=None)
    fig.savefig(stem.with_suffix(".png"), facecolor=PAPER, dpi=dpi, bbox_inches=None)


def main() -> None:
    paired = pd.read_csv(RESULT / "wave64_paired_analysis_dataset.tsv", sep="\t", na_values="NA")
    cross = pd.read_csv(RESULT / "wave64_crossomic_correlations.tsv", sep="\t", na_values="NA")
    survival = pd.read_csv(RESULT / "wave64_univariable_dfs_cox_models.tsv", sep="\t", na_values="NA")

    fig = plt.figure(figsize=(170 / 25.4, 154 / 25.4), constrained_layout=False)
    grid = fig.add_gridspec(2, 2, left=0.090, right=0.985, bottom=0.105, top=0.965,
                           width_ratios=[0.90, 1.10], height_ratios=[1.06, 0.94],
                           wspace=0.43, hspace=0.54)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, 0])
    ax_d = fig.add_subplot(grid[1, 1])
    plot_scatter(ax_a, paired, add_letter=True)
    plot_patient_tracks(ax_b, paired)
    plot_crossomic_forest(ax_c, cross)
    plot_survival_forest(ax_d, survival)
    assembled_stem = OUT / "Figure_S24_CHROME_paired_crossomic_candidate"
    save_figure(fig, assembled_stem)
    plt.close(fig)
    assembled_png = assembled_stem.with_suffix(".png")
    rendered = Image.open(assembled_png).convert("RGB")
    rendered.save(assembled_stem.with_suffix(".tiff"), compression="tiff_lzw", dpi=(600, 600))
    ImageOps.grayscale(rendered).save(OUT / "Figure_S24_CHROME_paired_crossomic_grayscale_check.png",
                                     dpi=(600, 600))

    fig_a, ax = plt.subplots(figsize=(78 / 25.4, 66 / 25.4))
    fig_a.subplots_adjust(left=0.18, right=0.98, bottom=0.18, top=0.97)
    plot_scatter(ax, paired, add_letter=False)
    save_figure(fig_a, PANELS / "Figure_S24A_model30_CHROME_scatter_Jung2019_Fig1a")
    plt.close(fig_a)

    fig_main, ax = plt.subplots(figsize=(76 / 25.4, 52 / 25.4))
    fig_main.subplots_adjust(left=0.19, right=0.98, bottom=0.22, top=0.96)
    plot_scatter(ax, paired, add_letter=False)
    save_figure(fig_main, PANELS / "Figure_3C_model30_CHROME_scatter_main_candidate")
    plt.close(fig_main)

    provenance = pd.DataFrame([
        {"panel": "A", "source": "wave64_paired_analysis_dataset.tsv; wave64_crossomic_correlations.tsv",
         "prototype": "Jung et al. Nature Communications 2019 Figure 1a upper scatter",
         "statistics_recomputed_during_render": False},
        {"panel": "B", "source": "wave64_paired_analysis_dataset.tsv",
         "prototype": "Cardoso et al. Genes Chromosomes Cancer 2026 Figure 4E",
         "statistics_recomputed_during_render": False},
        {"panel": "C", "source": "wave64_crossomic_correlations.tsv",
         "prototype": "Nicolle et al. Nature Communications 2019 Figure 4f",
         "statistics_recomputed_during_render": False},
        {"panel": "D", "source": "wave64_univariable_dfs_cox_models.tsv",
         "prototype": "Nicolle et al. Nature Communications 2019 Figure 4f",
         "statistics_recomputed_during_render": False},
    ])
    provenance.to_csv(OUT / "wave64_figure_provenance_manifest.tsv", sep="\t", index=False)
    print(OUT / "Figure_S24_CHROME_paired_crossomic_candidate.pdf")


if __name__ == "__main__":
    main()
