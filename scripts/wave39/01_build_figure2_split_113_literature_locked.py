#!/usr/bin/env python3
"""Wave 39 Figure 2: literature-locked, readable 113-workflow display.

This script is display-only. It uses the frozen Gate 5 source tables and does
not refit, rerank, filter, or otherwise change any analysis value. Panel A
retains the Xu et al. JTM 2026 Fig.5A annotated-heatmap grammar but divides the
113 frozen rows into two consecutive rank blocks. Panels B/C retain Xu Fig.5B
and Fig.5D grammar, panel D uses the published permutation-histogram grammar,
and panel E retains the Nicolle et al. Nat Commun 2019 Fig.4f table-forest.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4

CANVAS = "#FFFFFF"
INK = "#222222"
SOFT = "#737373"
RULE = "#D9D9D9"
PALE_RULE = "#F4F4F4"
NESTED = "#B2182B"
PCA = "#2166AC"
POSTHOC = "#737373"
XU_BAR = "#CC6C6C"
NULL_NEUTRAL = "#B8B8B8"
HEAT_LOW = "#2C7FB8"
HEAT_MID = "#F7F7F7"
HEAT_HIGH = "#D6604D"
MERGED_BAR = "#377EB8"

OUT = ROOT / "figures" / "jtm_main_figure2_wave39"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave39_figure2"
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 6.0,
            "axes.titlesize": 6.4,
            "axes.labelsize": 5.6,
            "xtick.labelsize": 5.2,
            "ytick.labelsize": 5.2,
            "legend.fontsize": 4.8,
            "legend.title_fontsize": 4.8,
            "axes.linewidth": 0.50,
            "xtick.major.width": 0.50,
            "ytick.major.width": 0.50,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": CANVAS,
            "axes.facecolor": CANVAS,
            "savefig.facecolor": CANVAS,
        }
    )


def save_panel(fig: plt.Figure, stem: str, width_mm: float, height_mm: float) -> list[Path]:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.set_size_inches(width_mm * MM, height_mm * MM)
    fig.savefig(pdf, facecolor=CANVAS)
    fig.savefig(png, dpi=600, facecolor=CANVAS)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, compression="tiff_lzw", dpi=(600, 600))
    return [pdf, png, tiff]


def panel_a_block(
    figure: plt.Figure,
    frame: pd.DataFrame,
    block_title: str,
    heat_left_mm: float,
    bar_left_mm: float,
    panel_width_mm: float,
    panel_height_mm: float,
    cmap: mpl.colors.Colormap,
    norm: mpl.colors.Normalize,
) -> None:
    heat_bottom_mm, heat_height_mm = 8.0, 99.5
    heat_width_mm, bar_width_mm = 18.0, 16.8
    strip_bottom_mm, strip_height_mm = 108.5, 3.8
    block_names = ["R01-R05", "R06-R10", "R11-R15", "R16-R20"]
    strip_colors = ["#62C7C3", "#78B95B", "#B979A7", "#F0CF62"]

    heat_axis = figure.add_axes(
        [
            heat_left_mm / panel_width_mm,
            heat_bottom_mm / panel_height_mm,
            heat_width_mm / panel_width_mm,
            heat_height_mm / panel_height_mm,
        ]
    )
    bar_axis = figure.add_axes(
        [
            bar_left_mm / panel_width_mm,
            heat_bottom_mm / panel_height_mm,
            bar_width_mm / panel_width_mm,
            heat_height_mm / panel_height_mm,
        ],
        sharey=heat_axis,
    )
    strip_axis = figure.add_axes(
        [
            heat_left_mm / panel_width_mm,
            strip_bottom_mm / panel_height_mm,
            heat_width_mm / panel_width_mm,
            strip_height_mm / panel_height_mm,
        ]
    )

    values = frame[block_names].to_numpy(dtype=float)
    heat_axis.imshow(
        values,
        aspect="auto",
        interpolation="none",
        cmap=cmap,
        norm=norm,
        origin="upper",
    )
    heat_axis.set_xticks([])
    heat_axis.set_yticks(np.arange(len(frame)))
    heat_axis.set_yticklabels(
        frame["reference_equivalent_label"], fontsize=3.45, fontweight="bold"
    )
    heat_axis.tick_params(axis="y", length=0, pad=2.3)
    heat_axis.set_xticks(np.arange(-0.5, len(block_names), 1), minor=True)
    heat_axis.set_yticks(np.arange(-0.5, len(frame), 1), minor=True)
    heat_axis.grid(which="minor", color=CANVAS, linewidth=0.25)
    heat_axis.tick_params(which="minor", bottom=False, left=False)
    for spine in heat_axis.spines.values():
        spine.set_visible(False)
    for row in range(len(frame)):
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
                    color="#111111",
                )

    y = np.arange(len(frame))
    merged = frame["Merged AUC"].to_numpy(dtype=float)
    bar_axis.barh(
        y,
        merged,
        height=0.82,
        color=MERGED_BAR,
        edgecolor=CANVAS,
        linewidth=0.22,
    )
    bar_axis.set_xlim(0, 1)
    bar_axis.set_ylim(len(frame) - 0.5, -0.5)
    bar_axis.set_xticks([0, 0.5, 1.0])
    bar_axis.set_xticklabels(["0", "0.5", "1"], fontsize=3.4)
    bar_axis.set_title("Merged AUC", fontsize=4.0, fontweight="bold", pad=3)
    bar_axis.tick_params(axis="y", left=False, labelleft=False)
    bar_axis.tick_params(axis="x", width=0.40, length=1.6, pad=0.8)
    bar_axis.spines[["top", "right", "left"]].set_visible(False)
    bar_axis.spines["bottom"].set_linewidth(0.40)
    for row, value in enumerate(merged):
        if np.isfinite(value):
            bar_axis.text(
                max(value - 0.018, 0.02),
                row,
                f"{value:.3f}",
                ha="right",
                va="center",
                fontsize=2.70,
                fontweight="bold",
                color="white" if value >= 0.58 else "#111111",
            )

    strip_axis.set_xlim(0, len(block_names))
    strip_axis.set_ylim(0, 1)
    for column, color in enumerate(strip_colors):
        strip_axis.add_patch(
            mpl.patches.Rectangle(
                (column + 0.04, 0.08),
                0.92,
                0.84,
                facecolor=color,
                edgecolor=CANVAS,
                linewidth=0.30,
            )
        )
        strip_axis.text(
            column + 0.50,
            0.50,
            block_names[column],
            ha="center",
            va="center",
            fontsize=2.85,
            fontweight="bold",
            color="#111111",
        )
    strip_axis.axis("off")
    figure.text(
        (heat_left_mm + 9.0) / panel_width_mm,
        116.7 / panel_height_mm,
        block_title,
        ha="center",
        va="center",
        fontsize=5.2,
        fontweight="bold",
        color=INK,
    )


def build_panel_a() -> tuple[list[Path], pd.DataFrame]:
    source_path = (
        ROOT
        / "results"
        / "figure_template_audit"
        / "wave1_sources"
        / "G5_F13_Xu2026_Fig5A_113_workflow_source.tsv"
    )
    frame = pd.read_csv(source_path, sep="\t")
    assert len(frame) == 113
    assert frame["rank"].tolist() == list(range(1, 114))
    frame.to_csv(RESULTS / "Figure_2A_source.tsv", sep="\t", index=False)

    panel_width_mm, panel_height_mm = 160.0, 120.0
    figure = plt.figure(
        figsize=(panel_width_mm * MM, panel_height_mm * MM), facecolor=CANVAS
    )
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "xu_fig5a_auc", [HEAT_LOW, HEAT_MID, HEAT_HIGH], N=256
    )
    norm = mpl.colors.Normalize(vmin=0.50, vmax=0.90, clip=True)

    first = frame.iloc[:57].copy()
    second = frame.iloc[57:].copy()
    panel_a_block(
        figure,
        first,
        "Ranks 1-57",
        heat_left_mm=35.0,
        bar_left_mm=54.0,
        panel_width_mm=panel_width_mm,
        panel_height_mm=panel_height_mm,
        cmap=cmap,
        norm=norm,
    )
    panel_a_block(
        figure,
        second,
        "Ranks 58-113",
        heat_left_mm=115.0,
        bar_left_mm=134.0,
        panel_width_mm=panel_width_mm,
        panel_height_mm=panel_height_mm,
        cmap=cmap,
        norm=norm,
    )

    color_axis = figure.add_axes([68 / 160, 1.7 / 120, 24 / 160, 1.4 / 120])
    scalar = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    colorbar = figure.colorbar(scalar, cax=color_axis, orientation="horizontal")
    colorbar.set_ticks([0.5, 0.7, 0.9])
    colorbar.set_ticklabels(["0.5", "0.7", "0.9"])
    colorbar.ax.tick_params(labelsize=3.4, length=1.2, width=0.4, pad=0.5)
    colorbar.outline.set_linewidth(0.35)
    colorbar.set_label("AUC", fontsize=3.8, fontweight="bold", labelpad=-11, x=-0.14)

    files = save_panel(
        figure, "Figure_2A_113_workflow_split_Xu2026_Fig5A", 160, 120
    )
    return files, frame


def build_panel_b() -> tuple[list[Path], pd.DataFrame]:
    frame = pd.read_csv(
        ROOT
        / "results"
        / "gate5_final_model_freeze"
        / "gate5_frozen_pca5_ridge_gene_parameters.tsv",
        sep="\t",
    )
    assert len(frame) == 30
    frame = frame.copy()
    frame["absolute_calibrated_coefficient"] = frame[
        "calibrated_standardized_logit_coefficient"
    ].abs()
    denominator = frame["absolute_calibrated_coefficient"].sum()
    frame["relative_absolute_coefficient_percent"] = (
        100 * frame["absolute_calibrated_coefficient"] / denominator
    )
    frame = frame.sort_values(
        ["relative_absolute_coefficient_percent", "gene_symbol"],
        ascending=[True, True],
        kind="stable",
    ).reset_index(drop=True)
    frame.to_csv(RESULTS / "Figure_2B_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots()
    y = np.arange(len(frame))
    ax.barh(
        y,
        frame["relative_absolute_coefficient_percent"],
        color=XU_BAR,
        edgecolor=CANVAS,
        linewidth=0.25,
        height=0.68,
    )
    ax.set_yticks(y, frame["gene_symbol"], fontsize=5.4)
    ax.set_xlabel("Absolute coefficient contribution (%)", fontsize=5.2)
    ax.set_title("Frozen 30-gene composition", loc="left", fontweight="bold", pad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=1.9, pad=1.1)
    ax.grid(False)
    xmax = float(frame["relative_absolute_coefficient_percent"].max())
    ax.set_xlim(0, xmax * 1.08)
    fig.subplots_adjust(left=0.27, right=0.97, top=0.95, bottom=0.10)
    return save_panel(fig, "Figure_2B_frozen30_Xu2026_Fig5B", 60, 89), frame


def build_panel_c() -> tuple[list[Path], pd.DataFrame]:
    frame = pd.read_csv(ROOT / "results" / "gate5_review" / "G5_F11_source.tsv", sep="\t")
    mapping = {
        "Nested 113 selection": ("Nested 113", NESTED, "-", 1.25),
        "PCA5+Ridge": ("PCA5+Ridge", PCA, "-", 1.25),
        "glmBoost (post-hoc fixed benchmark; not selected model)": (
            "glmBoost post-hoc",
            POSTHOC,
            "--",
            0.75,
        ),
    }
    fig, ax = plt.subplots()
    for model, group in frame.groupby("model", sort=False):
        short, color, style, width = mapping[model]
        auc = float(group["auc"].iloc[0])
        ax.plot(
            group["fpr"],
            group["tpr"],
            color=color,
            linestyle=style,
            linewidth=width,
            label=f"{short}  {auc:.3f}",
        )
    ax.plot([0, 1], [0, 1], color=NULL_NEUTRAL, linestyle="--", linewidth=0.50)
    ax.set(
        xlim=(0, 1), ylim=(0, 1), xlabel="1 - Specificity", ylabel="Sensitivity"
    )
    ax.set_title("Repeated OOF discrimination", loc="left", fontweight="bold", pad=2)
    ax.legend(
        title="Model  AUROC",
        frameon=False,
        loc="lower right",
        handlelength=1.7,
        borderaxespad=0.15,
        labelspacing=0.20,
        fontsize=4.1,
        title_fontsize=4.1,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=1.8, pad=1.0, labelsize=4.5)
    ax.xaxis.label.set_size(4.8)
    ax.yaxis.label.set_size(4.8)
    fig.subplots_adjust(left=0.19, right=0.96, top=0.88, bottom=0.20)
    frame.to_csv(RESULTS / "Figure_2C_source.tsv", sep="\t", index=False)
    return save_panel(fig, "Figure_2C_ROC_Xu2026_Fig5D", 45, 42), frame


def build_panel_d() -> tuple[list[Path], pd.DataFrame, pd.Series]:
    progress = pd.read_csv(
        ROOT / "results" / "gate5_permutations" / "gate5_permutation_progress.tsv",
        sep="\t",
    )
    summary = pd.read_csv(
        ROOT / "results" / "gate5_permutations" / "gate5_permutation_null_summary.tsv",
        sep="\t",
    ).iloc[0]
    assert len(progress) == 200
    fig, ax = plt.subplots()
    values = progress["selected_process_auc"].to_numpy(float)
    ax.hist(
        values,
        bins=np.linspace(0.20, 0.78, 19),
        color=NULL_NEUTRAL,
        edgecolor=CANVAS,
        linewidth=0.40,
    )
    ax.axvline(
        float(summary["observed_nested_selection_auc"]),
        color=NESTED,
        linewidth=1.35,
        label=f"Observed  {summary['observed_nested_selection_auc']:.3f}",
    )
    ax.axvline(
        float(summary["null_auc_q95"]),
        color=SOFT,
        linewidth=0.70,
        linestyle="--",
        label=f"Null 95th  {summary['null_auc_q95']:.3f}",
    )
    ax.set_xlabel("AUROC under permuted labels", fontsize=4.8)
    ax.set_ylabel("Permutation count", fontsize=4.8)
    ax.set_title("Nested permutations (n=200)", loc="left", fontweight="bold", pad=2)
    ax.text(
        0.98,
        0.97,
        f"Empirical P = {summary['empirical_p_one_sided']:.3f}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=4.4,
        color=INK,
    )
    ax.legend(
        frameon=False,
        loc="upper left",
        handlelength=1.5,
        borderaxespad=0.15,
        labelspacing=0.20,
        fontsize=4.1,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=1.8, pad=1.0, labelsize=4.5)
    fig.subplots_adjust(left=0.19, right=0.97, top=0.88, bottom=0.20)
    progress.to_csv(RESULTS / "Figure_2D_source.tsv", sep="\t", index=False)
    return (
        save_panel(fig, "Figure_2D_permutation_histogram_neutral", 45, 42),
        progress,
        summary,
    )


def build_panel_e() -> tuple[list[Path], pd.DataFrame]:
    source = pd.read_csv(
        ROOT
        / "results"
        / "gate5_sensitivity"
        / "gate5_sensitivity_metrics_with_bootstrap_ci.tsv",
        sep="\t",
    )
    keep = ["FULL", "NO_NY006", "LOCO_POOLED"]
    frame = source[source["analysis_id"].isin(keep)].copy()
    analysis_order = {value: index for index, value in enumerate(keep)}
    model_order = {"Nested 113 selection": 0, "PCA5+Ridge": 1}
    frame["analysis_order"] = frame["analysis_id"].map(analysis_order)
    frame["model_order"] = frame["model"].map(model_order)
    frame = frame.sort_values(
        ["analysis_order", "model_order"], kind="stable"
    ).reset_index(drop=True)
    assert len(frame) == 6
    frame.to_csv(RESULTS / "Figure_2E_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(
        0.01,
        0.975,
        "Center and cohort sensitivity",
        fontsize=6.2,
        fontweight="bold",
        ha="left",
        va="top",
        color=INK,
    )

    top, bottom = 0.77, 0.20
    row_h = (top - bottom) / len(frame)
    forest_left, forest_right = 0.49, 0.75
    xmin, xmax = 0.30, 0.95
    numeric_x = 0.79
    labels = {
        "FULL": "Primary repeated OOF",
        "NO_NY006": "NY006 excluded",
        "LOCO_POOLED": "Pooled leave-center-out",
    }
    model_short = {
        "Nested 113 selection": "Nested 113",
        "PCA5+Ridge": "PCA5+Ridge",
    }
    colors = {"Nested 113 selection": NESTED, "PCA5+Ridge": PCA}

    def tx(value: float) -> float:
        return forest_left + (value - xmin) / (xmax - xmin) * (
            forest_right - forest_left
        )

    for index, row in frame.iterrows():
        y0 = top - index * row_h
        y = y0 - row_h / 2
        if index % 2 == 0:
            ax.add_patch(
                plt.Rectangle(
                    (0.005, y0 - row_h),
                    0.99,
                    row_h,
                    facecolor=PALE_RULE,
                    edgecolor="none",
                )
            )
            ax.text(
                0.01,
                y,
                labels[row["analysis_id"]],
                ha="left",
                va="center",
                fontsize=4.8,
                color=INK,
            )
        ax.text(
            0.31,
            y,
            model_short[row["model"]],
            ha="left",
            va="center",
            fontsize=4.8,
            color=colors[row["model"]],
        )
        lo = float(row["auc_ci_low"])
        hi = float(row["auc_ci_high"])
        est = float(row["auc"])
        ax.plot(
            [tx(lo), tx(hi)],
            [y, y],
            color="#3A3A3A",
            linewidth=0.65,
            solid_capstyle="butt",
            clip_on=False,
        )
        ax.scatter(
            [tx(est)],
            [y],
            marker="s",
            s=10,
            color=colors[row["model"]],
            edgecolor=colors[row["model"]],
            linewidth=0.30,
            zorder=3,
        )
        ax.text(
            numeric_x,
            y,
            f"{est:.2f} ({lo:.2f}-{hi:.2f})",
            ha="left",
            va="center",
            fontsize=4.7,
            color=INK,
        )

    ax.plot(
        [tx(0.5), tx(0.5)],
        [bottom, top],
        color=SOFT,
        linewidth=0.50,
        linestyle="--",
    )
    ax.plot([0.005, 0.995], [top, top], color=RULE, linewidth=0.50)
    ax.plot([0.005, 0.995], [bottom, bottom], color=RULE, linewidth=0.50)
    ax.text(0.01, top + 0.018, "Analysis", ha="left", va="bottom", fontsize=4.8, fontweight="bold")
    ax.text(0.31, top + 0.018, "Model", ha="left", va="bottom", fontsize=4.8, fontweight="bold")
    ax.text((forest_left + forest_right) / 2, top + 0.018, "AUROC", ha="center", va="bottom", fontsize=4.8, fontweight="bold")
    ax.text(numeric_x, top + 0.018, "AUROC (95% CI)", ha="left", va="bottom", fontsize=4.8, fontweight="bold")
    for value in [0.3, 0.5, 0.7, 0.9]:
        ax.plot([tx(value), tx(value)], [bottom - 0.010, bottom], color=INK, linewidth=0.40)
        ax.text(tx(value), bottom - 0.025, f"{value:.1f}", ha="center", va="top", fontsize=4.6)
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    return save_panel(fig, "Figure_2E_sensitivity_Nicolle2019_Fig4f", 95, 43), frame


def assemble(panel_pdfs: dict[str, Path]) -> tuple[list[Path], dict[str, object]]:
    width_mm, height_mm = 170.0, 225.0
    doc = fitz.open()
    page = doc.new_page(width=width_mm * PT_PER_MM, height=height_mm * PT_PER_MM)
    placements_mm = {
        "A": (5.0, 8.0, 160.0, 120.0),
        "B": (5.0, 133.0, 60.0, 89.0),
        "C": (70.0, 133.0, 45.0, 42.0),
        "D": (120.0, 133.0, 45.0, 42.0),
        "E": (70.0, 179.0, 95.0, 43.0),
    }
    for label, (x, y, width, height) in placements_mm.items():
        source = fitz.open(panel_pdfs[label])
        rect = fitz.Rect(
            x * PT_PER_MM,
            y * PT_PER_MM,
            (x + width) * PT_PER_MM,
            (y + height) * PT_PER_MM,
        )
        page.show_pdf_page(rect, source, 0, keep_proportion=False)
        source.close()

    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    embedded_bold = "ArialBoldEmbedded"
    page.insert_font(fontname=embedded_bold, fontfile=bold_font)
    page.insert_text(
        (1.2 * PT_PER_MM, 6.0 * PT_PER_MM),
        "A",
        fontname=embedded_bold,
        fontsize=10.5,
        color=(0.08, 0.08, 0.08),
    )
    page.insert_text(
        (8.0 * PT_PER_MM, 6.0 * PT_PER_MM),
        "113-workflow benchmark",
        fontname=embedded_bold,
        fontsize=7.2,
        color=(0.10, 0.10, 0.10),
    )
    tags = {
        "B": (1.2, 137.0),
        "C": (66.2, 137.0),
        "D": (116.2, 137.0),
        "E": (66.2, 183.0),
    }
    for label, (x, y) in tags.items():
        page.insert_text(
            (x * PT_PER_MM, y * PT_PER_MM),
            label,
            fontname=embedded_bold,
            fontsize=10.5,
            color=(0.08, 0.08, 0.08),
        )

    pdf = OUT / "Figure_2_170x225mm_JTM_wave39_split113_v1.pdf"
    png = OUT / "Figure_2_170x225mm_JTM_wave39_split113_v1.png"
    tiff = OUT / "Figure_2_170x225mm_JTM_wave39_split113_v1.tiff"
    gray = OUT / "Figure_2_wave39_grayscale_check.png"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()

    rendered = fitz.open(pdf)
    pix_png = rendered[0].get_pixmap(
        matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False
    )
    png_image = Image.frombytes(
        "RGB", (pix_png.width, pix_png.height), pix_png.samples
    )
    png_image.save(png, dpi=(300, 300))
    ImageOps.grayscale(png_image).save(gray, dpi=(300, 300))
    pix_tiff = rendered[0].get_pixmap(
        matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False
    )
    Image.frombytes(
        "RGB", (pix_tiff.width, pix_tiff.height), pix_tiff.samples
    ).save(tiff, compression="tiff_lzw", dpi=(600, 600))
    rendered.close()
    return [pdf, png, tiff, gray], {
        "width_mm": width_mm,
        "height_mm": height_mm,
        "placements_mm": placements_mm,
        "pixel_width_300dpi": pix_png.width,
        "pixel_height_300dpi": pix_png.height,
    }


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def text_outside_page(pdf_path: Path) -> list[dict[str, object]]:
    doc = fitz.open(pdf_path)
    page = doc[0]
    width, height = page.rect.width, page.rect.height
    bad: list[dict[str, object]] = []
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line.get("spans", []):
                x0, y0, x1, y1 = span["bbox"]
                if x0 < -0.5 or y0 < -0.5 or x1 > width + 0.5 or y1 > height + 0.5:
                    bad.append({"text": span["text"], "bbox": span["bbox"]})
    doc.close()
    return bad


def main() -> None:
    configure()
    a_files, a_source = build_panel_a()
    b_files, b_source = build_panel_b()
    c_files, c_source = build_panel_c()
    d_files, d_source, d_summary = build_panel_d()
    e_files, e_source = build_panel_e()

    panel_map = {
        "A": a_files[0],
        "B": b_files[0],
        "C": c_files[0],
        "D": d_files[0],
        "E": e_files[0],
    }
    composite_files, geometry = assemble(panel_map)
    all_files = a_files + b_files + c_files + d_files + e_files + composite_files

    prototype_by_panel = {
        "A": "Xu et al. JTM 2026 Fig.5A",
        "B": "Xu et al. JTM 2026 Fig.5B",
        "C": "Xu et al. JTM 2026 Fig.5D",
        "D": "Published permutation-AUROC histogram grammar",
        "E": "Nicolle et al. Nat Commun 2019 Fig.4f",
        "COMPOSITE": "Literature-locked five-panel assembly",
    }
    rows = []
    for panel, files in [
        ("A", a_files),
        ("B", b_files),
        ("C", c_files),
        ("D", d_files),
        ("E", e_files),
        ("COMPOSITE", composite_files),
    ]:
        for path in files:
            rows.append(
                {
                    "panel": panel,
                    "file": str(path.relative_to(ROOT)),
                    "format": path.suffix.lower().lstrip("."),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                    "published_prototype": prototype_by_panel[panel],
                    "analysis_values_changed": False,
                }
            )
    pd.DataFrame(rows).to_csv(
        RESULTS / "Figure_2_wave39_manifest.tsv", sep="\t", index=False
    )

    pdf_doc = fitz.open(composite_files[0])
    page = pdf_doc[0]
    page_text = page.get_text()
    page_width_mm = page.rect.width / PT_PER_MM
    page_height_mm = page.rect.height / PT_PER_MM
    font_names = sorted({font[3] for font in page.get_fonts(full=True)})
    pdf_doc.close()
    outside = text_outside_page(composite_files[0])

    repeated_ids = a_source["workflow_id"].duplicated().sum()
    disallowed_tokens = ["provisional", "NE", "not estimable"]
    qc_rows = [
        ("A_exactly_113_rows", len(a_source) == 113, len(a_source)),
        ("A_ranks_1_through_113_once", a_source["rank"].tolist() == list(range(1, 114)), f"1-{int(a_source['rank'].max())}"),
        ("A_no_duplicate_workflow_ids", repeated_ids == 0, int(repeated_ids)),
        ("A_split_is_57_plus_56", len(a_source.iloc[:57]) == 57 and len(a_source.iloc[57:]) == 56, "57+56"),
        ("A_four_repeat_blocks_and_merged_auc", all(c in a_source.columns for c in ["R01-R05", "R06-R10", "R11-R15", "R16-R20", "Merged AUC"]), 5),
        ("B_all_30_frozen_genes", len(b_source) == 30, len(b_source)),
        ("B_contribution_sums_100", abs(b_source["relative_absolute_coefficient_percent"].sum() - 100) < 1e-9, b_source["relative_absolute_coefficient_percent"].sum()),
        ("C_three_ROC_curves", c_source["model"].nunique() == 3, c_source["model"].nunique()),
        ("D_all_200_permutations", len(d_source) == 200, len(d_source)),
        (
            "D_empirical_p_preserved",
            abs(
                float(d_summary["empirical_p_one_sided"])
                - (
                    1
                    + int(
                        (
                            d_source["selected_process_auc"]
                            >= float(d_summary["observed_nested_selection_auc"])
                        ).sum()
                    )
                )
                / (len(d_source) + 1)
            )
            < 1e-12,
            float(d_summary["empirical_p_one_sided"]),
        ),
        ("E_six_sensitivity_rows", len(e_source) == 6, len(e_source)),
        ("E_three_analyses", e_source["analysis_id"].nunique() == 3, e_source["analysis_id"].nunique()),
        ("all_panel_tags_A_to_E", all(tag in page_text for tag in "ABCDE"), "ABCDE"),
        ("composite_width_170mm", abs(page_width_mm - 170) < 0.2, page_width_mm),
        ("composite_height_225mm", abs(page_height_mm - 225) < 0.2, page_height_mm),
        ("no_text_outside_page", len(outside) == 0, len(outside)),
        ("no_provisional_or_NE_tokens", not any(token in page_text for token in disallowed_tokens), ";".join(disallowed_tokens)),
        ("fonts_embedded", len(font_names) > 0, ";".join(font_names)),
        ("all_outputs_exist", all(path.exists() for path in all_files), sum(path.exists() for path in all_files)),
    ]
    qc = pd.DataFrame(qc_rows, columns=["check", "pass", "observed"])
    qc.to_csv(RESULTS / "Figure_2_wave39_qc.tsv", sep="\t", index=False)
    with (RESULTS / "Figure_2_wave39_geometry.json").open("w") as handle:
        json.dump(geometry, handle, indent=2)
    with (RESULTS / "Figure_2_wave39_outside_text.json").open("w") as handle:
        json.dump(outside, handle, indent=2)
    if not bool(qc["pass"].all()):
        raise RuntimeError(qc.loc[~qc["pass"]].to_string(index=False))

    print(
        "WAVE39_FIGURE2_READY",
        f"{len(a_source)} workflows; {len(b_source)} genes;",
        f"{len(d_source)} permutations; {len(e_source)} sensitivity rows;",
        f"{len(qc)} QC checks passed",
    )


if __name__ == "__main__":
    main()
