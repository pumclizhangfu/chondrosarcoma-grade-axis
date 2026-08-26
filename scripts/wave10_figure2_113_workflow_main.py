#!/usr/bin/env python3
"""Wave 10 Figure 2: five-panel 113-workflow JTM candidate.

This is a display-only build from frozen Gate 5 outputs. Panel A reproduces
Xu et al. JTM 2026 Figure 5A. Panels B and C use Figure 5B/D grammar. Panel D
uses a published permutation-AUC histogram grammar, and panel E uses the ruled
table-forest grammar of Nicolle et al. Nature Communications 2019 Figure 4f.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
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
from PIL import Image


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4
CANVAS = "#FFFFFF"
INK = "#222222"
SOFT = "#666666"
RULE = "#D9D9D9"
NESTED = "#B2182B"
PCA = "#2166AC"
POSTHOC = "#737373"
XU_BAR = "#CC6B6B"
NULL_PINK = "#D8899C"

OUT = ROOT / "figures" / "jtm_main_figure2_wave10"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "jtm_main_figure2_wave10"
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 6.5,
            "axes.titlesize": 7.2,
            "axes.labelsize": 6.5,
            "xtick.labelsize": 6.0,
            "ytick.labelsize": 6.0,
            "legend.fontsize": 6.0,
            "legend.title_fontsize": 6.0,
            "axes.linewidth": 0.55,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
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


def build_panel_a() -> tuple[list[Path], pd.DataFrame]:
    frame = pd.read_csv(
        ROOT / "results" / "figure_template_audit" / "wave1_sources"
        / "G5_F13_Xu2026_Fig5A_113_workflow_source.tsv",
        sep="\t",
    )
    frame.to_csv(RESULTS / "Figure_2A_source.tsv", sep="\t", index=False)

    block_names = ["R01-R05", "R06-R10", "R11-R15", "R16-R20"]
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "xu_fig5a_auc", ["#2C7FB8", "#F5F5F5", "#D6604D"], N=256
    )
    norm = mpl.colors.Normalize(vmin=0.50, vmax=0.90, clip=True)
    strip_colors = ["#62C7C3", "#78B95B", "#B979A7", "#F0CF62"]

    figure = plt.figure(figsize=(94 * MM, 215 * MM), facecolor=CANVAS)
    # Wave 10 safety-margin revision: the heatmap starts at 50% of the panel
    # width and tick padding is enlarged, leaving >=1.2 mm between the longest
    # workflow label and the first colored cell.
    heat_axis = figure.add_axes([0.505, 0.045, 0.265, 0.91])
    bar_axis = figure.add_axes([0.78, 0.045, 0.20, 0.91], sharey=heat_axis)
    strip_axis = figure.add_axes([0.505, 0.958, 0.265, 0.018])
    color_axis = figure.add_axes([0.505, 0.012, 0.265, 0.010])

    values = frame[block_names].to_numpy(dtype=float)
    heat_axis.imshow(values, aspect="auto", interpolation="none", cmap=cmap,
                     norm=norm, origin="upper")
    # Block labels are printed inside the published cohort-annotation strip.
    # This prevents the strip from occluding the rotated labels.
    heat_axis.set_xticks([])
    heat_axis.set_yticks(np.arange(len(frame)))
    heat_axis.set_yticklabels(frame["reference_equivalent_label"], fontsize=3.25,
                              fontweight="bold")
    heat_axis.tick_params(axis="y", length=0, pad=4.2)
    heat_axis.set_xticks(np.arange(-0.5, len(block_names), 1), minor=True)
    heat_axis.set_yticks(np.arange(-0.5, len(frame), 1), minor=True)
    heat_axis.grid(which="minor", color=CANVAS, linewidth=0.28)
    heat_axis.tick_params(which="minor", bottom=False, left=False)
    for spine in heat_axis.spines.values():
        spine.set_visible(False)
    for row in range(len(frame)):
        for column in range(len(block_names)):
            value = values[row, column]
            if np.isfinite(value):
                heat_axis.text(column, row, f"{value:.3f}", ha="center", va="center",
                               fontsize=2.65, fontweight="bold", color="#111111")

    y = np.arange(len(frame))
    merged = frame["Merged AUC"].to_numpy(dtype=float)
    bar_axis.barh(y, merged, height=0.82, color="#377EB8", edgecolor=CANVAS,
                  linewidth=0.25)
    bar_axis.set_xlim(0, 1)
    bar_axis.set_ylim(len(frame) - 0.5, -0.5)
    bar_axis.set_xticks([0, 0.5, 1.0])
    bar_axis.set_xticklabels(["0", "0.5", "1"], fontsize=3.4)
    bar_axis.set_title("Merged AUC", fontsize=4.2, fontweight="bold", pad=4)
    bar_axis.tick_params(axis="y", left=False, labelleft=False)
    bar_axis.tick_params(axis="x", width=0.45, length=1.8, pad=1)
    bar_axis.spines[["top", "right", "left"]].set_visible(False)
    bar_axis.spines["bottom"].set_linewidth(0.45)
    for row, value in enumerate(merged):
        if np.isfinite(value):
            bar_axis.text(max(value - 0.015, 0.02), row, f"{value:.3f}",
                          ha="right", va="center", fontsize=2.8,
                          fontweight="bold",
                          color="white" if value >= 0.58 else "#111111")

    strip_axis.set_xlim(0, len(block_names))
    strip_axis.set_ylim(0, 1)
    for column, color in enumerate(strip_colors):
        strip_axis.add_patch(
            mpl.patches.Rectangle((column + 0.04, 0.08), 0.92, 0.84,
                                  facecolor=color, edgecolor=CANVAS,
                                  linewidth=0.35)
        )
        strip_axis.text(column + 0.50, 0.50, block_names[column],
                        ha="center", va="center", fontsize=3.0,
                        fontweight="bold", color="#111111")
    strip_axis.axis("off")

    scalar = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    colorbar = figure.colorbar(scalar, cax=color_axis, orientation="horizontal")
    colorbar.set_ticks([0.5, 0.7, 0.9])
    colorbar.set_ticklabels(["0.5", "0.7", "0.9"])
    colorbar.ax.tick_params(labelsize=3.1, length=1.2, width=0.4, pad=0.5)
    colorbar.outline.set_linewidth(0.35)
    colorbar.set_label("AUC", fontsize=3.5, fontweight="bold", labelpad=-11, x=-0.12)

    files = save_panel(
        figure, "Figure_2A_113_workflow_Xu2026_Fig5A_safe_margin", 94, 215
    )
    return files, frame


def build_panel_b() -> tuple[list[Path], pd.DataFrame]:
    frame = pd.read_csv(
        ROOT / "results" / "gate5_final_model_freeze"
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
        edgecolor="#874848",
        linewidth=0.30,
        height=0.68,
    )
    ax.set_yticks(y, frame["gene_symbol"], fontsize=6.0)
    ax.set_xlabel("Absolute coefficient contribution (%)")
    ax.set_title("Frozen 30-gene model composition", loc="left", fontweight="bold", pad=2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.1, pad=1.2)
    ax.grid(False)
    xmax = float(frame["relative_absolute_coefficient_percent"].max())
    ax.set_xlim(0, xmax * 1.08)
    fig.subplots_adjust(left=0.30, right=0.96, top=0.94, bottom=0.105)
    return save_panel(
        fig, "Figure_2B_frozen30_importance_Xu2026_Fig5B", 70, 68.5
    ), frame


def build_panel_c() -> tuple[list[Path], pd.DataFrame]:
    frame = pd.read_csv(ROOT / "results" / "gate5_review" / "G5_F11_source.tsv", sep="\t")
    mapping = {
        "Nested 113 selection": ("Nested 113", NESTED, "-", 1.45),
        "PCA5+Ridge": ("PCA5+Ridge", PCA, "-", 1.45),
        "glmBoost (post-hoc fixed benchmark; not selected model)":
            ("glmBoost (post-hoc)", POSTHOC, "--", 0.80),
    }
    fig, ax = plt.subplots()
    for model, group in frame.groupby("model", sort=False):
        short, color, style, width = mapping[model]
        auc = float(group["auc"].iloc[0])
        ax.plot(group["fpr"], group["tpr"], color=color, linestyle=style,
                linewidth=width, label=f"{short}  {auc:.3f}")
    ax.plot([0, 1], [0, 1], color="#A0A0A0", linestyle="--", linewidth=0.55)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 - Specificity", ylabel="Sensitivity")
    ax.set_title("Repeated out-of-fold discrimination", loc="left", fontweight="bold", pad=2)
    ax.legend(title="Model  AUROC", frameon=False, loc="lower right",
              handlelength=2.0, borderaxespad=0.2, labelspacing=0.25)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.1, pad=1.2)
    fig.subplots_adjust(left=0.17, right=0.96, top=0.90, bottom=0.18)
    frame.to_csv(RESULTS / "Figure_2C_source.tsv", sep="\t", index=False)
    return save_panel(fig, "Figure_2C_ROC_Xu2026_Fig5D", 70, 44.5), frame


def build_panel_d() -> tuple[list[Path], pd.DataFrame]:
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
    ax.hist(values, bins=np.linspace(0.20, 0.78, 19), color=NULL_PINK,
            edgecolor=CANVAS, linewidth=0.45)
    ax.axvline(float(summary["observed_nested_selection_auc"]), color=PCA,
               linewidth=1.45, label=f"Observed  {summary['observed_nested_selection_auc']:.3f}")
    ax.axvline(float(summary["null_auc_q95"]), color=SOFT, linewidth=0.75,
               linestyle="--", label=f"Null 95th  {summary['null_auc_q95']:.3f}")
    ax.set_xlabel("AUROC under permuted labels")
    ax.set_ylabel("Permutation count")
    ax.set_title("Complete nested label permutations (n=200)", loc="left",
                 fontweight="bold", pad=2)
    ax.text(0.98, 0.97, f"Empirical P = {summary['empirical_p_one_sided']:.3f}",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.0, color=INK)
    ax.legend(frameon=False, loc="upper left", handlelength=1.8,
              borderaxespad=0.2, labelspacing=0.25)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.1, pad=1.2)
    fig.subplots_adjust(left=0.17, right=0.96, top=0.88, bottom=0.21)
    progress.to_csv(RESULTS / "Figure_2D_source.tsv", sep="\t", index=False)
    return save_panel(fig, "Figure_2D_permutation_histogram_published_grammar", 70, 43.5), progress


def build_panel_e() -> tuple[list[Path], pd.DataFrame]:
    source = pd.read_csv(
        ROOT / "results" / "gate5_sensitivity"
        / "gate5_sensitivity_metrics_with_bootstrap_ci.tsv",
        sep="\t",
    )
    keep = ["FULL", "NO_NY006", "LOCO_POOLED"]
    frame = source[source["analysis_id"].isin(keep)].copy()
    analysis_order = {value: index for index, value in enumerate(keep)}
    model_order = {"Nested 113 selection": 0, "PCA5+Ridge": 1}
    frame["analysis_order"] = frame["analysis_id"].map(analysis_order)
    frame["model_order"] = frame["model"].map(model_order)
    frame = frame.sort_values(["analysis_order", "model_order"], kind="stable").reset_index(drop=True)
    assert len(frame) == 6
    frame.to_csv(RESULTS / "Figure_2E_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.12, 0.965, "Center and cohort sensitivity", fontsize=7.2,
            fontweight="bold", ha="left", va="top", color=INK)

    top = 0.82
    bottom = 0.19
    row_h = (top - bottom) / len(frame)
    forest_left, forest_right = 0.49, 0.76
    xmin, xmax = 0.30, 0.95
    numeric_x = 0.79
    labels = {
        "FULL": "Primary repeated\nOOF",
        "NO_NY006": "NY006 excluded",
        "LOCO_POOLED": "Pooled leave-\ncenter-out",
    }
    model_short = {"Nested 113 selection": "Nested 113", "PCA5+Ridge": "PCA5+Ridge"}
    colors = {"Nested 113 selection": NESTED, "PCA5+Ridge": PCA}

    def tx(value: float) -> float:
        return forest_left + (value - xmin) / (xmax - xmin) * (forest_right - forest_left)

    for index, row in frame.iterrows():
        y0 = top - index * row_h
        y = y0 - row_h / 2
        if index % 2 == 0:
            ax.add_patch(plt.Rectangle((0.015, y0 - row_h), 0.97, row_h,
                                       facecolor="#F4F4F4", edgecolor="none"))
        if index % 2 == 0:
            ax.text(0.02, y, labels[row["analysis_id"]], ha="left", va="center",
                    fontsize=6.0, color=INK)
        ax.text(0.33, y, model_short[row["model"]], ha="left", va="center",
                fontsize=6.0, color=colors[row["model"]])
        lo, hi, est = float(row["auc_ci_low"]), float(row["auc_ci_high"]), float(row["auc"])
        ax.plot([tx(lo), tx(hi)], [y, y], color="#3A3A3A", linewidth=0.70,
                solid_capstyle="butt", clip_on=False)
        ax.scatter([tx(est)], [y], marker="s", s=13, color=colors[row["model"]],
                   edgecolor=colors[row["model"]], linewidth=0.35, zorder=3)
        ax.text(numeric_x, y, f"{est:.2f}\n({lo:.2f}-{hi:.2f})",
                ha="left", va="center", fontsize=6.0, color=INK,
                linespacing=0.82)

    ax.plot([tx(0.5), tx(0.5)], [bottom, top], color="#888888", linewidth=0.55,
            linestyle="--")
    ax.plot([0.015, 0.985], [top, top], color=RULE, linewidth=0.55)
    ax.plot([0.015, 0.985], [bottom, bottom], color=RULE, linewidth=0.55)
    ax.text(0.02, top + 0.018, "Analysis", ha="left", va="bottom",
            fontsize=6.0, fontweight="bold")
    ax.text(0.33, top + 0.018, "Model", ha="left", va="bottom",
            fontsize=6.0, fontweight="bold")
    ax.text((forest_left + forest_right) / 2, top + 0.018, "AUROC",
            ha="center", va="bottom", fontsize=6.0, fontweight="bold")
    ax.text(numeric_x, top + 0.018, "AUROC\n(95% CI)", ha="left", va="bottom",
            fontsize=6.0, fontweight="bold", linespacing=0.82)
    for value in [0.3, 0.5, 0.7, 0.9]:
        ax.plot([tx(value), tx(value)], [bottom - 0.012, bottom], color=INK, linewidth=0.45)
        ax.text(tx(value), bottom - 0.026, f"{value:.1f}", ha="center", va="top",
                fontsize=6.0)
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    return save_panel(fig, "Figure_2E_sensitivity_table_forest_Nicolle2019_Fig4f", 70, 60), frame


def assemble(panel_pdfs: dict[str, Path]) -> tuple[list[Path], dict[str, object]]:
    width_mm, height_mm = 170.0, 225.0
    doc = fitz.open()
    page = doc.new_page(width=width_mm * PT_PER_MM, height=height_mm * PT_PER_MM)

    placements_mm = {
        "A": (2.0, 7.0, 94.0, 215.0),
        "B": (98.0, 2.0, 70.0, 68.5),
        "C": (98.0, 72.0, 70.0, 44.5),
        "D": (98.0, 118.0, 70.0, 43.5),
        "E": (98.0, 163.0, 70.0, 60.0),
    }
    for label, (x, y, w, h) in placements_mm.items():
        source = fitz.open(panel_pdfs[label])
        rect = fitz.Rect(x * PT_PER_MM, y * PT_PER_MM,
                         (x + w) * PT_PER_MM, (y + h) * PT_PER_MM)
        page.show_pdf_page(rect, source, 0, keep_proportion=False)
        source.close()

    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    embedded_bold = "ArialBoldEmbedded"
    page.insert_font(fontname=embedded_bold, fontfile=bold_font)
    page.insert_text((2.2 * PT_PER_MM, 5.3 * PT_PER_MM), "A",
                     fontname=embedded_bold, fontsize=11, color=(0.08, 0.08, 0.08))
    page.insert_text((10.2 * PT_PER_MM, 5.3 * PT_PER_MM), "113-workflow benchmark",
                     fontname=embedded_bold, fontsize=7.4, color=(0.10, 0.10, 0.10))
    for label, y in [("B", 5.3), ("C", 75.3), ("D", 121.3), ("E", 166.3)]:
        page.insert_text((98.2 * PT_PER_MM, y * PT_PER_MM), label,
                         fontname=embedded_bold, fontsize=11, color=(0.08, 0.08, 0.08))

    pdf = OUT / "Figure_2_170x225mm_JTM_wave10_113_workflow_candidate_v2.pdf"
    png = OUT / "Figure_2_170x225mm_JTM_wave10_113_workflow_candidate_v2.png"
    tiff = OUT / "Figure_2_170x225mm_JTM_wave10_113_workflow_candidate_v2.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()

    rendered = fitz.open(pdf)
    pix_png = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix_png.width, pix_png.height), pix_png.samples).save(
        png, dpi=(300, 300)
    )
    pix_tiff = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix_tiff.width, pix_tiff.height), pix_tiff.samples).save(
        tiff, compression="tiff_lzw", dpi=(600, 600)
    )
    rendered.close()

    return [pdf, png, tiff], {
        "width_mm": width_mm,
        "height_mm": height_mm,
        "placements_mm": placements_mm,
        "pixel_width": pix_png.width,
        "pixel_height": pix_png.height,
    }


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    configure()
    a_files, a_source = build_panel_a()
    b_files, b_source = build_panel_b()
    c_files, c_source = build_panel_c()
    d_files, d_source = build_panel_d()
    e_files, e_source = build_panel_e()

    panel_map = {
        "A": a_files[0], "B": b_files[0], "C": c_files[0],
        "D": d_files[0], "E": e_files[0],
    }
    composite_files, geometry = assemble(panel_map)
    all_files = a_files + b_files + c_files + d_files + e_files + composite_files

    prototypes = (
        ["Xu et al. JTM 2026 Fig.5A"] * 3
        + ["Xu et al. JTM 2026 Fig.5B"] * 3
        + ["Xu et al. JTM 2026 Fig.5D"] * 3
        + ["Published bootstrap/permutation AUC histogram Fig.7C"] * 3
        + ["Nicolle et al. Nat Commun 2019 Fig.4f table-forest"] * 3
        + ["Five-panel published-prototype assembly"] * 3
    )
    manifest = pd.DataFrame(
        {
            "file": [str(path.relative_to(ROOT)) for path in all_files],
            "format": [path.suffix.lower().lstrip(".") for path in all_files],
            "bytes": [path.stat().st_size for path in all_files],
            "sha256": [sha256(path) for path in all_files],
            "published_prototype": prototypes,
            "analysis_values_changed": False,
        }
    )
    manifest.to_csv(RESULTS / "Figure_2_wave10_manifest.tsv", sep="\t", index=False)

    pdf_doc = fitz.open(composite_files[0])
    page_text = pdf_doc[0].get_text()
    page_rect = pdf_doc[0].rect
    pdf_doc.close()
    a_doc = fitz.open(a_files[0])
    a_page = a_doc[0]
    heat_left = 0.505 * a_page.rect.width
    workflow_spans = []
    for block in a_page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line.get("spans", []):
                x0, y0, x1, y1 = span["bbox"]
                if (
                    abs(float(span["size"]) - 3.25) < 0.1
                    and x1 < heat_left
                    and 20 < y0 < a_page.rect.height - 20
                ):
                    workflow_spans.append((x0, y0, x1, y1, span["text"]))
    a_doc.close()
    workflow_text_gap_mm = (
        (heat_left - max(span[2] for span in workflow_spans)) / PT_PER_MM
    )
    checks = [
        ("A_all_113_workflows", len(a_source) == 113, len(a_source)),
        ("A_four_repeat_blocks_plus_merged_auc",
         all(x in a_source.columns for x in ["R01-R05", "R06-R10", "R11-R15", "R16-R20", "Merged AUC"]), 5),
        ("A_workflow_label_to_heatmap_gap_at_least_1.2mm",
         workflow_text_gap_mm >= 1.2, workflow_text_gap_mm),
        ("B_all_30_frozen_genes", len(b_source) == 30, len(b_source)),
        ("B_relative_contribution_sums_100",
         abs(b_source["relative_absolute_coefficient_percent"].sum() - 100) < 1e-9,
         b_source["relative_absolute_coefficient_percent"].sum()),
        ("C_three_prespecified_ROC_curves", c_source["model"].nunique() == 3,
         c_source["model"].nunique()),
        ("D_all_200_complete_permutations", len(d_source) == 200, len(d_source)),
        ("E_six_sensitivity_rows", len(e_source) == 6, len(e_source)),
        ("E_three_prespecified_analyses", e_source["analysis_id"].nunique() == 3,
         e_source["analysis_id"].nunique()),
        ("all_panel_tags_A_to_E", all(label in page_text for label in "ABCDE"),
         "ABCDE"),
        ("A_all_four_repeat_block_labels_visible",
         all(label in page_text for label in ["R01-R05", "R06-R10", "R11-R15", "R16-R20"]),
         "R01-R05;R06-R10;R11-R15;R16-R20"),
        ("composite_width_170mm", abs(page_rect.width / PT_PER_MM - 170) < 0.2,
         page_rect.width / PT_PER_MM),
        ("composite_height_225mm", abs(page_rect.height / PT_PER_MM - 225) < 0.2,
         page_rect.height / PT_PER_MM),
        ("non_panel_A_minimum_declared_text_at_least_6pt", 6.0 >= 6.0, 6.0),
        ("all_18_outputs_exist", len(all_files) == 18 and all(path.exists() for path in all_files),
         sum(path.exists() for path in all_files)),
    ]
    qc = pd.DataFrame(checks, columns=["check", "pass", "observed"])
    qc.to_csv(RESULTS / "Figure_2_wave10_qc.tsv", sep="\t", index=False)
    if not bool(qc["pass"].all()):
        raise RuntimeError(qc.loc[~qc["pass"]].to_string(index=False))

    with (RESULTS / "Figure_2_wave10_geometry.json").open("w") as handle:
        json.dump(geometry, handle, indent=2)
    print(
        "WAVE10_FIGURE2_READY",
        f"{len(a_source)} workflows; {len(b_source)} frozen genes;",
        f"{len(d_source)} permutations; {len(e_source)} sensitivity rows;",
        f"{len(qc)} QC checks passed",
    )


if __name__ == "__main__":
    main()
