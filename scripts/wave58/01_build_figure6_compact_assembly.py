#!/usr/bin/env python3
"""Build compact C--F panels and assemble the 170 x 225 mm Figure 6 candidate.

The script does not refit any statistic.  It reuses the frozen source tables and
preserves the already approved published visual grammars:

* C: Ao et al. 2026, Cancer Immunology Research, Figure 1C
* D: Bailey et al. 2023, Nature Communications, Figure 1c
* E: Sharifnia et al. 2019, Nature Medicine, Figure 2a
* F: Li et al. 2025, Nature Communications, Figure 5A

A and B are embedded directly from their previously approved vector PDFs.
"""

from __future__ import annotations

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
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4

FIGDIR = ROOT / "figures/jtm_main_figure6_wave58"
PANELDIR = FIGDIR / "panels"
RESULTDIR = ROOT / "results/wave58_figure6_assembly"

A_PDF = (
    ROOT
    / "figures/jtm_main_figure6_wave34/panels/"
    "Figure_6A_GeoMx_patient_region_Ao2026_grammar.pdf"
)
B_PDF = (
    ROOT
    / "figures/jtm_main_figure6_wave34/panels/"
    "Figure_6B_observable_effect_heatmap_published_grammar.pdf"
)
C_SOURCE = ROOT / "results/wave54_figure6C/Figure_6C_source.tsv"
D_SOURCE = ROOT / "results/wave55_figure6D/Figure_6D_pan_cancer_source.tsv.gz"
E_SOURCE = ROOT / "results/wave56_figure6E/Figure_6E_source.tsv"
F_SOURCE = ROOT / "results/wave57_figure6F/Figure_6F_compact_status_source.tsv"

ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
ARIAL_BOLD = Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf")

# Published-prototype colors, unchanged from the individually reviewed panels.
PERITUMOR = "#9565B0"
TUMOR = "#69AE63"
NEUTRAL = "#D1D1D1"
PAN_CANCER = "#C6C6C5"
CAL78_BLUE = "#4A5CA8"
POTENT = "#3953A4"
MID_DARK = "#8D8EC5"
MID_LIGHT = "#DAD7EC"
WEAK = "#F7F7FB"
MISSING = "#E2E2E2"
CELL_BG = "#D8EDEE"
COUNT_BG = "#B8DFF0"
COVERAGE = "#509AC0"
MR_SUPPORT = "#F08939"
COLOC_SUPPORT = "#80AA2F"
COLOC_EVALUABLE = "#9CC352"
JOINT_SUPPORT = "#A92B2B"
JOINT_BG = "#F5E8E8"
INK = "#2B2B2B"
WHITE = "#FFFFFF"
F_MATRIX_ASPECT = 0.145


def save_panel(fig: plt.Figure, stem: Path) -> Path:
    """Save a vector panel plus a 600-dpi review raster."""
    pdf = stem.with_suffix(".pdf")
    fig.savefig(pdf, facecolor="white")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    plt.close(fig)
    return pdf


def spread(values: np.ndarray, gap: float, lower: float, upper: float) -> np.ndarray:
    """Deterministically separate label positions while preserving rank order."""
    order = np.argsort(values)
    out = values.astype(float).copy()
    for index in range(1, len(order)):
        previous = order[index - 1]
        current = order[index]
        out[current] = max(out[current], out[previous] + gap)
    if out.max() > upper:
        out -= out.max() - upper
    if out.min() < lower:
        out += lower - out.min()
    return out


def build_c() -> Path:
    """Compact Ao-style patient-balanced regional volcano (76 x 38 mm)."""
    data = pd.read_csv(C_SOURCE, sep="\t")
    left = data.loc[data["display_class"].eq("Peritumor")].copy()
    right = data.loc[data["display_class"].eq("Tumor")].copy()

    fig, ax = plt.subplots(figsize=(76 * MM, 38 * MM), facecolor="white")
    ax.scatter(
        data["mean_tumor_minus_peritumor"],
        data["minus_log10_p"],
        s=3.2,
        c=NEUTRAL,
        alpha=0.68,
        edgecolors="none",
        rasterized=True,
        zorder=1,
    )
    for frame, color in ((left, PERITUMOR), (right, TUMOR)):
        ax.scatter(
            frame["mean_tumor_minus_peritumor"],
            frame["minus_log10_p"],
            s=12,
            c=color,
            edgecolors="white",
            linewidths=0.28,
            zorder=4,
        )

    # Keep the frozen five-per-arm label rule.  The shorter leader lines and
    # smaller type are assembly-only layout changes.
    left_order = left.sort_values("minus_log10_p", ascending=False, kind="stable")
    left_y = spread(left_order["minus_log10_p"].to_numpy(float), 0.18, 1.88, 2.94)
    for (_, row), y_text in zip(left_order.iterrows(), left_y):
        ax.annotate(
            str(row["gene"]),
            xy=(float(row["mean_tumor_minus_peritumor"]), float(row["minus_log10_p"])),
            xytext=(-0.26, float(y_text)),
            ha="right",
            va="center",
            fontsize=5.0,
            color=PERITUMOR,
            arrowprops={"arrowstyle": "-", "color": PERITUMOR, "lw": 0.42},
            zorder=5,
        )
    right_order = right.sort_values("minus_log10_p", ascending=False, kind="stable")
    right_y = spread(right_order["minus_log10_p"].to_numpy(float), 0.17, 0.86, 1.58)
    for (_, row), y_text in zip(right_order.iterrows(), right_y):
        ax.annotate(
            str(row["gene"]),
            xy=(float(row["mean_tumor_minus_peritumor"]), float(row["minus_log10_p"])),
            xytext=(0.23, float(y_text)),
            ha="left",
            va="center",
            fontsize=5.0,
            color=TUMOR,
            arrowprops={"arrowstyle": "-", "color": TUMOR, "lw": 0.42},
            zorder=5,
        )

    ax.axvline(0, color="#777777", lw=0.48, ls=(0, (4, 3)), zorder=0)
    ax.axhline(-np.log10(0.05), color="#A7A7A7", lw=0.42, zorder=0)
    ax.text(-0.69, 3.08, "Peritumor", color=PERITUMOR, fontsize=5.8, ha="left", va="top")
    ax.text(1.10, 3.08, "Tumor", color=TUMOR, fontsize=5.8, ha="right", va="top")
    ax.set_xlim(-0.71, 1.14)
    ax.set_ylim(-0.10, 3.16)
    ax.set_xlabel("Tumor − peritumor effect", fontsize=5.5, labelpad=2.2)
    # Plain Arial text avoids an undersized math-font subscript after assembly.
    ax.set_ylabel("−log10 paired P", fontsize=5.5, labelpad=2.3)
    ax.tick_params(axis="both", labelsize=5.0, width=0.45, length=2.0, colors=INK, pad=1.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(0.48)
    ax.spines[["left", "bottom"]].set_color(INK)
    fig.subplots_adjust(left=0.135, right=0.992, bottom=0.22, top=0.985)
    return save_panel(fig, PANELDIR / "Figure_6C_compact_Ao2026_Fig1C_v1")


def build_d() -> Path:
    """Compact Bailey-style pan-cancer dependency violins (158 x 32 mm)."""
    data = pd.read_csv(D_SOURCE, sep="\t")
    model_col = data.columns[0]
    cal = data.loc[data["model_role"].eq("CAL-78"), ["gene", "gene_effect"]].copy()
    # Preserve the frozen display order stored in the source table.
    order = list(dict.fromkeys(data["gene"].tolist()))
    distributions = [
        data.loc[data["gene"].eq(gene), "gene_effect"].dropna().to_numpy(float)
        for gene in order
    ]
    cal_values = cal.set_index("gene").loc[order, "gene_effect"].to_numpy(float)

    fig, ax = plt.subplots(figsize=(158 * MM, 32 * MM), facecolor="white")
    positions = np.arange(len(order), dtype=float)
    parts = ax.violinplot(
        distributions,
        positions=positions,
        widths=0.72,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        bw_method="scott",
    )
    for body in parts["bodies"]:
        body.set_facecolor(PAN_CANCER)
        body.set_edgecolor("none")
        body.set_alpha(1.0)
        body.set_zorder(1)
    ax.scatter(
        positions,
        cal_values,
        s=15,
        marker="D",
        c=CAL78_BLUE,
        edgecolors="white",
        linewidths=0.35,
        zorder=4,
    )
    ax.axhline(0, color="#B6B6B6", lw=0.45, zorder=0)
    ax.axhline(-0.5, color=CAL78_BLUE, lw=0.48, ls=(0, (4, 3)), alpha=0.80, zorder=0)
    ax.yaxis.grid(True, color="#EAEAEA", linewidth=0.40, zorder=0)
    ax.set_xlim(-0.65, len(order) - 0.35)
    # The small upper margin keeps the +1 tick fully inside the compact PDF.
    ax.set_ylim(-3.35, 1.12)
    ax.set_xticks(positions)
    ax.set_xticklabels(order, rotation=48, ha="right", rotation_mode="anchor", fontsize=5.2)
    ax.set_yticks([-3, -2, -1, 0, 1])
    ax.set_ylabel("Chronos gene effect", fontsize=5.7, labelpad=2.5)
    ax.tick_params(axis="y", labelsize=5.1, width=0.45, length=2.0, colors=INK, pad=1.5)
    ax.tick_params(axis="x", width=0, length=0, pad=1.5, colors=INK)
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["left"].set_linewidth(0.48)
    ax.legend(
        handles=[
            Line2D(
                [0], [0], marker="D", color="none", markerfacecolor=CAL78_BLUE,
                markeredgecolor="white", markeredgewidth=0.35, markersize=3.6,
                label="CAL-78",
            )
        ],
        loc="upper left",
        frameon=False,
        fontsize=5.3,
        handletextpad=0.25,
        borderaxespad=0.1,
    )
    fig.subplots_adjust(left=0.057, right=0.996, bottom=0.32, top=0.98)
    return save_panel(fig, PANELDIR / "Figure_6D_compact_Bailey2023_Fig1c_v1")


def build_e() -> Path:
    """Compact Sharifnia-style 20 x 10 GDSC heatmap (158 x 49 mm)."""
    source = pd.read_csv(E_SOURCE, sep="\t")
    drugs = (
        source[["drug_order", "drug"]]
        .drop_duplicates()
        .sort_values("drug_order", kind="stable")["drug"]
        .tolist()
    )
    ordered_columns = (
        source[["column_order", "dataset", "model"]]
        .drop_duplicates()
        .sort_values("column_order", kind="stable")
    )
    columns = list(zip(ordered_columns["dataset"], ordered_columns["model"]))
    matrix = np.full((len(drugs), len(columns)), np.nan)
    for _, row in source.iterrows():
        i = int(row["drug_order"]) - 1
        j = int(row["column_order"]) - 1
        if row["measurement_status"] == "MEASURED":
            matrix[i, j] = float(row["auc_percentile"])

    cmap = LinearSegmentedColormap.from_list(
        "sharifnia_fig2a_potency", [POTENT, MID_DARK, MID_LIGHT, WEAK], N=256
    )
    cmap.set_bad(MISSING)
    fig = plt.figure(figsize=(158 * MM, 49 * MM), facecolor="white")
    ax = fig.add_axes([0.205, 0.19, 0.655, 0.73])
    mesh = ax.pcolormesh(
        np.arange(matrix.shape[1] + 1),
        np.arange(matrix.shape[0] + 1),
        matrix,
        cmap=cmap,
        vmin=0,
        vmax=1,
        shading="flat",
        edgecolors="white",
        linewidth=0.30,
    )
    ax.set_xlim(0, matrix.shape[1])
    ax.set_ylim(matrix.shape[0], 0)
    ax.set_xticks(np.arange(matrix.shape[1]) + 0.5)
    ax.set_xticklabels(
        [model for _, model in columns],
        rotation=42,
        ha="right",
        rotation_mode="anchor",
        fontsize=5.0,
    )
    ax.set_yticks(np.arange(matrix.shape[0]) + 0.5)
    ax.set_yticklabels(drugs, fontsize=5.2)
    ax.tick_params(axis="both", length=0, pad=1.7, colors=INK)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.axvline(5, color="white", lw=2.3, zorder=4)
    ax.axvline(5, color="#B8B8B8", lw=0.40, zorder=5)
    ax.text(0.25, 1.018, "GDSC1", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.8)
    ax.text(0.75, 1.018, "GDSC2", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.8)

    cax = fig.add_axes([0.89, 0.39, 0.013, 0.38])
    cbar = fig.colorbar(mesh, cax=cax, ticks=[0, 0.5, 1])
    cbar.ax.invert_yaxis()
    cbar.ax.tick_params(labelsize=4.8, width=0.4, length=1.8, pad=1.5)
    cbar.outline.set_linewidth(0.42)
    cbar.set_label("AUC percentile\nlower = more sensitive", fontsize=5.0, labelpad=2.5)
    fig.legend(
        handles=[Patch(facecolor=MISSING, edgecolor="#BEBEBE", linewidth=0.35, label="Not measured")],
        loc="upper left",
        bbox_to_anchor=(0.872, 0.30),
        frameon=False,
        fontsize=4.8,
        handlelength=0.9,
        handleheight=0.65,
        handletextpad=0.35,
        borderaxespad=0,
    )
    return save_panel(fig, PANELDIR / "Figure_6E_compact_Sharifnia2019_Fig2a_v1")


def build_f() -> Path:
    """Compact Li-style categorical evidence matrix (158 x 38 mm)."""
    frame = pd.read_csv(F_SOURCE, sep="\t")
    columns = [
        ("signal_count", "Signal\ncount", "count"),
        ("mr_evaluable", "Tested", "coverage"),
        ("mr_nominal", "Nominal", "mr"),
        ("mr_fdr", "FDR", "mr"),
        ("fibroblast_pp_h4", "Fib", "coloc"),
        ("muscle_pp_h4", "Muscle", "coloc"),
    ]
    fig = plt.figure(figsize=(158 * MM, 38 * MM), facecolor="white")
    ax = fig.add_axes([0.12, 0.22, 0.84, 0.58])
    n_rows = len(frame)
    n_cols = len(columns)
    ax.set_xlim(0, n_cols + 1)
    ax.set_ylim(n_rows, 0)
    ax.set_aspect(F_MATRIX_ASPECT)

    for row_index, row in frame.iterrows():
        for column_index, (field, _label, kind) in enumerate(columns):
            value = row[field]
            if kind == "count":
                background = COUNT_BG
            elif kind == "coloc" and pd.isna(value):
                background = "#D9D9D9"
            else:
                background = CELL_BG
            ax.add_patch(
                Rectangle(
                    (column_index, row_index), 1, 1,
                    facecolor=background, edgecolor=WHITE, linewidth=0.75,
                )
            )
            if kind == "count":
                ax.text(
                    column_index + 0.5, row_index + 0.5, str(int(value)),
                    ha="center", va="center", fontsize=5.2, fontweight="bold", color=INK,
                )
            elif kind == "coloc" and not pd.isna(value):
                ax.scatter(
                    column_index + 0.5, row_index + 0.5,
                    s=19, c=COLOC_SUPPORT if float(value) >= 0.70 else COLOC_EVALUABLE,
                    edgecolors="none", zorder=5,
                )
            elif kind != "coloc" and bool(value):
                ax.scatter(
                    column_index + 0.5, row_index + 0.5,
                    s=19, c=COVERAGE if kind == "coverage" else MR_SUPPORT,
                    edgecolors="none", zorder=5,
                )

    for x in [1, 4, 6]:
        ax.axvline(x, color=WHITE, lw=1.8, zorder=8)
    for y in [6, 7, 12]:
        ax.axhline(y, color=WHITE, lw=1.8, zorder=8)

    joint_x, joint_width = n_cols + 0.08, 0.84
    ax.add_patch(
        Rectangle(
            (joint_x, 0), joint_width, n_rows,
            facecolor=JOINT_BG, edgecolor=WHITE, linewidth=0.8, zorder=10,
        )
    )
    ax.text(
        joint_x + joint_width / 2, n_rows / 2 - 0.18,
        f"{int(frame['joint_upgrade'].sum())}/{len(frame)}",
        ha="center", va="center", fontsize=6.9, fontweight="bold",
        color=JOINT_SUPPORT, zorder=11,
    )
    ax.text(
        joint_x + joint_width / 2, n_rows / 2 + 0.65, "upgraded",
        ha="center", va="center", fontsize=4.6, color="#737373", zorder=11,
    )

    ax.set_xticks(np.arange(n_cols) + 0.5, [label for _, label, _ in columns], fontsize=5.1)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=2.2, colors=INK)
    ax.set_yticks(np.arange(n_rows) + 0.5, frame["gene_symbol"], fontsize=5.2)
    ax.tick_params(axis="y", length=0, pad=2.5, colors=INK)
    for label in ax.get_yticklabels():
        label.set_fontstyle("italic")
    for spine in ax.spines.values():
        spine.set_visible(False)

    bracket_y = -2.05
    groups = [
        (1, 4, "MR", MR_SUPPORT),
        (4, 6, "Coloc", COLOC_SUPPORT),
        (joint_x, joint_x + joint_width, "Joint", JOINT_SUPPORT),
    ]
    for left, right, label, color in groups:
        ax.plot([left + 0.10, right - 0.10], [bracket_y, bracket_y], color=color, lw=0.72, clip_on=False)
        ax.plot([left + 0.10, left + 0.10], [bracket_y, bracket_y + 0.20], color=color, lw=0.72, clip_on=False)
        ax.plot([right - 0.10, right - 0.10], [bracket_y, bracket_y + 0.20], color=color, lw=0.72, clip_on=False)
        ax.text(
            (left + right) / 2, bracket_y - 0.15, label,
            ha="center", va="bottom", fontsize=5.3, color=INK,
        )

    fig.legend(
        handles=[
            Line2D([], [], marker="o", linestyle="none", markerfacecolor=COLOC_EVALUABLE,
                   markeredgecolor="none", markersize=3.2, label="Evaluable; PP.H4 < 0.70"),
            Line2D([], [], marker="o", linestyle="none", markerfacecolor=COLOC_SUPPORT,
                   markeredgecolor="none", markersize=3.2, label="PP.H4 ≥ 0.70"),
            Rectangle((0, 0), 1, 1, facecolor="#D9D9D9", edgecolor="none", label="Not evaluable"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.60, 0.035),
        ncol=3,
        frameon=False,
        fontsize=4.8,
        handletextpad=0.3,
        columnspacing=0.85,
        borderaxespad=0,
    )
    return save_panel(fig, PANELDIR / "Figure_6F_compact_Li2025_Fig5A_v1")


def mm_rect(x: float, y: float, width: float, height: float) -> fitz.Rect:
    return fitz.Rect(
        x * PT_PER_MM,
        y * PT_PER_MM,
        (x + width) * PT_PER_MM,
        (y + height) * PT_PER_MM,
    )


def assemble(
    panel_paths: dict[str, Path],
    output_name: str = "Figure_6_170x225mm_JTM_wave58_compact_CDEF_v1.pdf",
) -> tuple[Path, list[dict]]:
    """Embed all vector panels on the fixed JTM page and add panel letters."""
    page_width_mm, page_height_mm = 170.0, 225.0
    slots = {
        "A": (6.0, 4.0, 158.0, 48.0),
        "B": (6.0, 55.0, 76.0, 38.0),
        "C": (88.0, 55.0, 76.0, 38.0),
        "D": (6.0, 96.0, 158.0, 32.0),
        "E": (6.0, 131.0, 158.0, 49.0),
        "F": (6.0, 183.0, 158.0, 38.0),
    }
    document = fitz.open()
    page = document.new_page(width=page_width_mm * PT_PER_MM, height=page_height_mm * PT_PER_MM)
    layout_rows: list[dict] = []
    for label in "ABCDEF":
        path = panel_paths[label]
        source = fitz.open(path)
        source_rect = source[0].rect
        x, y, w, h = slots[label]
        target = mm_rect(x, y, w, h)
        source_aspect = source_rect.width / source_rect.height
        target_aspect = target.width / target.height
        if source_aspect > target_aspect:
            fitted_w = target.width
            fitted_h = fitted_w / source_aspect
            fitted = fitz.Rect(target.x0, target.y0 + (target.height - fitted_h) / 2, target.x1, target.y0 + (target.height + fitted_h) / 2)
        else:
            fitted_h = target.height
            fitted_w = fitted_h * source_aspect
            fitted = fitz.Rect(target.x0 + (target.width - fitted_w) / 2, target.y0, target.x0 + (target.width + fitted_w) / 2, target.y1)
        page.show_pdf_page(fitted, source, 0, keep_proportion=True, overlay=True)
        source.close()
        # B and C share one row; C therefore needs its own left-of-panel label
        # rather than reusing the page margin occupied by B.
        label_x_mm = 83.8 if label == "C" else 1.8
        page.insert_text(
            fitz.Point(label_x_mm * PT_PER_MM, (y + 4.0) * PT_PER_MM),
            label,
            fontsize=9.0,
            fontname=f"F{label}",
            fontfile=str(ARIAL_BOLD),
            color=(0.08, 0.08, 0.08),
            overlay=True,
        )
        layout_rows.append(
            {
                "panel": label,
                "source_pdf": str(path.relative_to(ROOT)),
                "slot_x_mm": x,
                "slot_y_mm": y,
                "slot_width_mm": w,
                "slot_height_mm": h,
                "fitted_width_mm": fitted.width / PT_PER_MM,
                "fitted_height_mm": fitted.height / PT_PER_MM,
                "published_prototype": {
                    "A": "Ao et al. 2026 Figure 1C heatmap grammar",
                    "B": "published effect-size heatmap grammar",
                    "C": "Ao et al. 2026 Figure 1C",
                    "D": "Bailey et al. 2023 Figure 1c",
                    "E": "Sharifnia et al. 2019 Figure 2a",
                    "F": "Li et al. 2025 Figure 5A",
                }[label],
            }
        )

    output = FIGDIR / output_name
    document.save(output, garbage=4, deflate=True)
    document.close()
    return output, layout_rows


def export_rasters(pdf_path: Path) -> tuple[Path, Path]:
    document = fitz.open(pdf_path)
    page = document[0]
    png_path = pdf_path.with_suffix(".png")
    tiff_path = pdf_path.with_suffix(".tiff")
    png_pix = page.get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    # Pillow records the intended print resolution in both raster outputs.
    from PIL import Image

    png_image = Image.frombytes("RGB", (png_pix.width, png_pix.height), png_pix.samples)
    png_image.save(png_path, dpi=(300, 300), optimize=True)
    tiff_pix = page.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    image = Image.frombytes("RGB", (tiff_pix.width, tiff_pix.height), tiff_pix.samples)
    image.save(tiff_path, compression="tiff_lzw", dpi=(600, 600))
    document.close()
    return png_path, tiff_path


def audit(pdf_path: Path, layout_rows: list[dict]) -> dict:
    document = fitz.open(pdf_path)
    page = document[0]
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        if "lines" in block
        for line in block["lines"]
        for span in line["spans"]
        if str(span.get("text", "")).strip()
    ]
    page_rect = page.rect
    out_of_bounds = []
    for span in spans:
        rect = fitz.Rect(span["bbox"])
        if not page_rect.contains(rect):
            out_of_bounds.append(span["text"])
    fonts = sorted({span["font"] for span in spans})
    audit_result = {
        "page_width_mm": page_rect.width / PT_PER_MM,
        "page_height_mm": page_rect.height / PT_PER_MM,
        "text_span_count": len(spans),
        "minimum_text_size_pt": min(span["size"] for span in spans),
        "maximum_text_size_pt": max(span["size"] for span in spans),
        "font_names": fonts,
        "out_of_bounds_text_count": len(out_of_bounds),
        "out_of_bounds_text": out_of_bounds,
        "statistics_refit": False,
        "layout": layout_rows,
    }
    document.close()
    return audit_result


def main() -> None:
    PANELDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)
    for required in [A_PDF, B_PDF, C_SOURCE, D_SOURCE, E_SOURCE, F_SOURCE, ARIAL_BOLD]:
        if not required.exists():
            raise FileNotFoundError(required)

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 5.5,
            "axes.linewidth": 0.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    panel_paths = {
        "A": A_PDF,
        "B": B_PDF,
        "C": build_c(),
        "D": build_d(),
        "E": build_e(),
        "F": build_f(),
    }
    pdf_path, layout_rows = assemble(panel_paths)
    png_path, tiff_path = export_rasters(pdf_path)
    audit_result = audit(pdf_path, layout_rows)

    pd.DataFrame(layout_rows).to_csv(
        RESULTDIR / "Figure_6_wave58_layout_manifest.tsv", sep="\t", index=False
    )
    with (RESULTDIR / "Figure_6_wave58_audit.json").open("w", encoding="utf-8") as handle:
        json.dump(audit_result, handle, ensure_ascii=False, indent=2)
    summary = {
        "status": "CANDIDATE_NOT_ACTIVATED",
        "release_protection": "Wave52 active release not overwritten",
        "figure_pdf": str(pdf_path.relative_to(ROOT)),
        "figure_png": str(png_path.relative_to(ROOT)),
        "figure_tiff": str(tiff_path.relative_to(ROOT)),
        "page_mm": [170, 225],
        "statistics_refit": False,
        "panel_count": 6,
        "out_of_bounds_text_count": audit_result["out_of_bounds_text_count"],
    }
    with (RESULTDIR / "Figure_6_wave58_candidate_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)
    print(json.dumps({**summary, "minimum_text_size_pt": audit_result["minimum_text_size_pt"]}, indent=2))


if __name__ == "__main__":
    main()
