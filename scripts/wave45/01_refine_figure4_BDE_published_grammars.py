#!/usr/bin/env python3
"""Wave45 refinement of Figure 4 panels B, D and E.

The biological calls and source tables remain frozen.  Only display grammar is
changed: B becomes an annotated patient burden heatmap, D becomes a normalized
effect-removal composition chart, and E becomes a point-free half-violin/box
distribution display.  Panels A and C are inherited unchanged from Wave44.
"""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment/matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageOps
from scipy.stats import gaussian_kde


BASE_SCRIPT = ROOT / "scripts/wave44/01_rebuild_figure4_from_high_impact_prototypes.py"
spec = importlib.util.spec_from_file_location("wave44_base", BASE_SCRIPT)
base = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(base)

base.OUT = ROOT / "figures/jtm_main_figure4_wave45"
base.PANELS = base.OUT / "panels"
base.RESULTS = ROOT / "results/wave45_figure4"
base.LOCK = ROOT / "config/wave45_figure4_BDE_prototype_lock.tsv"
base.OUT.mkdir(parents=True, exist_ok=True)
base.PANELS.mkdir(parents=True, exist_ok=True)
base.RESULTS.mkdir(parents=True, exist_ok=True)

PAPER = "#FFFFFF"
INK = "#1D2529"
MUTED = "#6F777B"
RULE = "#D9DEDF"
PALE = "#E9EDEC"
TERRACOTTA = "#A94E3F"
TERRACOTTA_DARK = "#7F352E"
SLATE = "#496E87"
TEAL = "#3F7C77"
SAND = "#B69A61"
GRADE_COLORS = {"low": SLATE, "intermediate": SAND, "high": TERRACOTTA}


def build_b(frame: pd.DataFrame) -> list[Path]:
    """Annotated sample burden heatmap after GLASS/Nature Cancer sample summaries."""
    fig = plt.figure(figsize=(75 * base.MM, 61 * base.MM))
    ax = fig.add_axes([0.12, 0.28, 0.81, 0.30])
    values = frame.p7_high_pct.to_numpy(float)[None, :]
    cmap = LinearSegmentedColormap.from_list(
        "p7_burden", ["#F4F1ED", "#D8AAA0", TERRACOTTA_DARK], 256
    )
    image = ax.imshow(values, aspect="auto", cmap=cmap, vmin=0, vmax=20,
                      interpolation="nearest")
    ax.set_xticks(np.arange(len(frame)), [p.split("_")[1] for p in frame.patient_id])
    ax.set_yticks([0], ["P7-high"])
    ax.tick_params(axis="x", length=0, pad=2.0, labelsize=4.6)
    ax.tick_params(axis="y", length=0, pad=3.0, labelsize=4.7)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for x, row in enumerate(frame.itertuples(index=False)):
        value = float(row.p7_high_pct)
        color = PAPER if value >= 12 else INK
        ax.text(x, 0, f"{value:.1f}%", ha="center", va="center",
                fontsize=5.0, fontweight="bold", color=color)
        ax.text(x, 0.92, f"{int(row.n_p7_high)}/{int(row.n_primary_malignant)}",
                transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=4.1, color=MUTED)

    grade_ax = fig.add_axes([0.12, 0.655, 0.81, 0.055])
    grade_rgb = np.asarray([to_rgb(GRADE_COLORS[g]) for g in frame.grade])[None, :, :]
    grade_ax.imshow(grade_rgb, aspect="auto", interpolation="nearest")
    grade_ax.set_xticks([]); grade_ax.set_yticks([])
    for spine in grade_ax.spines.values():
        spine.set_visible(False)
    fig.text(0.105, 0.682, "Grade", ha="right", va="center",
             fontsize=4.2, color=MUTED)
    for x, label in zip([1, 3, 4.5], ["Low", "Intermediate", "High"]):
        grade_ax.text(x, 1.40, label, ha="center", va="bottom",
                      fontsize=4.3, color=INK, fontweight="bold")

    cax = fig.add_axes([0.53, 0.155, 0.31, 0.027])
    colorbar = fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[0, 10, 20])
    colorbar.outline.set_linewidth(0.35)
    colorbar.ax.tick_params(labelsize=4.1, length=1.3, pad=1.0)
    fig.text(0.445, 0.169, "Fraction (%)", ha="right", va="center",
             fontsize=4.1, color=MUTED)
    fig.text(0.12, 0.955, "Patient-level P7-high burden", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.12, 0.205, "P7-high cells / primary malignant cells",
             ha="left", va="center", fontsize=4.0, color=MUTED)
    return base.save_panel(fig, "Figure_4B_patient_P7_high_burden_heatmap", 75, 61)


def build_d(source: pd.DataFrame) -> list[Path]:
    """Normalize heterogeneous effect units into retained-versus-removed shares."""
    fig = plt.figure(figsize=(98 * base.MM, 59 * base.MM))
    ax = fig.add_axes([0.34, 0.17, 0.47, 0.72])
    n = len(source)
    y = np.array([0, 1, 2, 3.35, 4.35, 5.35, 6.70, 7.70], dtype=float)
    attenuation = source.attenuation_pct.to_numpy(float)
    retained = 100 - attenuation
    ax.barh(y, attenuation, height=0.62, color=TEAL, edgecolor=PAPER,
            linewidth=0.35, label="Effect removed")
    ax.barh(y, retained, left=attenuation, height=0.62, color=PALE,
            edgecolor=PAPER, linewidth=0.35, label="Residual effect")
    ax.set_xlim(0, 100); ax.set_ylim(-0.75, 8.45); ax.invert_yaxis()
    ax.set_xticks([0, 50, 100]); ax.set_xlabel("Original effect (%)")
    ax.set_yticks([])
    ax.grid(axis="x", color=RULE, lw=0.35, zorder=0)
    base.clean(ax, left=False, bottom=True)

    short = [
        "E-MTAB-7264 | Original", "E-MTAB-7264 | No Core12",
        "E-MTAB-7264 | No model30", "GSE299759 | Original",
        "GSE299759 | No Core12", "GSE299759 | No model30",
        "model30", "Core12 | post-external",
    ]
    for yi, label, row in zip(y, short, source.itertuples(index=False)):
        ax.text(-2.0, yi, label, ha="right", va="center", clip_on=False,
                fontsize=4.05, color=SLATE if row.evidence == "scRNA" else INK,
                fontweight="bold" if row.evidence == "scRNA" else "normal")
        ax.text(min(row.attenuation_pct - 1.5, 94), yi, f"{row.attenuation_pct:.1f}%",
                ha="right", va="center", fontsize=4.25, color=PAPER,
                fontweight="bold")
        symbol = "β" if row.evidence == "Bulk" else "Δ"
        ax.text(103.0, yi, f"{symbol} {row.before:.2f}→{row.after:.2f}",
                ha="left", va="center", clip_on=False, fontsize=4.05, color=MUTED)

    fig.text(0.012, 0.935, "Effect removed after P7 adjustment", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.012, 0.765, "Bulk overlap audit", ha="left", va="center",
             fontsize=4.4, fontweight="bold", color=MUTED)
    fig.text(0.012, 0.300, "Single-cell decomposition", ha="left", va="center",
             fontsize=4.4, fontweight="bold", color=SLATE)
    fig.legend(handles=[Patch(facecolor=TEAL, edgecolor="none", label="Effect removed"),
                        Patch(facecolor=PALE, edgecolor="none", label="Residual effect")],
               frameon=False, ncol=2, loc="upper right", bbox_to_anchor=(0.985, 0.95),
               handlelength=0.8, handletextpad=0.3, columnspacing=0.75)
    return base.save_panel(fig, "Figure_4D_effect_removed_composition", 98, 59)


def build_e(frame: pd.DataFrame) -> list[Path]:
    """Point-free half-violin plus compact box summaries."""
    fig = plt.figure(figsize=(57 * base.MM, 59 * base.MM))
    ax = fig.add_axes([0.24, 0.20, 0.72, 0.68])
    order = ["model30", "core12_post_external"]
    labels = ["model30", "Core12\npost-external"]
    colors = [SLATE, TERRACOTTA]
    distributions = [
        frame.loc[frame.signature.eq(signature), "attenuation_pct"].to_numpy(float)
        for signature in order
    ]
    for position, values, color in zip([1, 2], distributions, colors):
        ygrid = np.linspace(values.min(), values.max(), 256)
        density = gaussian_kde(values, bw_method=0.28)(ygrid)
        density = density / density.max() * 0.38
        ax.fill_betweenx(ygrid, position + 0.03, position + 0.03 + density,
                         facecolor=color, alpha=0.90, linewidth=0)
        ax.plot(position + 0.03 + density, ygrid, color=color, lw=0.45)

        q1, median, q3 = np.quantile(values, [0.25, 0.5, 0.75])
        iqr = q3 - q1
        low = max(values.min(), q1 - 1.5 * iqr)
        high = min(values.max(), q3 + 1.5 * iqr)
        box_x = position - 0.11
        ax.plot([box_x, box_x], [low, high], color=color, lw=0.65)
        ax.add_patch(Rectangle((position - 0.18, q1), 0.14, q3 - q1,
                               facecolor=PAPER, edgecolor=color, linewidth=0.65))
        ax.plot([position - 0.18, position - 0.04], [median, median],
                color=INK, lw=0.85)
        ax.text(position + 0.24, min(101.1, values.max() + 0.35), f"{median:.1f}%",
                ha="center", va="bottom", fontsize=4.5, color=INK,
                fontweight="bold")

    ax.set_xlim(0.62, 2.55); ax.set_ylim(81.5, 101.6)
    ax.set_yticks([82, 86, 90, 94, 98]); ax.set_ylabel("Attenuation (%)")
    ax.set_xticks([1, 2], labels)
    ax.tick_params(axis="x", length=0, pad=2.2)
    ax.grid(axis="y", color=RULE, lw=0.35, zorder=0)
    base.clean(ax)
    fig.text(0.24, 0.955, "Patient-balanced attenuation", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.24, 0.075, "200 deterministic draws per signature", ha="left",
             va="center", fontsize=4.0, color=MUTED)
    return base.save_panel(fig, "Figure_4E_half_violin_box", 57, 59)


def assemble(panel_map: dict[str, Path]):
    placements = {
        "A": (5.0, 6.0, 75.0, 61.0), "B": (90.0, 6.0, 75.0, 61.0),
        "C": (5.0, 76.0, 160.0, 76.0),
        "D": (5.0, 160.0, 98.0, 59.0), "E": (108.0, 160.0, 57.0, 59.0),
    }
    letters = {"A": (1.4, 10.6), "B": (86.4, 10.6), "C": (1.4, 80.6),
               "D": (1.4, 164.6), "E": (104.4, 164.6)}
    doc = fitz.open()
    page = doc.new_page(width=base.WIDTH_MM * base.PT_PER_MM,
                        height=base.HEIGHT_MM * base.PT_PER_MM)
    for label, (x, y, width, height) in placements.items():
        source = fitz.open(panel_map[label])
        page.show_pdf_page(fitz.Rect(x * base.PT_PER_MM, y * base.PT_PER_MM,
                                     (x + width) * base.PT_PER_MM,
                                     (y + height) * base.PT_PER_MM),
                           source, 0, keep_proportion=True)
        source.close()
    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    for label, (x, y) in letters.items():
        page.insert_text((x * base.PT_PER_MM, y * base.PT_PER_MM), label,
                         fontname="ArialBoldEmbedded", fontsize=10.2,
                         color=(0.07, 0.07, 0.07))
    pdf = base.OUT / "Figure_4_170x225mm_JTM_wave45_BDE_refined_v1.pdf"
    png = base.OUT / "Figure_4_170x225mm_JTM_wave45_BDE_refined_v1.png"
    tiff = base.OUT / "Figure_4_170x225mm_JTM_wave45_BDE_refined_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True); doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    gray = base.OUT / "Figure_4_wave45_grayscale_check.png"
    with Image.open(png) as image:
        ImageOps.grayscale(image).save(gray, dpi=(300, 300))
    return [pdf, png, tiff, gray], placements


def main() -> None:
    base.build_b = build_b
    base.build_d = build_d
    base.build_e = build_e
    base.assemble = assemble
    base.main()
    renames = {
        "Figure_4_wave44_qc.tsv": "Figure_4_wave45_qc.tsv",
        "Figure_4_wave44_manifest.tsv": "Figure_4_wave45_manifest.tsv",
        "Figure_4_wave44_geometry.json": "Figure_4_wave45_geometry.json",
        "Figure_4_wave44_build_metadata.json": "Figure_4_wave45_build_metadata.json",
    }
    for old_name, new_name in renames.items():
        old = base.RESULTS / old_name
        if old.exists():
            old.replace(base.RESULTS / new_name)
    metadata = {
        "wave": 45,
        "panels_changed": ["B", "D", "E"],
        "panels_unchanged": ["A", "C"],
        "analysis_values_changed": False,
        "forbidden_raw_point_clouds": True,
        "display_grammars": {
            "B": "annotated patient burden heatmap",
            "D": "normalized effect-removed composition bars",
            "E": "point-free half-violin with compact box summary",
        },
    }
    (base.RESULTS / "Figure_4_wave45_refinement.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print("WAVE45_FIGURE4_BDE_READY")


if __name__ == "__main__":
    main()
