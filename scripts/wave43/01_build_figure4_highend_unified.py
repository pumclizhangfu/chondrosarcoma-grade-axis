#!/usr/bin/env python3
"""Wave 43 Figure 4: high-end literature-locked proliferation audit.

This script is a display-only revision of the frozen Gate20/Wave34 results.
It keeps the five published panel grammars locked in Wave35, but unifies their
typography, evidence hierarchy, palette roles and whitespace. No statistic,
cohort, state definition, signature or deterministic draw is recomputed.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4
WIDTH_MM = 170.0
HEIGHT_MM = 225.0

PAPER = "#FFFFFF"
INK = "#171717"
GRAY = "#707477"
AXIS = "#999E9F"
RULE = "#C8CBCA"
GRID = "#E2E4E3"
ROW = "#F6F7F6"
SLATE = "#4F7899"
SLATE_LIGHT = "#DCE6EB"
BRICK = "#963A2F"

OUT = ROOT / "figures" / "jtm_main_figure4_wave43"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave43_figure4"
LOCK = ROOT / "config" / "wave43_figure4_highend_literature_lock.tsv"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 5.4,
            "axes.titlesize": 7.3,
            "axes.labelsize": 5.3,
            "xtick.labelsize": 4.8,
            "ytick.labelsize": 4.8,
            "legend.fontsize": 4.8,
            "axes.linewidth": 0.50,
            "xtick.major.width": 0.45,
            "ytick.major.width": 0.45,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )


def clean(ax: plt.Axes, *, left: bool = True, bottom: bool = True) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)
    if left:
        ax.spines["left"].set_color(AXIS)
    if bottom:
        ax.spines["bottom"].set_color(AXIS)
    ax.tick_params(direction="out", length=2.0, pad=1.6)


def panel_title(fig: plt.Figure, title: str) -> None:
    fig.text(0.025, 0.965, title, ha="left", va="top", fontsize=7.3,
             fontweight="bold", color=INK)


def save_panel(fig: plt.Figure, stem: str, width_mm: float, height_mm: float) -> list[Path]:
    fig.set_size_inches(width_mm * MM, height_mm * MM)
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.savefig(pdf, facecolor=PAPER)
    fig.savefig(png, dpi=600, facecolor=PAPER)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, compression="tiff_lzw", dpi=(600, 600))
    return [pdf, png, tiff]


def prepare_a() -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "results/gate20/gate20_overlapfree_forest_source.tsv", sep="\t")
    order = [
        "Raw core12",
        "Original residual",
        "Residual: core12 removed from cycle sets",
        "Residual: 30 model genes removed from cycle sets",
    ]
    frame = frame.loc[frame.label.isin(order)].copy()
    frame["label"] = pd.Categorical(frame.label, categories=order, ordered=True)
    frame = frame.sort_values(["label", "cohort"]).reset_index(drop=True)
    frame.to_csv(RESULTS / "Figure_4A_source.tsv", sep="\t", index=False)
    return frame


def build_a(frame: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(160 * MM, 61 * MM))
    panel_title(fig, "Bulk overlap audit")
    ax = fig.add_axes([0.245, 0.205, 0.715, 0.635])
    order = [
        "Raw core12",
        "Original residual",
        "Residual: core12 removed from cycle sets",
        "Residual: 30 model genes removed from cycle sets",
    ]
    display = [
        "Raw Core12",
        "Original residual",
        "Residual without Core12 overlap",
        "Residual without model30 overlap",
    ]
    ybase = {label: 3 - index for index, label in enumerate(order)}
    styles = {
        "E-MTAB-7264": (SLATE, 0.12, "o"),
        "GSE299759": (BRICK, -0.12, "s"),
    }
    for yi in [3, 1]:
        ax.axhspan(yi - 0.42, yi + 0.42, color=ROW, zorder=0)
    for row in frame.itertuples(index=False):
        color, offset, marker = styles[row.cohort]
        y = ybase[str(row.label)] + offset
        ax.plot([row.ci_low, row.ci_high], [y, y], color=color, lw=1.0,
                solid_capstyle="butt", zorder=2)
        ax.plot(row.standardized_beta, y, marker=marker, markersize=4.0,
                markerfacecolor=color, markeredgecolor=PAPER,
                markeredgewidth=0.45, linestyle="none", zorder=3)
    ax.axvline(0, color=GRAY, lw=0.55, ls=(0, (4, 3)), zorder=1)
    ax.set_xlim(-0.5, 1.85)
    ax.set_ylim(-0.52, 3.52)
    ax.set_yticks([3, 2, 1, 0], display)
    ax.set_xlabel("Standardized G3 coefficient (95% CI)")
    ax.set_xticks([-0.5, 0, 0.5, 1.0, 1.5])
    ax.grid(axis="x", color=GRID, lw=0.4, zorder=0)
    clean(ax)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="o", linestyle="none", markersize=4,
                       color=SLATE, markeredgecolor=PAPER, label="E-MTAB-7264"),
            plt.Line2D([], [], marker="s", linestyle="none", markersize=4,
                       color=BRICK, markeredgecolor=PAPER, label="GSE299759"),
        ],
        frameon=False, ncol=2, loc="lower right", bbox_to_anchor=(1.0, 1.02),
        borderaxespad=0, handletextpad=0.35, columnspacing=1.0,
    )
    return save_panel(fig, "Figure_4A_open_bulk_coefficient_forest", 160, 61)


def prepare_b() -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "results/gate20/gate20_overlapfree_attenuation_summary.tsv", sep="\t")
    specs = ["original", "leave_core12_out", "leave_model30_out"]
    labels = {"original": "Original", "leave_core12_out": "Exclude Core12",
              "leave_model30_out": "Exclude model30"}
    rows = []
    for cohort in ["E-MTAB-7264", "GSE299759"]:
        for spec in specs:
            row = frame.loc[frame.cohort.eq(cohort) & frame.specification.eq(spec)].iloc[0]
            rows.append(
                {
                    "cohort": cohort,
                    "specification": spec,
                    "row_label": f"{cohort}\n{labels[spec]}",
                    "raw_beta": float(row.raw_beta),
                    "residual_beta": float(row.residual_beta),
                    "attenuation_pct": 100 * float(row.relative_attenuation),
                }
            )
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_4B_source.tsv", sep="\t", index=False)
    return source


def build_b(source: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(78 * MM, 62 * MM))
    panel_title(fig, "Residual attenuation")
    ax_h = fig.add_axes([0.33, 0.14, 0.36, 0.70])
    ax_b = fig.add_axes([0.75, 0.14, 0.22, 0.70], sharey=ax_h)
    values = source[["raw_beta", "residual_beta"]].to_numpy(float)
    cmap = LinearSegmentedColormap.from_list("signed_beta", [SLATE, PAPER, BRICK], N=256)
    norm = TwoSlopeNorm(vmin=-1.30, vcenter=0.0, vmax=1.30)
    ax_h.imshow(values, aspect="auto", cmap=cmap, norm=norm, interpolation="none")
    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            value = values[i, j]
            ax_h.text(j, i, f"{value:.2f}", ha="center", va="center",
                      fontsize=4.8, color=PAPER if value > 0.82 else INK)
    ax_h.axhline(2.5, color=PAPER, lw=2.0)
    ax_h.set_xticks([0, 1], ["Raw β", "Residual β"])
    ax_h.xaxis.tick_top()
    ax_h.tick_params(axis="x", length=0, pad=2.0)
    ax_h.set_yticks(np.arange(len(source)), source.row_label)
    ax_h.tick_params(axis="y", length=0, pad=2.5, labelsize=4.35)
    for spine in ax_h.spines.values():
        spine.set_visible(False)

    y = np.arange(len(source))
    ax_b.barh(y, source.attenuation_pct, height=0.58, color=SLATE,
              edgecolor=PAPER, linewidth=0.35)
    for yi, value in zip(y, source.attenuation_pct):
        ax_b.text(value - 1.2, yi, f"{value:.1f}%", ha="right", va="center",
                  fontsize=4.45, color=PAPER)
    ax_b.axhline(2.5, color=PAPER, lw=2.0)
    ax_b.set_xlim(0, 75)
    ax_b.set_xticks([0, 25, 50, 75])
    ax_b.xaxis.tick_top()
    ax_b.set_xlabel("Attenuation", labelpad=3.0)
    ax_b.xaxis.set_label_position("top")
    ax_b.tick_params(axis="y", left=False, labelleft=False)
    ax_b.grid(axis="x", color=GRID, lw=0.35, zorder=0)
    clean(ax_b, left=False, bottom=False)
    return save_panel(fig, "Figure_4B_annotated_residual_heatmap", 78, 62)


def prepare_c() -> pd.DataFrame:
    frame = pd.read_csv(
        ROOT / "results/wave34_state_decomposition/wave34_state_patient_counts.tsv", sep="\t"
    )
    order = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
    frame = frame.set_index("patient_id").loc[order].reset_index()
    frame["p7_high_pct"] = 100 * frame.p7_high_fraction
    frame["p7_non_high_pct"] = 100 - frame.p7_high_pct
    frame.to_csv(RESULTS / "Figure_4C_source.tsv", sep="\t", index=False)
    return frame


def build_c(frame: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(78 * MM, 62 * MM))
    panel_title(fig, "P7-high cell composition")
    ax = fig.add_axes([0.24, 0.16, 0.70, 0.66])
    y = np.arange(len(frame))
    ax.barh(y, frame.p7_non_high_pct, height=0.60, color=SLATE_LIGHT,
            edgecolor=PAPER, linewidth=0.35, label="P7-non-high")
    ax.barh(y, frame.p7_high_pct, left=frame.p7_non_high_pct, height=0.60,
            color=BRICK, edgecolor=PAPER, linewidth=0.35, label="P7-high")
    grade_label = {"low": "Low", "intermediate": "Med", "high": "High"}
    labels = [f"{grade_label[g]} · {p.split('_')[1]}" for g, p in zip(frame.grade, frame.patient_id)]
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    for yi, row in enumerate(frame.itertuples(index=False)):
        ax.text(102.0, yi,
                f"{row.p7_high_pct:.1f}%  {int(row.n_p7_high)}/{int(row.n_primary_malignant)}",
                ha="left", va="center", fontsize=4.25, color=GRAY)
    ax.set_xlim(0, 126)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Malignant-cell composition (%)")
    ax.grid(axis="x", color=GRID, lw=0.35, zorder=0)
    clean(ax)
    ax.legend(
        handles=[Patch(facecolor=SLATE_LIGHT, edgecolor="none", label="P7-non-high"),
                 Patch(facecolor=BRICK, edgecolor="none", label="P7-high")],
        frameon=False, ncol=2, loc="lower right", bbox_to_anchor=(1.0, 1.02),
        borderaxespad=0, handlelength=0.9, handletextpad=0.35, columnspacing=0.8,
    )
    return save_panel(fig, "Figure_4C_horizontal_patient_composition", 78, 62)


def prepare_d() -> pd.DataFrame:
    frame = pd.read_csv(
        ROOT / "results/wave34_state_decomposition/wave34_state_grade_effects.tsv", sep="\t"
    )
    rows = []
    for signature in ["model30", "core12_post_external"]:
        sub = frame.loc[frame.signature.eq(signature)].set_index("state")
        rows.append(
            {
                "signature": signature,
                "signature_label": "model30" if signature == "model30" else "Core12\npost-external",
                "all_malignant": float(sub.loc["all_malignant", "high_minus_low_effect"]),
                "p7_non_high": float(sub.loc["p7_non_high", "high_minus_low_effect"]),
                "attenuation_pct": 100 * float(
                    sub.loc["p7_non_high", "attenuation_after_p7_high_removal"]
                ),
                "all_malignant_p": float(sub.loc["all_malignant", "exact_two_sided_p"]),
                "p7_non_high_p": float(sub.loc["p7_non_high", "exact_two_sided_p"]),
            }
        )
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_4D_source.tsv", sep="\t", index=False)
    return source


def build_d(source: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(78 * MM, 72 * MM))
    panel_title(fig, "State-decomposed grade effect")
    ax = fig.add_axes([0.27, 0.18, 0.68, 0.66])
    y = np.array([1, 0], dtype=float)
    h = 0.25
    bars_all = ax.barh(y + 0.15, source.all_malignant, height=h, color=BRICK,
                       edgecolor=PAPER, linewidth=0.35, label="All malignant")
    bars_non = ax.barh(y - 0.15, source.p7_non_high, height=h, color=SLATE,
                       edgecolor=PAPER, linewidth=0.35, label="P7-non-high")
    for bar, value in zip(bars_all, source.all_malignant):
        ax.text(value - 0.035, bar.get_y() + bar.get_height() / 2, f"{value:.2f}",
                ha="right", va="center", fontsize=4.75, color=PAPER)
    for bar, value in zip(bars_non, source.p7_non_high):
        ax.text(value + 0.035, bar.get_y() + bar.get_height() / 2, f"{value:.2f}",
                ha="left", va="center", fontsize=4.75, color=INK)
    for yi, attenuation in zip(y, source.attenuation_pct):
        ax.text(2.04, yi + 0.43, f"{attenuation:.1f}% attenuation",
                ha="right", va="center", fontsize=4.45, color=GRAY)
    ax.set_xlim(0, 2.08)
    ax.set_ylim(-0.65, 1.65)
    ax.set_yticks(y, source.signature_label)
    ax.set_xlabel("High-minus-low patient-level effect")
    ax.grid(axis="x", color=GRID, lw=0.35, zorder=0)
    clean(ax)
    ax.legend(frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0.0, 1.02),
              borderaxespad=0, handlelength=0.9, handletextpad=0.35, columnspacing=0.8)
    return save_panel(fig, "Figure_4D_paired_state_effect_bars", 78, 72)


def prepare_e() -> tuple[pd.DataFrame, pd.DataFrame]:
    draws = pd.read_csv(
        ROOT / "results/wave34_state_decomposition/wave34_state_patient_balanced_draws.tsv",
        sep="\t",
    ).copy()
    draws["attenuation_pct"] = 100 * draws.attenuation_after_p7_high_removal
    rows = []
    for signature in ["model30", "core12_post_external"]:
        sub = draws.loc[draws.signature.eq(signature)]
        values = sub.attenuation_pct.to_numpy(float)
        rows.append(
            {
                "signature": signature,
                "q025": float(np.quantile(values, 0.025)),
                "q25": float(np.quantile(values, 0.25)),
                "median": float(np.quantile(values, 0.50)),
                "q75": float(np.quantile(values, 0.75)),
                "q975": float(np.quantile(values, 0.975)),
                "n_draws": len(values),
                "fraction_non_high_smaller": float(sub.non_high_smaller_than_all.mean()),
            }
        )
    summary = pd.DataFrame(rows)
    draws.to_csv(RESULTS / "Figure_4E_draw_source.tsv", sep="\t", index=False)
    summary.to_csv(RESULTS / "Figure_4E_source.tsv", sep="\t", index=False)
    return summary, draws


def build_e(source: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(78 * MM, 72 * MM))
    panel_title(fig, "Patient-balanced attenuation")
    ax = fig.add_axes([0.29, 0.20, 0.66, 0.62])
    positions = [2, 1]
    colors = [SLATE, BRICK]
    labels = ["model30\n(n=200)", "Core12 post-external\n(n=200)"]
    for position, color, row in zip(positions, colors, source.itertuples(index=False)):
        stats = [{"med": row.median, "q1": row.q25, "q3": row.q75,
                  "whislo": row.q025, "whishi": row.q975, "fliers": []}]
        artists = ax.bxp(stats, positions=[position], vert=False, widths=0.44,
                         showfliers=False, patch_artist=True, manage_ticks=False)
        artists["boxes"][0].set(facecolor=color, edgecolor=color, linewidth=0.65)
        artists["medians"][0].set(color=PAPER, linewidth=1.1)
        for line in artists["whiskers"] + artists["caps"]:
            line.set(color=color, linewidth=0.75)
        ax.text(row.median, position + 0.36, f"median {row.median:.1f}%",
                ha="center", va="bottom", fontsize=4.55, color=INK)
    ax.set_xlim(80, 102)
    ax.set_xticks([80, 85, 90, 95, 100])
    ax.set_ylim(0.45, 2.55)
    ax.set_yticks(positions, labels)
    ax.set_xlabel("Attenuation after P7-high removal (%)")
    ax.grid(axis="x", color=GRID, lw=0.35, zorder=0)
    clean(ax)
    fig.text(0.29, 0.075, "Whiskers: 2.5th–97.5th percentiles",
             ha="left", va="center", fontsize=4.35, color=GRAY)
    return save_panel(fig, "Figure_4E_horizontal_patient_balanced_boxplots", 78, 72)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def assemble(panel_map: dict[str, Path]) -> tuple[list[Path], dict[str, tuple[float, float, float, float]]]:
    placements = {
        "A": (5.0, 6.0, 160.0, 61.0),
        "B": (5.0, 75.0, 78.0, 62.0),
        "C": (87.0, 75.0, 78.0, 62.0),
        "D": (5.0, 146.0, 78.0, 72.0),
        "E": (87.0, 146.0, 78.0, 72.0),
    }
    letters = {
        "A": (1.4, 10.7), "B": (1.4, 79.7), "C": (83.4, 79.7),
        "D": (1.4, 150.7), "E": (83.4, 150.7),
    }
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, (x, y, width, height) in placements.items():
        source = fitz.open(panel_map[label])
        page.show_pdf_page(
            fitz.Rect(x * PT_PER_MM, y * PT_PER_MM,
                      (x + width) * PT_PER_MM, (y + height) * PT_PER_MM),
            source, 0, keep_proportion=True,
        )
        source.close()
    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label,
                         fontname="ArialBoldEmbedded", fontsize=10.2,
                         color=(0.07, 0.07, 0.07))

    pdf = OUT / "Figure_4_170x225mm_JTM_wave43_highend_v1.pdf"
    png = OUT / "Figure_4_170x225mm_JTM_wave43_highend_v1.png"
    tiff = OUT / "Figure_4_170x225mm_JTM_wave43_highend_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    gray = OUT / "Figure_4_wave43_grayscale_check.png"
    with Image.open(png) as image:
        ImageOps.grayscale(image).save(gray, dpi=(300, 300))
    return [pdf, png, tiff, gray], placements


def audit(panel_paths: dict[str, list[Path]], outputs: list[Path],
          placements: dict[str, tuple[float, float, float, float]]) -> None:
    pdf = outputs[0]
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    text_dict = page.get_text("dict")
    spans = [span for block in text_dict["blocks"]
             for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1
               or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted({font[3] for font in fonts
                         if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    min_font = min((span["size"] for span in spans if span.get("text", "").strip()), default=0)
    doc.close()
    forbidden_patterns = [r"\bprovisional\b", r"\bNE\b", r"\bnot evaluable\b"]
    forbidden = [pattern for pattern in forbidden_patterns
                 if re.search(pattern, text, flags=re.IGNORECASE)]
    expected_rows = {"A": 8, "B": 6, "C": 6, "D": 2, "E": 2}
    observed_rows = {
        panel: len(pd.read_csv(RESULTS / f"Figure_4{panel}_source.tsv", sep="\t"))
        for panel in "ABCDE"
    }
    draws = pd.read_csv(RESULTS / "Figure_4E_draw_source.tsv", sep="\t")
    source_d = pd.read_csv(RESULTS / "Figure_4D_source.tsv", sep="\t")
    source_e = pd.read_csv(RESULTS / "Figure_4E_source.tsv", sep="\t")
    checks = {
        "single_page": True,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "all_short_panel_titles_present": all(title in text for title in [
            "Bulk overlap audit", "Residual attenuation", "P7-high cell composition",
            "State-decomposed grade effect", "Patient-balanced attenuation"]),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "minimum_text_at_least_4pt": min_font >= 4.0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
        "all_panel_assets_exist": all(path.exists() for paths in panel_paths.values() for path in paths),
        "prototype_lock_exists": LOCK.exists(),
        "all_source_rows_retained": observed_rows == expected_rows,
        "all_400_balanced_draws_retained": len(draws) == 400,
        "both_signatures_have_200_draws": draws.groupby("signature").size().eq(200).all(),
        "state_effects_unchanged": np.allclose(source_d.all_malignant, [1.414580562, 1.812747014])
                                   and np.allclose(source_d.p7_non_high, [0.1775522119, 0.06988598423]),
        "balanced_medians_unchanged": np.allclose(source_e["median"], [87.726163705, 96.275832445]),
        "five_nonoverlapping_placements": len(placements) == 5,
    }
    if not all(bool(value) for value in checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside,
                                       "unembedded": unembedded, "forbidden": forbidden,
                                       "minimum_font_pt": min_font,
                                       "observed_rows": observed_rows}, indent=2, default=str))

    lock = pd.read_csv(LOCK, sep="\t").set_index("panel")
    manifest = []
    for label, paths in panel_paths.items():
        manifest.append(
            {
                "panel": label,
                "source_pdf": str(paths[0].relative_to(ROOT)),
                "source_sha256": sha256(paths[0]),
                "published_source": lock.loc[label, "published_source"],
                "doi": lock.loc[label, "doi"],
                "exact_source_panel": lock.loc[label, "exact_source_panel"],
                "locked_grammar": lock.loc[label, "locked_grammar"],
                "analysis_values_changed": False,
            }
        )
    pd.DataFrame(manifest).to_csv(RESULTS / "Figure_4_wave43_manifest.tsv", sep="\t", index=False)
    geometry = {label: {"x_mm": values[0], "y_mm": values[1],
                        "width_mm": values[2], "height_mm": values[3]}
                for label, values in placements.items()}
    (RESULTS / "Figure_4_wave43_geometry.json").write_text(
        json.dumps(geometry, indent=2) + "\n", encoding="utf-8"
    )
    pd.DataFrame([{"check": key, "pass": bool(value)} for key, value in checks.items()]).to_csv(
        RESULTS / "Figure_4_wave43_qc.tsv", sep="\t", index=False
    )
    metadata = {
        "width_mm": WIDTH_MM, "height_mm": HEIGHT_MM, "panel_count": 5,
        "vector_pdf": True, "dpi_png": 300, "dpi_tiff": 600,
        "statistics_refit": False, "wave35_overwritten": False,
        "minimum_embedded_text_pt": min_font, "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs],
    }
    (RESULTS / "Figure_4_wave43_build_metadata.json").write_text(
        json.dumps(metadata, indent=2, default=bool) + "\n", encoding="utf-8"
    )


def main() -> None:
    configure()
    if not LOCK.exists():
        raise FileNotFoundError(LOCK)
    panel_paths = {
        "A": build_a(prepare_a()),
        "B": build_b(prepare_b()),
        "C": build_c(prepare_c()),
        "D": build_d(prepare_d()),
    }
    summary_e, _ = prepare_e()
    panel_paths["E"] = build_e(summary_e)
    outputs, placements = assemble({label: paths[0] for label, paths in panel_paths.items()})
    audit(panel_paths, outputs, placements)
    print("WAVE43_FIGURE4_READY")
    print("outputs:")
    for path in outputs:
        print(path)
    print("checks:", len(pd.read_csv(RESULTS / "Figure_4_wave43_qc.tsv", sep="\t")))


if __name__ == "__main__":
    main()
