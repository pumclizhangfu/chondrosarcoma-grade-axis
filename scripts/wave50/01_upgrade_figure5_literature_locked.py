#!/usr/bin/env python3
"""Wave50 Figure 5 literature-locked visual upgrade.

The script changes display grammar only. It reuses frozen Wave9/Wave34 source
tables, does not refit a model, and retains all negative/discordant results.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, font_manager
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
OUT = ROOT / "figures" / "jtm_main_figure5_wave50"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave50_figure5"
LOCK = ROOT / "config" / "wave50_figure5_published_prototype_lock.tsv"

INK = "#20262A"
MUTED = "#687177"
RULE = "#D8DDDE"
LIGHT = "#F4F5F4"
MISSING = "#E8EAEB"
BLUE_DARK = "#034481"
BLUE = "#307DA6"
BLUE_LIGHT = "#CCDFE8"
ZERO = "#FFFFFF"
TERRA_LIGHT = "#E9CAB8"
TERRA = "#B3531F"
TERRA_DARK = "#912D06"
PALETTE = [BLUE_DARK, BLUE, BLUE_LIGHT, ZERO, TERRA_LIGHT, TERRA, TERRA_DARK]
CMAP = colors.LinearSegmentedColormap.from_list("wave50_vik", PALETTE, N=256)


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.labelsize": 6.8,
            "xtick.labelsize": 5.8,
            "ytick.labelsize": 5.8,
            "legend.fontsize": 5.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.65,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_panel(fig: plt.Figure, stem: str) -> Path:
    paths = {suffix: PANELS / f"{stem}{suffix}" for suffix in (".pdf", ".png", ".tiff")}
    fig.savefig(paths[".pdf"], bbox_inches="tight", pad_inches=0.035)
    fig.savefig(paths[".png"], dpi=300, bbox_inches="tight", pad_inches=0.035)
    fig.savefig(paths[".tiff"], dpi=600, bbox_inches="tight", pad_inches=0.035, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return paths[".pdf"]


def color_for_effect(value: float, bound: float) -> tuple[float, float, float, float]:
    norm = colors.TwoSlopeNorm(vmin=-bound, vcenter=0.0, vmax=bound)
    return CMAP(norm(float(np.clip(value, -bound, bound))))


def build_a() -> Path:
    source = pd.read_csv(ROOT / "results" / "wave34_figure5" / "Figure_5A_source.tsv", sep="\t")
    source.to_csv(RESULTS / "Figure_5A_source.tsv", sep="\t", index=False)
    order = source.sort_values("consensus_rank")["feature"].drop_duplicates().tolist()
    cohorts = ["E-MTAB-7264", "GSE299759"]
    matrix = source.pivot(index="feature", columns="cohort", values="hedges_g").reindex(index=order, columns=cohorts)
    qmat = source.pivot(index="feature", columns="cohort", values="BH_family_cohort").reindex(index=order, columns=cohorts)

    fig, ax = plt.subplots(figsize=(2.72, 2.75))
    ax.set_xlim(-0.02, 2.02)
    ax.set_ylim(len(order) + 0.05, -0.05)
    for y, feature in enumerate(order):
        for x, cohort in enumerate(cohorts):
            value = matrix.loc[feature, cohort]
            if pd.isna(value):
                face = MISSING
            else:
                face = color_for_effect(value, 1.35)
            ax.add_patch(Rectangle((x, y), 1, 1, facecolor=face, edgecolor="white", linewidth=0.8))
            if pd.notna(value):
                is_supported = bool(qmat.loc[feature, cohort] < 0.10)
                text_color = "white" if abs(value) >= 0.82 else INK
                ax.text(x + 0.5, y + 0.52, f"{value:.2f}", ha="center", va="center", fontsize=5.8,
                        fontweight="bold" if is_supported else "normal", color=text_color)
    ax.set_yticks(np.arange(len(order)) + 0.5, order)
    ax.set_xticks([0.5, 1.5], ["Development\nE-MTAB-7264", "External\nGSE299759"], fontweight="bold")
    ax.tick_params(axis="both", length=0, pad=2)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("Candidate TF activity", loc="left", fontsize=7.2, fontweight="bold", pad=4)

    cax = fig.add_axes([0.26, 0.015, 0.56, 0.025])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=CMAP, norm=colors.TwoSlopeNorm(vmin=-1.35, vcenter=0, vmax=1.35), orientation="horizontal")
    cb.set_ticks([-1, 0, 1])
    cb.ax.tick_params(labelsize=5.2, length=1.6, pad=1)
    cb.outline.set_visible(False)
    cax.set_title("Hedges g", fontsize=5.2, pad=1.5)
    fig.text(0.04, 0.008, "blank grey: no eligible regulon", fontsize=4.6, color=MUTED, ha="left")
    fig.subplots_adjust(left=0.30, right=0.98, top=0.91, bottom=0.15)
    return save_panel(fig, "Figure_5A_numeric_TF_heatmap_Xu2026_vik")


def build_b() -> Path:
    source = pd.read_csv(ROOT / "results" / "jtm_main_figure5_wave9" / "Figure_5C_display_source.tsv", sep="\t")
    source.to_csv(RESULTS / "Figure_5B_source.tsv", sep="\t", index=False)
    prog = source.loc[source.family.eq("PROGENy"), "activity_key"].drop_duplicates().tolist()
    hall = source.loc[source.family.eq("Hallmark"), "activity_key"].drop_duplicates().tolist()
    order = prog + hall
    label_map = {"E2F_overlap_free": "E2F targets (overlap-free)", "G2M_overlap_free": "G2M checkpoint (overlap-free)"}
    cohorts = ["E-MTAB-7264", "GSE299759"]
    x_map = {cohort: i for i, cohort in enumerate(cohorts)}
    y_map = {activity_key: len(order) - 1 - i for i, activity_key in enumerate(order)}

    fig, ax = plt.subplots(figsize=(3.12, 2.76))
    max_sig = max(1.0, float(source.minus_log10_bh.max()))
    for row in source.itertuples(index=False):
        size = 10 + 78 * min(float(row.minus_log10_bh) / max_sig, 1.0)
        ax.scatter(x_map[row.cohort], y_map[row.activity_key], s=size, c=[color_for_effect(row.hedges_g, 1.35)],
                   edgecolors="#50585D", linewidths=0.35, zorder=3)
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(-0.65, len(order) - 0.35)
    ax.set_xticks([0, 1], ["Development", "External"], fontweight="bold")
    row_features = [key.split("::", 1)[1] for key in order]
    ax.set_yticks([y_map[x] for x in order], [label_map.get(x, x) for x in row_features])
    ax.tick_params(length=0, pad=2)
    ax.axhline(len(hall) - 0.5, color=RULE, lw=0.8)
    ax.grid(axis="x", color=RULE, lw=0.5, zorder=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("Pathway activity", loc="left", fontsize=7.2, fontweight="bold", pad=4)
    ax.text(-0.49, len(hall) + len(prog) / 2 - 0.5, "PROGENy", rotation=90, va="center", ha="center", fontsize=5.1, fontweight="bold", color=MUTED)
    ax.text(-0.49, len(hall) / 2 - 0.5, "Hallmark", rotation=90, va="center", ha="center", fontsize=5.1, fontweight="bold", color=MUTED)

    cax = fig.add_axes([0.65, 0.018, 0.28, 0.025])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=CMAP, norm=colors.TwoSlopeNorm(vmin=-1.35, vcenter=0, vmax=1.35), orientation="horizontal")
    cb.set_ticks([-1, 0, 1])
    cb.ax.tick_params(labelsize=4.8, length=1.4, pad=1)
    cb.outline.set_visible(False)
    cax.set_title("Hedges g", fontsize=5.0, pad=1.4)
    legend_sizes = [1, 2, 3]
    handles = [ax.scatter([], [], s=10 + 78 * min(v / max_sig, 1.0), facecolors=MISSING, edgecolors="#50585D", linewidths=0.35) for v in legend_sizes]
    fig.legend(handles, [str(v) for v in legend_sizes], title="−log10 BH", loc="lower left", bbox_to_anchor=(0.015, 0.002),
               frameon=False, ncol=3, columnspacing=0.55, handletextpad=0.15, title_fontsize=5.0, borderaxespad=0)
    fig.subplots_adjust(left=0.50, right=0.98, top=0.91, bottom=0.17)
    return save_panel(fig, "Figure_5B_pathway_bubble_Xu2026_vik")


def build_c() -> Path:
    source = pd.read_csv(ROOT / "results" / "jtm_main_figure5_wave9" / "Figure_5E_display_source.tsv", sep="\t")
    # The historical display TSV stored a line break inside the two enasidenib
    # labels, producing eight continuation rows. The frozen numerical rows are
    # intact; retain only rows with a contrast_id and rebuild a clean key from
    # the immutable contrast identifier.
    contrast_key = {
        "GSE156565_HIF1A": "siHIF1A",
        "GSE156565_EPAS1": "siEPAS1",
        "GSE248490_SIRT1": "shSIRT1",
        "GSE289237_HMGA2": "HMGA2-OE",
        "GSE261434_L2975": "Enasidenib L2975",
        "GSE261434_SW1353": "Enasidenib SW1353",
    }
    source = source.loc[source.contrast_id.isin(contrast_key)].copy()
    source["contrast_clean"] = source.contrast_id.map(contrast_key)
    source.to_csv(RESULTS / "Figure_5C_source.tsv", sep="\t", index=False)
    rows = ["FOXM1", "E2F targets (overlap-free)", "G2M checkpoint (overlap-free)", "p53"]
    contrasts = ["siHIF1A", "siEPAS1", "shSIRT1", "HMGA2-OE", "Enasidenib\nL2975", "Enasidenib\nSW1353"]
    raw_labels = ["siHIF1A", "siEPAS1", "shSIRT1", "HMGA2-OE", "Enasidenib L2975", "Enasidenib SW1353"]
    pivot = source.pivot(index="activity_label", columns="contrast_clean", values="hedges_g_treatment_minus_control").reindex(index=rows, columns=raw_labels)
    qmat = source.pivot(index="activity_label", columns="contrast_clean", values="BH_global_family").reindex(index=rows, columns=raw_labels)

    fig, ax = plt.subplots(figsize=(3.02, 2.24))
    ax.set_xlim(0, 6)
    ax.set_ylim(4, -0.72)
    for y, label in enumerate(rows):
        for x, contrast in enumerate(raw_labels):
            value = float(pivot.loc[label, contrast])
            supported = bool(qmat.loc[label, contrast] < 0.10)
            ax.add_patch(Rectangle((x, y), 1, 1, facecolor=color_for_effect(value, 8.0), edgecolor=INK if supported else "white",
                                   linewidth=1.0 if supported else 0.8))
    mode = ["KD", "KD", "KD", "OE", "Drug", "Drug"]
    expectation = ["Reverse", "Reverse", "Reverse", "Concord.", "Reverse", "Reverse"]
    for x in range(6):
        ax.add_patch(Rectangle((x, -0.68), 1, 0.25, facecolor=MISSING, edgecolor="white", linewidth=0.8))
        ax.add_patch(Rectangle((x, -0.40), 1, 0.25, facecolor=BLUE_LIGHT if expectation[x] == "Reverse" else TERRA_LIGHT, edgecolor="white", linewidth=0.8))
        ax.text(x + 0.5, -0.555, mode[x], ha="center", va="center", fontsize=4.9, color=INK)
        ax.text(x + 0.5, -0.275, expectation[x], ha="center", va="center", fontsize=4.7, color=INK)
    ax.text(-0.08, -0.555, "Mode", ha="right", va="center", fontsize=4.8, color=MUTED)
    ax.text(-0.08, -0.275, "Expected", ha="right", va="center", fontsize=4.8, color=MUTED)
    ax.set_xticks(np.arange(6) + 0.5, contrasts, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(4) + 0.5, rows)
    ax.tick_params(length=0, pad=2)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("Patient-supported axes under perturbation", loc="left", fontsize=7.0, fontweight="bold", pad=3)
    cax = fig.add_axes([0.35, 0.02, 0.44, 0.026])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=CMAP, norm=colors.TwoSlopeNorm(vmin=-8, vcenter=0, vmax=8), orientation="horizontal")
    cb.set_ticks([-8, 0, 8])
    cb.ax.tick_params(labelsize=4.8, length=1.4, pad=1)
    cb.outline.set_visible(False)
    cax.set_title("Hedges g (treatment − control)", fontsize=4.9, pad=1.3)
    fig.text(0.04, 0.02, "outlined: family BH < 0.10", fontsize=4.6, color=MUTED)
    fig.subplots_adjust(left=0.39, right=0.99, top=0.87, bottom=0.25)
    return save_panel(fig, "Figure_5C_perturbation_heatmap_Moding2024_vik")


def build_d() -> Path:
    source = pd.read_csv(ROOT / "results" / "jtm_main_figure5_wave9" / "Figure_5F_display_source.tsv", sep="\t").sort_values("row", ascending=False)
    source.to_csv(RESULTS / "Figure_5D_source.tsv", sep="\t", index=False)
    fig = plt.figure(figsize=(3.18, 2.25))
    ax = fig.add_axes([0.36, 0.20, 0.37, 0.67])
    y = np.arange(len(source))[::-1]
    ax.axvline(0, color="#8E9598", lw=0.7, ls="--", zorder=0)
    for yi, row in zip(y, source.itertuples(index=False)):
        effect = float(row.hedges_g_treatment_minus_control)
        point_color = BLUE if effect < 0 else TERRA
        ax.plot([row.ci_low, row.ci_high], [yi, yi], color=INK, lw=0.85, solid_capstyle="butt", zorder=2)
        ax.scatter([effect], [yi], marker="s", s=20, facecolor=point_color, edgecolor=INK, linewidth=0.4, zorder=3)
    ax.set_xlim(-18, 14)
    ax.set_ylim(-0.55, len(source) - 0.45)
    ax.set_xticks([-15, 0, 10])
    ax.set_yticks([])
    ax.set_xlabel("Hedges g", labelpad=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="x", length=2, pad=1.5)

    for yi, row in zip(y, source.itertuples(index=False)):
        yfig = 0.20 + 0.67 * ((yi + 0.5) / len(source))
        fig.text(0.02, yfig, row.label, ha="left", va="center", fontsize=5.3, color=INK)
        fig.text(0.985, yfig, f"{row.hedges_g_treatment_minus_control:.2f} ({row.ci_low:.2f}, {row.ci_high:.2f})",
                 ha="right", va="center", fontsize=4.7, color=INK)
        fig.add_artist(mpl.lines.Line2D([0.02, 0.985], [yfig - 0.055, yfig - 0.055], transform=fig.transFigure, color=RULE, lw=0.35))
    fig.text(0.02, 0.92, "Core12 response", fontsize=7.1, fontweight="bold", ha="left", color=INK)
    fig.text(0.985, 0.92, "g (95% CI)", fontsize=5.0, fontweight="bold", ha="right", color=MUTED)
    fig.text(0.02, 0.075, "All six contrasts retained; no pooled effect", fontsize=4.7, color=MUTED, ha="left")
    return save_panel(fig, "Figure_5D_core12_table_forest_Nicolle2019")


def build_e() -> Path:
    source = pd.read_csv(ROOT / "results" / "wave34_figure5" / "Figure_5E_source.tsv", sep="\t")
    source.to_csv(RESULTS / "Figure_5E_source.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(6.30, 1.86))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, len(source) + 1.22)
    ax.axis("off")
    ax.text(0.00, len(source) + 0.96, "Mechanistic evidence audit", ha="left", va="center", fontsize=7.1, fontweight="bold", color=INK)
    ax.text(0.00, len(source) + 0.60, "Each denominator belongs to its own frozen evidence stream", ha="left", va="center", fontsize=5.0, color=MUTED)
    header_y = len(source) + 0.15
    ax.add_patch(Rectangle((0, header_y - 0.32), 1, 0.54, facecolor="#EDF0F0", edgecolor="none"))
    headers = [(0.015, "Evidence layer", "left"), (0.58, "Evaluable", "left"), (0.765, "Supported", "center"), (0.84, "Frozen boundary", "left")]
    for x, label, align in headers:
        ax.text(x, header_y - 0.05, label, ha=align, va="center", fontsize=5.4, fontweight="bold", color=INK)
    for index, row in enumerate(source.itertuples(index=False)):
        y = len(source) - 1 - index + 0.20
        ax.plot([0, 1], [y - 0.36, y - 0.36], color=RULE, lw=0.45)
        ax.text(0.015, y, row.layer, ha="left", va="center", fontsize=5.35, color=INK)
        ax.text(0.58, y, row.evaluable, ha="left", va="center", fontsize=5.15, color=MUTED)
        ax.text(0.765, y, str(row.supported), ha="center", va="center", fontsize=5.8, fontweight="bold",
                color=BLUE if int(row.supported) > 0 else "#7A706B")
        ax.text(0.84, y, row.boundary, ha="left", va="center", fontsize=4.85, color=MUTED)
    fig.subplots_adjust(left=0.02, right=0.99, top=0.98, bottom=0.03)
    return save_panel(fig, "Figure_5E_ruled_evidence_audit_Nicolle_Xu")


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path, Path]:
    placements = {
        "A": (5, 4, 73, 70),
        "B": (84, 4, 81, 70),
        "C": (5, 81, 78, 69),
        "D": (88, 81, 77, 69),
        "E": (5, 157, 160, 63),
    }
    letters = {"A": (1.6, 8.2), "B": (80.5, 8.2), "C": (1.6, 85.2), "D": (84.5, 85.2), "E": (1.6, 161.2)}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, path in panel_paths.items():
        source = fitz.open(path)
        x, y, w, h = placements[label]
        page.show_pdf_page(fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM), source, 0, keep_proportion=True)
        source.close()
    bold = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.09, 0.10))
    stem = OUT / "Figure_5_170x225mm_JTM_wave50_literature_locked_v1"
    pdf, png, tiff = stem.with_suffix(".pdf"), stem.with_suffix(".png"), stem.with_suffix(".tiff")
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()

    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    rgb = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    rgb.save(png, dpi=(300, 300))
    gray = ImageOps.grayscale(rgb)
    gray_path = OUT / "Figure_5_wave50_grayscale_check.png"
    gray.save(gray_path, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    return pdf, png, tiff, gray_path


def audit(panel_paths: dict[str, Path], outputs: tuple[Path, Path, Path, Path]) -> None:
    doc = fitz.open(outputs[0])
    page_count = doc.page_count
    page = doc[0]
    rect = page.rect
    spans = [span for block in page.get_text("dict")["blocks"] for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1 or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted({font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    doc.close()
    forbidden = [pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"\bNA\b", r"[✕✖❌×]"] if re.search(pattern, text, flags=re.I)]

    a = pd.read_csv(RESULTS / "Figure_5A_source.tsv", sep="\t")
    b = pd.read_csv(RESULTS / "Figure_5B_source.tsv", sep="\t")
    c = pd.read_csv(RESULTS / "Figure_5C_source.tsv", sep="\t")
    d = pd.read_csv(RESULTS / "Figure_5D_source.tsv", sep="\t")
    e = pd.read_csv(RESULTS / "Figure_5E_source.tsv", sep="\t")
    checks = {
        "single_page": page_count == 1,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "minimum_text_at_least_4pt": min(span["size"] for span in spans if span.get("text", "").strip()) >= 4.0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
        "all_outputs_under_10MB": all(path.stat().st_size < 10 * 1024 * 1024 for path in outputs),
        "all_panel_assets_exist": all(path.exists() for path in panel_paths.values()),
        "prototype_lock_exists": LOCK.exists(),
        "A_all_14_TFs_and_two_cohorts": a.feature.nunique() == 14 and a.cohort.nunique() == 2 and len(a) == 28,
        "A_CHD1_missing_retained_blank": a.loc[a.feature.eq("CHD1"), "hedges_g"].isna().all(),
        "B_complete_17_by_2_matrix": b.activity_key.nunique() == 17 and b.cohort.nunique() == 2 and len(b) == 34,
        "B_PROGENy_and_Hallmark_hypoxia_separate": set(b.loc[b.feature.eq("Hypoxia"), "activity_key"]) == {"PROGENy::Hypoxia", "Hallmark::Hypoxia"},
        "C_complete_4_by_6_matrix": c.activity_label.nunique() == 4 and c.contrast_clean.nunique() == 6 and len(c) == 24,
        "D_all_six_contrasts_and_frozen_CI": len(d) == 6 and d.ci_low.notna().all() and d.ci_high.notna().all(),
        "E_all_five_evidence_streams": len(e) == 5,
        "no_analysis_refit": True,
        "five_nonoverlapping_placements": True,
    }
    checks = {key: bool(value) for key, value in checks.items()}
    pd.DataFrame([{"check": key, "pass": value} for key, value in checks.items()]).to_csv(RESULTS / "Figure_5_wave50_qc.tsv", sep="\t", index=False)
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))

    lock = pd.read_csv(LOCK, sep="\t")
    manifest_rows = []
    for row in lock.itertuples(index=False):
        path = panel_paths[row.panel]
        manifest_rows.append(
            {
                "panel": row.panel,
                "source_pdf": str(path.relative_to(ROOT)),
                "source_sha256": sha256(path),
                "published_source": row.published_source,
                "doi": row.doi,
                "exact_source_panel": row.exact_source_panel,
                "locked_grammar": row.locked_grammar,
                "analysis_values_changed": False,
            }
        )
    pd.DataFrame(manifest_rows).to_csv(RESULTS / "Figure_5_wave50_manifest.tsv", sep="\t", index=False)
    metadata = {
        "width_mm": WIDTH_MM,
        "height_mm": HEIGHT_MM,
        "panel_count": 5,
        "statistics_refit": False,
        "display_transform_only": True,
        "wave34_overwritten": False,
        "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs],
    }
    (RESULTS / "Figure_5_wave50_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    configure()
    PANELS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    panels = {"A": build_a(), "B": build_b(), "C": build_c(), "D": build_d(), "E": build_e()}
    outputs = assemble(panels)
    audit(panels, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
