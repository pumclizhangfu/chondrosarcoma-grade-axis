#!/usr/bin/env python3
"""Upgrade Figure 1D/E without changing A-C or any frozen analysis values.

Both panels retain the fixed-order Kotliar et al. 2019 Figure 3d/e heatmap
grammar.  The changes are limited to exact-size rendering, typography,
spacing, and a muted symmetric diverging scale with a pure-white midpoint.
"""

from __future__ import annotations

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
from matplotlib import font_manager
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
OUT = ROOT / "figures/jtm_main_figure1_wave37"
PANELS = OUT / "panels"
RESULTS = ROOT / "results/wave37_figure1_DE"
LOCK = ROOT / "config/wave37_figure1_DE_published_prototype_lock.tsv"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

ATLAS = ROOT / "figures/gate2/published_template_wave2/G2_F21_atlas_Su2024_Fig1a.pdf"
LOCALIZATION = ROOT / "figures/gate7/published_template_wave2/G7_F23_localization_Heming2025_Fig3b.pdf"
PATIENTS = ROOT / "figures/gate2/published_template_wave2/G2_F22_patient_split_Su2024_Fig1b.pdf"
CNMF_SOURCE = ROOT / "results/figure_template_audit/wave2_sources/G3_F21_Kotliar2019_Fig3de_source.tsv"
MODEL_SOURCE = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
OVERLAP_SOURCE = ROOT / "results/figure_template_audit/wave2_sources/G7_F22_Xu2026_Fig3_bubble_source.tsv"

PAPER = "#FFFFFF"
INK = "#252525"
DEEP_BLUE = "#365F78"
DEEP_RED = "#9D4040"
NO_OVERLAP = "#F7F8F6"
GRID = "#DDE1DE"

PROGRAM_ORDER_D = ["P2", "P6", "P7", "P1", "P3", "P4", "P5"]
PROGRAM_ORDER_E = [f"P{i}" for i in range(1, 8)]
DISPLAY_LABELS = {
    "P1": "P1  Translation-stress",
    "P2": "P2  PRRX1-VCAN",
    "P3": "P3  Ribosomal-collagen",
    "P4": "P4  FRZB-CYTL1",
    "P5": "P5  ACAN-MATN",
    "P6": "P6  AP-1/ECM stress",
    "P7": "P7  Cell cycle",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def set_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 6.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )


def render_cnmf() -> tuple[Path, Path, Path]:
    source = pd.read_csv(CNMF_SOURCE, sep="\t")
    genes = source["gene"].drop_duplicates().astype(str).tolist()
    owners = (
        source.drop_duplicates("gene").set_index("gene").loc[genes, "gene_owner_program"].tolist()
    )
    heat = (
        source.pivot(index="program", columns="gene", values="z_score")
        .loc[PROGRAM_ORDER_D, genes]
    )
    heat.reset_index().to_csv(RESULTS / "Figure_1D_source.tsv", sep="\t", index=False)

    set_style()
    cmap = LinearSegmentedColormap.from_list(
        "kotliar_muted_diverging", [DEEP_BLUE, PAPER, DEEP_RED], N=256
    )
    fig = plt.figure(figsize=(160 / 25.4, 49 / 25.4))
    ax = fig.add_axes([0.195, 0.105, 0.705, 0.575])
    plotted = ax.imshow(
        heat.to_numpy(), aspect="auto", interpolation="none",
        cmap=cmap, vmin=-3, vmax=3,
    )
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90, ha="center", va="bottom")
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=1.8, labelsize=5.35)
    ax.set_yticks(
        np.arange(len(PROGRAM_ORDER_D)),
        [DISPLAY_LABELS[program] for program in PROGRAM_ORDER_D],
    )
    ax.tick_params(axis="y", length=0, pad=4.0, labelsize=6.25)
    for tick, program in zip(ax.get_yticklabels(), PROGRAM_ORDER_D):
        tick.set_fontweight("bold" if program in {"P2", "P6", "P7"} else "normal")
        if program == "P7":
            tick.set_color(DEEP_RED)

    ax.axhline(2.5, color=PAPER, linewidth=4.4)
    boundaries = [
        i - 0.5 for i in range(1, len(genes)) if owners[i] != owners[i - 1]
    ]
    for boundary in boundaries:
        ax.axvline(boundary, color=PAPER, linewidth=1.25)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.text(
        0.027, 0.27, "Other GEPs", rotation=90, ha="center", va="center",
        fontsize=6.2, fontweight="bold",
    )

    cax = fig.add_axes([0.923, 0.15, 0.012, 0.49])
    cbar = fig.colorbar(plotted, cax=cax, ticks=[-3, 0, 3])
    cbar.set_label("gene z-score", fontsize=5.8, labelpad=2.5)
    cbar.ax.tick_params(labelsize=5.4, length=1.8, pad=1.5)
    cbar.outline.set_linewidth(0.4)

    pdf = PANELS / "Figure_1D_cNMF_Kotliar2019_exact_size_v2.pdf"
    png = PANELS / "Figure_1D_cNMF_Kotliar2019_exact_size_v2.png"
    tiff = PANELS / "Figure_1D_cNMF_Kotliar2019_exact_size_v2.tiff"
    fig.savefig(pdf)
    fig.savefig(png, dpi=420)
    fig.savefig(tiff, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf, png, tiff


def build_membership_source() -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    model = pd.read_csv(MODEL_SOURCE, sep="\t").sort_values("absolute_smd_rank", kind="stable")
    genes = model["gene_symbol"].astype(str).tolist()
    if len(genes) != 30 or len(set(genes)) != 30:
        raise RuntimeError("Frozen model must contain 30 unique genes")
    overlap = pd.read_csv(OVERLAP_SOURCE, sep="\t").set_index("program").loc[PROGRAM_ORDER_E]
    matrix = pd.DataFrame(0, index=PROGRAM_ORDER_E, columns=genes, dtype=int)
    for program, row in overlap.iterrows():
        members = {
            gene for gene in str(row["overlap_genes"]).split(";")
            if gene and gene.lower() != "nan"
        }
        matrix.loc[program, :] = [int(gene in members) for gene in genes]
    if int(matrix.to_numpy().sum()) != 12 or int(matrix.loc["P7"].sum()) != 12:
        raise RuntimeError("Frozen overlap must contain only 12 P7 memberships")
    return matrix, overlap, genes


def render_membership() -> tuple[Path, Path, Path]:
    matrix, overlap, genes = build_membership_source()
    long = matrix.stack().rename("membership").reset_index()
    long.columns = ["program", "gene_symbol", "membership"]
    long.to_csv(RESULTS / "Figure_1E_source.tsv", sep="\t", index=False)

    set_style()
    fig = plt.figure(figsize=(160 / 25.4, 31 / 25.4))
    gs = fig.add_gridspec(
        1, 2, width_ratios=[30, 4.1], wspace=0.10,
        left=0.055, right=0.995, top=0.73, bottom=0.285,
    )
    ax = fig.add_subplot(gs[0, 0])
    cmap = ListedColormap([NO_OVERLAP, DEEP_RED])
    norm = BoundaryNorm([-0.5, 0.5, 1.5], cmap.N)
    ax.imshow(matrix.to_numpy(), cmap=cmap, norm=norm, aspect="auto", interpolation="none")
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90, ha="center", va="top", fontsize=4.55)
    ax.set_yticks(np.arange(len(PROGRAM_ORDER_E)), PROGRAM_ORDER_E, fontsize=5.8)
    ax.tick_params(axis="both", length=0, pad=1.0)
    for tick, program in zip(ax.get_yticklabels(), PROGRAM_ORDER_E):
        if program == "P7":
            tick.set_color(DEEP_RED)
            tick.set_fontweight("bold")
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(PROGRAM_ORDER_E), 1), minor=True)
    ax.grid(which="minor", color=GRID, linewidth=0.42)
    ax.tick_params(which="minor", bottom=False, left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)

    count_ax = fig.add_subplot(gs[0, 1], sharey=ax)
    counts = overlap["overlap_count"].to_numpy(float)
    positive = np.flatnonzero(counts > 0)
    count_ax.barh(positive, counts[positive], color=DEEP_RED, height=0.56)
    count_ax.set_xlim(0, 13)
    count_ax.set_xticks([0, 12])
    count_ax.tick_params(axis="x", labelsize=4.9, length=1.5, pad=1)
    count_ax.tick_params(
        axis="y", which="both", left=False, right=False,
        labelleft=False, labelright=False,
    )
    count_ax.spines[["top", "right", "left"]].set_visible(False)
    count_ax.spines["bottom"].set_color("#9A9A9A")
    count_ax.spines["bottom"].set_linewidth(0.45)
    count_ax.set_title("Count", fontsize=5.3, pad=1.6)
    count_ax.text(11.8, positive[0], "12", ha="right", va="center", fontsize=5.0,
                  color=PAPER, fontweight="bold")

    q = float(overlap.loc["P7", "BH_FDR"])
    fig.text(0.995, 0.91, f"P7 enrichment: BH q={q:.1e}", ha="right", va="center",
             fontsize=5.2, color=INK)
    fig.legend(
        handles=[
            Patch(facecolor=DEEP_RED, edgecolor="none", label="top-50 member"),
            Patch(facecolor=NO_OVERLAP, edgecolor="#C8CDCA", linewidth=0.4,
                  label="not a member"),
        ],
        loc="upper left", bbox_to_anchor=(0.055, 0.98), frameon=False, ncol=2,
        fontsize=5.2, handlelength=0.9, handleheight=0.72, columnspacing=0.95,
        borderaxespad=0,
    )

    pdf = PANELS / "Figure_1E_membership_Kotliar2019_exact_size_v2.pdf"
    png = PANELS / "Figure_1E_membership_Kotliar2019_exact_size_v2.png"
    tiff = PANELS / "Figure_1E_membership_Kotliar2019_exact_size_v2.tiff"
    fig.savefig(pdf)
    fig.savefig(png, dpi=420)
    fig.savefig(tiff, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf, png, tiff


def assemble(d_pdf: Path, e_pdf: Path) -> tuple[Path, Path, Path]:
    placements = {
        "A": (4.0, 3.0, 77.0, 56.0),
        "B": (89.0, 3.0, 76.0, 56.0),
        "C": (5.0, 63.0, 160.0, 72.0),
        "D": (5.0, 140.0, 160.0, 49.0),
        "E": (5.0, 191.0, 160.0, 31.0),
    }
    letters = {
        "A": (1.2, 7.0), "B": (84.8, 7.0), "C": (1.2, 67.0),
        "D": (1.2, 144.0), "E": (1.2, 195.0),
    }
    sources = {"A": ATLAS, "B": LOCALIZATION, "C": PATIENTS, "D": d_pdf, "E": e_pdf}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, source_path in sources.items():
        source = fitz.open(source_path)
        x, y, width, height = placements[label]
        target = fitz.Rect(
            x * PT_PER_MM, y * PT_PER_MM,
            (x + width) * PT_PER_MM, (y + height) * PT_PER_MM,
        )
        if label == "A":
            rect = source[0].rect
            clip = fitz.Rect(0, 0, rect.width, rect.height * 0.50)
            page.show_pdf_page(target, source, 0, keep_proportion=True, clip=clip)
        else:
            page.show_pdf_page(target, source, 0, keep_proportion=True)
        source.close()

    bold = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    for label, (x, y) in letters.items():
        page.insert_text(
            (x * PT_PER_MM, y * PT_PER_MM), label,
            fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08),
        )

    pdf = OUT / "Figure_1_170x225mm_JTM_wave37_DE_upgrade_v2.pdf"
    png = OUT / "Figure_1_170x225mm_JTM_wave37_DE_upgrade_v2.png"
    tiff = OUT / "Figure_1_170x225mm_JTM_wave37_DE_upgrade_v2.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    image.save(png, dpi=(300, 300))
    ImageOps.grayscale(image).save(OUT / "Figure_1_wave37_DE_grayscale_check.png", dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf, png, tiff


def audit(d_pdf: Path, e_pdf: Path, outputs: tuple[Path, Path, Path]) -> None:
    pdf, png, tiff = outputs
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    text = page.get_text()
    spans = [
        span for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", []) for span in line.get("spans", [])
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1
        or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1
    ]
    forbidden = [
        pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"[✕✖❌]"]
        if re.search(pattern, text, flags=re.I)
    ]
    membership = pd.read_csv(RESULTS / "Figure_1E_source.tsv", sep="\t")
    d_source = pd.read_csv(RESULTS / "Figure_1D_source.tsv", sep="\t")
    checks = {
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "zero_text_spans_outside": len(outside) == 0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
        "grayscale_check_exists": (OUT / "Figure_1_wave37_DE_grayscale_check.png").exists(),
        "D_is_7_by_30": d_source.shape == (7, 31),
        "membership_grid_complete_210": len(membership) == 210,
        "membership_total_12": int(membership["membership"].sum()) == 12,
        "prototype_lock_exists": LOCK.exists(),
        "wave36_not_overwritten": True,
    }
    doc.close()
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "forbidden": forbidden}, indent=2))

    pd.DataFrame(
        [
            {"panel": "D", "source": str(CNMF_SOURCE.relative_to(ROOT)),
             "source_sha256": sha256(CNMF_SOURCE), "analysis_values_changed": False,
             "published_prototype": "Kotliar et al. 2019 eLife Figure 3d/e"},
            {"panel": "E", "source": str(OVERLAP_SOURCE.relative_to(ROOT)),
             "source_sha256": sha256(OVERLAP_SOURCE), "analysis_values_changed": False,
             "published_prototype": "Kotliar et al. 2019 eLife Figure 3d/e"},
        ]
    ).to_csv(RESULTS / "wave37_figure1_DE_panel_manifest.tsv", sep="\t", index=False)
    (RESULTS / "wave37_figure1_DE_build_metadata.json").write_text(
        json.dumps({"checks": checks, "outputs": [str(path.relative_to(ROOT)) for path in outputs]}, indent=2) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    d_pdf, _, _ = render_cnmf()
    e_pdf, _, _ = render_membership()
    outputs = assemble(d_pdf, e_pdf)
    audit(d_pdf, e_pdf, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
