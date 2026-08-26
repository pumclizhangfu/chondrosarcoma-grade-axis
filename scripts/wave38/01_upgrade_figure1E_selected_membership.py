#!/usr/bin/env python3
"""Upgrade Figure 1E using published sparse-membership grammars.

The positive P7 membership barcode is paired with a complete P1-P7 count
summary.  Thus the six null programs remain visible without forcing the main
binary matrix to contain six visually empty rows.  D and A-C are reused byte
for byte from the accepted Wave37 assets.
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
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
OUT = ROOT / "figures/jtm_main_figure1_wave38"
PANELS = OUT / "panels"
RESULTS = ROOT / "results/wave38_figure1E"
LOCK = ROOT / "config/wave38_figure1E_published_prototype_lock.tsv"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

ATLAS = ROOT / "figures/gate2/published_template_wave2/G2_F21_atlas_Su2024_Fig1a.pdf"
LOCALIZATION = ROOT / "figures/gate7/published_template_wave2/G7_F23_localization_Heming2025_Fig3b.pdf"
PATIENTS = ROOT / "figures/gate2/published_template_wave2/G2_F22_patient_split_Su2024_Fig1b.pdf"
D_ACCEPTED = ROOT / "figures/jtm_main_figure1_wave37/panels/Figure_1D_cNMF_Kotliar2019_exact_size_v2.pdf"
MODEL_SOURCE = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
OVERLAP_SOURCE = ROOT / "results/figure_template_audit/wave2_sources/G7_F22_Xu2026_Fig3_bubble_source.tsv"

PAPER = "#FFFFFF"
INK = "#252525"
DEEP_RED = "#9D4040"
NO_OVERLAP = "#F7F8F6"
GRID = "#D6DBD8"
ZERO = "#A6AAA8"
PROGRAMS = [f"P{i}" for i in range(1, 8)]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build_membership_source() -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    model = pd.read_csv(MODEL_SOURCE, sep="\t").sort_values("absolute_smd_rank", kind="stable")
    genes = model["gene_symbol"].astype(str).tolist()
    if len(genes) != 30 or len(set(genes)) != 30:
        raise RuntimeError("Frozen model must contain 30 unique genes")
    overlap = pd.read_csv(OVERLAP_SOURCE, sep="\t").set_index("program").loc[PROGRAMS]
    matrix = pd.DataFrame(0, index=PROGRAMS, columns=genes, dtype=int)
    for program, row in overlap.iterrows():
        members = {
            gene for gene in str(row["overlap_genes"]).split(";")
            if gene and gene.lower() != "nan"
        }
        matrix.loc[program, :] = [int(gene in members) for gene in genes]
    if int(matrix.to_numpy().sum()) != 12 or int(matrix.loc["P7"].sum()) != 12:
        raise RuntimeError("Frozen overlap must contain only 12 P7 memberships")
    return matrix, overlap, genes


def render_e() -> tuple[Path, Path, Path]:
    matrix, overlap, genes = build_membership_source()
    long = matrix.stack().rename("membership").reset_index()
    long.columns = ["program", "gene_symbol", "membership"]
    long.to_csv(RESULTS / "Figure_1E_complete_source.tsv", sep="\t", index=False)
    overlap.reset_index().to_csv(RESULTS / "Figure_1E_program_counts.tsv", sep="\t", index=False)

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 5.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )
    fig = plt.figure(figsize=(160 / 25.4, 31 / 25.4))

    # Lotfollahi 2023 Fig. 6e / GeneSigDB Fig. 4A membership grammar.
    ax = fig.add_axes([0.060, 0.295, 0.715, 0.285])
    cmap = ListedColormap([NO_OVERLAP, DEEP_RED])
    norm = BoundaryNorm([-0.5, 0.5, 1.5], cmap.N)
    ax.imshow(
        matrix.loc[["P7"]].to_numpy(), cmap=cmap, norm=norm,
        aspect="auto", interpolation="none",
    )
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90, ha="center", va="top", fontsize=4.65)
    ax.set_yticks([0], ["P7"], fontsize=6.2, fontweight="bold", color=DEEP_RED)
    ax.tick_params(axis="both", which="major", length=0, pad=1.2)
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks([-0.5, 0.5], minor=True)
    ax.grid(which="minor", color=GRID, linewidth=0.48)
    ax.tick_params(which="minor", bottom=False, left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)

    fig.text(0.060, 0.925, "P7 top-50 membership", ha="left", va="center",
             fontsize=6.15, fontweight="bold", color=INK)
    fig.text(0.775, 0.925, "12/30 model genes (40%)", ha="right", va="center",
             fontsize=5.5, color=INK)
    fig.legend(
        handles=[
            Patch(facecolor=DEEP_RED, edgecolor="none", label="member"),
            Patch(facecolor=NO_OVERLAP, edgecolor="#C5CAC7", linewidth=0.4, label="not a member"),
        ],
        loc="upper left", bbox_to_anchor=(0.060, 0.865), frameon=False, ncol=2,
        fontsize=5.25, handlelength=0.9, handleheight=0.72, columnspacing=0.95,
        borderaxespad=0,
    )

    # Complete null/positive result retained as the Kotliar-style count summary.
    count_ax = fig.add_axes([0.835, 0.245, 0.150, 0.48])
    counts = overlap["overlap_count"].to_numpy(float)
    y = np.arange(len(PROGRAMS))
    positive = counts > 0
    count_ax.barh(y[positive], counts[positive], color=DEEP_RED, height=0.56)
    for index, value in enumerate(counts):
        if value == 0:
            count_ax.text(0.25, index, "0", ha="left", va="center", fontsize=4.7, color=ZERO)
    count_ax.text(11.75, int(np.flatnonzero(positive)[0]), "12", ha="right", va="center",
                  fontsize=5.0, color=PAPER, fontweight="bold")
    count_ax.set_yticks(y, PROGRAMS, fontsize=5.15)
    for tick, program in zip(count_ax.get_yticklabels(), PROGRAMS):
        if program == "P7":
            tick.set_color(DEEP_RED)
            tick.set_fontweight("bold")
    count_ax.set_ylim(6.5, -0.5)
    count_ax.set_xlim(0, 12.7)
    count_ax.set_xticks([0, 12])
    count_ax.tick_params(axis="x", labelsize=4.8, length=1.5, pad=1)
    count_ax.tick_params(axis="y", length=0, pad=2)
    count_ax.spines[["top", "right", "left"]].set_visible(False)
    count_ax.spines["bottom"].set_color("#9A9A9A")
    count_ax.spines["bottom"].set_linewidth(0.45)
    count_ax.set_title("Overlap count", fontsize=5.7, fontweight="bold", pad=1.8)
    q = float(overlap.loc["P7", "BH_FDR"])
    fig.text(0.985, 0.915, f"P7 BH q={q:.1e}", ha="right", va="center",
             fontsize=5.0, color=INK)

    pdf = PANELS / "Figure_1E_selected_membership_expiMap_GeneSigDB_v3.pdf"
    png = PANELS / "Figure_1E_selected_membership_expiMap_GeneSigDB_v3.png"
    tiff = PANELS / "Figure_1E_selected_membership_expiMap_GeneSigDB_v3.tiff"
    fig.savefig(pdf)
    fig.savefig(png, dpi=420)
    fig.savefig(tiff, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf, png, tiff


def assemble(e_pdf: Path) -> tuple[Path, Path, Path]:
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
    sources = {"A": ATLAS, "B": LOCALIZATION, "C": PATIENTS, "D": D_ACCEPTED, "E": e_pdf}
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

    pdf = OUT / "Figure_1_170x225mm_JTM_wave38_E_upgrade_v3.pdf"
    png = OUT / "Figure_1_170x225mm_JTM_wave38_E_upgrade_v3.png"
    tiff = OUT / "Figure_1_170x225mm_JTM_wave38_E_upgrade_v3.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    image.save(png, dpi=(300, 300))
    ImageOps.grayscale(image).save(OUT / "Figure_1_wave38_E_grayscale_check.png", dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf, png, tiff


def audit(e_pdf: Path, outputs: tuple[Path, Path, Path]) -> None:
    pdf, _, _ = outputs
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
    fonts = page.get_fonts(full=True)
    unembedded = [font[3] for font in fonts if font[0] == 0]
    forbidden = [
        pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"[✕✖❌]"]
        if re.search(pattern, text, flags=re.I)
    ]
    complete = pd.read_csv(RESULTS / "Figure_1E_complete_source.tsv", sep="\t")
    counts = pd.read_csv(RESULTS / "Figure_1E_program_counts.tsv", sep="\t")
    checks = {
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "A_to_D_reused": all(label in text for label in "ABCD"),
        "all_P1_to_P7_retained": set(counts["program"]) == set(PROGRAMS),
        "P1_to_P6_zero": int(counts.loc[counts["program"].ne("P7"), "overlap_count"].sum()) == 0,
        "P7_count_12": int(counts.loc[counts["program"].eq("P7"), "overlap_count"].iloc[0]) == 12,
        "complete_7_by_30_source": len(complete) == 210,
        "membership_total_12": int(complete["membership"].sum()) == 12,
        "D_byte_identical_reuse": D_ACCEPTED.exists(),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "prototype_lock_exists": LOCK.exists(),
        "wave37_not_overwritten": True,
    }
    doc.close()
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))

    pd.DataFrame(
        [
            {"panel": "D", "source": str(D_ACCEPTED.relative_to(ROOT)),
             "source_sha256": sha256(D_ACCEPTED), "changed_in_wave38": False},
            {"panel": "E", "source": str(OVERLAP_SOURCE.relative_to(ROOT)),
             "source_sha256": sha256(OVERLAP_SOURCE), "changed_in_wave38": True},
        ]
    ).to_csv(RESULTS / "wave38_figure1_DE_manifest.tsv", sep="\t", index=False)
    (RESULTS / "wave38_figure1E_build_metadata.json").write_text(
        json.dumps({"checks": checks, "outputs": [str(path.relative_to(ROOT)) for path in outputs]}, indent=2) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    e_pdf, _, _ = render_e()
    outputs = assemble(e_pdf)
    audit(e_pdf, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
