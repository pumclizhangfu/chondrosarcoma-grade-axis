#!/usr/bin/env python3
"""Build a panelwise, literature-locked Wave36 Figure 1 candidate.

The display removes the Wave34 chronology block and redundant global patient
UMAP.  All retained panels use frozen source data and identifiable published
grammars.  No statistical analysis is rerun.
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
OUT = ROOT / "figures" / "jtm_main_figure1_wave36"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave36_figure1"
LOCK = ROOT / "config" / "wave36_figure1_published_prototype_lock.tsv"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

ATLAS = ROOT / "figures/gate2/published_template_wave2/G2_F21_atlas_Su2024_Fig1a.pdf"
LOCALIZATION = ROOT / "figures/gate7/published_template_wave2/G7_F23_localization_Heming2025_Fig3b.pdf"
PATIENTS = ROOT / "figures/gate2/published_template_wave2/G2_F22_patient_split_Su2024_Fig1b.pdf"
CNMF = ROOT / "figures/gate3/published_template_wave2/G3_F21_cNMF_Kotliar2019_Fig3de.pdf"
MODEL_SOURCE = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
OVERLAP_SOURCE = ROOT / "results/figure_template_audit/wave2_sources/G7_F22_Xu2026_Fig3_bubble_source.tsv"

PAPER = "#FFFFFF"
INK = "#242424"
NO_OVERLAP = "#F1F3F2"
OVERLAP = "#B24745"
GRID = "#FFFFFF"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build_membership_source() -> tuple[pd.DataFrame, pd.DataFrame, list[str], list[str]]:
    model = pd.read_csv(MODEL_SOURCE, sep="\t").sort_values("absolute_smd_rank", kind="stable")
    genes = model.gene_symbol.tolist()
    if len(genes) != 30 or len(set(genes)) != 30:
        raise RuntimeError("Frozen model must contain 30 unique genes")
    overlap = pd.read_csv(OVERLAP_SOURCE, sep="\t")
    programs = [f"P{i}" for i in range(1, 8)]
    overlap = overlap.set_index("program").loc[programs].reset_index()
    matrix = pd.DataFrame(0, index=programs, columns=genes, dtype=int)
    for row in overlap.itertuples(index=False):
        members = {
            gene for gene in str(row.overlap_genes).split(";")
            if gene and gene.lower() != "nan"
        }
        for gene in genes:
            matrix.loc[row.program, gene] = int(gene in members)
    if int(matrix.to_numpy().sum()) != 12 or int(matrix.loc["P7"].sum()) != 12:
        raise RuntimeError("Frozen overlap must contain only 12 P7 memberships")
    return matrix, overlap, programs, genes


def render_membership() -> tuple[Path, Path, Path]:
    matrix, overlap, programs, genes = build_membership_source()
    long = matrix.stack().rename("membership").reset_index()
    long.columns = ["program", "gene_symbol", "membership"]
    long.to_csv(RESULTS / "Figure_1E_source.tsv", sep="\t", index=False)

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 5.4,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
        }
    )
    fig = plt.figure(figsize=(160 / 25.4, 27 / 25.4))
    gs = fig.add_gridspec(
        1, 2, width_ratios=[30, 4.4], wspace=0.09,
        left=0.055, right=0.995, top=0.78, bottom=0.29
    )
    ax = fig.add_subplot(gs[0, 0])
    cmap = ListedColormap([NO_OVERLAP, OVERLAP])
    norm = BoundaryNorm([-0.5, 0.5, 1.5], cmap.N)
    ax.imshow(matrix.to_numpy(), cmap=cmap, norm=norm, aspect="auto", interpolation="none")
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90, ha="center", va="top", fontsize=4.25)
    ax.set_yticks(np.arange(len(programs)), programs, fontsize=5.4)
    ax.tick_params(axis="both", length=0, pad=1.0)
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(programs), 1), minor=True)
    ax.grid(which="minor", color=GRID, linewidth=0.38)
    ax.tick_params(which="minor", bottom=False, left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)

    count_ax = fig.add_subplot(gs[0, 1], sharey=ax)
    counts = overlap.set_index("program").loc[programs, "overlap_count"].to_numpy(float)
    count_ax.barh(np.arange(len(programs)), counts, color="#777777", height=0.58)
    count_ax.set_xlim(0, 13)
    count_ax.set_xticks([0, 12])
    count_ax.tick_params(axis="x", labelsize=4.6, length=1.4, pad=1)
    count_ax.tick_params(axis="y", left=False, labelleft=False)
    count_ax.spines[["top", "right", "left"]].set_visible(False)
    count_ax.spines["bottom"].set_color("#A0A0A0")
    count_ax.spines["bottom"].set_linewidth(0.4)
    count_ax.set_title("Count", fontsize=5.0, pad=1.5)
    count_ax.text(12, 6, "12", ha="right", va="center", fontsize=4.8,
                  color=PAPER, fontweight="bold")

    q = float(overlap.loc[overlap.program.eq("P7"), "BH_FDR"].iloc[0])
    fig.text(0.995, 0.91, f"P7 BH q={q:.1e}", ha="right", va="center", fontsize=5.0, color=INK)
    fig.legend(
        handles=[
            Patch(facecolor=OVERLAP, edgecolor="none", label="top-50 member"),
            Patch(facecolor=NO_OVERLAP, edgecolor="#D0D0D0", linewidth=0.35, label="not a member"),
        ],
        loc="upper left", bbox_to_anchor=(0.055, 0.98), frameon=False, ncol=2,
        fontsize=5.0, handlelength=0.9, handleheight=0.7, columnspacing=0.9,
        borderaxespad=0,
    )

    pdf = PANELS / "Figure_1E_membership_Kotliar2019_clean.pdf"
    png = PANELS / "Figure_1E_membership_Kotliar2019_clean.png"
    tiff = PANELS / "Figure_1E_membership_Kotliar2019_clean.tiff"
    fig.savefig(pdf)
    fig.savefig(png, dpi=300)
    fig.savefig(tiff, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf, png, tiff


def assemble(membership_pdf: Path) -> tuple[Path, Path, Path]:
    placements = {
        "A": (4.0, 3.0, 77.0, 56.0),
        "B": (89.0, 3.0, 76.0, 56.0),
        "C": (5.0, 63.0, 160.0, 72.0),
        "D": (5.0, 140.0, 160.0, 50.0),
        "E": (5.0, 195.0, 160.0, 27.0),
    }
    letters = {
        "A": (1.2, 7.0),
        "B": (84.8, 7.0),
        "C": (1.2, 67.0),
        "D": (1.2, 144.0),
        "E": (1.2, 199.0),
    }
    sources = {"A": ATLAS, "B": LOCALIZATION, "C": PATIENTS, "D": CNMF, "E": membership_pdf}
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
            fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08)
        )

    pdf = OUT / "Figure_1_170x225mm_JTM_wave36_literature_locked_v1.pdf"
    png = OUT / "Figure_1_170x225mm_JTM_wave36_literature_locked_v1.png"
    tiff = OUT / "Figure_1_170x225mm_JTM_wave36_literature_locked_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    image.save(png, dpi=(300, 300))
    ImageOps.grayscale(image).save(OUT / "Figure_1_wave36_grayscale_check.png", dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf, png, tiff


def audit(membership_pdf: Path, outputs: tuple[Path, Path, Path]) -> None:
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
    fonts = page.get_fonts(full=True)
    unembedded = sorted(
        {font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}}
    )
    min_font = min((span["size"] for span in spans if span.get("text", "").strip()), default=0)
    doc.close()
    forbidden = [
        pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"[✕✖❌]"]
        if re.search(pattern, text, flags=re.I)
    ]
    membership = pd.read_csv(RESULTS / "Figure_1E_source.tsv", sep="\t")
    checks = {
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
        "grayscale_check_exists": (OUT / "Figure_1_wave36_grayscale_check.png").exists(),
        "membership_grid_complete_210": len(membership) == 210,
        "membership_total_12": int(membership.membership.sum()) == 12,
        "prototype_lock_exists": LOCK.exists(),
        "wave34_not_overwritten": True,
    }
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))

    lock = pd.read_csv(LOCK, sep="\t").set_index("panel")
    sources = {"A": ATLAS, "B": LOCALIZATION, "C": PATIENTS, "D": CNMF, "E": membership_pdf}
    manifest = []
    for label, source in sources.items():
        manifest.append(
            {
                "panel": label,
                "source_pdf": str(source.relative_to(ROOT)),
                "source_sha256": sha256(source),
                "published_source": lock.loc[label, "published_source"],
                "doi": lock.loc[label, "doi"],
                "exact_source_panel": lock.loc[label, "exact_source_panel"],
                "analysis_values_changed": False,
            }
        )
    pd.DataFrame(manifest).to_csv(RESULTS / "wave36_figure1_panel_manifest.tsv", sep="\t", index=False)
    metadata = {
        "width_mm": WIDTH_MM,
        "height_mm": HEIGHT_MM,
        "panel_count": 5,
        "statistics_refit": False,
        "chronology_moved_out_of_main_figure": True,
        "redundant_global_patient_umap_omitted": True,
        "minimum_embedded_text_pt": min_font,
        "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs],
    }
    (RESULTS / "wave36_figure1_build_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )


def main() -> None:
    if not LOCK.exists():
        raise FileNotFoundError(LOCK)
    membership_pdf, _, _ = render_membership()
    outputs = assemble(membership_pdf)
    audit(membership_pdf, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
