#!/usr/bin/env python3
"""Build Wave34 Figure 1 using the locked six-panel published-template layout."""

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
from matplotlib.patches import FancyArrowPatch, Rectangle
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
WIDTH_MM = 170.0
HEIGHT_MM = 225.0
OUT = ROOT / "figures" / "jtm_main_figure1_wave34"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave34_figure1"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

INK = "#202428"
GRAY = "#6E7478"
PRE = "#7E9AB1"
LOCKED = "#365F7D"
POST = "#A79A86"
PALE = "#F4F5F4"


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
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


def build_a() -> Path:
    source = pd.DataFrame(
        [
            {"phase": "PRE-LOCKED", "assets": "GSE184118, E-MTAB-7264", "unit": "6 + 56 patients", "output": "Patient-aware discovery\nNested 113-workflow evaluation"},
            {"phase": "LOCKED EXTERNAL", "assets": "GSE299759", "unit": "47 patients", "output": "Sealed PCA5+Ridge and threshold\nOne-time external evaluation"},
            {"phase": "POST-EXTERNAL", "assets": "GSE303334, GeoMx, perturbation\nand genetic assets", "unit": "patient-level explanatory analyses", "output": "core12 and state decomposition\nSpatial and translational boundaries"},
        ]
    )
    source.to_csv(RESULTS / "Figure_1A_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(6.35, 1.36))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    colors = [PRE, LOCKED, POST]
    xstarts = [0.0, 0.345, 0.69]
    widths = [0.31, 0.31, 0.31]
    for index, row in enumerate(source.itertuples(index=False)):
        x, width, color = xstarts[index], widths[index], colors[index]
        ax.add_patch(Rectangle((x, 0.05), width, 0.86, facecolor=PALE, edgecolor="#D5D9D8", linewidth=0.7))
        ax.add_patch(Rectangle((x, 0.71), width, 0.20, facecolor=color, edgecolor="none"))
        ax.text(x + 0.015, 0.81, row.phase, ha="left", va="center", color="white", fontsize=7.1, fontweight="bold")
        ax.text(x + 0.015, 0.62, row.assets, ha="left", va="top", color=INK, fontsize=6.1, fontweight="bold", wrap=True)
        ax.text(x + 0.015, 0.43, row.unit, ha="left", va="top", color=GRAY, fontsize=5.6, wrap=True)
        ax.text(x + 0.015, 0.25, row.output, ha="left", va="top", color=INK, fontsize=5.2, linespacing=1.2)
        if index < 2:
            ax.add_patch(FancyArrowPatch((x + width + 0.008, 0.48), (xstarts[index + 1] - 0.008, 0.48),
                                         arrowstyle="-|>", mutation_scale=7.5, linewidth=0.8, color="#8F9593"))
    ax.text(0.0, 0.98, "Analysis chronology and evidence locks", ha="left", va="top", fontsize=7.5, fontweight="bold", color=INK)
    pdf = PANELS / "Figure_1A_chronology_TRIPODAI_flow_grammar.pdf"
    png = PANELS / "Figure_1A_chronology_TRIPODAI_flow_grammar.png"
    tiff = PANELS / "Figure_1A_chronology_TRIPODAI_flow_grammar.tiff"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(tiff, dpi=600, bbox_inches="tight", pad_inches=0.03, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path]:
    placements = {
        "A": (6.0, 3.0, 158.0, 31.5),
        "B": (5.0, 40.0, 61.0, 84.0),
        "C": (71.0, 40.0, 94.0, 47.0),
        "D": (5.0, 143.0, 160.0, 45.0),
        "E": (71.0, 92.0, 45.0, 46.0),
        "F": (71.0, 191.0, 94.0, 32.0),
    }
    letters = {"A": (1.5, 7.0), "B": (1.5, 44.0), "C": (67.5, 44.0), "D": (1.5, 147.0), "E": (67.5, 96.0), "F": (67.5, 195.0)}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, source_path in panel_paths.items():
        source = fitz.open(source_path)
        x, y, w, h = placements[label]
        page.show_pdf_page(fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM),
                           source, 0, keep_proportion=True)
        source.close()
    bold_font = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08))

    pdf = OUT / "Figure_1_170x225mm_JTM_wave34_chronology_cellular_context_v1.pdf"
    png = OUT / "Figure_1_170x225mm_JTM_wave34_chronology_cellular_context_v1.png"
    tiff = OUT / "Figure_1_170x225mm_JTM_wave34_chronology_cellular_context_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    return pdf, png, tiff


def audit(panel_paths: dict[str, Path], outputs: tuple[Path, Path, Path]) -> None:
    pdf, _, _ = outputs
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    spans = [span for block in page.get_text("dict")["blocks"] for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1 or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted({font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    doc.close()
    forbidden_patterns = [r"\bprovisional\b", r"\bNE\b", r"[✕✖❌]"]
    forbidden = [pattern for pattern in forbidden_patterns if re.search(pattern, text, flags=re.IGNORECASE)]
    checks = {
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_F": all(letter in text for letter in "ABCDEF"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
    }
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))
    prototypes = {
        "A": "Published clinical-prediction study-flow grammar; TRIPOD+AI data chronology convention",
        "B": "Su et al. 2024 Communications Biology Figure 1a",
        "C": "Su et al. 2024 Communications Biology Figure 1b",
        "D": "Kotliar et al. 2019 eLife Figure 3d/e",
        "E": "Heming et al. 2025 Nature Communications Figure 3b",
        "F": "Kotliar et al. 2019 eLife Figure 3d/e fixed-order membership heatmap",
    }
    rows = []
    for label, path in panel_paths.items():
        rows.append({"panel": label, "source_pdf": str(path.relative_to(ROOT)), "source_sha256": sha256(path),
                     "published_prototype": prototypes[label], "analysis_values_changed": False})
    pd.DataFrame(rows).to_csv(RESULTS / "wave34_figure1_panel_manifest.tsv", sep="\t", index=False)
    metadata = {"width_mm": WIDTH_MM, "height_mm": HEIGHT_MM, "panel_count": 6, "statistics_refit": False,
                "checks": checks, "outputs": [str(path.relative_to(ROOT)) for path in outputs]}
    (RESULTS / "wave34_figure1_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    configure()
    panels = {
        "A": build_a(),
        "B": ROOT / "figures/gate2/published_template_wave2/G2_F21_atlas_Su2024_Fig1a.pdf",
        "C": ROOT / "figures/gate2/published_template_wave2/G2_F22_patient_split_Su2024_Fig1b.pdf",
        "D": ROOT / "figures/gate3/published_template_wave2/G3_F21_cNMF_Kotliar2019_Fig3de.pdf",
        "E": ROOT / "figures/gate7/published_template_wave2/G7_F23_localization_Heming2025_Fig3b.pdf",
        "F": ROOT / "figures/gate7/published_template_wave3/G7_F24_overlap_membership_heatmap_Kotliar2019_v1.pdf",
    }
    outputs = assemble(panels)
    audit(panels, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
