#!/usr/bin/env python3
"""Rebuild the accepted five-panel Figure 1 with a legibility-only C-panel fix.

The plot types, data, colors, labels and panel order are unchanged from Wave38.
Panel C is enlarged from 72 to 75 mm so that its smallest source labels clear the
4-pt JTM release threshold after vector placement.
"""

from __future__ import annotations

import json
from pathlib import Path
import re

import fitz
from matplotlib import font_manager
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/jtm_main_figure1_wave52"
RESULTS = ROOT / "results/wave52_figure1_five_panel"
PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0

SOURCES = {
    "A": ROOT / "figures/gate2/published_template_wave2/G2_F21_atlas_Su2024_Fig1a.pdf",
    "B": ROOT / "figures/gate7/published_template_wave2/G7_F23_localization_Heming2025_Fig3b.pdf",
    "C": ROOT / "figures/gate2/published_template_wave2/G2_F22_patient_split_Su2024_Fig1b.pdf",
    "D": ROOT / "figures/jtm_main_figure1_wave37/panels/Figure_1D_cNMF_Kotliar2019_exact_size_v2.pdf",
    "E": ROOT / "figures/jtm_main_figure1_wave38/panels/Figure_1E_selected_membership_expiMap_GeneSigDB_v3.pdf",
}

PLACEMENTS = {
    "A": (4.0, 3.0, 77.0, 56.0),
    "B": (89.0, 3.0, 76.0, 56.0),
    "C": (5.0, 61.5, 160.0, 75.0),
    "D": (5.0, 140.0, 160.0, 49.0),
    "E": (5.0, 191.0, 160.0, 31.0),
}

LETTERS = {
    "A": (1.2, 7.0),
    "B": (84.8, 7.0),
    "C": (1.2, 65.5),
    "D": (1.2, 144.0),
    "E": (1.2, 195.0),
}


def assemble() -> tuple[Path, Path, Path]:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    for path in SOURCES.values():
        if not path.exists():
            raise FileNotFoundError(path)

    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, source_path in SOURCES.items():
        source = fitz.open(source_path)
        x, y, width, height = PLACEMENTS[label]
        target = fitz.Rect(
            x * PT_PER_MM,
            y * PT_PER_MM,
            (x + width) * PT_PER_MM,
            (y + height) * PT_PER_MM,
        )
        if label == "A":
            source_rect = source[0].rect
            clip = fitz.Rect(0, 0, source_rect.width, source_rect.height * 0.50)
            page.show_pdf_page(target, source, 0, keep_proportion=True, clip=clip)
        else:
            page.show_pdf_page(target, source, 0, keep_proportion=True)
        source.close()

    bold = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    for label, (x, y) in LETTERS.items():
        page.insert_text(
            (x * PT_PER_MM, y * PT_PER_MM),
            label,
            fontname="ArialBoldEmbedded",
            fontsize=10.5,
            color=(0.08, 0.08, 0.08),
        )

    stem = OUT / "Figure_1_170x225mm_JTM_wave52_five_panel_v1"
    pdf = stem.with_suffix(".pdf")
    png = stem.with_suffix(".png")
    tiff = stem.with_suffix(".tiff")
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()

    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    image.save(png, dpi=(300, 300))
    ImageOps.grayscale(image).save(OUT / "Figure_1_wave52_grayscale_check.png", dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf, png, tiff


def audit(pdf: Path) -> dict[str, object]:
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    text = page.get_text()
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
        if span.get("text", "").strip()
    ]
    outside = [
        span
        for span in spans
        if span["bbox"][0] < -0.1
        or span["bbox"][1] < -0.1
        or span["bbox"][2] > rect.width + 0.1
        or span["bbox"][3] > rect.height + 0.1
    ]
    unembedded = sorted({font[3] for font in page.get_fonts(full=True) if font[0] == 0})
    sizes = [span["size"] for span in spans]
    forbidden = bool(re.search(r"\b(?:provisional|NE|NA)\b|[✕✖❌×]", text, flags=re.I))
    result = {
        "single_page": doc.page_count == 1,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "minimum_text_pt": min(sizes),
        "minimum_text_at_least_4pt": min(sizes) >= 4.0,
        "panel_letters_present": all(re.search(rf"\b{letter}\b", text) for letter in "ABCDE"),
        "zero_text_spans_outside": not outside,
        "all_fonts_embedded": not unembedded,
        "zero_forbidden_markers": not forbidden,
    }
    doc.close()
    if not all(
        result[key]
        for key in [
            "single_page",
            "minimum_text_at_least_4pt",
            "panel_letters_present",
            "zero_text_spans_outside",
            "all_fonts_embedded",
            "zero_forbidden_markers",
        ]
    ):
        raise RuntimeError(result)
    return result


def main() -> None:
    pdf, _, _ = assemble()
    result = audit(pdf)
    (RESULTS / "wave52_figure1_release_qc.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )
    print(pdf)
    print(result)


if __name__ == "__main__":
    main()
