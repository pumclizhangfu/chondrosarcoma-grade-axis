#!/usr/bin/env python3
"""Assemble the five audited published-template Figure 1 panels for JTM."""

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
from matplotlib import font_manager
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
WIDTH_MM = 170.0
HEIGHT_MM = 225.0
OUT = ROOT / "figures" / "jtm_main_figure1_wave20"
RESULTS = ROOT / "results" / "jtm_main_figure1_wave20"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

SOURCES = {
    "A": ROOT / "figures/gate2/published_template_wave2/G2_F21_atlas_Su2024_Fig1a.pdf",
    "B": ROOT / "figures/gate7/published_template_wave2/G7_F23_localization_Heming2025_Fig3b.pdf",
    "C": ROOT / "figures/gate7/published_template_wave3/G7_F24_overlap_membership_heatmap_Kotliar2019_v1.pdf",
    "D": ROOT / "figures/gate2/published_template_wave2/G2_F22_patient_split_Su2024_Fig1b.pdf",
    "E": ROOT / "figures/gate3/published_template_wave2/G3_F21_cNMF_Kotliar2019_Fig3de.pdf",
}

# The top block places A beside the two compact localization/overlap panels.
# B and C retain near-full-width published grammars below it.  The order is
# intentionally driven by legibility of the audited source panels, not by a
# new plotting geometry.
PLACEMENTS_MM = {
    "A": (2.0, 2.5, 64.0, 87.7),
    "B": (98.0, 3.0, 48.0, 48.9),
    "C": (69.0, 53.0, 97.0, 36.0),
    "D": (9.5, 92.0, 151.0, 75.1),
    "E": (10.0, 169.0, 150.0, 54.9),
}

LETTER_POSITIONS_MM = {
    "A": (0.8, 6.2),
    "B": (94.2, 6.5),
    "C": (65.2, 56.8),
    "D": (5.8, 95.8),
    "E": (6.2, 172.8),
}

PROTOTYPES = {
    "A": "Su et al. Communications Biology 2024 Figure 1a",
    "B": "Heming et al. Nature Communications 2025 Figure 3b",
    "C": "Kotliar et al. eLife 2019 Figure 3d/e fixed-order membership heatmap; frozen Xu et al. overlap statistics",
    "D": "Su et al. Communications Biology 2024 Figure 1b",
    "E": "Kotliar et al. eLife 2019 Figure 3d/e",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def assemble() -> tuple[Path, Path, Path]:
    for path in SOURCES.values():
        if not path.exists():
            raise FileNotFoundError(path)

    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, (x, y, width, height) in PLACEMENTS_MM.items():
        source = fitz.open(SOURCES[label])
        target = fitz.Rect(
            x * PT_PER_MM,
            y * PT_PER_MM,
            (x + width) * PT_PER_MM,
            (y + height) * PT_PER_MM,
        )
        page.show_pdf_page(target, source, 0, keep_proportion=True)
        source.close()

    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    embedded_bold = "ArialBoldEmbedded"
    page.insert_font(fontname=embedded_bold, fontfile=bold_font)
    for label, (x, y) in LETTER_POSITIONS_MM.items():
        page.insert_text(
            (x * PT_PER_MM, y * PT_PER_MM),
            label,
            fontname=embedded_bold,
            fontsize=10.5,
            color=(0.08, 0.08, 0.08),
        )

    pdf = OUT / "Figure_1_170x225mm_JTM_wave20_five_panel_candidate_v6.pdf"
    png = OUT / "Figure_1_170x225mm_JTM_wave20_five_panel_candidate_v6.png"
    tiff = OUT / "Figure_1_170x225mm_JTM_wave20_five_panel_candidate_v6.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()

    rendered = fitz.open(pdf)
    pix_png = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix_png.width, pix_png.height), pix_png.samples).save(
        png, dpi=(300, 300)
    )
    pix_tiff = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix_tiff.width, pix_tiff.height), pix_tiff.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf, png, tiff


def audit_and_write(pdf: Path, png: Path, tiff: Path) -> None:
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < 0 or span["bbox"][1] < 0
        or span["bbox"][2] > rect.width or span["bbox"][3] > rect.height
    ]
    unembedded = sorted({
        font[3]
        for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    page_text = page.get_text()
    doc.close()

    checks = {
        "page_width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "page_height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "all_panel_letters_A_to_E": all(label in page_text for label in "ABCDE"),
        "zero_text_spans_outside_page": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "five_audited_source_panels": len(SOURCES) == 5,
        "all_outputs_exist": all(path.exists() for path in (pdf, png, tiff)),
    }
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "unembedded": unembedded}, indent=2))

    manifest = []
    for label, path in SOURCES.items():
        manifest.append({
            "panel": label,
            "source_pdf": str(path.relative_to(ROOT)),
            "source_sha256": sha256(path),
            "published_prototype": PROTOTYPES[label],
            "analysis_values_changed": False,
            "placement_mm": ",".join(str(value) for value in PLACEMENTS_MM[label]),
        })
    pd.DataFrame(manifest).to_csv(
        RESULTS / "wave20_figure1_panel_manifest.tsv", sep="\t", index=False
    )
    metadata = {
        "width_mm": WIDTH_MM,
        "height_mm": HEIGHT_MM,
        "panel_count": 5,
        "vector_pdf": True,
        "dpi_png": 300,
        "dpi_tiff": 600,
        "statistics_refit": False,
        "old_patient_pseudobulk_panel_demoted_to_supplement": True,
        "checks": checks,
        "pdf": str(pdf.relative_to(ROOT)),
        "png": str(png.relative_to(ROOT)),
        "tiff": str(tiff.relative_to(ROOT)),
    }
    (RESULTS / "wave20_figure1_build_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )


def main() -> None:
    pdf, png, tiff = assemble()
    audit_and_write(pdf, png, tiff)
    print(pdf)
    print(png)
    print(tiff)


if __name__ == "__main__":
    main()
