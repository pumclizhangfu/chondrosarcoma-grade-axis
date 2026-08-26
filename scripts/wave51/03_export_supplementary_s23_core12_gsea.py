#!/usr/bin/env python3
"""Export the former main Figure 5E as submission-ready Supplementary Figure S23."""

from __future__ import annotations

from pathlib import Path
import os
import re

import fitz

MPL_CACHE = Path(__file__).resolve().parents[2] / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

from matplotlib import font_manager
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[2]
PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 75.0
SOURCE = ROOT / "figures/jtm_main_figure5_wave51/panels/Figure_5E_Kim2020_exact_BroadGSEA_facsimile.pdf"
OUT = ROOT / "figures/jtm_supplementary_wave51"
RESULTS = ROOT / "results/wave51_figure5"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    source = fitz.open(SOURCE)
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    page.show_pdf_page(
        fitz.Rect(7 * PT_PER_MM, 2 * PT_PER_MM, 167 * PT_PER_MM, 72 * PT_PER_MM),
        source,
        0,
        keep_proportion=True,
    )
    source.close()
    bold = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    page.insert_text(
        (1.6 * PT_PER_MM, 8.0 * PT_PER_MM), "A",
        fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.09, 0.10),
    )

    stem = OUT / "Supplementary_Figure_S23_Core12_real_perturbation_GSEA"
    pdf, png, tiff = stem.with_suffix(".pdf"), stem.with_suffix(".png"), stem.with_suffix(".tiff")
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()

    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )

    page = rendered[0]
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
    ]
    text = page.get_text()
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1
        or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1
    ]
    unembedded = sorted({font[3] for font in page.get_fonts(full=True) if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    rendered.close()
    forbidden = [
        pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"\bNA\b", r"[✕✖❌×]"]
        if re.search(pattern, text, flags=re.I)
    ]
    checks = {
        "single_page": True,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_75mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_A_present": "A" in text,
        "zero_text_spans_outside": not outside,
        "all_fonts_embedded": not unembedded,
        "minimum_text_at_least_4pt": min(span["size"] for span in spans if span.get("text", "").strip()) >= 4.0,
        "zero_forbidden_markers": not forbidden,
        "all_outputs_exist": all(path.exists() for path in [pdf, png, tiff]),
    }
    pd.DataFrame([{"check": key, "pass": bool(value)} for key, value in checks.items()]).to_csv(
        RESULTS / "Supplementary_Figure_S23_qc.tsv", sep="\t", index=False
    )
    if not all(checks.values()):
        raise RuntimeError({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden})
    for path in [pdf, png, tiff]:
        print(path)


if __name__ == "__main__":
    main()
