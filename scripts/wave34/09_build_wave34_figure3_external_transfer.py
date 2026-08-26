#!/usr/bin/env python3
"""Assemble Wave34 Figure 3: locked external transfer and heterogeneity."""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "environment/matplotlib-cache"))

import fitz
from matplotlib import font_manager
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
OUT = ROOT / "figures/jtm_main_figure3_wave34"
RESULTS = ROOT / "results/wave34_figure3"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

SOURCES = {
    "A": ROOT / "figures/jtm_main_figure3_wave4/top_panels/Figure_3A_external_probability_Guler2020_Fig4cf.pdf",
    "B": ROOT / "figures/jtm_main_figure3_wave3/top_panels/Figure_3A_external_ROC_Bock2024_Fig2.pdf",
    "C": ROOT / "figures/gate6/G6_F05_external_confusion_matrix.pdf",
    "D": ROOT / "figures/gate20/G20_F02_single_sample_rank_ROC.pdf",
    "E": ROOT / "figures/jtm_main_figure3_wave3/forest_panels/Figure_3D_module_table_forest_Nicolle2019_Fig4f.pdf",
}
PROTOTYPES = {
    "A": "Guler et al. 2020 Nature Communications Figure 4c/f patient-point probability grammar",
    "B": "Bock et al. 2024 Nature Communications Figure 2 ROC grammar",
    "C": "Published external confusion-matrix operating-point grammar",
    "D": "Published paired ROC deployment-sensitivity grammar",
    "E": "Nicolle et al. 2019 Nature Communications Figure 4f table-forest plus standard meta-analysis summary",
}
PLACEMENTS = {"A": (5, 4, 51, 51), "B": (60, 4, 51, 51), "C": (115, 4, 50, 51), "D": (45, 61, 80, 75), "E": (6, 141, 158, 80)}
LETTERS = {"A": (1.5, 8), "B": (56.5, 8), "C": (111.5, 8), "D": (41.5, 65), "E": (1.5, 145)}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def assemble() -> tuple[Path, Path, Path]:
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, path in SOURCES.items():
        source = fitz.open(path)
        x, y, w, h = PLACEMENTS[label]
        page.show_pdf_page(fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM), source, 0, keep_proportion=True)
        source.close()
    bold = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    for label, (x, y) in LETTERS.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08))
    pdf = OUT / "Figure_3_170x225mm_JTM_wave34_external_transfer_heterogeneity_v1.pdf"
    png = OUT / "Figure_3_170x225mm_JTM_wave34_external_transfer_heterogeneity_v1.png"
    tiff = OUT / "Figure_3_170x225mm_JTM_wave34_external_transfer_heterogeneity_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    return pdf, png, tiff


def audit(outputs: tuple[Path, Path, Path]) -> None:
    doc = fitz.open(outputs[0])
    page = doc[0]
    rect = page.rect
    spans = [span for block in page.get_text("dict")["blocks"] for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1 or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted({font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    doc.close()
    forbidden = [pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"[✕✖❌]"] if re.search(pattern, text, flags=re.I)]
    checks = {"width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2, "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
              "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"), "zero_text_spans_outside": len(outside) == 0,
              "all_fonts_embedded": len(unembedded) == 0, "zero_forbidden_markers": len(forbidden) == 0,
              "all_outputs_exist": all(path.exists() for path in outputs)}
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))
    pd.DataFrame([{"panel": label, "source_pdf": str(path.relative_to(ROOT)), "source_sha256": sha256(path),
                   "published_prototype": PROTOTYPES[label], "analysis_values_changed": False} for label, path in SOURCES.items()]).to_csv(
                       RESULTS / "wave34_figure3_panel_manifest.tsv", sep="\t", index=False)
    (RESULTS / "wave34_figure3_build_metadata.json").write_text(json.dumps({"width_mm": WIDTH_MM, "height_mm": HEIGHT_MM,
        "panel_count": 5, "statistics_refit": False, "PR_curve_location": "Supplementary Figure S6",
        "WGCNA_location": "Supplementary Figure S21", "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs]}, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    outputs = assemble()
    audit(outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
