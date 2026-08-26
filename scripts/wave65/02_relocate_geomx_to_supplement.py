#!/usr/bin/env python3
"""Relocate the former main GeoMx regional panel into Supplementary Figure S17.

The build changes display placement only. It preserves the original S17A and
the frozen former Figure 6C vector panel, replaces page 44 in the Wave64
S1-S24 review PDF, and does not refit any statistic.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave65_mplcache")

import fitz
import pandas as pd
from matplotlib import font_manager


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/jtm_supplementary_wave64/final/Supplementary_Figures_S1-S24_complete.pdf"
SOURCE_A = ROOT / "figures/gate11/G11_F02_patient_effect_bar.pdf"
SOURCE_B = ROOT / "figures/jtm_main_figure6_wave60/panels/Figure_6C_compact_Ao2026_Fig1C_v1.pdf"
FIGURE_DIR = ROOT / "figures/jtm_supplementary_wave65_positive_core"
RESULT_DIR = ROOT / "results/jtm_supplementary_wave65"
FINAL = RESULT_DIR / "final"
S17 = FIGURE_DIR / "Supplementary_Figure_S17_wave65.pdf"
COMBINED = FINAL / "Supplementary_Figures_S1-S24_wave65_positive_core.pdf"
PT_PER_MM = 72 / 25.4


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def mm_rect(x: float, y: float, w: float, h: float) -> fitz.Rect:
    return fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM)


def fitted(source: fitz.Rect, target: fitz.Rect) -> fitz.Rect:
    source_aspect = source.width / source.height
    target_aspect = target.width / target.height
    if source_aspect > target_aspect:
        height = target.width / source_aspect
        return fitz.Rect(target.x0, target.y0 + (target.height - height) / 2,
                         target.x1, target.y0 + (target.height + height) / 2)
    width = target.height * source_aspect
    return fitz.Rect(target.x0 + (target.width - width) / 2, target.y0,
                     target.x0 + (target.width + width) / 2, target.y1)


def build_s17() -> None:
    doc = fitz.open()
    page = doc.new_page(width=170 * PT_PER_MM, height=205 * PT_PER_MM)
    font_path = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True
    )
    page.insert_font(fontname="W65S17Bold", fontfile=font_path)

    # S17A is raster wrapped because its archived source has unembedded Type3
    # fonts. At the placed scale the effective resolution remains >500 dpi.
    source_a = fitz.open(SOURCE_A)
    target_a = fitted(source_a[0].rect, mm_rect(5, 4, 160, 105))
    pix = source_a[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    page.insert_image(target_a, stream=pix.tobytes("png"), keep_proportion=True)
    source_a.close()

    # S17B retains the original vector PDF and its published Ao et al. grammar.
    source_b = fitz.open(SOURCE_B)
    target_b = fitted(source_b[0].rect, mm_rect(5, 118, 160, 80))
    page.show_pdf_page(target_b, source_b, 0, keep_proportion=True, overlay=True)
    source_b.close()

    page.insert_text((1.5 * PT_PER_MM, 8 * PT_PER_MM), "A", fontsize=10,
                     fontname="W65S17Bold", color=(0.07, 0.09, 0.12))
    page.insert_text((1.5 * PT_PER_MM, 122 * PT_PER_MM), "B", fontsize=10,
                     fontname="W65S17Bold", color=(0.07, 0.09, 0.12))
    doc.save(S17, garbage=4, deflate=True)
    doc.close()


def audit_page(page: fitz.Page, number: int) -> dict[str, object]:
    spans = [
        span for block in page.get_text("dict").get("blocks", [])
        for line in block.get("lines", []) for span in line.get("spans", [])
        if str(span.get("text", "")).strip()
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.2 or span["bbox"][1] < -0.2
        or span["bbox"][2] > page.rect.width + 0.2
        or span["bbox"][3] > page.rect.height + 0.2
    ]
    unembedded = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    return {
        "page": number,
        "width_mm": page.rect.width / PT_PER_MM,
        "height_mm": page.rect.height / PT_PER_MM,
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "forbidden_marker_count": len(re.findall(
            r"\bprovisional\b|[\u2715\u2716\u274c]", page.get_text(), flags=re.I
        )),
        "minimum_text_pt": min((float(span["size"]) for span in spans), default=float("nan")),
    }


def main() -> None:
    for path in [BASE, SOURCE_A, SOURCE_B]:
        if not path.exists():
            raise FileNotFoundError(path)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    FINAL.mkdir(parents=True, exist_ok=True)
    build_s17()

    base = fitz.open(BASE)
    replacement = fitz.open(S17)
    if base.page_count != 59 or replacement.page_count != 1:
        raise RuntimeError(f"Unexpected page count: base={base.page_count}, S17={replacement.page_count}")
    combined = fitz.open()
    combined.insert_pdf(base, from_page=0, to_page=42)
    combined.insert_pdf(replacement)
    combined.insert_pdf(base, from_page=44, to_page=base.page_count - 1)
    base.close()
    replacement.close()
    combined.save(COMBINED, garbage=4, deflate=True, clean=True)
    combined.close()

    check = fitz.open(COMBINED)
    page_rows = [audit_page(page, index + 1) for index, page in enumerate(check)]
    s17_text = check[43].get_text()
    pass_all = (
        check.page_count == 59
        and "A" in s17_text and "B" in s17_text
        and all(row["out_of_bounds_text_count"] == 0 for row in page_rows)
        and all(not row["unembedded_fonts"] for row in page_rows)
        and all(row["forbidden_marker_count"] == 0 for row in page_rows)
    )
    check.close()
    pd.DataFrame(page_rows).to_csv(
        FINAL / "wave65_supplementary_page_qc.tsv", sep="\t", index=False
    )
    relocation = pd.DataFrame([
        {
            "figure": "Figure S17", "panel": "A",
            "source": str(SOURCE_A.relative_to(ROOT)),
            "action": "retained; 600-dpi wrapped because archived source fonts were unembedded",
            "published_prototype": "Xu et al. 2026 Figure 5B ranked bar",
            "statistics_refit": False,
        },
        {
            "figure": "Figure S17", "panel": "B",
            "source": str(SOURCE_B.relative_to(ROOT)),
            "action": "relocated from Wave64 main Figure 6C; vector preserved",
            "published_prototype": "Ao et al. 2026 Figure 1C regional display",
            "statistics_refit": False,
        },
    ])
    relocation.to_csv(RESULT_DIR / "wave65_s17_relocation_lock.tsv", sep="\t", index=False)
    metadata = {
        "status": "PASS" if pass_all else "FAIL",
        "base": str(BASE.relative_to(ROOT)),
        "replacement_page": 44,
        "page_count": 59,
        "standalone_s17": str(S17.relative_to(ROOT)),
        "combined": str(COMBINED.relative_to(ROOT)),
        "combined_sha256": sha256(COMBINED),
        "statistics_refit": False,
        "negative_evidence_deleted": False,
    }
    (RESULT_DIR / "wave65_supplementary_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(metadata, indent=2))
    if not pass_all:
        raise RuntimeError(metadata)


if __name__ == "__main__":
    main()
