#!/usr/bin/env python3
"""Build the Wave83 supplementary-figure PDF and run full-page technical QC.

The build removes six embedded internal production notes from S8-S9, refreshes
S23-S24 from their original plotting functions with a 5-point text floor, and
otherwise preserves the released S1-S24 pages byte-for-byte at page-content
level. No statistic, panel type, palette or scientific boundary is changed.
"""

from __future__ import annotations

from contextlib import contextmanager
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave83_supp_mplcache")

import fitz
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager
from matplotlib.text import Text
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "release/wave82_presubmission_minor_revision_v1/figures/Supplementary_Figures_S1_to_S24.pdf"
OUT = ROOT / "figures/wave83_supplement_qc"
PANELS = OUT / "panels"
RESULTS = ROOT / "results/wave83_supplement_qc"
COMBINED = OUT / "Supplementary_Figures_S1_to_S24_wave83_qc.pdf"
PT_PER_MM = 72.0 / 25.4


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextmanager
def minimum_text_size(points: float):
    original_set = Text.set_fontsize
    original_draw = Text.draw

    def floored(self, fontsize):
        try:
            fontsize = max(float(fontsize), points)
        except (TypeError, ValueError):
            pass
        return original_set(self, fontsize)

    def draw_floored(self, renderer):
        if self.get_text() and self.get_fontsize() < points:
            original_set(self, points)
        return original_draw(self, renderer)

    Text.set_fontsize = floored
    Text.draw = draw_floored
    try:
        yield
    finally:
        Text.set_fontsize = original_set
        Text.draw = original_draw


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def render_s23() -> Path:
    wave51 = load_module(
        ROOT / "scripts/wave51/01_rebuild_figure5_six_panel_narrative.py",
        "wave83_wave51_s23",
    )
    wave51.OUT = OUT
    wave51.PANELS = PANELS / "s23"
    wave51.PANELS.mkdir(parents=True, exist_ok=True)
    with minimum_text_size(5.0):
        panel = wave51.build_e_v8_exact_facsimile()

    source = fitz.open(panel)
    document = fitz.open()
    page = document.new_page(width=170 * PT_PER_MM, height=75 * PT_PER_MM)
    page.show_pdf_page(
        fitz.Rect(7 * PT_PER_MM, 2 * PT_PER_MM, 167 * PT_PER_MM, 72 * PT_PER_MM),
        source, 0, keep_proportion=True,
    )
    source.close()
    bold = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    page.insert_font(fontname="W83S23Bold", fontfile=bold)
    page.insert_text(
        (1.6 * PT_PER_MM, 8.0 * PT_PER_MM), "A",
        fontname="W83S23Bold", fontsize=10.5, color=(0.08, 0.09, 0.10),
    )
    output = OUT / "Supplementary_Figure_S23.pdf"
    document.save(output, garbage=4, deflate=True)
    document.close()
    return output


def render_s24() -> Path:
    wave64 = load_module(
        ROOT / "scripts/wave64/03_render_chrome_paired_figure.py",
        "wave83_wave64_s24",
    )
    wave64.OUT = OUT / "s24"
    wave64.PANELS = wave64.OUT / "panels"
    wave64.OUT.mkdir(parents=True, exist_ok=True)
    wave64.PANELS.mkdir(parents=True, exist_ok=True)
    original_survival_forest = wave64.plot_survival_forest

    def plot_survival_forest_with_readable_table(axis, survival):
        original_survival_forest(axis, survival)
        for label in axis.texts:
            if re.match(r"^\d+\.\d+ \(\d+\.\d+-\d+\.\d+\); P=", label.get_text()):
                label.set_x(2.55)

    wave64.plot_survival_forest = plot_survival_forest_with_readable_table
    with minimum_text_size(5.2):
        wave64.main()
    source = wave64.OUT / "Figure_S24_CHROME_paired_crossomic_candidate.pdf"
    output = OUT / "Supplementary_Figure_S24.pdf"
    source.replace(output)
    return output


def remove_internal_visual_notes(document: fitz.Document) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    pattern = re.compile(r"Visual prototype", flags=re.I)
    for page_index, page in enumerate(document):
        matched = []
        for block in page.get_text("dict").get("blocks", []):
            for line in block.get("lines", []):
                spans = [span for span in line.get("spans", []) if span.get("text", "").strip()]
                text = "".join(span.get("text", "") for span in spans)
                if spans and pattern.search(text):
                    rect = fitz.Rect(spans[0]["bbox"])
                    for span in spans[1:]:
                        rect.include_rect(fitz.Rect(span["bbox"]))
                    rect.x0 -= 0.5
                    rect.y0 -= 0.35
                    rect.x1 += 0.5
                    rect.y1 += 0.35
                    page.add_redact_annot(rect, fill=(1, 1, 1))
                    matched.append((text, rect))
        if matched:
            page.apply_redactions(
                images=fitz.PDF_REDACT_IMAGE_NONE,
                graphics=fitz.PDF_REDACT_LINE_ART_NONE,
                text=fitz.PDF_REDACT_TEXT_REMOVE,
            )
            for text, rect in matched:
                rows.append({
                    "page": page_index + 1,
                    "removed_text": text,
                    "x0": rect.x0, "y0": rect.y0,
                    "x1": rect.x1, "y1": rect.y1,
                })
    return rows


def replace_last_pages(base: fitz.Document, s23: Path, s24: Path) -> fitz.Document:
    if base.page_count != 59:
        raise RuntimeError(f"Expected 59 base pages, observed {base.page_count}")
    output = fitz.open()
    output.insert_pdf(base, from_page=0, to_page=56)
    for path in (s23, s24):
        source = fitz.open(path)
        if source.page_count != 1:
            raise RuntimeError(f"Expected one page: {path}")
        output.insert_pdf(source)
        source.close()
    return output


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
    minimum = min((float(span["size"]) for span in spans), default=float("nan"))
    text = page.get_text().replace("\u00ad", "-").replace("\u00a0", " ")
    below = sum(float(span["size"]) < 4.8 - 1e-6 for span in spans)
    if below == 0:
        readability = "PASS_4.8PT"
    elif number in {14, 21, 22, 23, 35, 36, 38, 39, 40, 47, 54}:
        readability = "DENSE_VECTOR_SUPPLEMENT"
    else:
        readability = "REVIEW_REQUIRED"
    return {
        "page": number,
        "width_mm": page.rect.width / PT_PER_MM,
        "height_mm": page.rect.height / PT_PER_MM,
        "minimum_text_pt": minimum,
        "text_spans_below_4.8pt": below,
        "readability_class": readability,
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "internal_visual_note_count": len(re.findall(r"Visual prototype|plot grammar|published prototype", text, flags=re.I)),
        "forbidden_marker_count": len(re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)),
    }


def render_preview(pdf: Path) -> None:
    document = fitz.open(pdf)
    for page_number in [21, 22, 23, 58, 59]:
        page = document[page_number - 1]
        pix = page.get_pixmap(matrix=fitz.Matrix(180 / 72, 180 / 72), alpha=False)
        Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
            OUT / f"Supplementary_page_{page_number:02d}_preview.png", dpi=(180, 180)
        )
    document.close()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    PANELS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    if not BASE.exists():
        raise FileNotFoundError(BASE)
    s23 = render_s23()
    s24 = render_s24()
    base = fitz.open(BASE)
    removed = remove_internal_visual_notes(base)
    combined = replace_last_pages(base, s23, s24)
    base.close()
    combined.set_metadata({
        "title": "Supplementary Figures S1-S24",
        "author": "Author information pending",
        "subject": "Submission-facing supplementary figures",
        "keywords": "chondrosarcoma; supplementary figures",
    })
    combined.save(COMBINED, garbage=4, deflate=True, clean=True)
    combined.close()

    check = fitz.open(COMBINED)
    rows = [audit_page(page, index + 1) for index, page in enumerate(check)]
    check.close()
    audit = pd.DataFrame(rows)
    audit.to_csv(RESULTS / "wave83_supplementary_page_qc.tsv", sep="\t", index=False)
    pd.DataFrame(removed).to_csv(
        RESULTS / "wave83_removed_internal_visual_notes.tsv", sep="\t", index=False
    )
    review_required = audit.loc[audit.readability_class.eq("REVIEW_REQUIRED")]
    pass_all = (
        len(removed) == 6
        and len(audit) == 59
        and audit.out_of_bounds_text_count.eq(0).all()
        and audit.unembedded_fonts.fillna("").eq("").all()
        and audit.internal_visual_note_count.eq(0).all()
        and audit.forbidden_marker_count.eq(0).all()
        and review_required.empty
        and audit.loc[audit.page.isin([58, 59]), "minimum_text_pt"].ge(5.0).all()
    )
    summary = {
        "status": "PASS" if pass_all else "FAIL",
        "pages": int(len(audit)),
        "removed_internal_visual_notes": int(len(removed)),
        "pages_at_or_above_4.8pt": int(audit.readability_class.eq("PASS_4.8PT").sum()),
        "dense_vector_supplement_pages": audit.loc[
            audit.readability_class.eq("DENSE_VECTOR_SUPPLEMENT"), "page"
        ].astype(int).tolist(),
        "pages_requiring_review": review_required.page.astype(int).tolist(),
        "minimum_text_pt": float(audit.minimum_text_pt.min()),
        "s23_minimum_text_pt": float(audit.loc[audit.page.eq(58), "minimum_text_pt"].iloc[0]),
        "s24_minimum_text_pt": float(audit.loc[audit.page.eq(59), "minimum_text_pt"].iloc[0]),
        "all_fonts_embedded": bool(audit.unembedded_fonts.fillna("").eq("").all()),
        "zero_out_of_bounds_text": bool(audit.out_of_bounds_text_count.eq(0).all()),
        "combined_pdf": str(COMBINED.relative_to(ROOT)),
        "combined_sha256": sha256(COMBINED),
        "statistics_refit": False,
        "plot_types_changed": False,
        "palettes_changed": False,
    }
    (RESULTS / "wave83_supplementary_qc_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    render_preview(COMBINED)
    print(json.dumps(summary, indent=2))
    if not pass_all:
        raise RuntimeError(summary)


if __name__ == "__main__":
    main()
