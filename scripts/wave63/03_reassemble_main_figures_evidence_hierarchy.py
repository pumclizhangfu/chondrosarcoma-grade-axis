#!/usr/bin/env python3
"""Wave63C display-only reassembly of main Figures 2-6.

Every data panel is a frozen PDF already tied to a published prototype.  This
script changes only panel size, placement, evidence badges and short takeaway
text; no analysis value, palette mapping or plot grammar is recomputed.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
from matplotlib import font_manager
import pandas as pd
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures" / "jtm_main_figures_wave63c_candidate"
RESULTS = ROOT / "results" / "wave63_figure_hierarchy"
LOCK = ROOT / "config" / "wave63_main_figure_hierarchy_prototype_lock.tsv"
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
PT_PER_MM = 72.0 / 25.4
INK = (0.07, 0.09, 0.12)
NAVY = (0.12, 0.25, 0.36)
DEEP_RED = (0.53, 0.18, 0.14)
TEAL = (0.00, 0.43, 0.38)
MUTED = (0.37, 0.40, 0.42)
PALE_WARM = (0.965, 0.948, 0.925)
PALE_BLUE = (0.925, 0.952, 0.965)
PALE_RED = (0.975, 0.935, 0.925)
WHITE = (1.0, 1.0, 1.0)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def mm_rect(x: float, y: float, w: float, h: float) -> fitz.Rect:
    return fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM)


def fitted_rect(source_rect: fitz.Rect, target: fitz.Rect) -> fitz.Rect:
    source_aspect = source_rect.width / source_rect.height
    target_aspect = target.width / target.height
    if source_aspect > target_aspect:
        width = target.width
        height = width / source_aspect
        return fitz.Rect(target.x0, target.y0 + (target.height - height) / 2, target.x1, target.y0 + (target.height + height) / 2)
    height = target.height
    width = height * source_aspect
    return fitz.Rect(target.x0 + (target.width - width) / 2, target.y0, target.x0 + (target.width + width) / 2, target.y1)


def place_pdf(page: fitz.Page, path: Path, slot: tuple[float, float, float, float]) -> dict[str, float]:
    source = fitz.open(path)
    target = mm_rect(*slot)
    fitted = fitted_rect(source[0].rect, target)
    page.show_pdf_page(fitted, source, 0, keep_proportion=True, overlay=True)
    source.close()
    return {
        "slot_x_mm": slot[0], "slot_y_mm": slot[1], "slot_width_mm": slot[2], "slot_height_mm": slot[3],
        "fitted_width_mm": fitted.width / PT_PER_MM, "fitted_height_mm": fitted.height / PT_PER_MM,
    }


def add_font(page: fitz.Page, name: str, weight: str = "normal") -> str:
    font_path = font_manager.findfont(font_manager.FontProperties(family="Arial", weight=weight), fallback_to_default=True)
    font_name = f"{name}{weight.title()}"
    page.insert_font(fontname=font_name, fontfile=font_path)
    return font_name


def add_letter(page: fitz.Page, letter: str, x: float, y: float, font: str) -> None:
    page.insert_text((x * PT_PER_MM, y * PT_PER_MM), letter, fontsize=10.0, fontname=font, color=INK, overlay=True)


def add_callout(
    page: fitz.Page,
    rect: tuple[float, float, float, float],
    headline: str,
    detail: str,
    bold: str,
    regular: str,
    fill=PALE_WARM,
    accent=NAVY,
    headline_size: float = 6.4,
    detail_size: float = 4.7,
) -> None:
    box = mm_rect(*rect)
    page.draw_rect(box, color=None, fill=fill, overlay=True)
    page.draw_rect(mm_rect(rect[0], rect[1], 1.2, rect[3]), color=None, fill=accent, overlay=True)
    x = (rect[0] + 3.2) * PT_PER_MM
    page.insert_text((x, (rect[1] + 4.4) * PT_PER_MM), headline, fontsize=headline_size, fontname=bold, color=accent, overlay=True)
    page.insert_textbox(
        mm_rect(rect[0] + 3.2, rect[1] + 5.3, rect[2] - 5.2, rect[3] - 5.8),
        detail, fontsize=detail_size, fontname=regular, color=MUTED, lineheight=1.05, overlay=True,
    )


def add_badge(page: fitz.Page, x: float, y: float, w: float, text: str, bold: str, fill, color) -> None:
    rect = mm_rect(x, y, w, 5.0)
    page.draw_rect(rect, color=None, fill=fill, overlay=True)
    page.insert_text(
        ((x + 1.8) * PT_PER_MM, (y + 3.55) * PT_PER_MM),
        text,
        fontsize=4.5,
        fontname=bold,
        color=color,
        overlay=True,
    )


def source_map(figure: int) -> dict[str, Path]:
    lock = pd.read_csv(LOCK, sep="\t")
    subset = lock.loc[lock["figure"].eq(figure)]
    return {row.panel: ROOT / row.source_asset for row in subset.itertuples(index=False)}


def build_figure2() -> tuple[fitz.Document, list[dict]]:
    panels = source_map(2)
    slots = {
        "A": (5, 4, 160, 113.5), "B": (5, 133, 48, 87),
        "C": (57, 133, 48, 44), "D": (111, 133, 54, 44), "E": (57, 180, 108, 40),
    }
    letters = {"A": (1.5, 8), "B": (1.5, 137), "C": (53.5, 137), "D": (107.5, 137), "E": (53.5, 184)}
    doc = fitz.open(); page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    regular, bold = add_font(page, "W63F2", "normal"), add_font(page, "W63F2", "bold")
    rows = []
    for panel, slot in slots.items():
        row = {"figure": 2, "panel": panel, "source_pdf": str(panels[panel].relative_to(ROOT))}
        row.update(place_pdf(page, panels[panel], slot)); rows.append(row)
        add_letter(page, panel, *letters[panel], bold)
    add_callout(
        page, (5, 119, 160, 10.5), "No demonstrated gain over PCA5+Ridge",
        "Selected 113-workflow process: delta AUROC +0.023 (conditional 95% CI -0.036 to 0.088); Brier score did not improve.",
        bold, regular, fill=PALE_WARM, accent=DEEP_RED, headline_size=6.2, detail_size=4.5,
    )
    return doc, rows


def build_figure3() -> tuple[fitz.Document, list[dict]]:
    panels = source_map(3)
    slots = {"A": (5, 4, 76, 65), "B": (86, 4, 79, 65), "C": (5, 73, 76, 52), "D": (86, 77, 79, 48), "E": (5, 144, 160, 76)}
    letters = {"A": (1.5, 8), "B": (82.5, 8), "C": (1.5, 77), "D": (82.5, 81), "E": (1.5, 148)}
    doc = fitz.open(); page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    regular, bold = add_font(page, "W63F3", "normal"), add_font(page, "W63F3", "bold")
    rows = []
    for panel, slot in slots.items():
        row = {"figure": 3, "panel": panel, "source_pdf": str(panels[panel].relative_to(ROOT))}
        row.update(place_pdf(page, panels[panel], slot)); rows.append(row)
        add_letter(page, panel, *letters[panel], bold)
    add_badge(page, 88, 72, 34, "POST-HOC SENSITIVITY", bold, PALE_BLUE, NAVY)
    add_callout(
        page, (5, 129, 160, 11), "Locked transfer remained limited",
        "AUROC 0.695 | frozen-threshold sensitivity 0.278 | label-free transductive cohort-level preprocessing, not an isolated-specimen rule.",
        bold, regular, fill=PALE_BLUE, accent=TEAL, headline_size=6.2, detail_size=4.45,
    )
    return doc, rows


def build_figure4() -> tuple[fitz.Document, list[dict]]:
    panels = source_map(4)
    slots = {"A": (5, 4, 75, 58), "B": (85, 4, 80, 58), "C": (5, 63, 160, 72.5), "D": (5, 137, 102, 69), "E": (110.8, 138, 54.4, 65)}
    letters = {"A": (1.5, 8), "B": (81.5, 8), "C": (1.5, 67), "D": (1.5, 141), "E": (107.5, 142)}
    doc = fitz.open(); page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    regular, bold = add_font(page, "W63F4", "normal"), add_font(page, "W63F4", "bold")
    rows = []
    for panel, slot in slots.items():
        row = {"figure": 4, "panel": panel, "source_pdf": str(panels[panel].relative_to(ROOT))}
        row.update(place_pdf(page, panels[panel], slot)); rows.append(row)
        add_letter(page, panel, *letters[panel], bold)
    add_badge(page, 113, 204, 50, "200 DETERMINISTIC DRAWS - NOT PATIENTS", bold, PALE_WARM, DEEP_RED)
    add_callout(
        page, (5, 210, 160, 10), "Malignant-definition sensitivity preserved direction",
        "SCEVAN-tumor-only set: 10,988 cells; model30, core12 and P7-top30 retained 88.6%-90.5% of primary high-minus-low effects.",
        bold, regular, fill=PALE_BLUE, accent=NAVY, headline_size=5.8, detail_size=4.25,
    )
    return doc, rows


def build_figure5() -> tuple[fitz.Document, list[dict]]:
    panels = source_map(5)
    slots = {"A": (5, 4, 75, 58), "B": (85, 4, 80, 58), "C": (5, 69, 53, 54), "D": (64, 69, 101, 54), "E": (5, 139, 160, 80)}
    letters = {"A": (1.5, 8), "B": (81.5, 8), "C": (1.5, 73), "D": (60.5, 73), "E": (1.5, 143)}
    doc = fitz.open(); page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    regular, bold = add_font(page, "W63F5", "normal"), add_font(page, "W63F5", "bold")
    rows = []
    for panel, slot in slots.items():
        row = {"figure": 5, "panel": panel, "source_pdf": str(panels[panel].relative_to(ROOT))}
        row.update(place_pdf(page, panels[panel], slot)); rows.append(row)
        add_letter(page, panel, *letters[panel], bold)
    add_badge(page, 7, 64, 28, "INFERRED NOMINATION", bold, PALE_WARM, DEEP_RED)
    add_badge(page, 66, 64, 34, "IN SILICO PERTURBATION", bold, PALE_BLUE, NAVY)
    add_callout(
        page, (5, 126, 160, 10), "Disease-matched real perturbation set the evidence ceiling",
        "Enasidenib produced opposite E2F/G2M responses in L2975 and SW1353; the frozen disease-matched panel achieved 0/7 closure.",
        bold, regular, fill=PALE_RED, accent=DEEP_RED, headline_size=5.9, detail_size=4.3,
    )
    return doc, rows


def build_figure6() -> tuple[fitz.Document, list[dict]]:
    panels = source_map(6)
    slots = {"A": (5, 4, 160, 41), "B": (5, 47, 78, 34), "C": (87, 47, 78, 34), "D": (5, 99, 160, 34), "E": (5, 142, 92, 78), "F": (101, 142, 64, 78)}
    letters = {"A": (1.5, 8), "B": (1.5, 51), "C": (83.5, 51), "D": (1.5, 103), "E": (1.5, 146), "F": (97.5, 146)}
    doc = fitz.open(); page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    regular, bold = add_font(page, "W63F6", "normal"), add_font(page, "W63F6", "bold")
    rows = []
    for panel, slot in slots.items():
        row = {"figure": 6, "panel": panel, "source_pdf": str(panels[panel].relative_to(ROOT))}
        row.update(place_pdf(page, panels[panel], slot)); rows.append(row)
        add_letter(page, panel, *letters[panel], bold)
    add_callout(
        page, (5, 83, 160, 10.5), "Targeted spatial audit - descriptive n=4",
        "Core12 coverage 4/12: full-core test not evaluable. Partial score positive in 1/4 cases; the overlap-free 120-gene program was also positive in 1/4.",
        bold, regular, fill=PALE_BLUE, accent=NAVY, headline_size=5.8, detail_size=4.45,
    )
    add_badge(page, 7, 135, 42, "FROZEN TOP-20 | 198/200 MEASURED", bold, PALE_BLUE, NAVY)
    add_badge(page, 103, 135, 59, "MR 2/13 NOMINAL | COLOC 0/20 | JOINT 0/13", bold, PALE_WARM, DEEP_RED)
    page.insert_text((7 * PT_PER_MM, 97 * PT_PER_MM), "Pan-cancer background n=1,178; CAL-78 is the only eligible disease-matched CRISPR model", fontsize=4.5, fontname=regular, color=MUTED, overlay=True)
    return doc, rows


def export(doc: fitz.Document, figure: int) -> tuple[Path, Path, Path, Path]:
    stem = OUT / f"Figure_{figure}_170x225mm_JTM_wave63c_evidence_hierarchy_v1"
    pdf, png, tiff, gray = stem.with_suffix(".pdf"), stem.with_suffix(".png"), stem.with_suffix(".tiff"), OUT / f"Figure_{figure}_wave63c_grayscale_check.png"
    doc.save(pdf, garbage=4, deflate=True); doc.close()
    rendered = fitz.open(pdf)
    pix300 = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image300 = Image.frombytes("RGB", (pix300.width, pix300.height), pix300.samples)
    image300.save(png, dpi=(300, 300)); ImageOps.grayscale(image300).save(gray, dpi=(300, 300))
    pix600 = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix600.width, pix600.height), pix600.samples).save(tiff, compression="tiff_lzw", dpi=(600, 600))
    rendered.close()
    return pdf, png, tiff, gray


def audit(pdf: Path, figure: int, expected_letters: str) -> dict:
    document = fitz.open(pdf); page = document[0]; rect = page.rect
    spans = [span for block in page.get_text("dict")["blocks"] for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.2 or span["bbox"][1] < -0.2 or span["bbox"][2] > rect.width + 0.2 or span["bbox"][3] > rect.height + 0.2]
    text = page.get_text()
    unembedded = sorted({font[3] for font in page.get_fonts(full=True) if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    minimum = min(span["size"] for span in spans if span.get("text", "").strip())
    document.close()
    forbidden = [pattern for pattern in [r"\bprovisional\b", r"[\u2715\u2716\u274c]"] if re.search(pattern, text, flags=re.I)]
    tolerance = 2.5 if figure == 2 else 3.8
    return {
        "figure": figure, "single_page": True,
        "width_mm": rect.width / PT_PER_MM, "height_mm": rect.height / PT_PER_MM,
        "panel_letters_present": all(letter in text for letter in expected_letters),
        "out_of_bounds_text_count": len(outside), "unembedded_fonts": ";".join(unembedded),
        "minimum_text_pt": minimum, "minimum_text_pass": minimum >= tolerance,
        "forbidden_marker_count": len(forbidden), "pdf_sha256": sha256(pdf),
    }


def build_review_copy(paths: list[Path]) -> Path:
    review = fitz.open()
    figure1 = ROOT / "figures/jtm_main_figure1_wave52/Figure_1_170x225mm_JTM_wave52_five_panel_v1.pdf"
    sources = [figure1] + paths
    for path in sources:
        source = fitz.open(path); review.insert_pdf(source); source.close()
    out = OUT / "JTM_Main_Figures_1_to_6_wave63c_candidate_review_copy.pdf"
    review.save(out, garbage=4, deflate=True); review.close()
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True); RESULTS.mkdir(parents=True, exist_ok=True)
    builders = {2: build_figure2, 3: build_figure3, 4: build_figure4, 5: build_figure5, 6: build_figure6}
    outputs, layout_rows, audit_rows = [], [], []
    for figure, builder in builders.items():
        doc, rows = builder(); files = export(doc, figure); outputs.append(files[0]); layout_rows.extend(rows)
        audit_rows.append(audit(files[0], figure, "ABCDEF"[: 6 if figure == 6 else 5]))
    review = build_review_copy(outputs)
    pd.DataFrame(layout_rows).to_csv(RESULTS / "wave63_main_figure_layout_manifest.tsv", sep="\t", index=False)
    pd.DataFrame(audit_rows).to_csv(RESULTS / "wave63_main_figure_qc.tsv", sep="\t", index=False)
    if not all(row["panel_letters_present"] and row["out_of_bounds_text_count"] == 0 and not row["unembedded_fonts"] and row["minimum_text_pass"] and row["forbidden_marker_count"] == 0 for row in audit_rows):
        raise RuntimeError(json.dumps(audit_rows, indent=2))
    metadata = {
        "status": "WAVE63C_CANDIDATE_COMPLETE", "statistics_refit": False,
        "plot_grammar_changed": False, "prototype_lock": str(LOCK.relative_to(ROOT)),
        "review_copy": str(review.relative_to(ROOT)), "review_copy_sha256": sha256(review),
        "active_release_changed": False,
    }
    (RESULTS / "wave63_main_figure_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(review)
    print(pd.DataFrame(audit_rows).to_string(index=False))


if __name__ == "__main__":
    main()
