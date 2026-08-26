#!/usr/bin/env python3
"""Re-render Figures 1, 3 and 4 with a submission-readability font floor.

The scientific sources, panel order, geometry, plot types and palettes are
unchanged. Only text size and the resulting local spacing are refreshed from
the original panel-generating functions.
"""

from __future__ import annotations

from contextlib import contextmanager
import hashlib
import importlib.util
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave83_mplcache")

import fitz
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import font_manager
from matplotlib.text import Text
import numpy as np
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/wave83_remaining_readability"
PANELS = OUT / "panels"
RESULTS = ROOT / "results/wave83_remaining_readability"
PT_PER_MM = 72.0 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextmanager
def minimum_text_size(points: float):
    """Apply a rendering-only lower bound to Matplotlib text."""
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


def mm_rect(x: float, y: float, width: float, height: float) -> fitz.Rect:
    return fitz.Rect(
        x * PT_PER_MM, y * PT_PER_MM,
        (x + width) * PT_PER_MM, (y + height) * PT_PER_MM,
    )


def fitted_rect(source: fitz.Rect, target: fitz.Rect) -> fitz.Rect:
    source_aspect = source.width / source.height
    target_aspect = target.width / target.height
    if source_aspect > target_aspect:
        height = target.width / source_aspect
        return fitz.Rect(target.x0, target.y0 + (target.height - height) / 2,
                         target.x1, target.y0 + (target.height + height) / 2)
    width = target.height * source_aspect
    return fitz.Rect(target.x0 + (target.width - width) / 2, target.y0,
                     target.x0 + (target.width + width) / 2, target.y1)


def add_letters(page: fitz.Page, letters: dict[str, tuple[float, float]]) -> None:
    path = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    page.insert_font(fontname="W83ArialBold", fontfile=path)
    for label, (x, y) in letters.items():
        page.insert_text(
            (x * PT_PER_MM, y * PT_PER_MM), label,
            fontname="W83ArialBold", fontsize=10.5,
            color=(0.08, 0.08, 0.08), overlay=True,
        )


def save_document(document: fitz.Document, figure: int) -> Path:
    stem = OUT / f"Figure_{figure}_170x225mm_wave83_readability_v1"
    pdf = stem.with_suffix(".pdf")
    png = stem.with_suffix(".png")
    tiff = stem.with_suffix(".tiff")
    gray = OUT / f"Figure_{figure}_wave83_grayscale_check.png"
    document.save(pdf, garbage=4, deflate=True)
    document.close()
    rendered = fitz.open(pdf)
    pix300 = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image300 = Image.frombytes("RGB", (pix300.width, pix300.height), pix300.samples)
    image300.save(png, dpi=(300, 300))
    ImageOps.grayscale(image300).save(gray, dpi=(300, 300))
    pix600 = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix600.width, pix600.height), pix600.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf


def render_figure1_panels() -> dict[str, Path]:
    panel_dir = PANELS / "figure1"
    result_dir = RESULTS / "figure1"
    panel_dir.mkdir(parents=True, exist_ok=True)
    result_dir.mkdir(parents=True, exist_ok=True)

    gate2 = load_module(ROOT / "scripts/gate2_published_su2024_fig1ab.py", "wave83_gate2")
    gate2.OUT = panel_dir
    gate2.SOURCE_OUT = result_dir
    frame = gate2.load_frozen_embedding()
    pad_x = 0.04 * (frame["UMAP_1"].max() - frame["UMAP_1"].min())
    pad_y = 0.04 * (frame["UMAP_2"].max() - frame["UMAP_2"].min())
    xlim = (frame["UMAP_1"].min() - pad_x, frame["UMAP_1"].max() + pad_x)
    ylim = (frame["UMAP_2"].min() - pad_y, frame["UMAP_2"].max() + pad_y)
    with minimum_text_size(9.1):
        a = gate2.panel_f1a(frame, xlim, ylim)[0]
        c = gate2.panel_f1b(frame, xlim, ylim)[0]

    gate7 = load_module(ROOT / "scripts/gate7_published_heming2025_fig3b.py", "wave83_gate7")
    gate7.OUT = panel_dir
    gate7.SOURCE_OUT = result_dir
    with minimum_text_size(8.0):
        gate7.main()
    b = panel_dir / "G7_F23_localization_Heming2025_Fig3b.pdf"

    wave37 = load_module(ROOT / "scripts/wave37/01_upgrade_figure1_DE_literature_locked.py", "wave83_wave37")
    wave37.OUT = OUT
    wave37.PANELS = panel_dir
    wave37.RESULTS = result_dir
    with minimum_text_size(5.2):
        d = wave37.render_cnmf()[0]

    wave38 = load_module(ROOT / "scripts/wave38/01_upgrade_figure1E_selected_membership.py", "wave83_wave38")
    wave38.OUT = OUT
    wave38.PANELS = panel_dir
    wave38.RESULTS = result_dir
    with minimum_text_size(5.2):
        e = wave38.render_e()[0]
    return {"A": a, "B": b, "C": c, "D": d, "E": e}


def build_figure1() -> Path:
    sources = render_figure1_panels()
    placements = {
        "A": (4.0, 3.0, 77.0, 56.0),
        "B": (89.0, 3.0, 76.0, 56.0),
        "C": (5.0, 61.5, 160.0, 75.0),
        "D": (5.0, 140.0, 160.0, 49.0),
        "E": (5.0, 191.0, 160.0, 31.0),
    }
    letters = {
        "A": (1.2, 7.0), "B": (84.8, 7.0), "C": (1.2, 65.5),
        "D": (1.2, 144.0), "E": (1.2, 195.0),
    }
    document = fitz.open()
    page = document.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, path in sources.items():
        source = fitz.open(path)
        target = mm_rect(*placements[label])
        if label == "A":
            rect = source[0].rect
            clip = fitz.Rect(0, 0, rect.width, rect.height * 0.50)
            page.show_pdf_page(target, source, 0, keep_proportion=True, clip=clip)
        else:
            page.show_pdf_page(target, source, 0, keep_proportion=True)
        source.close()
    add_letters(page, letters)
    return save_document(document, 1)


def build_figure3() -> Path:
    wave65 = load_module(ROOT / "scripts/wave65/01_build_positive_core_main_figures.py", "wave83_wave65")
    wave65.OUT = OUT
    wave65.PANELS = PANELS / "figure3"
    wave65.RESULTS = RESULTS / "figure3"
    wave65.PANELS.mkdir(parents=True, exist_ok=True)
    wave65.RESULTS.mkdir(parents=True, exist_ok=True)
    with minimum_text_size(5.2):
        new_e = wave65.render_chrome_patient_tracks()
    sources = wave65.source_map(3)
    sources["E"] = new_e
    placements = {
        "A": (5, 4, 76, 62), "B": (86, 4, 79, 62),
        "C": (5, 70, 76, 55), "D": (86, 70, 79, 55),
        "E": (5, 130, 160, 90),
    }
    letters = {
        "A": (1.5, 8), "B": (82.5, 8), "C": (1.5, 74),
        "D": (82.5, 74), "E": (1.5, 134),
    }
    document = fitz.open()
    page = document.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, path in sources.items():
        source = fitz.open(path)
        target = fitted_rect(source[0].rect, mm_rect(*placements[label]))
        page.show_pdf_page(target, source, 0, keep_proportion=True, overlay=True)
        source.close()
    add_letters(page, letters)
    return save_document(document, 3)


def render_figure4_panels() -> dict[str, Path]:
    wave48 = load_module(ROOT / "scripts/wave48/01_upgrade_figure4D_effect_decomposition.py", "wave83_wave48")
    base = wave48.base
    panel_dir = PANELS / "figure4"
    result_dir = RESULTS / "figure4"
    panel_dir.mkdir(parents=True, exist_ok=True)
    result_dir.mkdir(parents=True, exist_ok=True)
    base.OUT = OUT
    base.PANELS = panel_dir
    base.RESULTS = result_dir
    base.configure()
    meta, expression, genes, model = base.read_single_cell_sources()
    with minimum_text_size(5.2):
        a = base.build_a(meta)[0]
        b = wave48.w47.build_b(base.prepare_b())[0]
        c = base.build_c(meta, expression, genes, model)[0]
        d = wave48.build_d(base.prepare_d())[0]
        e = wave48.w47.w46.wave44_e(base.prepare_e())[0]
    return {"A": a, "B": b, "C": c, "D": d, "E": e}


def build_figure4() -> Path:
    sources = render_figure4_panels()
    placements = {
        "A": (5, 4, 75, 59), "B": (85, 4, 80, 59),
        "C": (5, 64, 160, 76), "D": (5, 142, 102, 78),
        "E": (110, 142, 55, 78),
    }
    letters = {
        "A": (1.5, 8), "B": (81.5, 8), "C": (1.5, 68),
        "D": (1.5, 146), "E": (106.5, 146),
    }
    document = fitz.open()
    page = document.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, path in sources.items():
        source = fitz.open(path)
        target = fitted_rect(source[0].rect, mm_rect(*placements[label]))
        page.show_pdf_page(target, source, 0, keep_proportion=True, overlay=True)
        source.close()
    add_letters(page, letters)
    return save_document(document, 4)


def audit(pdf: Path, figure: int) -> dict[str, object]:
    document = fitz.open(pdf)
    page = document[0]
    spans = [
        span for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", []) for span in line.get("spans", [])
        if span.get("text", "").strip()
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
    minimum = min(float(span["size"]) for span in spans)
    text = page.get_text().replace("\u00ad", "-").replace("\u00a0", " ")
    row = {
        "figure": figure,
        "single_page": document.page_count == 1,
        "width_mm": page.rect.width / PT_PER_MM,
        "height_mm": page.rect.height / PT_PER_MM,
        "minimum_text_pt": minimum,
        "minimum_text_at_least_5pt": minimum >= 5.0 - 1e-6,
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "panel_letters_present": all(letter in text for letter in "ABCDE"),
        "pdf_sha256": sha256(pdf),
    }
    document.close()
    return row


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    PANELS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    outputs = {1: build_figure1(), 3: build_figure3(), 4: build_figure4()}
    rows = [audit(path, figure) for figure, path in outputs.items()]
    (RESULTS / "wave83_remaining_readability_qc.json").write_text(
        json.dumps(rows, indent=2) + "\n", encoding="utf-8"
    )
    if not all(
        row["single_page"]
        and row["minimum_text_at_least_5pt"]
        and row["out_of_bounds_text_count"] == 0
        and not row["unembedded_fonts"]
        and row["panel_letters_present"]
        for row in rows
    ):
        raise RuntimeError(rows)
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
