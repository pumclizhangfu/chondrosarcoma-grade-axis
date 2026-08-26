#!/usr/bin/env python3
"""Build a clean Figure 2 without the canvas-level narrative strip.

All five scientific panels are byte-identical vector sources already locked to
published plot grammars.  This display-only composition removes the redundant
two-line takeaway band, reallocates its space to the data panels, and leaves the
full comparison values in the existing Figure 2 legend and Results text.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import re
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave73_mplcache")

import fitz
from matplotlib import font_manager
import pandas as pd
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/jtm_main_figure2_wave73_clean_candidate"
RESULTS = ROOT / "results/wave73_figure2_clean"
LOCK = ROOT / "config/wave73_figure2_clean_annotation_lock.tsv"
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
PT_PER_MM = 72.0 / 25.4
INK = (0.07, 0.09, 0.12)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def mm_rect(x: float, y: float, width: float, height: float) -> fitz.Rect:
    return fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + width) * PT_PER_MM, (y + height) * PT_PER_MM)


def fitted_rect(source: fitz.Rect, target: fitz.Rect) -> fitz.Rect:
    source_aspect = source.width / source.height
    target_aspect = target.width / target.height
    if source_aspect > target_aspect:
        width = target.width
        height = width / source_aspect
        return fitz.Rect(target.x0, target.y0 + (target.height - height) / 2, target.x1, target.y0 + (target.height + height) / 2)
    height = target.height
    width = height * source_aspect
    return fitz.Rect(target.x0 + (target.width - width) / 2, target.y0, target.x0 + (target.width + width) / 2, target.y1)


def add_font(page: fitz.Page, name: str, weight: str) -> str:
    path = font_manager.findfont(font_manager.FontProperties(family="Arial", weight=weight), fallback_to_default=True)
    font_name = f"{name}{weight.title()}"
    page.insert_font(fontname=font_name, fontfile=path)
    return font_name


def place_pdf(page: fitz.Page, source_path: Path, slot: tuple[float, float, float, float]) -> dict:
    source = fitz.open(source_path)
    target = mm_rect(*slot)
    fitted = fitted_rect(source[0].rect, target)
    page.show_pdf_page(fitted, source, 0, keep_proportion=True, overlay=True)
    source.close()
    return {
        "slot_x_mm": slot[0], "slot_y_mm": slot[1],
        "slot_width_mm": slot[2], "slot_height_mm": slot[3],
        "fitted_width_mm": fitted.width / PT_PER_MM,
        "fitted_height_mm": fitted.height / PT_PER_MM,
    }


def build() -> tuple[fitz.Document, list[dict]]:
    lock = pd.read_csv(LOCK, sep="\t")
    sources = {row.panel: ROOT / row.source_asset for row in lock.itertuples(index=False)}
    slots = {
        "A": (5, 4, 160, 123),
        "B": (5, 130, 50, 90),
        "C": (58, 130, 49, 46),
        "D": (111, 130, 54, 46),
        "E": (58, 178, 107, 44),
    }
    letters = {"A": (1.5, 8), "B": (1.5, 134), "C": (54.5, 134), "D": (107.5, 134), "E": (54.5, 182)}
    document = fitz.open()
    page = document.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    bold = add_font(page, "W73F2", "bold")
    rows = []
    for panel in "ABCDE":
        record = {
            "figure": 2,
            "panel": panel,
            "source_pdf": str(sources[panel].relative_to(ROOT)),
            "source_sha256": sha256(sources[panel]),
            "narrative_strip_removed": True,
        }
        record.update(place_pdf(page, sources[panel], slots[panel]))
        rows.append(record)
        page.insert_text(
            (letters[panel][0] * PT_PER_MM, letters[panel][1] * PT_PER_MM),
            panel, fontsize=10.0, fontname=bold, color=INK, overlay=True,
        )
    return document, rows


def export(document: fitz.Document) -> dict[str, Path]:
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / "Figure_2_170x225mm_wave73_clean_v1"
    paths = {
        "pdf": stem.with_suffix(".pdf"),
        "png": stem.with_suffix(".png"),
        "tiff": stem.with_suffix(".tiff"),
        "grayscale": OUT / "Figure_2_wave73_clean_v1_grayscale_check.png",
    }
    document.save(paths["pdf"], garbage=4, deflate=True)
    document.close()
    rendered = fitz.open(paths["pdf"])
    pix300 = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image300 = Image.frombytes("RGB", (pix300.width, pix300.height), pix300.samples)
    image300.save(paths["png"], dpi=(300, 300))
    ImageOps.grayscale(image300).save(paths["grayscale"], dpi=(300, 300))
    pix600 = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix600.width, pix600.height), pix600.samples).save(
        paths["tiff"], compression="tiff_lzw", dpi=(600, 600)
    )
    rendered.close()
    return paths


def audit(pdf: Path) -> dict:
    document = fitz.open(pdf)
    page = document[0]
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
        if span.get("text", "").strip()
    ]
    text = page.get_text().replace("\u00ad", "-").replace("\u00a0", " ")
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.2 or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2 or span["bbox"][3] > rect.height + 0.2
    ]
    unembedded = sorted({font[3] for font in page.get_fonts(full=True) if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    removed_tokens = [
        "No demonstrated gain over PCA5+Ridge",
        "Selected 113-workflow process: delta AUROC",
        "Brier score did not improve",
    ]
    row = {
        "single_page": document.page_count == 1,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "dimension_pass": abs(rect.width / PT_PER_MM - 170.0) < 0.05 and abs(rect.height / PT_PER_MM - 225.0) < 0.05,
        "panel_letters_present": all(letter in text for letter in "ABCDE"),
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "minimum_text_pt": min(span["size"] for span in spans),
        "complete_registry_exception_pass": min(span["size"] for span in spans) >= 2.5,
        "removed_narrative_token_count": sum(token in text for token in removed_tokens),
        "forbidden_marker_count": len(re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)),
        "pdf_sha256": sha256(pdf),
    }
    document.close()
    return row


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    document, layout = build()
    paths = export(document)
    qc = audit(paths["pdf"])
    pd.DataFrame(layout).to_csv(RESULTS / "wave73_figure2_layout.tsv", sep="\t", index=False)
    pd.DataFrame([qc]).to_csv(RESULTS / "wave73_figure2_qc.tsv", sep="\t", index=False)
    metadata = {
        "status": "PASS" if all([
            qc["single_page"], qc["dimension_pass"], qc["panel_letters_present"],
            qc["out_of_bounds_text_count"] == 0, qc["unembedded_fonts"] == "",
            qc["complete_registry_exception_pass"], qc["removed_narrative_token_count"] == 0,
            qc["forbidden_marker_count"] == 0,
        ]) else "FAIL",
        "figure": 2,
        "change": "Removed the canvas-level two-line narrative strip and enlarged the five locked scientific panels.",
        "statistics_changed": False,
        "palette_changed": False,
        "panel_grammar_changed": False,
        "legend_changed": False,
        "published_prototype_lock": str(LOCK.relative_to(ROOT)),
        "outputs": {key: str(path.relative_to(ROOT)) for key, path in paths.items()},
        "output_sha256": {key: sha256(path) for key, path in paths.items()},
        "qc": qc,
    }
    (RESULTS / "wave73_figure2_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))
    if metadata["status"] != "PASS":
        raise RuntimeError(metadata)


if __name__ == "__main__":
    main()
