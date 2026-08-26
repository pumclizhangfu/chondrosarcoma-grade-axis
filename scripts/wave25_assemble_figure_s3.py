#!/usr/bin/env python3
"""Assemble the fully recovered Figure S3 as four publication-width sheets."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import fitz
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
LOCK = ROOT / "results" / "jtm_supplementary_wave24" / "wave24_supplementary_panel_source_lock.tsv"
OUT = ROOT / "results" / "jtm_supplementary_wave25"
REPORT = ROOT / "reports" / "124_wave25_figure_s3_recovery_and_assembly.md"
ARIAL_BOLD = Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf")

MM_TO_PT = 72 / 25.4
PAGE_WIDTH = 170 * MM_TO_PT
MAX_HEIGHT = 225 * MM_TO_PT
LETTER_STRIP = 10.5
ROW_GAP = 2.0
PAGE_MARGIN = 2.0
PANEL_FONT_SIZE = 9.5


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def pdf_size(path: Path) -> tuple[float, float]:
    with fitz.open(path) as document:
        rect = document[0].rect
        return float(rect.width), float(rect.height)


def source_min_text(path: Path) -> float | None:
    if path.suffix.lower() != ".pdf":
        return None
    values: list[float] = []
    with fitz.open(path) as document:
        for block in document[0].get_text("dict").get("blocks", []):
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    if span.get("text", "").strip():
                        values.append(float(span["size"]))
    return min(values) if values else None


def image_size(path: Path) -> tuple[int, int]:
    with Image.open(path) as image:
        return int(image.width), int(image.height)


def place_panel(
    page: fitz.Page,
    row: pd.Series,
    target: fitz.Rect,
    audit_rows: list[dict[str, object]],
) -> None:
    path = ROOT / str(row.source_path)
    font_name = f"S3ArialBold{row.panel}"
    page.insert_font(fontname=font_name, fontfile=str(ARIAL_BOLD))
    page.insert_text(
        fitz.Point(target.x0, target.y0 - 1.8),
        str(row.panel),
        fontname=font_name,
        fontsize=PANEL_FONT_SIZE,
        color=(0, 0, 0),
    )

    if path.suffix.lower() == ".pdf":
        source_width, source_height = pdf_size(path)
        scale = min(target.width / source_width, target.height / source_height)
        placed_width = source_width * scale
        placed_height = source_height * scale
        placed = fitz.Rect(
            target.x0 + (target.width - placed_width) / 2,
            target.y0 + (target.height - placed_height) / 2,
            target.x0 + (target.width + placed_width) / 2,
            target.y0 + (target.height + placed_height) / 2,
        )
        with fitz.open(path) as source:
            page.show_pdf_page(placed, source, int(row.source_page) - 1, keep_proportion=True)
        minimum = source_min_text(path)
        effective_minimum = minimum * scale if minimum is not None else None
        effective_dpi = None
        source_kind = "vector_pdf"
    else:
        pixel_width, pixel_height = image_size(path)
        scale = min(target.width / pixel_width, target.height / pixel_height)
        placed_width = pixel_width * scale
        placed_height = pixel_height * scale
        placed = fitz.Rect(
            target.x0 + (target.width - placed_width) / 2,
            target.y0 + (target.height - placed_height) / 2,
            target.x0 + (target.width + placed_width) / 2,
            target.y0 + (target.height + placed_height) / 2,
        )
        page.insert_image(placed, filename=str(path), keep_proportion=True)
        minimum = None
        effective_minimum = None
        effective_dpi = min(pixel_width * 72 / placed.width, pixel_height * 72 / placed.height)
        source_kind = "raster_png"

    audit_rows.append(
        {
            "sheet": int(row.sheet),
            "panel": str(row.panel),
            "source_path": str(row.source_path),
            "source_sha256": sha256(path),
            "source_kind": source_kind,
            "placed_x0_pt": placed.x0,
            "placed_y0_pt": placed.y0,
            "placed_x1_pt": placed.x1,
            "placed_y1_pt": placed.y1,
            "scale_factor": scale,
            "source_min_text_pt": minimum,
            "effective_min_text_pt": effective_minimum,
            "effective_raster_dpi": effective_dpi,
        }
    )


def add_sheet_one(document: fitz.Document, rows: pd.DataFrame, audit: list[dict[str, object]]) -> None:
    a = rows.loc[rows.panel.eq("A")].iloc[0]
    b = rows.loc[rows.panel.eq("B")].iloc[0]
    c = rows.loc[rows.panel.eq("C")].iloc[0]
    c_width, c_height = pdf_size(ROOT / str(c.source_path))
    b_width, b_height = pdf_size(ROOT / str(b.source_path))
    column_gap = 4.0
    a_width = PAGE_WIDTH - 2 * PAGE_MARGIN - column_gap - c_width
    a_pixel_width, a_pixel_height = image_size(ROOT / str(a.source_path))
    a_height = a_width * a_pixel_height / a_pixel_width
    row_height = max(a_height, c_height)
    b_target_width = 450.0
    b_target_height = b_height * b_target_width / b_width
    page_height = (
        2 * PAGE_MARGIN
        + 2 * LETTER_STRIP
        + row_height
        + ROW_GAP
        + b_target_height
    )
    page = document.new_page(width=PAGE_WIDTH, height=page_height)
    y = PAGE_MARGIN + LETTER_STRIP
    place_panel(page, a, fitz.Rect(PAGE_MARGIN, y, PAGE_MARGIN + a_width, y + a_height), audit)
    c_x = PAGE_WIDTH - PAGE_MARGIN - c_width
    place_panel(page, c, fitz.Rect(c_x, y, c_x + c_width, y + c_height), audit)
    y += row_height + ROW_GAP + LETTER_STRIP
    b_x = (PAGE_WIDTH - b_target_width) / 2
    place_panel(page, b, fitz.Rect(b_x, y, b_x + b_target_width, y + b_target_height), audit)


def add_vertical_sheet(
    document: fitz.Document,
    rows: pd.DataFrame,
    target_widths: dict[str, float],
    audit: list[dict[str, object]],
) -> None:
    sizes: list[tuple[pd.Series, float, float]] = []
    for _, row in rows.sort_values("panel").iterrows():
        source_width, source_height = pdf_size(ROOT / str(row.source_path))
        target_width = float(target_widths.get(str(row.panel), source_width))
        target_height = source_height * target_width / source_width
        sizes.append((row, target_width, target_height))
    page_height = (
        2 * PAGE_MARGIN
        + len(sizes) * LETTER_STRIP
        + sum(item[2] for item in sizes)
        + (len(sizes) - 1) * ROW_GAP
    )
    if page_height > MAX_HEIGHT:
        raise RuntimeError(f"Sheet {int(rows.sheet.iloc[0])} exceeds 225 mm: {page_height / MM_TO_PT:.2f} mm")
    page = document.new_page(width=PAGE_WIDTH, height=page_height)
    y = PAGE_MARGIN + LETTER_STRIP
    for index, (row, target_width, target_height) in enumerate(sizes):
        x = (PAGE_WIDTH - target_width) / 2
        place_panel(page, row, fitz.Rect(x, y, x + target_width, y + target_height), audit)
        y += target_height
        if index < len(sizes) - 1:
            y += ROW_GAP + LETTER_STRIP


def inspect_output(path: Path, audit: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, object]]:
    rows: list[dict[str, object]] = []
    with fitz.open(path) as document:
        for page_index, page in enumerate(document):
            text_sizes: list[float] = []
            outside = 0
            for block in page.get_text("dict").get("blocks", []):
                for line in block.get("lines", []):
                    for span in line.get("spans", []):
                        if not span.get("text", "").strip():
                            continue
                        text_sizes.append(float(span["size"]))
                        box = fitz.Rect(span["bbox"])
                        if not page.rect.contains(box):
                            outside += 1
            fonts = document.get_page_fonts(page_index, full=True)
            unembedded = 0
            for font in fonts:
                xref = int(font[0])
                if xref <= 0:
                    unembedded += 1
                    continue
                try:
                    if not document.extract_font(xref)[3]:
                        unembedded += 1
                except RuntimeError:
                    unembedded += 1
            rows.append(
                {
                    "sheet": page_index + 1,
                    "width_mm": page.rect.width / MM_TO_PT,
                    "height_mm": page.rect.height / MM_TO_PT,
                    "minimum_extracted_text_pt": min(text_sizes) if text_sizes else None,
                    "text_spans_outside_page": outside,
                    "font_resources": len(fonts),
                    "unembedded_font_resources": unembedded,
                }
            )
    page_audit = pd.DataFrame(rows)
    vector = audit.loc[audit.source_kind.eq("vector_pdf")]
    raster = audit.loc[audit.source_kind.eq("raster_png")]
    summary = {
        "sheets": int(page_audit.shape[0]),
        "panels": int(audit.shape[0]),
        "all_sources_hash_matched_lock": True,
        "all_vector_panel_effective_text_at_least_6pt": bool((vector.effective_min_text_pt >= 6 - 1e-6).all()),
        "all_raster_panels_at_least_300dpi": bool((raster.effective_raster_dpi >= 300).all()),
        "all_sheets_width_170mm": bool((page_audit.width_mm.sub(170).abs() < 0.01).all()),
        "all_sheets_height_at_most_225mm": bool((page_audit.height_mm <= 225 + 0.01).all()),
        "no_text_overflow": bool(page_audit.text_spans_outside_page.eq(0).all()),
        "all_fonts_embedded": bool(page_audit.unembedded_font_resources.eq(0).all()),
    }
    return page_audit, summary


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    lock = pd.read_csv(LOCK, sep="\t")
    rows = lock.loc[lock.figure_number.eq(3)].sort_values("panel").reset_index(drop=True)
    if rows.panel.tolist() != list("ABCDEFGHIJK"):
        raise RuntimeError(f"Expected Figure S3 panels A-K, observed {rows.panel.tolist()}")
    if not bool(rows.source_exists.all() and rows.page_valid.all()):
        raise RuntimeError("Figure S3 source lock is not fully resolved")
    if not ARIAL_BOLD.exists():
        raise RuntimeError(f"Arial Bold font not found: {ARIAL_BOLD}")

    document = fitz.open()
    audit_rows: list[dict[str, object]] = []
    add_sheet_one(document, rows.loc[rows.sheet.eq(1)], audit_rows)
    add_vertical_sheet(document, rows.loc[rows.sheet.eq(2)], {"D": 470, "E": 470, "F": 470}, audit_rows)
    add_vertical_sheet(document, rows.loc[rows.sheet.eq(3)], {"G": 476.4, "H": 470}, audit_rows)
    add_vertical_sheet(document, rows.loc[rows.sheet.eq(4)], {"I": 450, "J": 463.6, "K": 450}, audit_rows)

    combined = OUT / "Figure_S3_recovered_four_sheet.pdf"
    document.save(combined, garbage=4, deflate=True)
    for page_index in range(document.page_count):
        one = fitz.open()
        one.insert_pdf(document, from_page=page_index, to_page=page_index)
        one.save(OUT / f"Figure_S3_sheet_{page_index + 1}.pdf", garbage=4, deflate=True)
        pixmap = document[page_index].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
        pixmap.save(OUT / f"Figure_S3_sheet_{page_index + 1}_300dpi.png")
        one.close()
    document.close()

    audit = pd.DataFrame(audit_rows).sort_values("panel").reset_index(drop=True)
    lock_hashes = rows.set_index("panel")["source_sha256"].astype(str)
    audit["lock_sha256"] = audit.panel.map(lock_hashes)
    audit["source_hash_matches_lock"] = audit.source_sha256.eq(audit.lock_sha256)
    audit.to_csv(OUT / "wave25_figure_s3_panel_placement_audit.tsv", sep="\t", index=False)

    page_audit, summary = inspect_output(combined, audit)
    summary["all_sources_hash_matched_lock"] = bool(audit.source_hash_matches_lock.all())
    page_audit.to_csv(OUT / "wave25_figure_s3_page_engineering_audit.tsv", sep="\t", index=False)
    (OUT / "wave25_figure_s3_assembly_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    if not all(summary.values()):
        raise RuntimeError(f"Figure S3 assembly audit failed: {summary}")

    lines = [
        "# Wave 25: Figure S3 recovery and assembly",
        "",
        "## Outcome",
        "",
        "Figure S3 is fully resolved as 11 data-backed panels on four continuation sheets. "
        "All previously absent Gate 3/Gate 3b sources were regenerated from the locked raw-count pipeline; "
        "no panel was reconstructed from prose or rounded report values.",
        "",
        "## Scientific recovery checks",
        "",
        "- Primary cNMF: K=7 and projected per-cell usages match the frozen downstream audit.",
        "- LOPO: program pass counts are 2/6, 5/6, 5/6, 5/6, 4/6, 5/6 and 6/6 for P1-P7.",
        "- Alternate draws: all seven programs pass all five resampled discovery draws.",
        "- Per-patient cNMF: selected K values are 5, 6, 5, 5, 5 and 4.",
        "- Cross-patient alignment: 30 patient programs form 23 meta-programs; none is a formal shared nontechnical meta-program.",
        "",
        "## Figure engineering",
        "",
        "The original K-curve, heatmap, bar-chart and clustering grammars and their locked palettes are unchanged. "
        "Source canvases were re-exported at the final 170-mm figure width so vector text remains at least 6 pt. "
        "Panel letters are continuous (A-K), subtitles were omitted, and all sheets remain within 225 mm height.",
        "",
        "## Deliverables",
        "",
        "- `results/jtm_supplementary_wave25/Figure_S3_recovered_four_sheet.pdf`",
        "- `results/jtm_supplementary_wave25/Figure_S3_sheet_1.pdf` through `Figure_S3_sheet_4.pdf`",
        "- matching `Figure_S3_sheet_*_300dpi.png` previews",
        "- `results/jtm_supplementary_wave25/wave25_figure_s3_panel_placement_audit.tsv`",
        "- `results/jtm_supplementary_wave25/wave25_figure_s3_page_engineering_audit.tsv`",
        "- `results/jtm_supplementary_wave25/wave25_figure_s3_assembly_summary.json`",
    ]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(page_audit.to_string(index=False))
    print(json.dumps(summary, indent=2))
    print(REPORT.relative_to(ROOT))


if __name__ == "__main__":
    main()
