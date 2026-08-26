#!/usr/bin/env python3
"""Assemble the seven JBO main figures on exact 175-mm production canvases."""

from __future__ import annotations

import json
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "jbo_final"
PANELS = OUT / "panels"
OUT.mkdir(parents=True, exist_ok=True)
PT_PER_MM = 72 / 25.4
ARIAL_BOLD = Path("/opt/X11/share/system_fonts/Supplemental/Arial Bold.ttf")


LAYOUTS: dict[int, list[list[tuple[str, float, float]]]] = {
    1: [[("A", 86, 58), ("B", 86, 58)],
        [("C", 110, 58), ("F", 62, 58)],
        [("D", 74, 70), ("E", 98, 70)]],
    2: [[("A", 175, 47)],
        [("B", 86, 68), ("C", 86, 68)],
        [("D", 175, 48)]],
    3: [[("A", 84, 66), ("B", 88, 66)],
        [("C", 84, 57), ("D", 88, 57)],
        [("E", 175, 61)]],
    4: [[("A", 92, 80), ("B", 80, 80)],
        [("C", 110, 62), ("D", 62, 62)]],
    5: [[("A", 55, 62), ("B", 117, 62)],
        [("C", 82, 62), ("D", 90, 62)],
        [("E", 175, 68)]],
    6: [[("A", 108, 66), ("B", 64, 66)],
        [("C", 78, 72), ("D", 94, 72)]],
    7: [[("A", 75, 70), ("B", 97, 70)],
        [("C", 75, 64), ("D", 97, 64)],
        [("E", 175, 63)]],
}


def mm(value: float) -> float:
    return value * PT_PER_MM


def source_map() -> dict[tuple[int, str], tuple[Path, Path]]:
    assignment = pd.read_csv(ROOT / "results/manuscript/figure_assignment.tsv", sep="\t")
    assignment = assignment.loc[assignment.location.eq("Main")]
    mapping: dict[tuple[int, str], tuple[Path, Path]] = {}
    for row in assignment.itertuples(index=False):
        number = int(str(row.item).split()[-1])
        production = PANELS / f"Figure_{number}_{row.panel}.pdf"
        registered = ROOT / row.source_path
        mapping[(number, str(row.panel))] = (
            production if production.is_file() else registered,
            registered,
        )
    return mapping


def content_rect(page: fitz.Page) -> fitz.Rect:
    """Return a conservative content box for legacy panels, excluding page whitespace."""
    boxes: list[fitz.Rect] = []
    for block in page.get_text("blocks"):
        if str(block[4]).strip():
            boxes.append(fitz.Rect(block[:4]))
    for drawing in page.get_drawings():
        rect = fitz.Rect(drawing["rect"])
        # Ignore a page-size white canvas rectangle when present.
        if rect.width < page.rect.width * 0.98 or rect.height < page.rect.height * 0.98:
            boxes.append(rect)
    for image in page.get_images(full=True):
        for rect in page.get_image_rects(image[0]):
            boxes.append(fitz.Rect(rect))
    if not boxes:
        return page.rect
    union = boxes[0]
    for box in boxes[1:]:
        union |= box
    pad = 1.5
    union = fitz.Rect(max(page.rect.x0, union.x0 - pad), max(page.rect.y0, union.y0 - pad),
                      min(page.rect.x1, union.x1 + pad), min(page.rect.y1, union.y1 + pad))
    return union


def assemble(number: int, sources: dict[tuple[int, str], tuple[Path, Path]]) -> list[dict[str, object]]:
    rows = LAYOUTS[number]
    gutter = 3.0
    height_mm = sum(row[0][2] for row in rows) + gutter * (len(rows) - 1)
    doc = fitz.open()
    page = doc.new_page(width=mm(175), height=mm(height_mm))
    panel_label_font = "hebo"
    if ARIAL_BOLD.is_file():
        page.insert_font(fontname="jboarialbold", fontfile=str(ARIAL_BOLD))
        panel_label_font = "jboarialbold"
    records: list[dict[str, object]] = []
    y = 0.0
    for row in rows:
        x = 0.0
        for panel, width, height in row:
            source_path, registered_path = sources[(number, panel)]
            if not source_path.is_file():
                raise FileNotFoundError(source_path)
            src = fitz.open(source_path)
            src_page = src[0]
            is_production = source_path.parent == PANELS
            clip = src_page.rect if is_production else content_rect(src_page)
            target = fitz.Rect(mm(x), mm(y), mm(x + width), mm(y + height))
            # A very small inset prevents neighboring vector strokes from touching.
            inset = 0.0 if is_production else 0.65
            placed = fitz.Rect(target.x0 + mm(inset), target.y0 + mm(inset),
                               target.x1 - mm(inset), target.y1 - mm(inset))
            page.show_pdf_page(placed, src, 0, keep_proportion=True, clip=clip)
            # Conventional 9-pt bold panel label on a tiny white backing patch.
            label_box = fitz.Rect(mm(x + 0.5), mm(y + 0.35), mm(x + 6.2), mm(y + 5.3))
            page.draw_rect(label_box, color=None, fill=(1, 1, 1), overlay=True)
            page.insert_text((mm(x + 1.0), mm(y + 4.1)), panel, fontsize=9,
                             fontname=panel_label_font, color=(0, 0, 0), overlay=True)
            records.append(
                {
                    "figure": number,
                    "panel": panel,
                    "target_width_mm": width,
                    "target_height_mm": height,
                    "production_source": str(source_path.relative_to(ROOT)),
                    "registered_gate_source": str(registered_path.relative_to(ROOT)),
                    "source_width_mm": round(src_page.rect.width / PT_PER_MM, 3),
                    "source_height_mm": round(src_page.rect.height / PT_PER_MM, 3),
                    "source_is_final_size": is_production,
                }
            )
            src.close()
            x += width + gutter
        if abs(x - gutter - 175) > 1e-6:
            raise RuntimeError(f"Figure {number} row width is {x - gutter} mm, expected 175")
        y += row[0][2] + gutter
    if abs(y - gutter - height_mm) > 1e-6:
        raise RuntimeError(f"Figure {number} height mismatch")
    pdf = OUT / f"Figure_{number}_175mm.pdf"
    doc.save(pdf, garbage=4, deflate=True)
    pix = page.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    pix.save(OUT / f"Figure_{number}_175mm.png")
    doc.close()
    return records


def main() -> None:
    sources = source_map()
    records: list[dict[str, object]] = []
    for number in range(1, 8):
        records.extend(assemble(number, sources))
    pd.DataFrame(records).to_csv(OUT / "jbo_175mm_assembly_manifest.tsv", sep="\t", index=False)
    metadata = {
        "canvas_width_mm": 175,
        "gutter_mm": 3,
        "panel_label_pt": 9,
        "figures": {str(k): sum(row[0][2] for row in v) + 3 * (len(v) - 1) for k, v in LAYOUTS.items()},
        "priority_final_size_panels": int(sum(bool(r["source_is_final_size"]) for r in records)),
        "total_panels": len(records),
    }
    (OUT / "jbo_175mm_assembly_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
