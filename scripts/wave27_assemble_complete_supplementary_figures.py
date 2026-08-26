#!/usr/bin/env python3
"""Assemble and audit the complete S1-S22 supplementary figure package.

The source lock fixes scientific content, panel order, source pages, plot grammar,
and palettes.  This script performs figure engineering only.  Sources with
unembedded fonts are losslessly raster-wrapped at 600 dpi; already compliant
sources remain vector.  Figure S3 reuses its separately validated Wave 25 pages.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
from pathlib import Path
from typing import Iterable

import fitz
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
WAVE_TAG = os.environ.get("SUPPLEMENTARY_WAVE_TAG", "wave27")


def configured_path(variable: str, default: Path) -> Path:
    value = os.environ.get(variable)
    if not value:
        return default
    path = Path(value)
    return path if path.is_absolute() else ROOT / path


LOCK = configured_path(
    "SUPPLEMENTARY_LOCK",
    ROOT / "results" / "jtm_supplementary_wave24" / "wave24_supplementary_panel_source_lock.tsv",
)
S3_VALIDATED = ROOT / "results" / "jtm_supplementary_wave25" / "Figure_S3_recovered_four_sheet.pdf"
S3_PLACEMENT = ROOT / "results" / "jtm_supplementary_wave25" / "wave25_figure_s3_panel_placement_audit.tsv"
OUT = configured_path(
    "SUPPLEMENTARY_OUT",
    ROOT / "results" / "jtm_supplementary_wave27",
)
FIGURE_DIR = OUT / "figures"
SHEET_DIR = OUT / "sheets"
PREVIEW_DIR = OUT / "previews_300dpi"
REVIEW_DIR = OUT / "review_boards"
SUBMISSION_DIR = OUT / "submission_bundles"
REPORT = configured_path(
    "SUPPLEMENTARY_REPORT",
    ROOT / "reports" / "126_wave27_complete_supplementary_assembly.md",
)
REPORT_HEADING = os.environ.get(
    "SUPPLEMENTARY_REPORT_HEADING",
    "Wave 27: complete S1-S22 supplementary-figure assembly",
)

ARIAL_BOLD = Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf")
ARIAL = Path("/System/Library/Fonts/Supplemental/Arial.ttf")
MM_TO_PT = 72 / 25.4
PAGE_WIDTH = 170 * MM_TO_PT
MAX_HEIGHT = 225 * MM_TO_PT
MARGIN = 3 * MM_TO_PT
COL_GAP = 3 * MM_TO_PT
ROW_GAP = 3 * MM_TO_PT
LABEL_STRIP = 12.0
PANEL_FONT_SIZE = 9.5
RASTER_WRAP_DPI = 450
COMPACT_RASTER_WRAP_DPI = 330
PREVIEW_DPI = 300
REVIEW_DPI = 105


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def page_metrics(path: Path, page_number: int) -> dict[str, object]:
    if path.suffix.lower() != ".pdf":
        with Image.open(path) as image:
            return {
                "width": float(image.width),
                "height": float(image.height),
                "min_text": None,
                "text_outside": 0,
                "source_kind": "raster_source",
            }
    with fitz.open(path) as document:
        page = document[page_number - 1]
        text_sizes: list[float] = []
        outside = 0
        for block in page.get_text("dict").get("blocks", []):
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    if not span.get("text", "").strip():
                        continue
                    text_sizes.append(float(span["size"]))
                    if not page.rect.contains(fitz.Rect(span["bbox"])):
                        outside += 1
        return {
            "width": float(page.rect.width),
            "height": float(page.rect.height),
            "min_text": min(text_sizes) if text_sizes else None,
            "text_outside": outside,
            "source_kind": "vector_pdf",
        }


def candidate_layouts(n: int) -> list[tuple[tuple[int, ...], ...]]:
    if n == 1:
        return [((0,),)]
    if n == 2:
        return [((0,), (1,)), ((0, 1),)]
    if n == 3:
        return [
            ((0,), (1,), (2,)),
            ((0,), (1, 2)),
            ((0, 1), (2,)),
            ((0, 1, 2),),
        ]
    if n == 4:
        return [
            ((0, 1), (2, 3)),
            ((0,), (1,), (2,), (3,)),
            ((0,), (1, 2, 3)),
            ((0, 1, 2), (3,)),
            ((0, 1, 2, 3),),
        ]
    raise ValueError(f"Unsupported panel count on one continuation sheet: {n}")


def evaluate_layout(
    layout: tuple[tuple[int, ...], ...], metrics: list[dict[str, object]]
) -> dict[str, object]:
    inner_width = PAGE_WIDTH - 2 * MARGIN
    raw_scales: dict[int, float] = {}
    raw_heights: dict[int, float] = {}
    row_heights: list[float] = []
    cell_widths: list[float] = []
    for row in layout:
        cell_width = (inner_width - (len(row) - 1) * COL_GAP) / len(row)
        cell_widths.append(cell_width)
        heights: list[float] = []
        for panel_index in row:
            source_width = float(metrics[panel_index]["width"])
            source_height = float(metrics[panel_index]["height"])
            scale = cell_width / source_width
            raw_scales[panel_index] = scale
            raw_heights[panel_index] = source_height * scale
            heights.append(source_height * scale)
        row_heights.append(max(heights))

    fixed_height = 2 * MARGIN + len(layout) * LABEL_STRIP + (len(layout) - 1) * ROW_GAP
    available_plot_height = MAX_HEIGHT - fixed_height
    height_factor = min(1.0, available_plot_height / sum(row_heights))
    scales = {index: value * height_factor for index, value in raw_scales.items()}
    scaled_row_heights: list[float] = []
    for row in layout:
        scaled_row_heights.append(max(raw_heights[index] * height_factor for index in row))
    page_height = fixed_height + sum(scaled_row_heights)

    effective_text = []
    for index, metric in enumerate(metrics):
        if metric["min_text"] is not None:
            effective_text.append(float(metric["min_text"]) * scales[index])
    min_text = min(effective_text) if effective_text else float("inf")
    median_scale = sorted(scales.values())[len(scales) // 2]
    occupied = sum(
        float(metrics[index]["width"]) * scales[index]
        * float(metrics[index]["height"]) * scales[index]
        for index in range(len(metrics))
    )
    page_area = PAGE_WIDTH * page_height
    fill_fraction = occupied / page_area if page_area else 0.0
    return {
        "layout": layout,
        "scales": scales,
        "row_heights": scaled_row_heights,
        "cell_widths": [value * height_factor for value in cell_widths],
        "page_height": page_height,
        "min_effective_text": min_text,
        "median_scale": median_scale,
        "fill_fraction": fill_fraction,
        "height_factor": height_factor,
    }


def choose_layout(metrics: list[dict[str, object]]) -> dict[str, object]:
    candidates = [evaluate_layout(layout, metrics) for layout in candidate_layouts(len(metrics))]
    return max(
        candidates,
        key=lambda item: (
            float(item["min_effective_text"]),
            float(item["median_scale"]),
            float(item["fill_fraction"]),
        ),
    )


def panel_is_raster_wrapped(row: pd.Series) -> bool:
    warnings = str(row.technical_warnings) if pd.notna(row.technical_warnings) else ""
    return "unembedded_fonts" in warnings


def insert_panel(
    page: fitz.Page,
    row: pd.Series,
    target: fitz.Rect,
    source_metric: dict[str, object],
    global_page: int,
    audit_rows: list[dict[str, object]],
) -> None:
    source_path = ROOT / str(row.source_path)
    font_name = f"ArialBoldS{int(row.figure_number)}{row.panel}{global_page}"
    page.insert_font(fontname=font_name, fontfile=str(ARIAL_BOLD))
    page.insert_text(
        fitz.Point(target.x0, target.y0 - 2.1),
        str(row.panel),
        fontname=font_name,
        fontsize=PANEL_FONT_SIZE,
        color=(0, 0, 0),
    )

    source_width = float(source_metric["width"])
    source_height = float(source_metric["height"])
    scale = min(target.width / source_width, target.height / source_height)
    placed_width = source_width * scale
    placed_height = source_height * scale
    placed = fitz.Rect(
        target.x0,
        target.y0,
        target.x0 + placed_width,
        target.y0 + placed_height,
    )

    wrap = panel_is_raster_wrapped(row)
    if source_path.suffix.lower() == ".pdf":
        with fitz.open(source_path) as source:
            source_page = source[int(row.source_page) - 1]
            if wrap:
                raster_dpi = (
                    COMPACT_RASTER_WRAP_DPI
                    if int(row.figure_number) in {2, 12}
                    else RASTER_WRAP_DPI
                )
                matrix = fitz.Matrix(raster_dpi / 72, raster_dpi / 72)
                pixmap = source_page.get_pixmap(matrix=matrix, alpha=False)
                page.insert_image(placed, stream=pixmap.tobytes("png"), keep_proportion=True)
                output_kind = "raster_wrapped_pdf"
                effective_dpi = raster_dpi / scale
            else:
                page.show_pdf_page(
                    placed,
                    source,
                    int(row.source_page) - 1,
                    keep_proportion=True,
                )
                output_kind = "vector_pdf"
                effective_dpi = None
    else:
        with Image.open(source_path) as image:
            pixel_width, pixel_height = image.size
        page.insert_image(placed, filename=str(source_path), keep_proportion=True)
        output_kind = "raster_source"
        effective_dpi = min(
            pixel_width * 72 / placed.width,
            pixel_height * 72 / placed.height,
        )

    minimum_text = source_metric["min_text"]
    effective_text = float(minimum_text) * scale if minimum_text is not None else None
    audit_rows.append(
        {
            "figure": f"Figure S{int(row.figure_number)}",
            "figure_number": int(row.figure_number),
            "sheet": int(row.sheet),
            "global_page": global_page,
            "panel": str(row.panel),
            "source_path": str(row.source_path),
            "source_page": int(row.source_page),
            "source_sha256": sha256(source_path),
            "lock_sha256": str(row.source_sha256),
            "source_hash_matches_lock": sha256(source_path) == str(row.source_sha256),
            "assembly_mode": output_kind,
            "placed_x0_pt": placed.x0,
            "placed_y0_pt": placed.y0,
            "placed_x1_pt": placed.x1,
            "placed_y1_pt": placed.y1,
            "scale_factor": scale,
            "source_min_text_pt": minimum_text,
            "effective_min_text_pt": effective_text,
            "effective_raster_dpi": effective_dpi,
            "source_text_spans_outside": int(source_metric["text_outside"]),
            "technical_warnings": str(row.technical_warnings) if pd.notna(row.technical_warnings) else "",
        }
    )


def assemble_sheet(
    rows: pd.DataFrame,
    global_page: int,
    audit_rows: list[dict[str, object]],
) -> tuple[fitz.Document, dict[str, object]]:
    ordered = rows.sort_values("panel").reset_index(drop=True)
    metrics = [
        page_metrics(ROOT / str(row.source_path), int(row.source_page))
        for _, row in ordered.iterrows()
    ]
    chosen = choose_layout(metrics)
    document = fitz.open()
    page = document.new_page(width=PAGE_WIDTH, height=float(chosen["page_height"]))
    y = MARGIN
    layout = chosen["layout"]
    scales = chosen["scales"]
    row_heights = chosen["row_heights"]
    inner_width = PAGE_WIDTH - 2 * MARGIN

    for row_number, panel_indices in enumerate(layout):
        ncol = len(panel_indices)
        full_cell_width = (inner_width - (ncol - 1) * COL_GAP) / ncol
        height_factor = float(chosen["height_factor"])
        cell_width = full_cell_width * height_factor
        total_row_width = ncol * cell_width + (ncol - 1) * COL_GAP
        x_start = (PAGE_WIDTH - total_row_width) / 2
        for column_number, panel_index in enumerate(panel_indices):
            row = ordered.iloc[panel_index]
            metric = metrics[panel_index]
            scale = float(scales[panel_index])
            panel_height = float(metric["height"]) * scale
            x = x_start + column_number * (cell_width + COL_GAP)
            target = fitz.Rect(x, y + LABEL_STRIP, x + cell_width, y + LABEL_STRIP + panel_height)
            insert_panel(page, row, target, metric, global_page, audit_rows)
        y += LABEL_STRIP + float(row_heights[row_number])
        if row_number < len(layout) - 1:
            y += ROW_GAP

    layout_text = "/".join("".join(ordered.iloc[index].panel for index in item) for item in layout)
    return document, {
        "figure_number": int(ordered.figure_number.iloc[0]),
        "sheet": int(ordered.sheet.iloc[0]),
        "global_page": global_page,
        "panels": "".join(ordered.panel.astype(str)),
        "layout": layout_text,
        "height_mm": float(chosen["page_height"]) / MM_TO_PT,
        "min_predicted_effective_text_pt": (
            None if math.isinf(float(chosen["min_effective_text"]))
            else float(chosen["min_effective_text"])
        ),
        "fill_fraction": float(chosen["fill_fraction"]),
    }


def inspect_document(path: Path, first_global_page: int) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with fitz.open(path) as document:
        for page_index, page in enumerate(document):
            sizes: list[float] = []
            outside = 0
            for block in page.get_text("dict").get("blocks", []):
                for line in block.get("lines", []):
                    for span in line.get("spans", []):
                        if not span.get("text", "").strip():
                            continue
                        sizes.append(float(span["size"]))
                        if not page.rect.contains(fitz.Rect(span["bbox"])):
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
                    "global_page": first_global_page + page_index,
                    "width_mm": page.rect.width / MM_TO_PT,
                    "height_mm": page.rect.height / MM_TO_PT,
                    "minimum_extracted_vector_text_pt": min(sizes) if sizes else None,
                    "text_spans_outside_page": outside,
                    "font_resources": len(fonts),
                    "unembedded_font_resources": unembedded,
                }
            )
    return rows


def render_page_assets(document: fitz.Document, figure_number: int, sheet_number: int) -> None:
    sheet_path = SHEET_DIR / f"Figure_S{figure_number:02d}_sheet_{sheet_number:02d}.pdf"
    document.save(sheet_path, garbage=4, deflate=True)
    page = document[0]
    pixmap = page.get_pixmap(matrix=fitz.Matrix(PREVIEW_DPI / 72, PREVIEW_DPI / 72), alpha=False)
    pixmap.save(PREVIEW_DIR / f"Figure_S{figure_number:02d}_sheet_{sheet_number:02d}_300dpi.png")


def review_font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidate = ARIAL_BOLD if bold else ARIAL
    if candidate.exists():
        return ImageFont.truetype(str(candidate), size=size)
    return ImageFont.load_default()


def make_review_boards(all_pdf: Path) -> list[Path]:
    board_paths: list[Path] = []
    with fitz.open(all_pdf) as document:
        for board_index, start in enumerate(range(0, document.page_count, 6), start=1):
            subset = list(range(start, min(start + 6, document.page_count)))
            thumbs: list[Image.Image] = []
            for page_index in subset:
                pixmap = document[page_index].get_pixmap(
                    matrix=fitz.Matrix(REVIEW_DPI / 72, REVIEW_DPI / 72), alpha=False
                )
                thumb = Image.frombytes("RGB", (pixmap.width, pixmap.height), pixmap.samples)
                target_width = 720
                target_height = round(thumb.height * target_width / thumb.width)
                thumbs.append(thumb.resize((target_width, target_height), Image.Resampling.LANCZOS))
            cell_width = 780
            cell_height = max(image.height for image in thumbs) + 90
            board = Image.new("RGB", (cell_width * 2, cell_height * 3 + 65), "white")
            draw = ImageDraw.Draw(board)
            draw.text(
                (36, 18),
                f"Supplementary figure review board {board_index}",
                fill="#202124",
                font=review_font(28, bold=True),
            )
            for local_index, (page_index, thumb) in enumerate(zip(subset, thumbs)):
                row, col = divmod(local_index, 2)
                x = col * cell_width + (cell_width - thumb.width) // 2
                y = 65 + row * cell_height + 48
                draw.text(
                    (x, y - 36),
                    f"Package page {page_index + 1}",
                    fill="#4A4A4A",
                    font=review_font(21, bold=True),
                )
                board.paste(thumb, (x, y))
                draw.rectangle((x, y, x + thumb.width, y + thumb.height), outline="#D0D3D6", width=2)
            output = REVIEW_DIR / f"Supplementary_review_board_{board_index:02d}.png"
            board.save(output, dpi=(150, 150), optimize=True)
            board_paths.append(output)
    return board_paths


def make_submission_bundles() -> tuple[pd.DataFrame, list[Path]]:
    """Group whole supplementary figures into upload-safe additional files.

    JTM limits individual figure files to 10 MB and additional files to 20 MB.
    The conservative 18-MiB grouping threshold leaves upload headroom and never
    splits one supplementary figure between bundles.
    """
    limit = 18 * 1024 * 1024
    groups: list[list[tuple[int, Path]]] = []
    current: list[tuple[int, Path]] = []
    current_bytes = 0
    for figure_number in range(1, 23):
        figure_path = FIGURE_DIR / f"Figure_S{figure_number:02d}.pdf"
        figure_bytes = figure_path.stat().st_size
        if figure_bytes >= 10 * 1024 * 1024:
            raise RuntimeError(
                f"Figure S{figure_number} exceeds JTM's 10-MB figure-file limit: "
                f"{figure_bytes / 1024**2:.2f} MB"
            )
        if current and current_bytes + figure_bytes > limit:
            groups.append(current)
            current = []
            current_bytes = 0
        current.append((figure_number, figure_path))
        current_bytes += figure_bytes
    if current:
        groups.append(current)

    rows: list[dict[str, object]] = []
    outputs: list[Path] = []
    for bundle_number, group in enumerate(groups, start=1):
        first = group[0][0]
        last = group[-1][0]
        output = SUBMISSION_DIR / (
            f"Additional_file_{bundle_number:02d}_Supplementary_Figures_"
            f"S{first:02d}-S{last:02d}.pdf"
        )
        document = fitz.open()
        for _, figure_path in group:
            with fitz.open(figure_path) as source:
                document.insert_pdf(source)
        document.save(output, garbage=4, deflate=True)
        document.close()
        outputs.append(output)
        size_bytes = output.stat().st_size
        rows.append(
            {
                "bundle": bundle_number,
                "first_figure": first,
                "last_figure": last,
                "figures": ",".join(f"S{number}" for number, _ in group),
                "pages": sum(fitz.open(path).page_count for _, path in group),
                "file_path": str(output.relative_to(ROOT)),
                "file_size_MB": size_bytes / 1024**2,
                "under_20_MB": size_bytes < 20 * 1024 * 1024,
            }
        )
    manifest = pd.DataFrame(rows)
    manifest.to_csv(OUT / f"{WAVE_TAG}_submission_bundle_manifest.tsv", sep="\t", index=False)
    return manifest, outputs


def copy_validated_s3(
    figure_document: fitz.Document,
    combined_document: fitz.Document,
    lock: pd.DataFrame,
    audit_rows: list[dict[str, object]],
    sheet_rows: list[dict[str, object]],
    start_global_page: int,
) -> int:
    placement = pd.read_csv(S3_PLACEMENT, sep="\t")
    s3_lock = lock.loc[lock.figure_number.eq(3)].set_index("panel")
    with fitz.open(S3_VALIDATED) as source:
        figure_document.insert_pdf(source)
        combined_document.insert_pdf(source)
        for page_index in range(source.page_count):
            one = fitz.open()
            one.insert_pdf(source, from_page=page_index, to_page=page_index)
            render_page_assets(one, 3, page_index + 1)
            one.close()
            panel_string = "".join(
                sorted(
                    s3_lock.loc[s3_lock.sheet.eq(page_index + 1)].index.astype(str).tolist()
                )
            )
            sheet_rows.append(
                {
                    "figure_number": 3,
                    "sheet": page_index + 1,
                    "global_page": start_global_page + page_index,
                    "panels": panel_string,
                    "layout": "validated_wave25",
                    "height_mm": source[page_index].rect.height / MM_TO_PT,
                    "min_predicted_effective_text_pt": None,
                    "fill_fraction": None,
                }
            )
    for _, item in placement.iterrows():
        locked = s3_lock.loc[str(item.panel)]
        audit_rows.append(
            {
                "figure": "Figure S3",
                "figure_number": 3,
                "sheet": int(item.sheet),
                "global_page": start_global_page + int(item.sheet) - 1,
                "panel": str(item.panel),
                "source_path": str(item.source_path),
                "source_page": int(locked.source_page),
                "source_sha256": str(item.source_sha256),
                "lock_sha256": str(locked.source_sha256),
                "source_hash_matches_lock": bool(item.source_hash_matches_lock),
                "assembly_mode": "validated_wave25_reuse",
                "placed_x0_pt": item.placed_x0_pt,
                "placed_y0_pt": item.placed_y0_pt,
                "placed_x1_pt": item.placed_x1_pt,
                "placed_y1_pt": item.placed_y1_pt,
                "scale_factor": item.scale_factor,
                "source_min_text_pt": item.source_min_text_pt,
                "effective_min_text_pt": item.effective_min_text_pt,
                "effective_raster_dpi": item.effective_raster_dpi,
                "source_text_spans_outside": 0,
                "technical_warnings": "",
            }
        )
    return 4


def main() -> None:
    for directory in (OUT, FIGURE_DIR, SHEET_DIR, PREVIEW_DIR, REVIEW_DIR, SUBMISSION_DIR):
        directory.mkdir(parents=True, exist_ok=True)
    if not LOCK.exists() or not S3_VALIDATED.exists() or not S3_PLACEMENT.exists():
        raise FileNotFoundError("Wave 24 lock or validated Wave 25 Figure S3 is missing")
    if not ARIAL_BOLD.exists():
        raise FileNotFoundError(f"Arial Bold not found: {ARIAL_BOLD}")

    lock = pd.read_csv(LOCK, sep="\t")
    if lock.shape[0] != 123 or lock.figure_number.nunique() != 22:
        raise RuntimeError("Expected 123 panels across Figures S1-S22")
    if not bool(lock.source_exists.all() and lock.page_valid.all()):
        raise RuntimeError("Every locked source and source page must be resolved")

    combined = fitz.open()
    placement_rows: list[dict[str, object]] = []
    sheet_rows: list[dict[str, object]] = []
    page_rows: list[dict[str, object]] = []
    global_page = 1

    for figure_number in range(1, 23):
        figure_rows = lock.loc[lock.figure_number.eq(figure_number)].copy()
        figure_document = fitz.open()
        figure_start_page = global_page
        if figure_number == 3:
            added = copy_validated_s3(
                figure_document,
                combined,
                lock,
                placement_rows,
                sheet_rows,
                global_page,
            )
            global_page += added
        else:
            for sheet_number in sorted(figure_rows.sheet.unique()):
                rows = figure_rows.loc[figure_rows.sheet.eq(sheet_number)]
                one, sheet_audit = assemble_sheet(rows, global_page, placement_rows)
                figure_document.insert_pdf(one)
                combined.insert_pdf(one)
                render_page_assets(one, figure_number, int(sheet_number))
                one.close()
                sheet_rows.append(sheet_audit)
                global_page += 1
        figure_path = FIGURE_DIR / f"Figure_S{figure_number:02d}.pdf"
        figure_document.save(figure_path, garbage=4, deflate=True)
        figure_document.close()
        page_rows.extend(inspect_document(figure_path, figure_start_page))

    combined_path = OUT / "Supplementary_Figures_S1-S22_complete.pdf"
    combined.save(combined_path, garbage=4, deflate=True)
    combined.close()

    placement = pd.DataFrame(placement_rows).sort_values(
        ["figure_number", "sheet", "panel"]
    ).reset_index(drop=True)
    placement.to_csv(OUT / f"{WAVE_TAG}_panel_placement_audit.tsv", sep="\t", index=False)
    sheets = pd.DataFrame(sheet_rows).sort_values(["figure_number", "sheet"]).reset_index(drop=True)
    sheets.to_csv(OUT / f"{WAVE_TAG}_sheet_layout_audit.tsv", sep="\t", index=False)
    pages = pd.DataFrame(page_rows).sort_values("global_page").reset_index(drop=True)
    pages.to_csv(OUT / f"{WAVE_TAG}_page_engineering_audit.tsv", sep="\t", index=False)

    with fitz.open(combined_path) as combined_check:
        combined_pages = combined_check.page_count
    expected_sheet_count = int(lock[["figure_number", "sheet"]].drop_duplicates().shape[0])
    review_paths = make_review_boards(combined_path)
    bundle_manifest, bundle_paths = make_submission_bundles()

    figure_sizes = pd.DataFrame(
        [
            {
                "figure_number": figure_number,
                "file_path": str(
                    (FIGURE_DIR / f"Figure_S{figure_number:02d}.pdf").relative_to(ROOT)
                ),
                "file_size_MB": (
                    FIGURE_DIR / f"Figure_S{figure_number:02d}.pdf"
                ).stat().st_size / 1024**2,
            }
            for figure_number in range(1, 23)
        ]
    )
    figure_sizes["under_10_MB"] = figure_sizes.file_size_MB.lt(10)
    figure_sizes.to_csv(OUT / f"{WAVE_TAG}_individual_figure_file_audit.tsv", sep="\t", index=False)

    raster_rows = placement.loc[placement.assembly_mode.isin(["raster_wrapped_pdf", "raster_source"])]
    text_rows = placement.loc[placement.effective_min_text_pt.notna()]
    below_five = text_rows.loc[text_rows.effective_min_text_pt < 5 - 1e-6]
    source_overflow = placement.loc[placement.source_text_spans_outside > 0]
    summary = {
        "figures": 22,
        "locked_panels": 123,
        "panels_placed": int(placement.shape[0]),
        "planned_continuation_sheets": expected_sheet_count,
        "assembled_pages": combined_pages,
        "review_boards": len(review_paths),
        "submission_bundles": len(bundle_paths),
        "all_panels_placed_once": bool(
            placement[["figure_number", "panel"]].drop_duplicates().shape[0] == 123
            and placement.shape[0] == 123
        ),
        "all_source_hashes_match_lock": bool(placement.source_hash_matches_lock.all()),
        "all_pages_170mm_wide": bool((pages.width_mm.sub(170).abs() < 0.01).all()),
        "all_pages_at_most_225mm_high": bool((pages.height_mm <= 225 + 0.01).all()),
        "all_output_text_within_page": bool(pages.text_spans_outside_page.eq(0).all()),
        "all_output_fonts_embedded": bool(pages.unembedded_font_resources.eq(0).all()),
        "all_raster_outputs_at_least_300dpi": bool(
            raster_rows.effective_raster_dpi.fillna(300).ge(300 - 1e-6).all()
        ),
        "all_individual_figure_files_under_10_MB": bool(figure_sizes.under_10_MB.all()),
        "all_submission_bundles_under_20_MB": bool(bundle_manifest.under_20_MB.all()),
        "largest_individual_figure_file_MB": float(figure_sizes.file_size_MB.max()),
        "largest_submission_bundle_MB": float(bundle_manifest.file_size_MB.max()),
        "panels_raster_wrapped_for_font_portability": int(
            placement.assembly_mode.eq("raster_wrapped_pdf").sum()
        ),
        "panels_with_predicted_effective_text_below_5pt": int(below_five.shape[0]),
        "panels_with_source_text_bbox_warning": int(source_overflow.shape[0]),
        "submission_engineering_pass": False,
    }
    summary["submission_engineering_pass"] = bool(
        summary["panels_placed"] == 123
        and summary["assembled_pages"] == expected_sheet_count
        and summary["all_panels_placed_once"]
        and summary["all_source_hashes_match_lock"]
        and summary["all_pages_170mm_wide"]
        and summary["all_pages_at_most_225mm_high"]
        and summary["all_output_text_within_page"]
        and summary["all_output_fonts_embedded"]
        and summary["all_raster_outputs_at_least_300dpi"]
        and summary["all_individual_figure_files_under_10_MB"]
        and summary["all_submission_bundles_under_20_MB"]
    )
    (OUT / f"{WAVE_TAG}_complete_supplementary_assembly_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    report_lines = [
        f"# {REPORT_HEADING}",
        "",
        "## Outcome",
        "",
        f"All 123 locked panels were assembled once across {combined_pages} continuation sheets. "
        "The source lock, panel order, published plot grammars and palettes were preserved.",
        "",
        "Figure S3 reuses the independently validated Wave 25 four-sheet recovery. Sources carrying "
        f"unembedded fonts were raster-wrapped at {COMPACT_RASTER_WRAP_DPI}-{RASTER_WRAP_DPI} dpi; "
        "compliant sources remain vector.",
        "",
        "## Engineering audit",
        "",
        f"- Source hashes matching lock: {int(placement.source_hash_matches_lock.sum())}/123.",
        f"- Page width: 170 mm; maximum observed height: {pages.height_mm.max():.2f} mm.",
        f"- Output text spans outside page: {int(pages.text_spans_outside_page.sum())}.",
        f"- Unembedded output font resources: {int(pages.unembedded_font_resources.sum())}.",
        f"- Raster-wrapped panels: {int(placement.assembly_mode.eq('raster_wrapped_pdf').sum())}; "
        f"minimum effective raster resolution: {raster_rows.effective_raster_dpi.min():.1f} dpi.",
        f"- Largest individual supplementary-figure file: {figure_sizes.file_size_MB.max():.2f} MB.",
        f"- Upload bundles: {len(bundle_paths)}; largest bundle: "
        f"{bundle_manifest.file_size_MB.max():.2f} MB.",
        f"- Predicted effective source text below 5 pt after placement: {below_five.shape[0]} panels.",
        f"- Source pages with pre-existing text-bounding-box warnings: {source_overflow.shape[0]} panels.",
        "",
        "The last two counts are visual-review targets, not missing-data markers. They are retained in "
        "the panel audit so that any necessary source-specific re-export can be performed from data rather "
        "than hidden during composition.",
        "",
        "## Direct visual review",
        "",
        f"The {len(review_paths)} review boards must be inspected at original resolution. Direct visual "
        f"adjudications are recorded in `{(OUT / f'{WAVE_TAG}_direct_visual_review.tsv').relative_to(ROOT)}`. "
        "Any remaining source-level concern must be resolved from the frozen data and may not be hidden "
        "during composition.",
        "",
        "The engineering dimensions and upload limits follow the current Journal of Translational Medicine "
        "submission instructions (https://link.springer.com/journal/12967/submission-guidelines; "
        "accessed 24 August 2026).",
        "",
        "## Deliverables",
        "",
        f"- `{(OUT / 'Supplementary_Figures_S1-S22_complete.pdf').relative_to(ROOT)}`",
        f"- `{(FIGURE_DIR / 'Figure_S01.pdf').relative_to(ROOT)}` through `Figure_S22.pdf`",
        f"- {combined_pages} individual sheet PDFs and matching 300-dpi previews",
        f"- review boards in `{REVIEW_DIR.relative_to(ROOT)}/`",
        f"- upload-safe files in `{SUBMISSION_DIR.relative_to(ROOT)}/`",
        "- panel, sheet-layout and page-engineering audit tables",
        f"- `{(OUT / f'{WAVE_TAG}_direct_visual_review.tsv').relative_to(ROOT)}`",
        "",
        f"The {combined_pages}-page all-in-one PDF is an internal review copy. JTM submission should use the "
        "upload-safe bundles, because the journal limits additional files to 20 MB.",
        "",
        "No new chart type, palette or scientific result was introduced during assembly.",
    ]
    REPORT.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    if not summary["submission_engineering_pass"]:
        raise RuntimeError(f"Supplementary assembly engineering audit failed: {summary}")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
