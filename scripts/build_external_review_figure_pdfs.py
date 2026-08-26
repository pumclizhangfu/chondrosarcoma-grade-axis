#!/usr/bin/env python3
"""Assemble frozen main-figure source panels into review-only multipage PDFs.

This script does not rasterize, recolor, resize, crop, or otherwise alter any
panel. It concatenates the existing vector PDFs in Figure/Panel order and adds
PDF outline entries for external visual review. Multi-page source panels remain
complete and are not selectively reduced.
"""

from __future__ import annotations

import re
from pathlib import Path

from pypdf import PdfReader, PdfWriter


ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "external_review_package_chatgpt_deep_research_20260820"
PANEL_DIR = PACKAGE / "figures" / "panel_pdfs"
FIGURE_DIR = PACKAGE / "figures"
PANEL_RE = re.compile(r"^Figure_(?P<figure>[1-7])_(?P<panel>[A-F])_(?P<name>.+)\.pdf$")


def panel_files() -> dict[int, list[tuple[str, Path]]]:
    grouped: dict[int, list[tuple[str, Path]]] = {i: [] for i in range(1, 8)}
    for path in PANEL_DIR.glob("Figure_*_*.pdf"):
        match = PANEL_RE.match(path.name)
        if not match:
            continue
        grouped[int(match.group("figure"))].append((match.group("panel"), path))
    for figure, rows in grouped.items():
        rows.sort(key=lambda item: item[0])
        observed = [panel for panel, _ in rows]
        if observed != list("ABCDEF"):
            raise RuntimeError(f"Figure {figure}: expected panels A-F, observed {observed}")
    return grouped


def append_panel(writer: PdfWriter, path: Path, label: str, parent=None) -> int:
    reader = PdfReader(str(path))
    start_page = len(writer.pages)
    panel_parent = writer.add_outline_item(label, start_page, parent=parent)
    for page_number, page in enumerate(reader.pages, start=1):
        page_index = len(writer.pages)
        writer.add_page(page)
        if len(reader.pages) > 1:
            writer.add_outline_item(
                f"{label} — source page {page_number}/{len(reader.pages)}",
                page_index,
                parent=panel_parent,
            )
    return start_page


def main() -> None:
    grouped = panel_files()

    all_writer = PdfWriter()
    for figure in range(1, 8):
        figure_writer = PdfWriter()
        figure_start = len(all_writer.pages)
        figure_bookmark = all_writer.add_outline_item(f"Figure {figure}", figure_start)

        for panel, path in grouped[figure]:
            panel_label = f"Panel {panel}: {path.stem.split(f'Figure_{figure}_{panel}_', 1)[1]}"
            append_panel(figure_writer, path, panel_label)
            append_panel(all_writer, path, panel_label, parent=figure_bookmark)

        figure_writer.add_metadata(
            {
                "/Title": f"Figure {figure} frozen source panels A-F",
                "/Subject": "Review-only concatenation; source vector panels are unmodified",
            }
        )
        with (FIGURE_DIR / f"Figure_{figure}_panels_A-F.pdf").open("wb") as handle:
            figure_writer.write(handle)

    all_writer.add_metadata(
        {
            "/Title": "All main-figure frozen source panels (42 pages)",
            "/Subject": "Review-only concatenation; source vector panels are unmodified",
        }
    )
    with (FIGURE_DIR / "All_main_figure_source_pages_61_pages.pdf").open("wb") as handle:
        all_writer.write(handle)


if __name__ == "__main__":
    main()
