#!/usr/bin/env python3
"""Inventory supplementary-figure/table assets before JTM assembly.

This script does not redraw or assemble any scientific panel. It reconciles the
frozen supplementary assignment table with manuscript citations, legends and
the PDF files currently present in the project, then reports genuine source,
legend and packaging gaps.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
ASSIGNMENT = ROOT / "results/manuscript/figure_assignment.tsv"
RESULTS = ROOT / "results/jtm_supplementary_wave23"
REPORT = ROOT / "reports/122_wave23_supplementary_asset_inventory.md"
RESULTS.mkdir(parents=True, exist_ok=True)

MM_PER_PT = 25.4 / 72
FIGURE_RE = re.compile(r"^Figure S(\d+)$")
LEGEND_RE = re.compile(r"^## Supplementary Figure S(\d+)\.\s*(.*)$", re.M)
TABLE_HEADING_RE = re.compile(r"^## Supplementary Table S(\d+)\.\s*(.*)$", re.M)


def relative(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def manuscript_texts() -> dict[Path, str]:
    return {
        path: path.read_text(encoding="utf-8")
        for path in sorted((ROOT / "manuscript").glob("*.md"))
    }


def cited_supplement_ids(texts: dict[Path, str], object_name: str) -> set[int]:
    """Extract S-numbers immediately attached to Figure(s) or Table(s)."""
    ids: set[int] = set()
    citation = re.compile(
        rf"\b{object_name}s?\s+"
        rf"(S\d+(?:(?:\s*[,;&/]\s*|\s+(?:and|to)\s+|\s*[–—-]\s*)S?\d+)*)",
        re.I,
    )
    for text in texts.values():
        for match in citation.finditer(text):
            ids.update(int(value) for value in re.findall(r"\d+", match.group(1)))
    return ids


def supplementary_legends(texts: dict[Path, str]) -> dict[int, dict[str, str]]:
    legends: dict[int, dict[str, str]] = {}
    for path, text in texts.items():
        for match in LEGEND_RE.finditer(text):
            number = int(match.group(1))
            legends[number] = {
                "title": match.group(2).strip(),
                "file": relative(path),
            }
    return legends


def supplementary_tables(texts: dict[Path, str]) -> dict[int, dict[str, str]]:
    tables: dict[int, dict[str, str]] = {}
    for path, text in texts.items():
        for match in TABLE_HEADING_RE.finditer(text):
            number = int(match.group(1))
            tables[number] = {
                "title": match.group(2).strip(),
                "file": relative(path),
            }
    return tables


ART_SUFFIXES = {".pdf", ".png", ".tif", ".tiff"}


def art_files_in_path(path: Path) -> list[Path]:
    if path.is_file() and path.suffix.lower() in ART_SUFFIXES:
        return [path]
    if path.is_dir():
        files = sorted(
            candidate for candidate in path.iterdir()
            if candidate.is_file() and candidate.suffix.lower() in ART_SUFFIXES
        )
        pdf_stems = {candidate.stem for candidate in files if candidate.suffix.lower() == ".pdf"}
        return [
            candidate for candidate in files
            if candidate.suffix.lower() == ".pdf" or candidate.stem not in pdf_stems
        ]
    return []


def alternative_matches(raw: str) -> list[Path]:
    """Find conservative basename or gate-directory alternatives for stale paths."""
    requested = Path(raw.rstrip("/"))
    matches: list[Path] = []
    if requested.suffix.lower() == ".pdf":
        for base in (ROOT / "figures", ROOT / "results"):
            matches.extend(base.rglob(requested.name))
    else:
        gate_name = requested.parent.name if requested.name == "figures" else requested.name
        for base in (ROOT / "figures", ROOT / "results"):
            matches.extend(path for path in base.rglob(gate_name) if path.is_dir())
    return sorted(set(matches))


def final_candidates(number: int) -> list[Path]:
    pattern = re.compile(
        rf"(?i)(?:supplementary[_ -]*)?(?:figure|fig)[_ -]*S0*{number}(?!\d)"
    )
    candidates = []
    for base in (ROOT / "figures", ROOT / "results"):
        for path in base.rglob("*.pdf"):
            if pattern.search(path.stem):
                candidates.append(path)
    return sorted(set(candidates))


def inspect_pdf(path: Path) -> dict[str, object]:
    row: dict[str, object] = {
        "path": relative(path),
        "file_MB": round(path.stat().st_size / 1024 / 1024, 3),
        "sha256": sha256(path),
    }
    try:
        document = fitz.open(path)
    except Exception as exc:  # pragma: no cover - only used for corrupted files
        row.update({
            "open_ok": False,
            "error": str(exc),
            "pages": 0,
            "width_mm_min": None,
            "width_mm_max": None,
            "height_mm_min": None,
            "height_mm_max": None,
            "min_text_pt": None,
            "all_fonts_embedded": False,
            "unembedded_fonts": "",
            "text_spans_outside": None,
        })
        return row

    widths: list[float] = []
    heights: list[float] = []
    sizes: list[float] = []
    outside = 0
    unembedded: set[str] = set()
    for page in document:
        widths.append(page.rect.width * MM_PER_PT)
        heights.append(page.rect.height * MM_PER_PT)
        for font in page.get_fonts(full=True):
            xref, _, subtype, name = font[:4]
            try:
                _, _, _, data = document.extract_font(xref)
            except Exception:
                data = b""
            if not data:
                unembedded.add(f"{name} ({subtype})")
        for block in page.get_text("dict").get("blocks", []):
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    size = float(span.get("size", 0))
                    if size > 0:
                        sizes.append(size)
                    x0, y0, x1, y1 = span.get("bbox", (0, 0, 0, 0))
                    if x0 < -0.1 or y0 < -0.1 or x1 > page.rect.width + 0.1 or y1 > page.rect.height + 0.1:
                        outside += 1
    row.update({
        "open_ok": True,
        "error": "",
        "pages": document.page_count,
        "width_mm_min": round(min(widths), 2),
        "width_mm_max": round(max(widths), 2),
        "height_mm_min": round(min(heights), 2),
        "height_mm_max": round(max(heights), 2),
        "min_text_pt": round(min(sizes), 2) if sizes else None,
        "all_fonts_embedded": not unembedded,
        "unembedded_fonts": "; ".join(sorted(unembedded)),
        "text_spans_outside": outside,
    })
    document.close()
    return row


def inspect_raster(path: Path) -> dict[str, object]:
    row: dict[str, object] = {
        "path": relative(path),
        "file_MB": round(path.stat().st_size / 1024 / 1024, 3),
        "sha256": sha256(path),
    }
    try:
        with Image.open(path) as image:
            dpi = image.info.get("dpi", (None, None))
            if not isinstance(dpi, tuple):
                dpi = (dpi, dpi)
            row.update({
                "open_ok": True,
                "format": image.format or path.suffix.lstrip(".").upper(),
                "pixel_width": image.width,
                "pixel_height": image.height,
                "dpi_x": round(float(dpi[0]), 2) if dpi[0] else None,
                "dpi_y": round(float(dpi[1]), 2) if len(dpi) > 1 and dpi[1] else None,
                "color_mode": image.mode,
                "error": "",
            })
    except Exception as exc:  # pragma: no cover - only used for corrupted files
        row.update({
            "open_ok": False,
            "format": "",
            "pixel_width": None,
            "pixel_height": None,
            "dpi_x": None,
            "dpi_y": None,
            "color_mode": "",
            "error": str(exc),
        })
    return row


def build_figure_inventory(
    assignments: pd.DataFrame,
    legends: dict[int, dict[str, str]],
    cited: set[int],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    summary_rows: list[dict[str, object]] = []
    pdf_paths: set[Path] = set()
    raster_paths: set[Path] = set()

    for _, assignment in assignments.iterrows():
        match = FIGURE_RE.match(str(assignment["item"]))
        if not match:
            continue
        number = int(match.group(1))
        raw_parts = [part.strip() for part in str(assignment["source_path"]).split(";") if part.strip()]
        missing: list[str] = []
        alternatives: list[str] = []
        resolved: list[Path] = []
        contains_directory = False
        for raw_part in raw_parts:
            path = ROOT / raw_part.rstrip("/")
            if path.is_dir():
                contains_directory = True
            candidates = art_files_in_path(path)
            if candidates:
                resolved.extend(candidates)
                pdf_paths.update(candidate for candidate in candidates if candidate.suffix.lower() == ".pdf")
                raster_paths.update(candidate for candidate in candidates if candidate.suffix.lower() != ".pdf")
            else:
                missing.append(raw_part)
                alternatives.extend(relative(path) for path in alternative_matches(raw_part))

        finals = final_candidates(number)
        pdf_paths.update(finals)
        if missing:
            source_status = "MISSING_OR_STALE_SOURCE_PATH"
        elif contains_directory:
            source_status = "NEEDS_PANEL_SELECTION"
        elif len(resolved) == 1:
            source_status = "SINGLE_SOURCE_READY"
        else:
            source_status = "EXPLICIT_SOURCES_READY"

        legend_status = "PRESENT" if number in legends else "MISSING"
        final_status = "FOUND" if finals else "NOT_ASSEMBLED"
        if missing:
            overall = "SOURCE_GAP"
        elif legend_status == "MISSING":
            overall = "LEGEND_GAP"
        elif not finals:
            overall = "NEEDS_ASSEMBLY"
        else:
            overall = "TECHNICAL_REVIEW_REQUIRED"

        summary_rows.append({
            "figure": f"Figure S{number}",
            "number": number,
            "cited_in_manuscript_set": number in cited,
            "assignment_kind": assignment["panel"],
            "source_path": assignment["source_path"],
            "declared_segments": len(raw_parts),
            "resolved_art_count": len(set(resolved)),
            "resolved_pdf_count": len({path for path in resolved if path.suffix.lower() == '.pdf'}),
            "resolved_raster_count": len({path for path in resolved if path.suffix.lower() != '.pdf'}),
            "missing_paths": "; ".join(missing),
            "alternative_matches": "; ".join(sorted(set(alternatives))),
            "source_status": source_status,
            "legend_status": legend_status,
            "legend_file": legends.get(number, {}).get("file", ""),
            "final_pdf_count": len(finals),
            "final_pdf_candidates": "; ".join(relative(path) for path in finals),
            "final_status": final_status,
            "overall": overall,
            "message": assignment["manuscript_message"],
            "evidence_status": assignment["evidence_status"],
            "prototype": assignment["published_visual_prototype"],
        })

    pdf_rows = [inspect_pdf(path) for path in sorted(pdf_paths)]
    raster_rows = [inspect_raster(path) for path in sorted(raster_paths)]
    return (
        pd.DataFrame(summary_rows).sort_values("number"),
        pd.DataFrame(pdf_rows).sort_values("path") if pdf_rows else pd.DataFrame(),
        pd.DataFrame(raster_rows).sort_values("path") if raster_rows else pd.DataFrame(),
    )


def write_report(
    figures: pd.DataFrame,
    pdfs: pd.DataFrame,
    rasters: pd.DataFrame,
    cited_figures: set[int],
    legends: dict[int, dict[str, str]],
    cited_tables: set[int],
    tables: dict[int, dict[str, str]],
) -> None:
    missing_source = figures.loc[figures.overall == "SOURCE_GAP", "figure"].tolist()
    missing_legend = figures.loc[figures.legend_status == "MISSING", "figure"].tolist()
    unassembled = figures.loc[figures.final_status == "NOT_ASSEMBLED", "figure"].tolist()
    directory_selection = figures.loc[
        figures.source_status == "NEEDS_PANEL_SELECTION", "figure"
    ].tolist()
    candidate_font_actions = []
    tiny_text_actions = []
    overflow_actions = []
    if not pdfs.empty:
        candidate_font_actions = pdfs.loc[~pdfs.all_fonts_embedded, "path"].tolist()
        tiny_text_actions = pdfs.loc[pdfs.min_text_pt.notna() & (pdfs.min_text_pt < 6), "path"].tolist()
        overflow_actions = pdfs.loc[pdfs.text_spans_outside.fillna(0) > 0, "path"].tolist()

    table_headings = set(tables)
    missing_cited_tables = sorted(cited_tables - table_headings)
    uncited_table_sections = sorted(table_headings - cited_tables)
    table_number_gaps = (
        sorted(set(range(1, max(table_headings) + 1)) - table_headings)
        if table_headings else []
    )

    lines = [
        "# Wave 23: JTM supplementary asset inventory",
        "",
        "## Executive outcome",
        "",
        f"The frozen architecture assigns {len(figures)} supplementary figures (S1–S22). "
        f"No submission-ready Figure S-numbered composite PDF is currently present ({len(unassembled)}/{len(figures)} not assembled).",
        "",
        f"Only {len(legends)}/22 supplementary legends are written: "
        f"{', '.join(f'S{number}' for number in sorted(legends)) or 'none'}. "
        f"The genuine legend gap is therefore {len(missing_legend)} figures.",
        "",
        f"Source-path reconciliation found {len(missing_source)} assignment rows with stale or missing paths "
        f"and {len(directory_selection)} directory-level rows that still require an explicit frozen panel list.",
        "",
        "## Figure-by-figure status",
        "",
        "| Figure | Cited | Source assets (PDF/raster) | Source | Legend | Final file | Overall |",
        "|---|---:|---:|---|---|---|---|",
    ]
    for _, row in figures.iterrows():
        lines.append(
            f"| {row.figure} | {'yes' if row.cited_in_manuscript_set else 'no'} | "
            f"{int(row.resolved_art_count)} ({int(row.resolved_pdf_count)}/{int(row.resolved_raster_count)}) | "
            f"{row.source_status} | {row.legend_status} | "
            f"{row.final_status} | {row.overall} |"
        )

    lines.extend([
        "",
        "## Real gaps that must be closed before assembly",
        "",
        f"- Stale/missing source assignments ({len(missing_source)}): "
        f"{', '.join(missing_source) if missing_source else 'none'}.",
        f"- Missing legends ({len(missing_legend)}): "
        f"{', '.join(missing_legend) if missing_legend else 'none'}.",
        f"- Directory-level source selections not yet frozen ({len(directory_selection)}): "
        f"{', '.join(directory_selection) if directory_selection else 'none'}.",
        f"- Submission composites absent ({len(unassembled)}): all S1–S22 must be assembled or intentionally consolidated.",
        "",
        "## Candidate-PDF engineering warnings",
        "",
        f"- Candidate PDFs inspected: {len(pdfs)}.",
        f"- Raster-only source panels inspected: {len(rasters)}.",
        f"- PDFs with unembedded fonts: {len(candidate_font_actions)}.",
        f"- PDFs with extracted text below 6 pt before any assembly scaling: {len(tiny_text_actions)}.",
        f"- PDFs with text spans outside their page boxes: {len(overflow_actions)}.",
        "",
        "These are source-panel warnings, not automatic scientific exclusions. Final assembly must use explicit millimetre dimensions, preserve aspect ratio, keep panel labels outside data regions and embed all fonts.",
        "",
        "## Supplementary-table continuity",
        "",
        f"- Table sections present: {', '.join(f'S{number}' for number in sorted(table_headings)) or 'none'}.",
        f"- Table IDs cited in manuscript files: {', '.join(f'S{number}' for number in sorted(cited_tables)) or 'none'}.",
        f"- Cited table IDs without a section: {', '.join(f'S{number}' for number in missing_cited_tables) or 'none'}.",
        f"- Existing but uncited table sections: {', '.join(f'S{number}' for number in uncited_table_sections) or 'none'}.",
        f"- Numbering gaps below the current maximum: {', '.join(f'S{number}' for number in table_number_gaps) or 'none'}.",
        "",
        "The current S1/S4/S6/S10 headings are not submission-contiguous. Unless missing S2–S3, S5 and S7–S9 tables are still planned, the existing four tables should be renumbered consecutively and every in-text citation updated together.",
        "",
        "## Recommended packaging decision",
        "",
        "Use one combined, bookmarked Supplementary Material PDF containing supplementary methods, complete legends and Figures S1–S22, with data-heavy tables supplied separately as XLSX/TSV where useful. Current JTM articles commonly expose supplementary figures as one combined supplementary material file, while Springer requires figure files to remain separate from the main manuscript during submission. This is a packaging convention, not a reason to alter any scientific result.",
        "",
        "## Next production order",
        "",
        "1. Repair stale source mappings and freeze exact panel lists for every directory-level row.",
        "2. Write complete legends S1–S19 before graphic assembly, so panel letters and order are locked once.",
        "3. Assemble S1–S22 using published plot grammars already registered in `figure_assignment.tsv`; do not invent new chart types or palettes.",
        "4. Run the same embedded-font, page-boundary, minimum-text and file-size audit used for the main figures.",
        "5. Renumber supplementary tables only after confirming whether the absent table IDs are intentional placeholders.",
        "",
        "## Machine-readable outputs",
        "",
        "- `results/jtm_supplementary_wave23/wave23_supplementary_figure_inventory.tsv`",
        "- `results/jtm_supplementary_wave23/wave23_supplementary_pdf_engineering.tsv`",
        "- `results/jtm_supplementary_wave23/wave23_supplementary_raster_engineering.tsv`",
        "- `results/jtm_supplementary_wave23/wave23_supplementary_summary.json`",
    ])
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    texts = manuscript_texts()
    cited_figures = cited_supplement_ids(texts, "Figure")
    cited_tables = cited_supplement_ids(texts, "Table")
    legends = supplementary_legends(texts)
    tables = supplementary_tables(texts)

    assignments = pd.read_csv(ASSIGNMENT, sep="\t")
    assignments = assignments.loc[assignments.location.eq("Supplement")].copy()
    figures, pdfs, rasters = build_figure_inventory(assignments, legends, cited_figures)
    figures.to_csv(
        RESULTS / "wave23_supplementary_figure_inventory.tsv", sep="\t", index=False
    )
    pdfs.to_csv(
        RESULTS / "wave23_supplementary_pdf_engineering.tsv", sep="\t", index=False
    )
    rasters.to_csv(
        RESULTS / "wave23_supplementary_raster_engineering.tsv", sep="\t", index=False
    )

    summary = {
        "supplementary_figures_assigned": int(len(figures)),
        "supplementary_figures_cited": sorted(cited_figures),
        "legends_present": sorted(legends),
        "legend_gap": figures.loc[figures.legend_status.eq("MISSING"), "number"].astype(int).tolist(),
        "source_gap": figures.loc[figures.overall.eq("SOURCE_GAP"), "number"].astype(int).tolist(),
        "directory_selection_needed": figures.loc[
            figures.source_status.eq("NEEDS_PANEL_SELECTION"), "number"
        ].astype(int).tolist(),
        "submission_composites_found": int(figures.final_pdf_count.sum()),
        "candidate_pdfs_inspected": int(len(pdfs)),
        "candidate_rasters_inspected": int(len(rasters)),
        "candidate_pdfs_unembedded_fonts": int((~pdfs.all_fonts_embedded).sum()) if not pdfs.empty else 0,
        "candidate_pdfs_min_text_below_6pt": int(
            (pdfs.min_text_pt.notna() & (pdfs.min_text_pt < 6)).sum()
        ) if not pdfs.empty else 0,
        "candidate_pdfs_text_overflow": int((pdfs.text_spans_outside.fillna(0) > 0).sum()) if not pdfs.empty else 0,
        "supplementary_table_sections": sorted(tables),
        "supplementary_table_citations": sorted(cited_tables),
        "missing_cited_table_sections": sorted(cited_tables - set(tables)),
        "uncited_table_sections": sorted(set(tables) - cited_tables),
    }
    (RESULTS / "wave23_supplementary_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    write_report(figures, pdfs, rasters, cited_figures, legends, cited_tables, tables)

    print(figures[[
        "figure", "resolved_art_count", "resolved_pdf_count", "resolved_raster_count",
        "source_status", "legend_status",
        "final_status", "overall",
    ]].to_string(index=False))
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(relative(REPORT))


if __name__ == "__main__":
    main()
