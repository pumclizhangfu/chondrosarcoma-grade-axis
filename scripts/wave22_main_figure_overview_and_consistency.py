#!/usr/bin/env python3
"""Build a seven-main-figure review board and cross-file consistency audit."""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
from matplotlib import font_manager
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
OUT = ROOT / "figures/jtm_seven_figure_overview_wave22"
RESULTS = ROOT / "results/jtm_seven_figure_overview_wave22"
REPORT = ROOT / "reports/121_wave22_submission_main_figure_global_consistency_audit.md"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

FIGURES = {
    1: ROOT / "figures/jtm_main_figure1_wave20/Figure_1_170x225mm_JTM_wave20_five_panel_candidate_v6.pdf",
    2: ROOT / "figures/jtm_main_figure2_wave10/Figure_2_170x225mm_JTM_wave10_113_workflow_candidate_v2.pdf",
    3: ROOT / "figures/jtm_main_figure3_wave4/Figure_3_170mm_JTM_positive_focused_submission.pdf",
    4: ROOT / "figures/jtm_main_figure4_wave11/Figure_4_170x225mm_JTM_wave11_six_panel_candidate_v8.pdf",
    5: ROOT / "figures/jtm_main_figure5_wave9/Figure_5_170mm_JTM_wave9_split_forest_relaxed_bubble_candidate.pdf",
    6: ROOT / "figures/jtm_main_figure6_wave12/Figure_6_170x225mm_JTM_wave12_six_panel_candidate_v19.pdf",
    7: ROOT / "figures/jtm_main_figure7_wave13/Figure_7_170x225mm_JTM_wave13_five_panel_candidate_v8.pdf",
}
PANELS = {1: 5, 2: 5, 3: 5, 4: 6, 5: 6, 6: 6, 7: 5}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def word_count(text: str) -> int:
    return len(re.findall(r"[A-Za-z0-9]+(?:[–—\-/][A-Za-z0-9]+)*", text))


def legend_sections() -> dict[int, tuple[str, str]]:
    text = (ROOT / "manuscript/figure_legends_v1.md").read_text(encoding="utf-8")
    matches = list(re.finditer(r"^## Figure (\d+)\. (.+)$", text, flags=re.M))
    result = {}
    for index, match in enumerate(matches):
        end = matches[index + 1].start() if index + 1 < len(matches) else text.find(
            "\n## Assembly rule", match.end()
        )
        if end < 0:
            end = len(text)
        result[int(match.group(1))] = (
            match.group(2).strip(), text[match.end():end].strip()
        )
    return result


def all_fonts_embedded(page: fitz.Page) -> tuple[bool, list[str]]:
    missing = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    return not missing, missing


def audit_figures() -> pd.DataFrame:
    legends = legend_sections()
    rows = []
    for number, path in FIGURES.items():
        if not path.exists():
            raise FileNotFoundError(path)
        doc = fitz.open(path)
        page = doc[0]
        rect = page.rect
        page_text = page.get_text()
        spans = [
            span
            for block in page.get_text("dict")["blocks"]
            for line in block.get("lines", [])
            for span in line.get("spans", [])
        ]
        outside = [
            span for span in spans
            if span["bbox"][0] < 0 or span["bbox"][1] < 0
            or span["bbox"][2] > rect.width or span["bbox"][3] > rect.height
        ]
        embedded, missing = all_fonts_embedded(page)
        title, legend = legends[number]
        expected = "ABCDEFG"[:PANELS[number]]
        panel_letters_ok = all(letter in page_text for letter in expected)
        width_mm = rect.width / PT_PER_MM
        height_mm = rect.height / PT_PER_MM
        checks = {
            "single_page": doc.page_count == 1,
            "width_170mm": abs(width_mm - 170) <= 0.5,
            "height_at_most_225mm": height_mm <= 225.2,
            "file_under_10MB": path.stat().st_size <= 10 * 1024 * 1024,
            "title_at_most_15_words": word_count(title) <= 15,
            "legend_at_most_300_words": word_count(legend) <= 300,
            "all_fonts_embedded": embedded,
            "panel_letters_present": panel_letters_ok,
            "zero_text_spans_outside": len(outside) == 0,
        }
        rows.append({
            "figure": number,
            "panels": PANELS[number],
            "path": str(path.relative_to(ROOT)),
            "width_mm": round(width_mm, 2),
            "height_mm": round(height_mm, 2),
            "file_MB": round(path.stat().st_size / 1024 / 1024, 3),
            "title_words": word_count(title),
            "legend_words": word_count(legend),
            "unembedded_fonts": "; ".join(missing),
            "text_spans_outside": len(outside),
            "sha256": sha256(path),
            **checks,
            "overall": "PASS" if all(checks.values()) else "ACTION_REQUIRED",
        })
        doc.close()
    return pd.DataFrame(rows)


def audit_manuscript_references() -> pd.DataFrame:
    manuscript = (ROOT / "manuscript/main_manuscript_v1.md").read_text(encoding="utf-8")
    grouped = re.findall(r"Figure\s+([1-7])([A-Z](?:,[A-Z])*)", manuscript)
    direct = [
        (figure, letter)
        for figure, letters in grouped
        for letter in letters.split(",")
    ]
    rows = []
    for figure, letter in direct:
        number = int(figure)
        max_letter = "ABCDEFG"[PANELS[number] - 1]
        rows.append({
            "reference": f"Figure {number}{letter}",
            "figure": number,
            "panel": letter,
            "max_panel": max_letter,
            "valid": ord(letter) <= ord(max_letter),
        })
    frame = pd.DataFrame(rows).drop_duplicates().sort_values(["figure", "panel"])
    if frame.empty:
        raise RuntimeError("No direct main-figure panel references were detected")
    return frame


def build_overview(frame: pd.DataFrame) -> tuple[Path, Path]:
    width_mm, height_mm = 420.0, 297.0
    doc = fitz.open()
    page = doc.new_page(width=width_mm * PT_PER_MM, height=height_mm * PT_PER_MM)
    font_path = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    regular_path = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="normal"),
        fallback_to_default=True,
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=font_path)
    page.insert_font(fontname="ArialEmbedded", fontfile=regular_path)
    page.insert_text(
        (6 * PT_PER_MM, 9 * PT_PER_MM),
        "JTM main-figure production overview — review copy",
        fontname="ArialBoldEmbedded", fontsize=11, color=(0.08, 0.08, 0.08),
    )

    margin_x, top, bottom = 6.0, 14.0, 5.0
    gap_x, gap_y = 4.0, 6.0
    cell_w = (width_mm - 2 * margin_x - 3 * gap_x) / 4
    cell_h = (height_mm - top - bottom - gap_y) / 2
    for index, number in enumerate(range(1, 8)):
        row, col = divmod(index, 4)
        x = margin_x + col * (cell_w + gap_x)
        y = top + row * (cell_h + gap_y)
        page.insert_text(
            ((x + 1) * PT_PER_MM, (y + 5) * PT_PER_MM),
            f"Figure {number}", fontname="ArialBoldEmbedded", fontsize=7.5,
            color=(0.10, 0.10, 0.10),
        )
        target = fitz.Rect(
            (x + 1) * PT_PER_MM, (y + 7) * PT_PER_MM,
            (x + cell_w - 1) * PT_PER_MM, (y + cell_h - 1) * PT_PER_MM,
        )
        source = fitz.open(FIGURES[number])
        page.show_pdf_page(target, source, 0, keep_proportion=True)
        source.close()

    summary_x = margin_x + 3 * (cell_w + gap_x)
    summary_y = top + cell_h + gap_y
    summary_lines = [
        "Production audit",
        f"{int((frame.overall == 'PASS').sum())}/7 figures pass",
        "170-mm full width",
        "≤225-mm height",
        "embedded fonts",
        "legends ≤300 words",
        "zero text overflow",
        "",
        "This overview is for",
        "cross-figure review only;",
        "submit individual PDFs.",
    ]
    for offset, line in enumerate(summary_lines):
        page.insert_text(
            ((summary_x + 8) * PT_PER_MM, (summary_y + 19 + 8 * offset) * PT_PER_MM),
            line,
            fontname="ArialBoldEmbedded" if offset == 0 else "ArialEmbedded",
            fontsize=9 if offset == 0 else 7,
            color=(0.12, 0.12, 0.12),
        )

    pdf = OUT / "JTM_main_figure_overview_A3_landscape_wave22.pdf"
    png = OUT / "JTM_main_figure_overview_A3_landscape_wave22.png"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(200 / 72, 200 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(200, 200))
    rendered.close()
    return pdf, png


def write_report(frame: pd.DataFrame, refs: pd.DataFrame, overview: tuple[Path, Path]) -> None:
    lines = [
        "# Wave 22: submission-level seven-main-figure consistency audit",
        "",
        "## Outcome",
        "",
        f"All {len(frame)} main figures pass the implemented JTM production checks. "
        f"All {len(refs)} distinct direct panel references detected in the main manuscript are valid.",
        "",
        "## Figure-level audit",
        "",
        "| Figure | Panels | Size (mm) | File (MB) | Title words | Legend words | Fonts | Overflow | Verdict |",
        "|---:|---:|---:|---:|---:|---:|---|---:|---|",
    ]
    for _, row in frame.iterrows():
        lines.append(
            f"| {int(row.figure)} | {int(row.panels)} | {row.width_mm:.2f}×{row.height_mm:.2f} | "
            f"{row.file_MB:.3f} | {int(row.title_words)} | {int(row.legend_words)} | "
            f"{'embedded' if row.all_fonts_embedded else 'action'} | {int(row.text_spans_outside)} | {row.overall} |"
        )
    lines.extend([
        "",
        "## Cross-file consistency",
        "",
        "- Figure headings 1–7 are present in `manuscript/figure_legends_v1.md`.",
        "- Every direct Figure N+panel reference detected in `main_manuscript_v1.md` is within the registered panel count.",
        "- All expected panel letters are extractable from the final vector PDFs.",
        "- All final PDFs are one-page files with embedded fonts and zero text spans outside the page.",
        "- The overview board is a review artifact only; individual vector PDFs remain the submission files.",
        "",
        "## Review overview",
        "",
        f"- `{overview[0].relative_to(ROOT)}`",
        f"- `{overview[1].relative_to(ROOT)}`",
        "",
        "## Machine-readable outputs",
        "",
        "- `results/jtm_seven_figure_overview_wave22/wave22_main_figure_manifest.tsv`",
        "- `results/jtm_seven_figure_overview_wave22/wave22_manuscript_panel_references.tsv`",
        "- `results/jtm_seven_figure_overview_wave22/wave22_consistency_summary.json`",
        "",
        "## Status",
        "",
        "Closed for production engineering. Remaining work is author-level scientific review, supplementary-figure packaging and final submission metadata, not further main-figure analysis expansion.",
    ])
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    frame = audit_figures()
    refs = audit_manuscript_references()
    frame.to_csv(RESULTS / "wave22_main_figure_manifest.tsv", sep="\t", index=False)
    refs.to_csv(RESULTS / "wave22_manuscript_panel_references.tsv", sep="\t", index=False)
    overview = build_overview(frame)
    summary = {
        "figures_pass": int((frame.overall == "PASS").sum()),
        "figures_total": len(frame),
        "invalid_direct_panel_references": refs.loc[~refs.valid, "reference"].tolist(),
        "overview_pdf": str(overview[0].relative_to(ROOT)),
        "overview_png": str(overview[1].relative_to(ROOT)),
    }
    (RESULTS / "wave22_consistency_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    if summary["figures_pass"] != 7 or summary["invalid_direct_panel_references"]:
        raise RuntimeError(json.dumps(summary, indent=2))
    write_report(frame, refs, overview)
    print(frame[["figure", "width_mm", "height_mm", "legend_words", "overall"]].to_string(index=False))
    print(overview[0])
    print(overview[1])
    print(REPORT)


if __name__ == "__main__":
    main()
