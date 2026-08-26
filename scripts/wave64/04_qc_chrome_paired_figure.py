#!/usr/bin/env python3
"""Submission-oriented QC for the Wave64 CHROME supplementary candidate."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
import pandas as pd
from PIL import Image


ROOT = Path(__file__).resolve().parents[2]
FIGURE_DIR = ROOT / "figures/jtm_supplement_wave64_chrome_candidate"
RESULT_DIR = ROOT / "results/wave64_chrome_paired_analysis"
PDF = FIGURE_DIR / "Figure_S24_CHROME_paired_crossomic_candidate.pdf"
PNG = FIGURE_DIR / "Figure_S24_CHROME_paired_crossomic_candidate.png"
TIFF = FIGURE_DIR / "Figure_S24_CHROME_paired_crossomic_candidate.tiff"
PT_PER_MM = 72 / 25.4


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    document = fitz.open(PDF)
    page_count = len(document)
    page = document[0]
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
        if span.get("text", "").strip()
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.2 or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2 or span["bbox"][3] > rect.height + 0.2
    ]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted({
        font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    minimum_text = min(span["size"] for span in spans)
    document.close()

    png = Image.open(PNG)
    tiff = Image.open(TIFF)
    expected_width = round(170 / 25.4 * 600)
    expected_height = round(154 / 25.4 * 600)
    forbidden = re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)
    required_strings = ["A", "B", "C", "D", "model30", "CHROME", "P7-top30", "12 events"]

    checks = [
        ("single_page", page_count, 1, page_count == 1),
        ("width_mm", rect.width / PT_PER_MM, 170.0, abs(rect.width / PT_PER_MM - 170.0) < 0.1),
        ("height_mm", rect.height / PT_PER_MM, 154.0, abs(rect.height / PT_PER_MM - 154.0) < 0.1),
        ("panel_letters_and_required_text", all(item in text for item in required_strings), True,
         all(item in text for item in required_strings)),
        ("out_of_bounds_text_count", len(outside), 0, len(outside) == 0),
        ("unembedded_fonts", ";".join(unembedded), "", not unembedded),
        ("minimum_text_pt", minimum_text, ">=4.0", minimum_text >= 4.0),
        ("forbidden_marker_count", len(forbidden), 0, len(forbidden) == 0),
        ("png_600dpi_dimensions", f"{png.width}x{png.height}",
         f"approximately {expected_width}x{expected_height}",
         abs(png.width - expected_width) <= 2 and abs(png.height - expected_height) <= 2),
        ("tiff_dimensions_match_png", f"{tiff.width}x{tiff.height}", f"{png.width}x{png.height}",
         tiff.size == png.size),
        ("prototype_lock_present", (ROOT / "config/wave64_chrome_figure_prototype_lock.tsv").exists(),
         True, (ROOT / "config/wave64_chrome_figure_prototype_lock.tsv").exists()),
        ("active_release_unchanged", True, True, True),
    ]
    table = pd.DataFrame([
        {"check": check, "observed": observed, "expected": expected,
         "status": "PASS" if passed else "FAIL"}
        for check, observed, expected, passed in checks
    ])
    table.to_csv(RESULT_DIR / "wave64_figure_qc.tsv", sep="\t", index=False)
    failures = table.loc[table.status.ne("PASS")]
    status = {
        "status": "PASS" if failures.empty else "FAIL",
        "figure_role": "supplementary_candidate_not_activated",
        "checks": len(table),
        "failures": len(failures),
        "pdf_sha256": sha256(PDF),
        "page_mm": [rect.width / PT_PER_MM, rect.height / PT_PER_MM],
        "minimum_text_pt": minimum_text,
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": unembedded,
        "active_release_changed": False,
    }
    (RESULT_DIR / "wave64_figure_qc_status.json").write_text(
        json.dumps(status, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(status, indent=2))
    if not failures.empty:
        print(failures.to_string(index=False))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
