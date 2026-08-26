#!/usr/bin/env python3
"""Build a nonactivated Figure 3 candidate replacing the redundant confusion matrix."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import re
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave64_figure3_mplcache")

import fitz
import pandas as pd
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/jtm_main_figure3_wave64_chrome_candidate"
RESULT = ROOT / "results/wave64_chrome_paired_analysis"
LOCK = ROOT / "config/wave64_figure3_chrome_candidate_lock.tsv"
PT_PER_MM = 72 / 25.4


def load_wave63_module():
    path = ROOT / "scripts/wave63/03_reassemble_main_figures_evidence_hierarchy.py"
    spec = importlib.util.spec_from_file_location("wave63_figure_hierarchy", path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Cannot load Wave63 figure hierarchy module")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    base = load_wave63_module()
    OUT.mkdir(parents=True, exist_ok=True)
    panels = base.source_map(3)
    panels["C"] = (
        ROOT / "figures/jtm_supplement_wave64_chrome_candidate/panels/"
        "Figure_3C_model30_CHROME_scatter_main_candidate.pdf"
    )
    slots = {
        "A": (5, 4, 76, 65), "B": (86, 4, 79, 65),
        "C": (5, 73, 76, 52), "D": (86, 77, 79, 48), "E": (5, 133, 160, 76),
    }
    letters = {"A": (1.5, 8), "B": (82.5, 8), "C": (1.5, 77), "D": (82.5, 81), "E": (1.5, 137)}
    document = fitz.open()
    page = document.new_page(width=170 * PT_PER_MM, height=225 * PT_PER_MM)
    regular = base.add_font(page, "W64F3", "normal")
    bold = base.add_font(page, "W64F3", "bold")
    layout_rows = []
    for panel, slot in slots.items():
        row = {
            "figure": 3,
            "panel": panel,
            "source_pdf": str(panels[panel].relative_to(ROOT)),
            "wave64_change": "confusion_matrix_replaced_by_paired_CHROME" if panel == "C" else "retained_unchanged",
        }
        row.update(base.place_pdf(page, panels[panel], slot))
        layout_rows.append(row)
        base.add_letter(page, panel, *letters[panel], bold)
    base.add_badge(page, 88, 72, 34, "POST-HOC SENSITIVITY", bold, base.PALE_BLUE, base.NAVY)
    page.insert_text(
        (7 * PT_PER_MM, 71.1 * PT_PER_MM),
        "Frozen threshold: sensitivity 0.278 | specificity 0.897",
        fontsize=4.15,
        fontname=regular,
        color=base.MUTED,
        overlay=True,
    )

    pdf = OUT / "Figure_3_170x225mm_JTM_wave64_CHROME_candidate_v2.pdf"
    document.save(pdf, garbage=4, deflate=True)
    document.close()

    rendered = fitz.open(pdf)
    pix300 = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image300 = Image.frombytes("RGB", (pix300.width, pix300.height), pix300.samples)
    png = pdf.with_suffix(".png")
    image300.save(png, dpi=(300, 300))
    ImageOps.grayscale(image300).save(
        OUT / "Figure_3_wave64_CHROME_candidate_grayscale_check.png", dpi=(300, 300)
    )
    pix600 = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    image600 = Image.frombytes("RGB", (pix600.width, pix600.height), pix600.samples)
    tiff = pdf.with_suffix(".tiff")
    image600.save(tiff, compression="tiff_lzw", dpi=(600, 600))

    page = rendered[0]
    rect = page.rect
    spans = [
        span for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", []) for span in line.get("spans", [])
        if span.get("text", "").strip()
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.2 or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2 or span["bbox"][3] > rect.height + 0.2
    ]
    text = page.get_text()
    unembedded = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    minimum_text = min(span["size"] for span in spans)
    rendered.close()
    forbidden = re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)

    qc = {
        "status": "PASS" if (
            all(letter in text for letter in "ABCDE")
            and not outside and not unembedded and minimum_text >= 3.8 and not forbidden
        ) else "FAIL",
        "single_page": True,
        "page_mm": [rect.width / PT_PER_MM, rect.height / PT_PER_MM],
        "panel_letters_present": all(letter in text for letter in "ABCDE"),
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": unembedded,
        "minimum_text_pt": minimum_text,
        "forbidden_marker_count": len(forbidden),
        "active_release_changed": False,
        "pdf_sha256": sha256(pdf),
    }
    pd.DataFrame(layout_rows).to_csv(
        RESULT / "wave64_figure3_candidate_layout_manifest.tsv", sep="\t", index=False
    )
    (RESULT / "wave64_figure3_candidate_qc.json").write_text(
        json.dumps(qc, indent=2) + "\n", encoding="utf-8"
    )
    metadata = {
        "status": "CANDIDATE_NOT_ACTIVATED",
        "figure": str(pdf.relative_to(ROOT)),
        "prototype_lock": str(LOCK.relative_to(ROOT)),
        "replacement": "Figure 3C confusion matrix -> paired model30-CHROME scatter",
        "statistics_refit_during_assembly": False,
        "active_release_changed": False,
        "qc": qc["status"],
    }
    (RESULT / "wave64_figure3_candidate_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(metadata, indent=2))
    if qc["status"] != "PASS":
        raise SystemExit(json.dumps(qc, indent=2))


if __name__ == "__main__":
    main()
