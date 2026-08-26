#!/usr/bin/env python3
"""Freeze the approved Wave74 six-main-figure bundle.

Figures 1 and 3--6 are copied byte-for-byte from the Wave65 positive-core
freeze. Figure 2 is copied byte-for-byte from the user-approved Wave73 clean
composition. No scientific panel is regenerated in this step.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "config/wave74_main_figure_release_lock.tsv"
OUT = ROOT / "figures/jtm_main_figures_wave74_clean_candidate"
RESULTS = ROOT / "results/wave74_main_figure_release"
REPORT = ROOT / "reports/190_wave74_main_figure_release.md"
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
PT_PER_MM = 72.0 / 25.4


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def audit_pdf(path: Path, figure: int) -> dict:
    document = fitz.open(path)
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
    out_of_bounds = [
        span for span in spans
        if span["bbox"][0] < -0.2 or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2 or span["bbox"][3] > rect.height + 0.2
    ]
    unembedded = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    narrative_tokens = (
        "No demonstrated gain over PCA5+Ridge",
        "Selected 113-workflow process: delta AUROC",
        "Brier score did not improve",
    )
    row = {
        "figure": figure,
        "page_count": document.page_count,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "dimension_pass": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.05 and abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.05,
        "panel_letters_present": all(re.search(rf"(?m)^\s*{letter}\s*$", text) for letter in "ABCDE"),
        "out_of_bounds_text_count": len(out_of_bounds),
        "unembedded_fonts": ";".join(unembedded),
        "minimum_text_pt": min((span["size"] for span in spans), default=0),
        "forbidden_marker_count": len(re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)),
        "figure2_removed_narrative_token_count": sum(token in text for token in narrative_tokens) if figure == 2 else 0,
        "pdf_sha256": sha256(path),
    }
    row["status"] = "PASS" if all((
        row["page_count"] == 1,
        row["dimension_pass"],
        row["panel_letters_present"],
        row["out_of_bounds_text_count"] == 0,
        row["unembedded_fonts"] == "",
        row["forbidden_marker_count"] == 0,
        row["figure2_removed_narrative_token_count"] == 0,
    )) else "FAIL"
    document.close()
    return row


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    lock = pd.read_csv(LOCK, sep="\t")
    hash_rows = []
    qc_rows = []
    review = fitz.open()
    for record in lock.itertuples(index=False):
        figure = int(record.figure)
        sources = {
            "pdf": ROOT / record.approved_source_pdf,
            "png": ROOT / record.approved_source_png,
            "tiff": ROOT / record.approved_source_tiff,
            "grayscale": ROOT / record.approved_grayscale,
        }
        destinations = {
            "pdf": OUT / f"Figure_{figure}_170x225mm_wave74_clean_v1.pdf",
            "png": OUT / f"Figure_{figure}_170x225mm_wave74_clean_v1.png",
            "tiff": OUT / f"Figure_{figure}_170x225mm_wave74_clean_v1.tiff",
            "grayscale": OUT / f"Figure_{figure}_wave74_clean_v1_grayscale_check.png",
        }
        for kind, source in sources.items():
            if not source.exists():
                raise FileNotFoundError(source)
            shutil.copy2(source, destinations[kind])
            identical = sha256(source) == sha256(destinations[kind])
            hash_rows.append({
                "figure": figure,
                "asset": kind,
                "source": str(source.relative_to(ROOT)),
                "source_sha256": sha256(source),
                "destination": str(destinations[kind].relative_to(ROOT)),
                "destination_sha256": sha256(destinations[kind]),
                "byte_identical": identical,
            })
            if not identical:
                raise RuntimeError(f"Copy hash mismatch: {source}")
        qc_rows.append(audit_pdf(destinations["pdf"], figure))
        source_pdf = fitz.open(destinations["pdf"])
        review.insert_pdf(source_pdf)
        source_pdf.close()

    review_path = OUT / "Main_Figures_1_to_6_wave74_clean_v1_review.pdf"
    if review_path.exists():
        review_path.unlink()
    review.save(review_path, garbage=4, deflate=True)
    review.close()

    hashes = pd.DataFrame(hash_rows)
    qc = pd.DataFrame(qc_rows)
    hashes.to_csv(RESULTS / "wave74_main_figure_hashes.tsv", sep="\t", index=False)
    qc.to_csv(RESULTS / "wave74_main_figure_qc.tsv", sep="\t", index=False)
    status = "PASS" if hashes.byte_identical.all() and qc.status.eq("PASS").all() else "FAIL"
    metadata = {
        "status": status,
        "release": "Wave74 six-main-figure clean freeze",
        "change_scope": "Figure 2 canvas composition only: redundant narrative strip removed; Figures 1 and 3-6 unchanged.",
        "statistics_changed": False,
        "palette_changed": False,
        "scientific_panels_changed": False,
        "panel_grammar_changed": False,
        "legend_changed": False,
        "figures": 6,
        "panels": 30,
        "byte_identity_checks": int(len(hashes)),
        "byte_identity_passed": int(hashes.byte_identical.sum()),
        "figure_qc_passed": int(qc.status.eq("PASS").sum()),
        "review_pdf": str(review_path.relative_to(ROOT)),
        "review_pdf_sha256": sha256(review_path),
        "lock": str(LOCK.relative_to(ROOT)),
    }
    write_text(RESULTS / "wave74_main_figure_metadata.json", json.dumps(metadata, indent=2, ensure_ascii=False))
    report = f"""# Wave74 main-figure release

## Result

**Status: {status}.** The approved clean Figure 2 was promoted into a new six-main-figure freeze. Figures 1 and 3–6 are byte-identical to the prior active freeze. Figure 2 is byte-identical to the user-approved Wave73 candidate.

## Locked scope

- Scientific statistics, palettes, panel grammars and legends changed: no.
- Figure 2 display change: the redundant two-line canvas narrative was removed; all five locked vector panels were retained and enlarged.
- Byte-identity checks: {int(hashes.byte_identical.sum())}/{len(hashes)} PASS.
- Figure PDF QC: {int(qc.status.eq('PASS').sum())}/{len(qc)} PASS.
- Review PDF: `{review_path.relative_to(ROOT)}`.
- Metadata: `results/wave74_main_figure_release/wave74_main_figure_metadata.json`.
"""
    write_text(REPORT, report)
    print(json.dumps(metadata, indent=2, ensure_ascii=False))
    if status != "PASS":
        raise RuntimeError(metadata)


if __name__ == "__main__":
    main()
