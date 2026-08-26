#!/usr/bin/env python3
"""Append the registered Wave64 CHROME figure to the audited S1-S23 PDF."""

from __future__ import annotations

import hashlib
import json
import re
import shutil
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/jtm_supplementary_wave62/final/Supplementary_Figures_S1-S23_complete.pdf"
S24_DIR = ROOT / "figures/jtm_supplement_wave64_chrome_candidate"
S24 = S24_DIR / "Figure_S24_CHROME_paired_crossomic_candidate.pdf"
FINAL_FIGURE_DIR = ROOT / "figures/jtm_supplementary_wave64_final"
OUT = ROOT / "results/jtm_supplementary_wave64/final"
COMBINED = OUT / "Supplementary_Figures_S1-S24_complete.pdf"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def audit_page(page: fitz.Page, page_number: int) -> dict[str, object]:
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.2
        or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2
        or span["bbox"][3] > rect.height + 0.2
    ]
    unembedded = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    text = page.get_text()
    return {
        "page": page_number,
        "width_pt": rect.width,
        "height_pt": rect.height,
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "forbidden_marker_count": len(re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)),
        "minimum_text_pt": min((span["size"] for span in spans if span.get("text", "").strip()), default=float("nan")),
    }


def main() -> None:
    for source in [BASE, S24]:
        if not source.exists():
            raise FileNotFoundError(source)
    OUT.mkdir(parents=True, exist_ok=True)
    FINAL_FIGURE_DIR.mkdir(parents=True, exist_ok=True)

    standalone_sources = {
        S24: FINAL_FIGURE_DIR / "Supplementary_Figure_S24.pdf",
        S24_DIR / "Figure_S24_CHROME_paired_crossomic_candidate.png": FINAL_FIGURE_DIR / "Supplementary_Figure_S24.png",
        S24_DIR / "Figure_S24_CHROME_paired_crossomic_candidate.tiff": FINAL_FIGURE_DIR / "Supplementary_Figure_S24.tiff",
        S24_DIR / "Figure_S24_CHROME_paired_crossomic_grayscale_check.png": FINAL_FIGURE_DIR / "Supplementary_Figure_S24_grayscale_check.png",
    }
    copy_rows = []
    for source, target in standalone_sources.items():
        if not source.exists():
            raise FileNotFoundError(source)
        shutil.copy2(source, target)
        copy_rows.append({
            "source": str(source.relative_to(ROOT)),
            "destination": str(target.relative_to(ROOT)),
            "source_sha256": sha256(source),
            "destination_sha256": sha256(target),
            "byte_identical": sha256(source) == sha256(target),
        })

    base_doc = fitz.open(BASE)
    s24_doc = fitz.open(S24)
    if s24_doc.page_count != 1:
        raise RuntimeError(f"S24 must be one page, observed {s24_doc.page_count}")
    combined = fitz.open()
    combined.insert_pdf(base_doc)
    combined.insert_pdf(s24_doc)
    expected_pages = base_doc.page_count + 1
    source_s24_text = s24_doc[0].get_text()
    base_doc.close()
    s24_doc.close()
    combined.save(COMBINED, garbage=4, deflate=True)
    combined.close()

    check = fitz.open(COMBINED)
    page_rows = [audit_page(page, index + 1) for index, page in enumerate(check)]
    last_text_match = check[-1].get_text() == source_s24_text
    observed_pages = check.page_count
    check.close()
    page_qc = pd.DataFrame(page_rows)
    page_qc.to_csv(OUT / "wave64_supplementary_page_qc.tsv", sep="\t", index=False)
    pd.DataFrame(copy_rows).to_csv(OUT / "wave64_s24_source_manifest.tsv", sep="\t", index=False)

    pass_all = (
        observed_pages == expected_pages
        and last_text_match
        and all(row["byte_identical"] for row in copy_rows)
        and page_qc["out_of_bounds_text_count"].eq(0).all()
        and page_qc["unembedded_fonts"].fillna("").eq("").all()
        and page_qc["forbidden_marker_count"].eq(0).all()
    )
    metadata = {
        "status": "PASS" if pass_all else "FAIL",
        "base": str(BASE.relative_to(ROOT)),
        "base_pages": expected_pages - 1,
        "s24_source": str(S24.relative_to(ROOT)),
        "combined": str(COMBINED.relative_to(ROOT)),
        "combined_pages": observed_pages,
        "last_page_text_matches_s24": last_text_match,
        "combined_sha256": sha256(COMBINED),
        "statistics_refit": False,
        "plot_grammar_changed": False,
    }
    (OUT / "wave64_supplementary_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    if not pass_all:
        raise RuntimeError(metadata)
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
