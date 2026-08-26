#!/usr/bin/env python3
"""Publish the complete S1-S23 supplementary-figure review PDF and source lock."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OLD_PDF = ROOT / "results/jtm_supplementary_wave28/final/Supplementary_Figures_S1-S22_complete.pdf"
OLD_LOCK = ROOT / "results/jtm_supplementary_wave28/wave28_upgraded_supplementary_panel_source_lock.tsv"
S23_PDF = ROOT / "figures/jtm_supplementary_wave51/Supplementary_Figure_S23_Core12_real_perturbation_GSEA.pdf"
OUT = ROOT / "results/jtm_supplementary_wave62"
FINAL = OUT / "final"
OUT_PDF = FINAL / "Supplementary_Figures_S1-S23_complete.pdf"
OUT_LOCK = OUT / "wave62_supplementary_panel_source_lock.tsv"
OUT_AUDIT = OUT / "wave62_supplementary_release_audit.tsv"
OUT_SUMMARY = OUT / "wave62_supplementary_release_summary.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def pdf_min_text_pt(path: Path) -> float | None:
    values: list[float] = []
    with fitz.open(path) as document:
        for page in document:
            for block in page.get_text("dict").get("blocks", []):
                for line in block.get("lines", []):
                    for span in line.get("spans", []):
                        if str(span.get("text", "")).strip():
                            values.append(float(span.get("size", 0)))
    return min(values) if values else None


def main() -> None:
    FINAL.mkdir(parents=True, exist_ok=True)
    for required in (OLD_PDF, OLD_LOCK, S23_PDF):
        if not required.exists():
            raise FileNotFoundError(required)

    with fitz.open() as combined:
        with fitz.open(OLD_PDF) as old_document:
            combined.insert_pdf(old_document)
        with fitz.open(S23_PDF) as s23_document:
            if len(s23_document) != 1:
                raise RuntimeError("Supplementary Figure S23 must be a one-page PDF")
            combined.insert_pdf(s23_document)
        combined.set_metadata(
            {
                "title": "Supplementary Figures S1-S23",
                "author": "Author information pending",
                "subject": "Wave62 complete supplementary-figure review release",
                "keywords": "chondrosarcoma; supplementary figures; Wave62",
            }
        )
        combined.save(OUT_PDF, garbage=4, deflate=True, clean=True)

    lock = pd.read_csv(OLD_LOCK, sep="\t")
    if set(lock["figure_number"].astype(int)) != set(range(1, 23)):
        raise RuntimeError("Wave28 source lock is not an exact S1-S22 registry")

    source_hash = sha256(S23_PDF)
    with fitz.open(S23_PDF) as s23:
        page = s23[0]
        width_mm = page.rect.width / 72 * 25.4
        height_mm = page.rect.height / 72 * 25.4

    new_row = {column: "" for column in lock.columns}
    new_row.update(
        {
            "figure": "Figure S23",
            "figure_number": 23,
            "panel": "A",
            "sheet": 1,
            "source_path": str(S23_PDF.relative_to(ROOT)),
            "source_page": 1,
            "source_page_count": 1,
            "panel_title": "Core12 enrichment after disease-matched real perturbation",
            "source_exists": True,
            "page_valid": True,
            "source_sha256": source_hash,
            "technical_warnings": "",
            "source_status": "READY",
            "scientific_role": "Complete six-contrast Core12 real-perturbation enrichment audit",
            "evidence_status": "Secondary negative/context-dependent perturbation audit",
            "published_visual_prototype": "Kim et al. three-tier Broad-GSEA grammar",
            "palette_rule": "Frozen Wave51 published-template colors",
            "upgrade_parent_source_path": str(S23_PDF.relative_to(ROOT)),
            "upgrade_parent_sha256": source_hash,
            "upgrade_type": "ADDED_WAVE51_S23",
            "upgrade_wave": "wave62",
            "upgraded_source_min_text_pt": pdf_min_text_pt(S23_PDF),
            "upgraded_source_width_mm": width_mm,
            "upgraded_source_height_mm": height_mm,
        }
    )
    lock = pd.concat([lock, pd.DataFrame([new_row], columns=lock.columns)], ignore_index=True)
    lock.to_csv(OUT_LOCK, sep="\t", index=False)

    with fitz.open(OUT_PDF) as release_pdf:
        page_count = len(release_pdf)
        last_width_mm = release_pdf[-1].rect.width / 72 * 25.4
        last_height_mm = release_pdf[-1].rect.height / 72 * 25.4

    checks = {
        "source_s1_s22_pdf_exists": OLD_PDF.exists(),
        "source_s23_pdf_exists": S23_PDF.exists(),
        "release_pdf_has_58_pages": page_count == 58,
        "source_lock_has_124_panel_rows": len(lock) == 124,
        "source_lock_has_exactly_s1_to_s23": set(lock["figure_number"].astype(int)) == set(range(1, 24)),
        "source_lock_has_23_figures": lock["figure_number"].astype(int).nunique() == 23,
        "s23_has_one_registered_panel": len(lock.loc[lock["figure_number"].astype(int).eq(23)]) == 1,
        "s23_panel_is_A": lock.loc[lock["figure_number"].astype(int).eq(23), "panel"].astype(str).tolist() == ["A"],
        "s23_release_width_is_170mm": abs(last_width_mm - 170.0) < 0.1,
        "s23_release_height_is_75mm": abs(last_height_mm - 75.0) < 0.1,
        "all_registered_sources_exist": bool(lock["source_exists"].astype(str).str.lower().eq("true").all()),
        "all_registered_pages_valid": bool(lock["page_valid"].astype(str).str.lower().eq("true").all()),
    }
    audit = pd.DataFrame([{"check": name, "pass": passed} for name, passed in checks.items()])
    audit.to_csv(OUT_AUDIT, sep="\t", index=False)
    summary = {
        "release": "wave62",
        "supplementary_figures": 23,
        "registered_panels": int(len(lock)),
        "review_pdf_pages": page_count,
        "s23_min_text_pt": pdf_min_text_pt(S23_PDF),
        "release_pdf_sha256": sha256(OUT_PDF),
        "source_lock_sha256": sha256(OUT_LOCK),
        "checks_passed": int(audit["pass"].sum()),
        "checks_total": int(len(audit)),
        "all_checks_pass": bool(audit["pass"].all()),
    }
    OUT_SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if not summary["all_checks_pass"]:
        failed = audit.loc[~audit["pass"], "check"].tolist()
        raise RuntimeError(f"Wave62 supplementary release failed: {failed}")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
