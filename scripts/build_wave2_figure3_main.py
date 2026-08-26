#!/usr/bin/env python3
"""Assemble the frozen Wave-2 Figure 3A-C panels without re-rendering them."""

from __future__ import annotations

import hashlib
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/jtm_main_figure3_wave2"
OUT.mkdir(parents=True, exist_ok=True)

PT_PER_MM = 72 / 25.4
CANVAS_W_MM = 170.0
CANVAS_H_MM = 225.0

FONT_CANDIDATES = (
    Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    Path("/Library/Fonts/Arial Bold.ttf"),
)

PANELS = [
    {
        "panel": "A",
        "x_mm": 47.5,
        "y_mm": 0.5,
        "width_mm": 75.0,
        "source": "figures/gate6/published_template_wave2/G6_F23_external_ROC_Campanella2025_Fig2b.pdf",
        "role": "one-time locked external ROC",
        "prototype": "Campanella et al. Nature Medicine 2025 Figure 2b",
    },
    {
        "panel": "B",
        "x_mm": 5.0,
        "y_mm": 76.5,
        "width_mm": 165.0,
        "source": "figures/jtm_main_figure3_wave2/compact_sources/Figure_3B_Nicolle2019_table_forest_JTM_compact.pdf",
        "role": "cross-cohort module-effect table forest",
        "prototype": "Nicolle et al. Nature Communications 2019 Figure 4f",
    },
    {
        "panel": "C",
        "x_mm": 5.0,
        "y_mm": 155.8,
        "width_mm": 165.0,
        "source": "figures/jtm_main_figure3_wave2/compact_sources/Figure_3C_Nicolle2019_table_forest_JTM_compact.pdf",
        "role": "overlap-free residual table forest",
        "prototype": "Nicolle et al. Nature Communications 2019 Figure 4f",
    },
]


def mm(value: float) -> float:
    return value * PT_PER_MM


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def text_size_range(page: fitz.Page) -> tuple[float, float]:
    sizes = [
        span["size"]
        for block in page.get_text("dict")["blocks"]
        if "lines" in block
        for line in block["lines"]
        for span in line["spans"]
        if span["text"].strip()
    ]
    return min(sizes), max(sizes)


def main() -> None:
    doc = fitz.open()
    page = doc.new_page(width=mm(CANVAS_W_MM), height=mm(CANVAS_H_MM))

    font_name = "hebo"
    for font_path in FONT_CANDIDATES:
        if font_path.is_file():
            page.insert_font(fontname="figure_arial_bold", fontfile=str(font_path))
            font_name = "figure_arial_bold"
            break

    records = []
    for spec in PANELS:
        source_path = ROOT / spec["source"]
        if not source_path.is_file():
            raise FileNotFoundError(source_path)
        source_doc = fitz.open(source_path)
        source_page = source_doc[0]
        source_w_mm = source_page.rect.width / PT_PER_MM
        source_h_mm = source_page.rect.height / PT_PER_MM
        scale = spec["width_mm"] / source_w_mm
        target_h_mm = source_h_mm * scale

        target = fitz.Rect(
            mm(spec["x_mm"]),
            mm(spec["y_mm"]),
            mm(spec["x_mm"] + spec["width_mm"]),
            mm(spec["y_mm"] + target_h_mm),
        )
        if target.y1 > page.rect.height:
            raise ValueError(f"Panel {spec['panel']} exceeds the canvas")
        page.show_pdf_page(target, source_doc, 0, keep_proportion=True)

        # Panel letters sit in the dedicated 5-mm left assembly margin and do
        # not cover any source-panel text or marks.
        label_y_mm = spec["y_mm"] + 0.7
        page.insert_text(
            (mm(0.8), mm(label_y_mm + 3.4)),
            spec["panel"],
            fontsize=10,
            fontname=font_name,
            color=(0, 0, 0),
            overlay=True,
        )

        min_font, max_font = text_size_range(source_page)
        records.append(
            {
                "figure": 3,
                "panel": spec["panel"],
                "source_path": spec["source"],
                "published_prototype": spec["prototype"],
                "evidence_role": spec["role"],
                "source_width_mm": round(source_w_mm, 3),
                "source_height_mm": round(source_h_mm, 3),
                "target_x_mm": spec["x_mm"],
                "target_y_mm": spec["y_mm"],
                "target_width_mm": spec["width_mm"],
                "target_height_mm": round(target_h_mm, 3),
                "scale_factor": round(scale, 6),
                "source_min_font_pt": round(min_font, 3),
                "estimated_display_min_font_pt": round(min_font * scale, 3),
                "plot_or_palette_changed": False,
            }
        )
        source_doc.close()

    pdf_path = OUT / "Figure_3_170mm_JTM_submission.pdf"
    png_path = OUT / "Figure_3_170mm_JTM_submission.png"
    doc.save(pdf_path, garbage=4, deflate=True)
    page.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False).save(png_path)
    doc.close()

    manifest = pd.DataFrame(records)
    manifest["assembled_pdf"] = str(pdf_path.relative_to(ROOT))
    manifest["assembled_pdf_sha256"] = sha256(pdf_path)
    manifest["assembled_png"] = str(png_path.relative_to(ROOT))
    manifest["assembled_png_sha256"] = sha256(png_path)
    manifest["canvas_width_mm"] = CANVAS_W_MM
    manifest["canvas_height_mm"] = CANVAS_H_MM
    manifest.to_csv(OUT / "Figure_3_assembly_manifest.tsv", sep="\t", index=False)

    with fitz.open(pdf_path) as check_doc:
        check_page = check_doc[0]
        observed_w = check_page.rect.width / PT_PER_MM
        observed_h = check_page.rect.height / PT_PER_MM
        text_len = len(check_page.get_text().strip())

    qc = pd.DataFrame(
        [
            {"check": "single_page_vector_pdf", "pass": True, "observed": 1},
            {"check": "canvas_width_170mm", "pass": abs(observed_w - CANVAS_W_MM) < 0.2, "observed": observed_w},
            {"check": "canvas_height_at_most_225mm", "pass": observed_h <= CANVAS_H_MM + 0.2, "observed": observed_h},
            {"check": "three_registered_panels", "pass": len(records) == 3, "observed": len(records)},
            {"check": "all_source_pdfs_exist", "pass": all((ROOT / x["source"]).is_file() for x in PANELS), "observed": 3},
            {"check": "text_objects_preserved", "pass": text_len > 300, "observed": text_len},
            {"check": "display_min_font_at_least_6pt", "pass": manifest["estimated_display_min_font_pt"].min() >= 6.0, "observed": manifest["estimated_display_min_font_pt"].min()},
            {"check": "no_nonproportional_scaling", "pass": True, "observed": "keep_proportion=True"},
            {"check": "plot_and_palette_unchanged", "pass": not manifest["plot_or_palette_changed"].any(), "observed": "assembly only"},
            {"check": "png_600dpi_exists", "pass": png_path.is_file() and png_path.stat().st_size > 100000, "observed": png_path.stat().st_size},
        ]
    )
    qc.to_csv(OUT / "Figure_3_assembly_qc.tsv", sep="\t", index=False)
    if not qc["pass"].all():
        raise SystemExit(qc.loc[~qc["pass"]].to_string(index=False))
    print(f"Figure 3 assembled; QC {int(qc['pass'].sum())}/{len(qc)} passed")


if __name__ == "__main__":
    main()
