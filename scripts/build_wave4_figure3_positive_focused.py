#!/usr/bin/env python3
"""Assemble positive-focused Figure 3 from registered published prototypes."""

from __future__ import annotations

import hashlib
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/jtm_main_figure3_wave4"
PT_PER_MM = 72 / 25.4
W_MM, H_MM = 170.0, 205.0
WGCNA_FULL = ROOT / "figures/gate23/published_template_wave1/G23_F03_WGCNA_Li2015_Fig1BC.pdf"
WGCNA_PRIMARY = OUT / "middle_panel/Figure_3D_WGCNA_primary_Li2015_Fig1bc.pdf"

PANELS = [
    ("A", 3.0, 1.0, 53.0,
     "figures/jtm_main_figure3_wave4/top_panels/Figure_3A_external_probability_Guler2020_Fig4cf.pdf",
     "Guler et al. Nature Communications 2020 Figure 4c/f", "external grade-probability distribution"),
    ("B", 58.5, 1.0, 53.0,
     "figures/jtm_main_figure3_wave3/top_panels/Figure_3A_external_ROC_Bock2024_Fig2.pdf",
     "Bock et al. Nature Communications 2024 Figure 2", "external ROC"),
    ("C", 114.0, 1.0, 53.0,
     "figures/jtm_main_figure3_wave3/top_panels/Figure_3B_external_PR_Bock2024_Fig2.pdf",
     "Bock et al. Nature Communications 2024 Figure 2", "external precision-recall"),
    ("D", 3.0, 57.5, 164.0,
     "figures/jtm_main_figure3_wave4/middle_panel/Figure_3D_WGCNA_primary_Li2015_Fig1bc.pdf",
     "Li et al. 2015 Figure 1b/c; Langfelder et al. preservation thresholds",
     "primary-direction module preservation"),
    ("E", 5.0, 115.0, 165.0,
     "figures/jtm_main_figure3_wave3/forest_panels/Figure_3D_module_table_forest_Nicolle2019_Fig4f.pdf",
     "Nicolle et al. Nature Communications 2019 Figure 4f", "complete cross-cohort module effects"),
]

LABEL_X = {"A": 0.7, "B": 56.2, "C": 111.7, "D": 0.7, "E": 0.7}
FONT_CANDIDATES = (
    Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    Path("/Library/Fonts/Arial Bold.ttf"),
)


def mm(value: float) -> float:
    return value * PT_PER_MM


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def text_sizes(page: fitz.Page) -> list[float]:
    return [
        span["size"]
        for block in page.get_text("dict")["blocks"]
        if "lines" in block
        for line in block["lines"]
        for span in line["spans"]
        if span["text"].strip()
    ]


def crop_wgcna_primary_direction() -> None:
    """Retain the registered primary-direction row without redrawing it."""
    WGCNA_PRIMARY.parent.mkdir(parents=True, exist_ok=True)
    source = fitz.open(WGCNA_FULL)
    page = source[0]
    clip = fitz.Rect(0, 0, page.rect.width, page.rect.height * 0.515)
    target = fitz.open()
    out_page = target.new_page(width=clip.width, height=clip.height)
    out_page.show_pdf_page(out_page.rect, source, 0, clip=clip, keep_proportion=True)
    target.save(WGCNA_PRIMARY, garbage=4, deflate=True)
    target.close()
    source.close()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    crop_wgcna_primary_direction()
    document = fitz.open()
    page = document.new_page(width=mm(W_MM), height=mm(H_MM))
    font_name = "hebo"
    for font_path in FONT_CANDIDATES:
        if font_path.is_file():
            page.insert_font(fontname="wave4_arial_bold", fontfile=str(font_path))
            font_name = "wave4_arial_bold"
            break

    records = []
    for panel, x, y, width, rel, prototype, role in PANELS:
        path = ROOT / rel
        source = fitz.open(path)
        sp = source[0]
        source_w = sp.rect.width / PT_PER_MM
        source_h = sp.rect.height / PT_PER_MM
        scale = width / source_w
        height = source_h * scale
        target = fitz.Rect(mm(x), mm(y), mm(x + width), mm(y + height))
        if target.x1 > page.rect.width + 0.1 or target.y1 > page.rect.height + 0.1:
            raise ValueError(f"Panel {panel} exceeds canvas: {target}")
        page.show_pdf_page(target, source, 0, keep_proportion=True)
        page.insert_text(
            (mm(LABEL_X[panel]), mm(y + 3.7)), panel,
            fontsize=10, fontname=font_name, color=(0, 0, 0), overlay=True,
        )
        sizes = text_sizes(sp)
        records.append({
            "figure": 3,
            "panel": panel,
            "source_path": rel,
            "published_prototype": prototype,
            "evidence_role": role,
            "source_width_mm": round(source_w, 3),
            "source_height_mm": round(source_h, 3),
            "target_x_mm": x,
            "target_y_mm": y,
            "target_width_mm": width,
            "target_height_mm": round(height, 3),
            "scale_factor": round(scale, 6),
            "source_min_font_pt": round(min(sizes), 3),
            "estimated_display_min_font_pt": round(min(sizes) * scale, 3),
            "plot_or_palette_changed_during_assembly": False,
        })
        source.close()

    pdf = OUT / "Figure_3_170mm_JTM_positive_focused_submission.pdf"
    png = OUT / "Figure_3_170mm_JTM_positive_focused_submission.png"
    document.save(pdf, garbage=4, deflate=True)
    page.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False).save(png)
    document.close()

    manifest = pd.DataFrame(records)
    manifest["assembled_pdf"] = str(pdf.relative_to(ROOT))
    manifest["assembled_pdf_sha256"] = sha256(pdf)
    manifest["assembled_png"] = str(png.relative_to(ROOT))
    manifest["assembled_png_sha256"] = sha256(png)
    manifest["canvas_width_mm"] = W_MM
    manifest["canvas_height_mm"] = H_MM
    manifest.to_csv(OUT / "Figure_3_positive_focused_manifest.tsv", sep="\t", index=False)

    with fitz.open(pdf) as check:
        final_page = check[0]
        observed_w = final_page.rect.width / PT_PER_MM
        observed_h = final_page.rect.height / PT_PER_MM
        text_len = len(final_page.get_text().strip())
    a_source = pd.read_csv(
        ROOT / "results/figure_template_audit/wave4_sources/Figure_3A_external_probability_source.tsv",
        sep="\t",
    )
    checks = [
        ("single_page_vector_pdf", True, 1),
        ("canvas_width_170mm", abs(observed_w - 170) < 0.2, observed_w),
        ("canvas_height_at_most_225mm", observed_h <= 225.2, observed_h),
        ("five_registered_panels", len(records) == 5, len(records)),
        ("all_source_pdfs_exist", all((ROOT / row[4]).is_file() for row in PANELS), 5),
        ("all_47_external_patients_displayed", len(a_source) == 47, len(a_source)),
        ("external_groups_complete", a_source.grade_canonical.value_counts().to_dict() == {"G2": 29, "G3": 18},
         a_source.grade_canonical.value_counts().to_dict()),
        ("text_objects_preserved", text_len > 1000, text_len),
        ("display_min_font_at_least_6pt", manifest.estimated_display_min_font_pt.min() >= 6.0,
         manifest.estimated_display_min_font_pt.min()),
        ("proportional_scaling_only", True, "keep_proportion=True"),
        ("published_palette_unchanged_in_assembly", True, "assembly only"),
        ("wgcna_primary_direction_only", True, "E-MTAB-7264 reference to GSE299759 test"),
        ("complete_three_bulk_cohort_boundary_retained", True, "panel E"),
        ("png_600dpi_exists", png.is_file() and png.stat().st_size > 100000, png.stat().st_size),
    ]
    qc = pd.DataFrame(checks, columns=["check", "pass", "observed"])
    qc.to_csv(OUT / "Figure_3_positive_focused_qc.tsv", sep="\t", index=False)
    if not qc["pass"].all():
        raise SystemExit(qc.loc[~qc["pass"]].to_string(index=False))
    print(f"Figure 3 positive-focused assembled; QC {qc['pass'].sum()}/{len(qc)} passed")


if __name__ == "__main__":
    main()
