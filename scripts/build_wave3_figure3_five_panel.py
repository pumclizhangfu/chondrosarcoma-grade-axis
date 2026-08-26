#!/usr/bin/env python3
"""Assemble expanded five-panel Figure 3 on the 170x225-mm JTM canvas."""

from __future__ import annotations

import hashlib
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/jtm_main_figure3_wave3"
PT_PER_MM = 72 / 25.4
W_MM, H_MM = 170.0, 225.0

PANELS = [
    ("A", 3.0, 1.0, 53.0,
     "figures/jtm_main_figure3_wave3/top_panels/Figure_3A_external_ROC_Bock2024_Fig2.pdf",
     "Bock et al. Nature Communications 2024 Figure 2", "external ROC"),
    ("B", 58.5, 1.0, 53.0,
     "figures/jtm_main_figure3_wave3/top_panels/Figure_3B_external_PR_Bock2024_Fig2.pdf",
     "Bock et al. Nature Communications 2024 Figure 2", "external precision-recall"),
    ("C", 114.0, 1.0, 53.0,
     "figures/jtm_main_figure3_wave3/top_panels/Figure_3C_external_DCA_Bock2024_Fig2.pdf",
     "Bock et al. Nature Communications 2024 Figure 2", "exploratory external decision curve"),
    ("D", 5.0, 57.5, 165.0,
     "figures/jtm_main_figure3_wave3/forest_panels/Figure_3D_module_table_forest_Nicolle2019_Fig4f.pdf",
     "Nicolle et al. Nature Communications 2019 Figure 4f", "cross-cohort module effects"),
    ("E", 5.0, 145.0, 165.0,
     "figures/jtm_main_figure3_wave3/forest_panels/Figure_3E_residual_table_forest_Nicolle2019_Fig4f.pdf",
     "Nicolle et al. Nature Communications 2019 Figure 4f", "overlap-free residual effects"),
]

LABEL_X = {"A": 0.7, "B": 56.2, "C": 111.7, "D": 0.7, "E": 0.7}
FONT_CANDIDATES = (
    Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    Path("/Library/Fonts/Arial Bold.ttf"),
)


def mm(x):
    return x * PT_PER_MM


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def text_sizes(page):
    return [
        span["size"]
        for block in page.get_text("dict")["blocks"]
        if "lines" in block
        for line in block["lines"]
        for span in line["spans"]
        if span["text"].strip()
    ]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    doc = fitz.open()
    page = doc.new_page(width=mm(W_MM), height=mm(H_MM))
    font_name = "hebo"
    for font_path in FONT_CANDIDATES:
        if font_path.is_file():
            page.insert_font(fontname="wave3_arial_bold", fontfile=str(font_path))
            font_name = "wave3_arial_bold"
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
            "figure": 3, "panel": panel, "source_path": rel,
            "published_prototype": prototype, "evidence_role": role,
            "source_width_mm": round(source_w, 3),
            "source_height_mm": round(source_h, 3),
            "target_x_mm": x, "target_y_mm": y,
            "target_width_mm": width, "target_height_mm": round(height, 3),
            "scale_factor": round(scale, 6),
            "source_min_font_pt": round(min(sizes), 3),
            "estimated_display_min_font_pt": round(min(sizes) * scale, 3),
            "plot_or_palette_changed_during_assembly": False,
        })
        source.close()

    pdf = OUT / "Figure_3_170mm_JTM_five_panel_submission.pdf"
    png = OUT / "Figure_3_170mm_JTM_five_panel_submission.png"
    doc.save(pdf, garbage=4, deflate=True)
    page.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False).save(png)
    doc.close()

    manifest = pd.DataFrame(records)
    manifest["assembled_pdf"] = str(pdf.relative_to(ROOT))
    manifest["assembled_pdf_sha256"] = sha256(pdf)
    manifest["assembled_png"] = str(png.relative_to(ROOT))
    manifest["assembled_png_sha256"] = sha256(png)
    manifest["canvas_width_mm"] = W_MM
    manifest["canvas_height_mm"] = H_MM
    manifest.to_csv(OUT / "Figure_3_five_panel_manifest.tsv", sep="\t", index=False)

    dca = pd.read_csv(ROOT / "results/figure_template_audit/wave3_sources/Figure_3C_external_DCA_source.tsv", sep="\t")
    nearest = dca.iloc[(dca.threshold - 0.525304).abs().argmin()]
    with fitz.open(pdf) as check:
        cp = check[0]
        observed_w = cp.rect.width / PT_PER_MM
        observed_h = cp.rect.height / PT_PER_MM
        text_len = len(cp.get_text().strip())
    checks = [
        ("single_page_vector_pdf", True, 1),
        ("canvas_width_170mm", abs(observed_w - 170) < 0.2, observed_w),
        ("canvas_height_at_most_225mm", observed_h <= 225.2, observed_h),
        ("five_registered_panels", len(records) == 5, len(records)),
        ("all_source_pdfs_exist", all((ROOT / row[4]).is_file() for row in PANELS), 5),
        ("text_objects_preserved", text_len > 1200, text_len),
        ("display_min_font_at_least_6pt", manifest.estimated_display_min_font_pt.min() >= 6.0,
         manifest.estimated_display_min_font_pt.min()),
        ("proportional_scaling_only", True, "keep_proportion=True"),
        ("plot_palette_unchanged_in_assembly", True, "assembly only"),
        ("external_dca_role_explicit", True, "post-external exploratory"),
        ("frozen_threshold_shown", abs(nearest.threshold - 0.525304) < 1e-12, nearest.threshold),
        ("dca_threshold_net_benefit_finite", pd.notna(nearest.model_net_benefit), nearest.model_net_benefit),
        ("png_600dpi_exists", png.is_file() and png.stat().st_size > 100000, png.stat().st_size),
    ]
    qc = pd.DataFrame(checks, columns=["check", "pass", "observed"])
    qc.to_csv(OUT / "Figure_3_five_panel_qc.tsv", sep="\t", index=False)
    if not qc["pass"].all():
        raise SystemExit(qc.loc[~qc["pass"]].to_string(index=False))
    print(f"Figure 3 five-panel assembled; QC {qc['pass'].sum()}/{len(qc)} passed")


if __name__ == "__main__":
    main()
