#!/usr/bin/env python3
"""Published-template crops for the two main Gate 2 UMAP panels.

Only panel selection is changed: the broad-cell-type half and the final
lineage+CNV-consensus half are retained.  The source vector content, colors,
point sizes, labels and legends are not altered.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results/gate2/figures"
OUT = ROOT / "results/gate2_review"
OUT.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def extract_half(source: Path, output_stem: str, half: str) -> tuple[Path, Path, fitz.Rect]:
    src = fitz.open(source)
    page = src[0]
    mid = page.rect.x0 + page.rect.width / 2
    if half == "left":
        clip = fitz.Rect(page.rect.x0, page.rect.y0, mid, page.rect.y1)
    elif half == "right":
        clip = fitz.Rect(mid, page.rect.y0, page.rect.x1, page.rect.y1)
    else:
        raise ValueError(half)
    pdf = FIG / f"{output_stem}.pdf"
    png = FIG / f"{output_stem}.png"
    doc = fitz.open()
    out_page = doc.new_page(width=clip.width, height=clip.height)
    out_page.show_pdf_page(out_page.rect, src, 0, clip=clip, keep_proportion=True)
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    pix = page.get_pixmap(matrix=fitz.Matrix(3.5, 3.5), clip=clip, alpha=False)
    pix.save(png)
    src.close()
    return pdf, png, clip


def main() -> None:
    sources = [
        (
            "G2_F11", FIG / "GSE184118_annotated_UMAP.pdf",
            "G2_F11_broad_celltype_UMAP_review", "left",
            "Broad cell type only; preliminary-state half moved to Supplementary Figure S2",
        ),
        (
            "G2_F12", FIG / "GSE184118_malignancy_consensus_UMAP.pdf",
            "G2_F12_lineage_CNV_consensus_UMAP_review", "right",
            "Final lineage+CNV consensus only; SCEVAN-only half moved to Supplementary Figure S2",
        ),
    ]
    rows = []
    for figure_id, source, stem, half, message in sources:
        pdf, png, clip = extract_half(source, stem, half)
        rows.append(
            {
                "figure_id": figure_id,
                "pdf": str(pdf.relative_to(ROOT)),
                "png": str(png.relative_to(ROOT)),
                "source": str(source.relative_to(ROOT)),
                "source_sha256": sha256(source),
                "source_half": half,
                "clip_rect_points": f"{clip.x0:.3f},{clip.y0:.3f},{clip.x1:.3f},{clip.y1:.3f}",
                "published_prototype": "Su et al. 2024 chondrosarcoma single-cell atlas standard UMAP",
                "palette_rule": "Source vectors and colors unchanged",
                "message": message,
            }
        )
    pd.DataFrame(rows).to_csv(OUT / "gate2_review_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
