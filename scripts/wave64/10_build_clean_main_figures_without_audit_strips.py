#!/usr/bin/env python3
"""Build clean Wave64 Figures 4-6 without manuscript-audit annotation strips.

All scientific panels are reused from their locked vector sources. The script
removes only canvas-level audit banners, evidence badges and duplicate
subtitles, then reallocates the released space to the data panels. Figures 1-3
are copied byte-for-byte from the approved Wave64 v1 set.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import shutil
from pathlib import Path

import fitz
import pandas as pd
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/jtm_main_figures_wave64_clean_candidate"
RESULTS = ROOT / "results/wave64_clean_main_figures"
LOCK = ROOT / "config/wave64_clean_figure_annotation_lock.tsv"
PT_PER_MM = 72.0 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0


def load_base_module():
    path = ROOT / "scripts/wave63/03_reassemble_main_figures_evidence_hierarchy.py"
    spec = importlib.util.spec_from_file_location("wave63_figure_base", path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Cannot load the frozen Wave63 panel composer")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BASE = load_base_module()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def compose(figure: int, slots: dict[str, tuple[float, float, float, float]], letters: dict[str, tuple[float, float]]) -> tuple[fitz.Document, list[dict[str, object]]]:
    panels = BASE.source_map(figure)
    document = fitz.open()
    page = document.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    bold = BASE.add_font(page, f"W64CleanF{figure}", "bold")
    rows: list[dict[str, object]] = []
    for panel, slot in slots.items():
        row: dict[str, object] = {
            "figure": figure,
            "panel": panel,
            "source_pdf": str(panels[panel].relative_to(ROOT)),
            "annotation_strip_removed": True,
        }
        row.update(BASE.place_pdf(page, panels[panel], slot))
        rows.append(row)
        BASE.add_letter(page, panel, *letters[panel], bold)
    return document, rows


def build_figure4() -> tuple[fitz.Document, list[dict[str, object]]]:
    slots = {
        "A": (5, 4, 75, 59),
        "B": (85, 4, 80, 59),
        "C": (5, 64, 160, 76),
        "D": (5, 142, 102, 78),
        "E": (110, 142, 55, 78),
    }
    letters = {"A": (1.5, 8), "B": (81.5, 8), "C": (1.5, 68), "D": (1.5, 146), "E": (106.5, 146)}
    return compose(4, slots, letters)


def build_figure5() -> tuple[fitz.Document, list[dict[str, object]]]:
    slots = {
        "A": (5, 4, 75, 58),
        "B": (85, 4, 80, 58),
        "C": (5, 64, 53, 62),
        "D": (64, 64, 101, 62),
        "E": (5, 128, 160, 92),
    }
    letters = {"A": (1.5, 8), "B": (81.5, 8), "C": (1.5, 68), "D": (60.5, 68), "E": (1.5, 132)}
    return compose(5, slots, letters)


def build_figure6() -> tuple[fitz.Document, list[dict[str, object]]]:
    slots = {
        "A": (5, 4, 160, 43),
        "B": (5, 49, 78, 40),
        "C": (87, 49, 78, 40),
        "D": (5, 91, 160, 51),
        "E": (5, 145, 92, 75),
        "F": (101, 145, 64, 75),
    }
    letters = {"A": (1.5, 8), "B": (1.5, 53), "C": (83.5, 53), "D": (1.5, 95), "E": (1.5, 149), "F": (97.5, 149)}
    return compose(6, slots, letters)


def export(document: fitz.Document, figure: int) -> tuple[Path, Path, Path, Path]:
    stem = OUT / f"Figure_{figure}_170x225mm_JTM_wave64_clean_v2"
    pdf = stem.with_suffix(".pdf")
    png = stem.with_suffix(".png")
    tiff = stem.with_suffix(".tiff")
    gray = OUT / f"Figure_{figure}_wave64_clean_v2_grayscale_check.png"
    document.save(pdf, garbage=4, deflate=True)
    document.close()
    rendered = fitz.open(pdf)
    pix300 = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image300 = Image.frombytes("RGB", (pix300.width, pix300.height), pix300.samples)
    image300.save(png, dpi=(300, 300))
    ImageOps.grayscale(image300).save(gray, dpi=(300, 300))
    pix600 = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix600.width, pix600.height), pix600.samples).save(
        tiff, compression="tiff_lzw", dpi=(600, 600)
    )
    rendered.close()
    return pdf, png, tiff, gray


def audit(figure: int, pdf: Path) -> dict[str, object]:
    document = fitz.open(pdf)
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
        if span["bbox"][0] < -0.2
        or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2
        or span["bbox"][3] > rect.height + 0.2
    ]
    text = page.get_text().replace("\u00ad", "-").replace("\u00a0", " ")
    unembedded = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    removed_tokens = [
        "Malignant-definition sensitivity preserved direction",
        "200 DETERMINISTIC DRAWS - NOT PATIENTS",
        "INFERRED NOMINATION",
        "IN SILICO PERTURBATION",
        "Disease-matched real perturbation set the evidence ceiling",
        "Targeted spatial audit - descriptive n=4",
        "FROZEN TOP-20 | 198/200 MEASURED",
        "MR 2/13 NOMINAL | COLOC 0/20 | JOINT 0/13",
        "Pan-cancer background n=1,178; CAL-78 is the only eligible disease-matched CRISPR model",
    ]
    row = {
        "figure": figure,
        "single_page": document.page_count == 1,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "dimension_pass": abs(rect.width / PT_PER_MM - 170.0) < 0.05 and abs(rect.height / PT_PER_MM - 225.0) < 0.05,
        "panel_letters_present": all(letter in text for letter in "ABCDEF"[: 6 if figure == 6 else 5]),
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "minimum_text_pt": min(span["size"] for span in spans),
        "minimum_text_pass": min(span["size"] for span in spans) >= 3.8,
        "removed_annotation_token_count": sum(token in text for token in removed_tokens),
        "forbidden_marker_count": len(re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)),
        "pdf_sha256": sha256(pdf),
    }
    document.close()
    return row


def copy_approved_figure(figure: int) -> list[dict[str, object]]:
    source_stem = ROOT / "figures/jtm_main_figures_wave64_candidate" / f"Figure_{figure}_170x225mm_JTM_wave64_candidate_v1"
    rows = []
    for suffix in [".pdf", ".png", ".tiff"]:
        source = source_stem.with_suffix(suffix)
        target = OUT / f"Figure_{figure}_170x225mm_JTM_wave64_clean_v2{suffix}"
        shutil.copy2(source, target)
        rows.append({
            "figure": figure,
            "source": str(source.relative_to(ROOT)),
            "destination": str(target.relative_to(ROOT)),
            "byte_identical": sha256(source) == sha256(target),
        })
    gray_source = ROOT / "figures/jtm_main_figures_wave64_candidate" / f"Figure_{figure}_wave64_candidate_grayscale_check.png"
    gray_target = OUT / f"Figure_{figure}_wave64_clean_v2_grayscale_check.png"
    shutil.copy2(gray_source, gray_target)
    rows.append({
        "figure": figure,
        "source": str(gray_source.relative_to(ROOT)),
        "destination": str(gray_target.relative_to(ROOT)),
        "byte_identical": sha256(gray_source) == sha256(gray_target),
    })
    return rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    copy_rows: list[dict[str, object]] = []
    for figure in [1, 2, 3]:
        copy_rows.extend(copy_approved_figure(figure))

    builders = {4: build_figure4, 5: build_figure5, 6: build_figure6}
    layout_rows: list[dict[str, object]] = []
    qc_rows: list[dict[str, object]] = []
    for figure, builder in builders.items():
        document, layout = builder()
        layout_rows.extend(layout)
        pdf, _, _, _ = export(document, figure)
        qc_rows.append(audit(figure, pdf))

    review = fitz.open()
    for figure in range(1, 7):
        pdf = OUT / f"Figure_{figure}_170x225mm_JTM_wave64_clean_v2.pdf"
        source = fitz.open(pdf)
        review.insert_pdf(source)
        source.close()
    review_path = OUT / "JTM_Main_Figures_1_to_6_wave64_clean_v2_review_copy.pdf"
    review.save(review_path, garbage=4, deflate=True)
    review.close()

    qc = pd.DataFrame(qc_rows)
    qc.to_csv(RESULTS / "wave64_clean_figures_4_to_6_qc.tsv", sep="\t", index=False)
    pd.DataFrame(layout_rows).to_csv(RESULTS / "wave64_clean_figures_4_to_6_layout.tsv", sep="\t", index=False)
    pd.DataFrame(copy_rows).to_csv(RESULTS / "wave64_clean_figures_1_to_3_copy_manifest.tsv", sep="\t", index=False)
    pass_mask = (
        qc["single_page"]
        & qc["dimension_pass"]
        & qc["panel_letters_present"]
        & qc["out_of_bounds_text_count"].eq(0)
        & qc["unembedded_fonts"].fillna("").eq("")
        & qc["minimum_text_pass"]
        & qc["removed_annotation_token_count"].eq(0)
        & qc["forbidden_marker_count"].eq(0)
    )
    if not pass_mask.all() or not all(row["byte_identical"] for row in copy_rows):
        raise RuntimeError({
            "qc_failures": qc.loc[~pass_mask].to_dict(orient="records"),
            "copy_failures": [row for row in copy_rows if not row["byte_identical"]],
        })
    metadata = {
        "status": "PASS",
        "review_copy": str(review_path.relative_to(ROOT)),
        "review_copy_sha256": sha256(review_path),
        "figures_1_to_3_byte_identical": True,
        "figures_4_to_6_statistics_refit": False,
        "figures_4_to_6_palette_changed": False,
        "figures_4_to_6_panel_grammar_changed": False,
        "audit_strips_removed": True,
        "prototype_lock": str(LOCK.relative_to(ROOT)),
    }
    (RESULTS / "wave64_clean_main_figure_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(review_path)
    print(qc.to_string(index=False))


if __name__ == "__main__":
    main()
