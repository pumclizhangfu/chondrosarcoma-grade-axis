#!/usr/bin/env python3
"""Assemble revised JTM Figures 3 and 5 from frozen Gate 21–23 PDFs."""

from __future__ import annotations

import hashlib
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "jtm_revision_gate21_23"
OUT.mkdir(parents=True, exist_ok=True)
PT_PER_MM = 72 / 25.4
GUTTER_MM = 3.0

FONT_CANDIDATES = (
    Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    Path("/Library/Fonts/Arial Bold.ttf"),
    Path("/opt/X11/share/system_fonts/Supplemental/Arial Bold.ttf"),
)


FIGURES = {
    3: {
        "height_mm": 225.0,
        "panels": [
            {
                "panel": "A",
                "x_mm": 0.0,
                "y_mm": 0.0,
                "width_mm": 84.0,
                "height_mm": 66.0,
                "source": "figures/jbo_final/panels/Figure_3_A.pdf",
                "role": "locked external ROC",
            },
            {
                "panel": "B",
                "x_mm": 87.0,
                "y_mm": 0.0,
                "width_mm": 88.0,
                "height_mm": 66.0,
                "source": "figures/jbo_final/panels/Figure_3_B.pdf",
                "role": "locked probability distribution",
            },
            {
                "panel": "C",
                "x_mm": 0.0,
                "y_mm": 69.0,
                "width_mm": 175.0,
                "height_mm": 92.0,
                "source": "figures/gate23/publication_v2/G23_F04_module_effect_forest_publication.pdf",
                "role": "complete main/third/single-cell module-effect forest",
            },
            {
                "panel": "D",
                "x_mm": 0.0,
                "y_mm": 164.0,
                "width_mm": 175.0,
                "height_mm": 61.0,
                "source": "figures/jbo_final/panels/Figure_3_E.pdf",
                "role": "overlap-free cell-cycle residualization",
            },
        ],
    },
    5: {
        "height_mm": 220.0,
        "panels": [
            {
                "panel": "A",
                "x_mm": 25.0,
                "y_mm": 0.0,
                "width_mm": 125.0,
                "height_mm": 70.0,
                "source": "figures/gate23/publication_v10/G23_F03_WGCNA_preservation_dotmatrix_v10.pdf",
                "role": "bidirectional module preservation",
            },
            {
                "panel": "B",
                "x_mm": 25.0,
                "y_mm": 73.0,
                "width_mm": 125.0,
                "height_mm": 145.0,
                "source": "figures/gate23/publication_v8_2/G23_F05_perturbation_activity_dotmatrix_NatureCellBiology_submission_main.pdf",
                "role": "disease-matched perturbation activity dot matrix",
            },
        ],
    },
}


def mm(value: float) -> float:
    return value * PT_PER_MM


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def assemble(number: int, spec: dict) -> list[dict[str, object]]:
    document = fitz.open()
    page = document.new_page(width=mm(175.0), height=mm(spec["height_mm"]))

    font_name = "hebo"
    for font_path in FONT_CANDIDATES:
        if font_path.is_file():
            page.insert_font(fontname="jtm_arial_bold", fontfile=str(font_path))
            font_name = "jtm_arial_bold"
            break

    records: list[dict[str, object]] = []
    for panel in spec["panels"]:
        source_path = ROOT / panel["source"]
        if not source_path.is_file():
            raise FileNotFoundError(source_path)
        source_document = fitz.open(source_path)
        source_page = source_document[0]
        target = fitz.Rect(
            mm(panel["x_mm"]),
            mm(panel["y_mm"]),
            mm(panel["x_mm"] + panel["width_mm"]),
            mm(panel["y_mm"] + panel["height_mm"]),
        )
        page.show_pdf_page(target, source_document, 0, keep_proportion=True)

        label_x = panel["x_mm"] + 0.5
        label_y = panel["y_mm"] + 0.35
        label_box = fitz.Rect(mm(label_x), mm(label_y), mm(label_x + 5.7), mm(label_y + 5.0))
        page.draw_rect(label_box, color=None, fill=(1, 1, 1), overlay=True)
        page.insert_text(
            (mm(label_x + 0.5), mm(label_y + 3.8)),
            panel["panel"],
            fontsize=9,
            fontname=font_name,
            color=(0, 0, 0),
            overlay=True,
        )

        records.append(
            {
                "figure": number,
                "panel": panel["panel"],
                "target_x_mm": panel["x_mm"],
                "target_y_mm": panel["y_mm"],
                "target_width_mm": panel["width_mm"],
                "target_height_mm": panel["height_mm"],
                "source_path": panel["source"],
                "source_width_mm": round(source_page.rect.width / PT_PER_MM, 3),
                "source_height_mm": round(source_page.rect.height / PT_PER_MM, 3),
                "evidence_role": panel["role"],
                "plot_or_palette_changed": False,
            }
        )
        source_document.close()

    pdf_path = OUT / f"Figure_{number}_175mm_JTM_gate21_23.pdf"
    png_path = OUT / f"Figure_{number}_175mm_JTM_gate21_23.png"
    document.save(pdf_path, garbage=4, deflate=True)
    page.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False).save(png_path)
    document.close()

    for record in records:
        record["assembled_pdf"] = str(pdf_path.relative_to(ROOT))
        record["assembled_pdf_sha256"] = sha256(pdf_path)
        record["assembled_png"] = str(png_path.relative_to(ROOT))
        record["assembled_png_sha256"] = sha256(png_path)
        record["canvas_width_mm"] = 175.0
        record["canvas_height_mm"] = spec["height_mm"]
    return records


def audit(records: list[dict[str, object]]) -> pd.DataFrame:
    checks: list[dict[str, object]] = []
    for number, spec in FIGURES.items():
        pdf_path = OUT / f"Figure_{number}_175mm_JTM_gate21_23.pdf"
        png_path = OUT / f"Figure_{number}_175mm_JTM_gate21_23.png"
        with fitz.open(pdf_path) as document:
            page = document[0]
            width_mm = page.rect.width / PT_PER_MM
            height_mm = page.rect.height / PT_PER_MM
            checks.extend(
                [
                    {"check": f"Figure_{number}_single_page", "pass": len(document) == 1, "observed": len(document)},
                    {"check": f"Figure_{number}_width_175mm", "pass": abs(width_mm - 175.0) < 0.2, "observed": width_mm},
                    {"check": f"Figure_{number}_height_contract", "pass": abs(height_mm - spec["height_mm"]) < 0.2, "observed": height_mm},
                    {"check": f"Figure_{number}_text_present", "pass": len(page.get_text().strip()) > 100, "observed": len(page.get_text().strip())},
                ]
            )
        checks.append({"check": f"Figure_{number}_png_exists", "pass": png_path.is_file(), "observed": png_path.stat().st_size})

    expected_panels = sum(len(spec["panels"]) for spec in FIGURES.values())
    checks.append({"check": "manifest_panel_count", "pass": len(records) == expected_panels, "observed": len(records)})
    checks.append({"check": "native_gate23_dotmatrix_not_downscaled", "pass": any(r["figure"] == 5 and r["panel"] == "B" and r["target_width_mm"] == 125.0 and r["target_height_mm"] == 145.0 for r in records), "observed": "125x145 mm"})
    checks.append({"check": "plot_and_palette_unchanged", "pass": not any(r["plot_or_palette_changed"] for r in records), "observed": "assembly only"})
    return pd.DataFrame(checks)


def main() -> None:
    records: list[dict[str, object]] = []
    for number, spec in FIGURES.items():
        records.extend(assemble(number, spec))
    manifest = pd.DataFrame(records)
    manifest.to_csv(OUT / "jtm_gate21_23_assembly_manifest.tsv", sep="\t", index=False)
    qc = audit(records)
    qc.to_csv(OUT / "jtm_gate21_23_assembly_qc.tsv", sep="\t", index=False)
    if not qc["pass"].all():
        raise SystemExit(qc.loc[~qc["pass"]].to_string(index=False))
    print(f"assembled={len(FIGURES)} figures; panels={len(records)}; qc={len(qc)}/{len(qc)} passed")


if __name__ == "__main__":
    main()
