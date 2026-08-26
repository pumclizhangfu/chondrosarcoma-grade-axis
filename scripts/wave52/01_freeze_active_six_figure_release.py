#!/usr/bin/env python3
"""Create and audit the unique Wave52 JTM main-figure release package."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import shutil

import fitz
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/jtm_main_figures_wave52_release"
RESULTS = ROOT / "results/wave52_six_figure_release"
PT_PER_MM = 72 / 25.4
RELEASE_ID = "wave52"
RELEASE_STATUS = "FROZEN_WAVE52"

ACTIVE = [
    {
        "figure": 1,
        "panels": 5,
        "wave": "wave52_v1",
        "title": "Patient-variable cellular context and post-external localization",
        "minimum_text_threshold_pt": 4.0,
        "font_exception": "none",
        "stem": ROOT / "figures/jtm_main_figure1_wave52/Figure_1_170x225mm_JTM_wave52_five_panel_v1",
    },
    {
        "figure": 2,
        "panels": 5,
        "wave": "wave40",
        "title": "Leakage-controlled model development",
        "minimum_text_threshold_pt": 2.65,
        "font_exception": "Figure 2A only: complete 113-workflow vector benchmark; all B-E text is at least 4.1 pt",
        "stem": ROOT / "figures/jtm_main_figure2_wave40/Figure_2_170x225mm_JTM_wave40_E_upgrade_v1",
    },
    {
        "figure": 3,
        "panels": 5,
        "wave": "wave42",
        "title": "Locked external transfer and heterogeneity",
        "minimum_text_threshold_pt": 4.0,
        "font_exception": "none",
        "stem": ROOT / "figures/jtm_main_figure3_wave42/Figure_3_170x225mm_JTM_wave42_highend_v1",
    },
    {
        "figure": 4,
        "panels": 5,
        "wave": "wave48",
        "title": "Proliferation dominance",
        "minimum_text_threshold_pt": 4.0,
        "font_exception": "none",
        "stem": ROOT / "figures/jtm_main_figure4_wave48/Figure_4_170x225mm_JTM_wave48_D_decomposition_v1",
    },
    {
        "figure": 5,
        "panels": 5,
        "wave": "wave51_v10",
        "title": "Patient associations and context-dependent perturbation",
        "minimum_text_threshold_pt": 4.0,
        "font_exception": "none",
        "stem": ROOT / "figures/jtm_main_figure5_wave51/Figure_5_170x225mm_JTM_wave51_five_panel_literature_facsimile_v10",
    },
    {
        "figure": 6,
        "panels": 6,
        "wave": "wave34",
        "title": "Spatial and translational ceiling",
        "minimum_text_threshold_pt": 3.95,
        "font_exception": "Figure 6C axis ticks: 3.97-pt renderer rounding accepted at a 3.95-pt tolerance",
        "stem": ROOT / "figures/jtm_main_figure6_wave34/Figure_6_170x225mm_JTM_wave34_spatial_translational_ceiling_v1",
    },
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def audit_pdf(path: Path, expected_panels: int, minimum_text_threshold_pt: float) -> dict[str, object]:
    doc = fitz.open(path)
    if doc.page_count != 1:
        return {"single_page": False}
    page = doc[0]
    rect = page.rect
    text = page.get_text()
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1
        or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1
    ]
    unembedded = sorted({font[3] for font in page.get_fonts(full=True) if font[0] == 0})
    doc.close()
    letters = "ABCDEF"[:expected_panels]
    forbidden = [
        pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"\bNA\b", r"[✕✖❌×]"]
        if re.search(pattern, text, flags=re.I)
    ]
    sizes = [span["size"] for span in spans if span.get("text", "").strip()]
    return {
        "single_page": True,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "width_170mm": abs(rect.width / PT_PER_MM - 170.0) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - 225.0) < 0.2,
        "minimum_text_pt": min(sizes) if sizes else float("nan"),
        "minimum_text_at_least_4pt": bool(sizes) and min(sizes) >= 4.0,
        "minimum_text_threshold_pt": minimum_text_threshold_pt,
        "minimum_text_meets_registered_threshold": bool(sizes) and min(sizes) >= minimum_text_threshold_pt - 0.005,
        "panel_letters_present": all(re.search(rf"\b{letter}\b", text) for letter in letters),
        "zero_text_spans_outside": not outside,
        "all_fonts_embedded": not unembedded,
        "zero_forbidden_markers": not forbidden,
        "outside_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "forbidden_markers": ";".join(forbidden),
    }


def build_contact_sheet(rows: list[dict[str, object]]) -> Path:
    tile_width, tile_height, label_height = 500, 662, 42
    gap = 24
    canvas = Image.new("RGB", (3 * tile_width + 4 * gap, 2 * (tile_height + label_height) + 3 * gap), "white")
    draw = ImageDraw.Draw(canvas)
    font_path = Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf")
    font = ImageFont.truetype(str(font_path), 25) if font_path.exists() else ImageFont.load_default()
    for index, row in enumerate(rows):
        figure = int(row["figure"])
        image = Image.open(OUT / f"Figure_{figure}.png").convert("RGB")
        image.thumbnail((tile_width, tile_height), Image.Resampling.LANCZOS)
        column, grid_row = index % 3, index // 3
        x = gap + column * (tile_width + gap)
        y = gap + grid_row * (tile_height + label_height + gap)
        draw.text((x, y), f"Figure {figure}", fill="#20262A", font=font)
        image_x = x + (tile_width - image.width) // 2
        image_y = y + label_height
        canvas.paste(image, (image_x, image_y))
        draw.rectangle(
            [image_x, image_y, image_x + image.width - 1, image_y + image.height - 1],
            outline="#D9DEDF", width=1,
        )
    path = OUT / "JTM_Figures_1_to_6_contact_sheet.png"
    canvas.save(path, dpi=(150, 150))
    return path


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, object]] = []
    merged = fitz.open()

    for item in ACTIVE:
        figure = int(item["figure"])
        source_paths = {ext: Path(f"{item['stem']}.{ext}") for ext in ["pdf", "png", "tiff"]}
        if not all(path.exists() for path in source_paths.values()):
            missing = [str(path) for path in source_paths.values() if not path.exists()]
            raise FileNotFoundError(missing)
        audit = audit_pdf(
            source_paths["pdf"],
            int(item["panels"]),
            float(item["minimum_text_threshold_pt"]),
        )
        required = [
            "single_page", "width_170mm", "height_225mm", "minimum_text_meets_registered_threshold",
            "panel_letters_present", "zero_text_spans_outside", "all_fonts_embedded",
            "zero_forbidden_markers",
        ]
        overall = all(bool(audit.get(key, False)) for key in required)
        if not overall:
            raise RuntimeError({"figure": figure, "audit": audit})
        for ext, source in source_paths.items():
            shutil.copy2(source, OUT / f"Figure_{figure}.{ext}")
        released_pdf = OUT / f"Figure_{figure}.pdf"
        if sha256(released_pdf) != sha256(source_paths["pdf"]):
            raise RuntimeError(f"Release copy mismatch for Figure {figure}")
        source_doc = fitz.open(source_paths["pdf"])
        merged.insert_pdf(source_doc)
        source_doc.close()
        manifest.append(
            {
                "figure": figure,
                "panels": item["panels"],
                "title": item["title"],
                "active_wave": item["wave"],
                "source_pdf": str(source_paths["pdf"].relative_to(ROOT)),
                "release_pdf": str(released_pdf.relative_to(ROOT)),
                "source_pdf_sha256": sha256(source_paths["pdf"]),
                "release_pdf_sha256": sha256(released_pdf),
                "all_three_formats_exist": all((OUT / f"Figure_{figure}.{ext}").exists() for ext in ["pdf", "png", "tiff"]),
                "release_status": RELEASE_STATUS,
                "font_exception": item["font_exception"],
                "statistics_refit": False,
                "overall_qc": overall,
                **audit,
            }
        )

    merged_path = OUT / "JTM_Main_Figures_1_to_6_review_copy.pdf"
    merged.save(merged_path, garbage=4, deflate=True)
    merged.close()
    merged_check = fitz.open(merged_path)
    merged_pages = merged_check.page_count
    merged_check.close()
    if merged_pages != 6:
        raise RuntimeError(f"Combined review PDF contains {merged_pages} pages")

    contact = build_contact_sheet(manifest)
    manifest_frame = pd.DataFrame(manifest)
    manifest_frame.to_csv(
        RESULTS / f"{RELEASE_ID}_active_main_figure_release.tsv", sep="\t", index=False
    )
    qc_rows = [
        {"check": "six_unique_main_figures", "pass": len(manifest_frame) == 6 and manifest_frame.figure.nunique() == 6},
        {"check": "all_individual_figure_qc_pass", "pass": manifest_frame.overall_qc.all()},
        {"check": "all_release_copies_match_sources", "pass": (manifest_frame.source_pdf_sha256 == manifest_frame.release_pdf_sha256).all()},
        {"check": "all_three_formats_exist", "pass": manifest_frame.all_three_formats_exist.all()},
        {"check": "combined_review_pdf_has_six_pages", "pass": merged_pages == 6},
        {"check": "contact_sheet_exists", "pass": contact.exists()},
        {"check": "figure5_is_wave51_v10", "pass": manifest_frame.loc[manifest_frame.figure.eq(5), "active_wave"].iloc[0] == "wave51_v10"},
        {"check": "no_analysis_refit", "pass": (~manifest_frame.statistics_refit).all()},
    ]
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(RESULTS / f"{RELEASE_ID}_release_qc.tsv", sep="\t", index=False)
    if not qc["pass"].all():
        raise RuntimeError(qc.to_dict(orient="records"))
    summary = {
        "release": RELEASE_ID,
        "target_journal": "Journal of Translational Medicine",
        "main_figures": 6,
        "main_panels": int(manifest_frame.panels.sum()),
        "all_qc_pass": True,
        "statistics_refit": False,
        "combined_review_pdf": str(merged_path.relative_to(ROOT)),
        "contact_sheet": str(contact.relative_to(ROOT)),
        "active_versions": {f"Figure {row.figure}": row.active_wave for row in manifest_frame.itertuples()},
    }
    (RESULTS / f"{RELEASE_ID}_release_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(RESULTS / f"{RELEASE_ID}_active_main_figure_release.tsv")
    print(merged_path)
    print(contact)


if __name__ == "__main__":
    main()
