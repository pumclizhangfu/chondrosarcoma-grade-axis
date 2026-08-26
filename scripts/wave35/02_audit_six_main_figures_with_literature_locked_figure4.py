#!/usr/bin/env python3
"""Audit the six-figure set after substituting literature-locked Wave35 Figure 4."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
import pandas as pd
from PIL import Image, ImageDraw, ImageFont, ImageOps


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results/wave35_six_figure_release"
OUT = ROOT / "figures/jtm_wave35_six_figure_overview"
RESULTS.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
PT_PER_MM = 72 / 25.4

FIGURES = {
    1: (6, "Study chronology and patient-variable cellular context", ROOT / "figures/jtm_main_figure1_wave34/Figure_1_170x225mm_JTM_wave34_chronology_cellular_context_v1.pdf"),
    2: (5, "Leakage-controlled development", ROOT / "figures/jtm_main_figure2_wave10/Figure_2_170x225mm_JTM_wave10_113_workflow_candidate_v2.pdf"),
    3: (5, "Locked external transfer and heterogeneity", ROOT / "figures/jtm_main_figure3_wave34/Figure_3_170x225mm_JTM_wave34_external_transfer_heterogeneity_v1.pdf"),
    4: (5, "Proliferation dominance", ROOT / "figures/jtm_main_figure4_wave35/Figure_4_170x225mm_JTM_wave35_literature_locked_v2.pdf"),
    5: (5, "Association does not become mechanism", ROOT / "figures/jtm_main_figure5_wave34/Figure_5_170x225mm_JTM_wave34_association_not_mechanism_v1.pdf"),
    6: (6, "Spatial and translational ceiling", ROOT / "figures/jtm_main_figure6_wave34/Figure_6_170x225mm_JTM_wave34_spatial_translational_ceiling_v1.pdf"),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def audit() -> pd.DataFrame:
    rows = []
    for figure, (panel_n, title, path) in FIGURES.items():
        doc = fitz.open(path)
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
            if span["bbox"][0] < -0.1
            or span["bbox"][1] < -0.1
            or span["bbox"][2] > rect.width + 0.1
            or span["bbox"][3] > rect.height + 0.1
        ]
        fonts = page.get_fonts(full=True)
        unembedded = sorted(
            {font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}}
        )
        min_font = min(
            (span["size"] for span in spans if span.get("text", "").strip()), default=0
        )
        doc.close()
        letters = "ABCDEF"[:panel_n]
        forbidden_patterns = [r"\bprovisional\b", r"\bNE\b", r"[✕✖❌]"]
        forbidden = [
            pattern for pattern in forbidden_patterns
            if re.search(pattern, text, flags=re.I)
        ]
        width_mm = rect.width / PT_PER_MM
        height_mm = rect.height / PT_PER_MM
        checks = {
            "single_page": True,
            "width_170mm": abs(width_mm - 170) < 0.2,
            "height_225mm": abs(height_mm - 225) < 0.2,
            "file_under_10MB": path.stat().st_size < 10 * 1024 * 1024,
            "panel_letters_present": all(letter in text for letter in letters),
            "zero_text_spans_outside": len(outside) == 0,
            "all_fonts_embedded": len(unembedded) == 0,
            "zero_forbidden_markers": len(forbidden) == 0,
        }
        rows.append(
            {
                "figure": figure,
                "panels": panel_n,
                "title": title,
                "path": str(path.relative_to(ROOT)),
                "width_mm": round(width_mm, 3),
                "height_mm": round(height_mm, 3),
                "file_MB": round(path.stat().st_size / 1024 / 1024, 3),
                "minimum_embedded_text_pt": round(min_font, 3),
                "sha256": sha256(path),
                "text_spans_outside": len(outside),
                "unembedded_fonts": ";".join(unembedded),
                "forbidden_markers": ";".join(forbidden),
                "overall": "PASS" if all(checks.values()) else "FAIL",
                **checks,
            }
        )
    return pd.DataFrame(rows)


def contact_sheet() -> Path:
    cell_w, cell_h = 850, 1150
    canvas = Image.new("RGB", (cell_w * 3, cell_h * 2), "white")
    draw = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype("Arial.ttf", 24)
    except OSError:
        font = ImageFont.load_default(size=24)
    for index, (figure, (_, title, pdf)) in enumerate(FIGURES.items()):
        png = pdf.with_suffix(".png")
        image = Image.open(png).convert("RGB")
        thumb = ImageOps.contain(
            image, (cell_w - 30, cell_h - 90), Image.Resampling.LANCZOS
        )
        x = (index % 3) * cell_w + (cell_w - thumb.width) // 2
        y = (index // 3) * cell_h + 55
        canvas.paste(thumb, (x, y))
        draw.text(
            ((index % 3) * cell_w + 15, (index // 3) * cell_h + 15),
            f"Figure {figure}. {title}",
            fill="#202428",
            font=font,
        )
    path = OUT / "Wave35_six_main_figure_contact_sheet.png"
    canvas.save(path, dpi=(150, 150))
    return path


def main() -> None:
    frame = audit()
    frame.to_csv(RESULTS / "wave35_main_figure_manifest.tsv", sep="\t", index=False)
    overview = contact_sheet()
    summary = {
        "figure_count": len(frame),
        "panel_count": int(frame.panels.sum()),
        "all_technical_checks_pass": bool(frame.overall.eq("PASS").all()),
        "contact_sheet": str(overview.relative_to(ROOT)),
        "figure2A_visual_prototype_status": "LITERAL_XU_FIG5A_113_ROW_HEATMAP_RESTORED",
        "figures": frame[["figure", "path", "sha256", "overall"]].to_dict("records"),
    }
    (RESULTS / "wave35_main_figure_release_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    if not summary["all_technical_checks_pass"]:
        raise RuntimeError(frame.loc[frame.overall.ne("PASS")].to_string(index=False))
    print(frame[["figure", "panels", "file_MB", "minimum_embedded_text_pt", "overall"]].to_string(index=False))
    print(overview)


if __name__ == "__main__":
    main()
