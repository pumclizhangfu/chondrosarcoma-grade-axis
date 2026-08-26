#!/usr/bin/env python3
"""Audit current seven-main-figure candidates against JTM production rules."""

from __future__ import annotations

import json
import re
from pathlib import Path

import fitz
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "jtm_main_figure_wave14_audit"
OUT.mkdir(parents=True, exist_ok=True)

FIGURES = {
    1: ROOT / "figures/jtm_main_figure1_wave20/Figure_1_170x225mm_JTM_wave20_five_panel_candidate_v6.pdf",
    2: ROOT / "figures/jtm_main_figure2_wave10/Figure_2_170x225mm_JTM_wave10_113_workflow_candidate_v2.pdf",
    3: ROOT / "figures/jtm_main_figure3_wave4/Figure_3_170mm_JTM_positive_focused_submission.pdf",
    4: ROOT / "figures/jtm_main_figure4_wave11/Figure_4_170x225mm_JTM_wave11_six_panel_candidate_v8.pdf",
    5: ROOT / "figures/jtm_main_figure5_wave9/Figure_5_170mm_JTM_wave9_split_forest_relaxed_bubble_candidate.pdf",
    6: ROOT / "figures/jtm_main_figure6_wave12/Figure_6_170x225mm_JTM_wave12_six_panel_candidate_v19.pdf",
    7: ROOT / "figures/jtm_main_figure7_wave13/Figure_7_170x225mm_JTM_wave13_five_panel_candidate_v8.pdf",
}
PANELS = {1: 5, 2: 5, 3: 5, 4: 6, 5: 6, 6: 6, 7: 5}
MANUAL_NOTE = {
    1: "Current 170x225-mm five-panel candidate; full overlap heatmap and muted palette with JAMA deep-red accent",
    2: "Current 170x225-mm five-panel candidate; 113 workflows retained and all fonts embedded",
    3: "Current 170-mm submission composite",
    4: "Current 170x225-mm six-panel production candidate",
    5: "Current full-width production candidate",
    6: "Current subtitle-free 170x225-mm six-panel candidate; panels D and F rebalanced and all PDF text spans remain inside the page",
    7: "Current 170x225-mm candidate; 225 mm is the figure-plus-legend ceiling, so production may still rescale it",
}

OFFICIAL_URL = "https://link.springer.com/journal/12967/submission-guidelines"


def words(text: str) -> int:
    return len(re.findall(r"[A-Za-z0-9]+(?:[–—\-/][A-Za-z0-9]+)*", text))


def legend_sections() -> dict[int, tuple[str, str]]:
    text = (ROOT / "manuscript/figure_legends_v1.md").read_text(encoding="utf-8")
    matches = list(re.finditer(r"^## Figure (\d+)\. (.+)$", text, flags=re.M))
    result = {}
    for index, match in enumerate(matches):
        number = int(match.group(1))
        end = matches[index + 1].start() if index + 1 < len(matches) else text.find("\n## Assembly rule", match.end())
        if end < 0:
            end = len(text)
        body = text[match.end():end].strip()
        result[number] = (match.group(2).strip(), body)
    return result


def all_fonts_embedded(doc: fitz.Document) -> tuple[bool, list[str]]:
    unembedded = []
    for page in doc:
        for font in page.get_fonts(full=True):
            xref, _, subtype, name = font[:4]
            try:
                _, _, _, data = doc.extract_font(xref)
            except Exception:
                data = b""
            if not data:
                unembedded.append(f"{name} ({subtype})")
    return not unembedded, sorted(set(unembedded))


def main() -> None:
    legends = legend_sections()
    rows = []
    for number, path in FIGURES.items():
        doc = fitz.open(path)
        page = doc[0]
        width = page.rect.width * 25.4 / 72
        height = page.rect.height * 25.4 / 72
        fonts_ok, missing_fonts = all_fonts_embedded(doc)
        title, body = legends[number]
        checks = {
            "single_composite_page": len(doc) == 1,
            "full_width_170mm": abs(width - 170) <= 0.5,
            "height_at_most_225mm": height <= 225.01,
            "file_at_most_10MB": path.stat().st_size <= 10 * 1024 * 1024,
            "all_fonts_embedded": fonts_ok,
            "title_at_most_15_words": words(title) <= 15,
            "legend_at_most_300_words": words(body) <= 300,
        }
        rows.append({
            "figure": number,
            "panels": PANELS[number],
            "path": str(path.relative_to(ROOT)),
            "width_mm": round(width, 2),
            "height_mm": round(height, 2),
            "file_MB": round(path.stat().st_size / 1024 / 1024, 3),
            "title_words": words(title),
            "legend_words": words(body),
            "unembedded_fonts": "; ".join(missing_fonts),
            **checks,
            "overall": "PASS" if all(checks.values()) else "ACTION_REQUIRED",
            "manual_note": MANUAL_NOTE[number],
        })
        doc.close()
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "wave14_jtm_main_figure_audit.tsv", sep="\t", index=False)
    summary = {
        "official_guideline": OFFICIAL_URL,
        "official_rules": {
            "multipanel_single_file": True,
            "title_max_words": 15,
            "legend_max_words": 300,
            "full_width_mm": 170,
            "figure_plus_legend_max_height_mm": 225,
            "approximate_raster_dpi": 300,
            "minimum_line_width_pt": 0.25,
            "fonts_embedded": True,
            "file_max_MB": 10,
        },
        "pass": int((frame.overall == "PASS").sum()),
        "action_required": int((frame.overall == "ACTION_REQUIRED").sum()),
        "height_actions": frame.loc[~frame.height_at_most_225mm, "figure"].tolist(),
        "font_actions": frame.loc[~frame.all_fonts_embedded, "figure"].tolist(),
        "unresolved_jtm_composite": [],
    }
    (OUT / "wave14_jtm_main_figure_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(frame[["figure", "width_mm", "height_mm", "title_words", "legend_words",
                 "all_fonts_embedded", "overall"]].to_string(index=False))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
