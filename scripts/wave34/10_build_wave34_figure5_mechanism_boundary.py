#!/usr/bin/env python3
"""Build Wave34 Figure 5: association does not become mechanism."""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment/matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
OUT = ROOT / "figures/jtm_main_figure5_wave34"
PANELS = OUT / "panels"
RESULTS = ROOT / "results/wave34_figure5"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

INK = "#202428"
GRAY = "#6E7478"
BLUE = "#4F7899"
RED = "#8F2D2C"
LIGHT = "#F5F6F5"
GRID = "#D9DCDA"


def configure() -> None:
    mpl.rcParams.update({"font.family": "Arial", "font.size": 7.0, "axes.labelsize": 7.0,
                         "xtick.labelsize": 5.8, "ytick.labelsize": 5.8, "legend.fontsize": 5.6,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "figure.facecolor": "white", "savefig.facecolor": "white"})


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_panel(fig: plt.Figure, stem: str) -> Path:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(tiff, dpi=600, bbox_inches="tight", pad_inches=0.04, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf


def build_a() -> Path:
    frame = pd.read_csv(ROOT / "results/jtm_main_figure5_wave9/Figure_5B_faceted_forest_source.tsv", sep="\t")
    frame = frame.loc[frame.family.eq("TF") & frame.cohort.isin(["E-MTAB-7264", "GSE299759"]) & frame.y_base.notna()].copy()
    frame.to_csv(RESULTS / "Figure_5A_source.tsv", sep="\t", index=False)
    features = frame.sort_values("y_base", ascending=False).feature.drop_duplicates().tolist()
    fig, axes = plt.subplots(1, 2, figsize=(3.18, 2.55), sharey=True, gridspec_kw={"wspace": 0.10})
    cohorts = [("E-MTAB-7264", "Development", BLUE), ("GSE299759", "External", RED)]
    for ax, (cohort, title, color) in zip(axes, cohorts):
        sub = frame.loc[frame.cohort.eq(cohort)].set_index("feature").reindex(features)
        y = np.arange(len(features))[::-1]
        valid = sub.hedges_g.notna().to_numpy()
        ax.axvline(0, color="#9EA3A2", lw=0.65, ls="--")
        ax.errorbar(sub.loc[valid, "hedges_g"], y[valid],
                    xerr=np.vstack([sub.loc[valid, "hedges_g"] - sub.loc[valid, "ci_low"], sub.loc[valid, "ci_high"] - sub.loc[valid, "hedges_g"]]),
                    fmt="o", markersize=3.2, color=color, ecolor=color, elinewidth=0.8, capsize=0, zorder=3)
        ax.set_xlim(-1.55, 2.15)
        ax.set_ylim(-0.6, len(features) - 0.4)
        ax.set_title(title, fontsize=6.4, fontweight="bold", pad=2.5)
        ax.grid(axis="x", color=GRID, lw=0.4, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#9EA3A2")
        ax.spines["bottom"].set_color("#9EA3A2")
        ax.tick_params(direction="out", length=2, pad=1.4)
    axes[0].set_yticks(np.arange(len(features))[::-1], features)
    axes[1].tick_params(labelleft=False)
    fig.supxlabel("Hedges g (G3 − G2)", y=0.01, fontsize=6.6)
    fig.text(0.5, 0.99, "FOXM1 supported in both cohorts; all 14 TFs retained", ha="center", va="top", fontsize=5.4, color=GRAY)
    return save_panel(fig, "Figure_5A_TF_faceted_forest_published_grammar_no_missing_glyphs")


def build_e() -> Path:
    rows = [
        {"layer": "Cross-patient regulator nomination", "evaluable": "2 candidates", "supported": 0, "boundary": "strict Gate 8 criteria"},
        {"layer": "Patient-level virtual perturbation", "evaluable": "2 candidates", "supported": 0, "boundary": "all bidirectional criteria"},
        {"layer": "Two-cohort TF activity", "evaluable": "14 TFs", "supported": 1, "boundary": "complete-family support"},
        {"layer": "Two-cohort pathway activity", "evaluable": "17 axes", "supported": 3, "boundary": "1 PROGENy + 2 Hallmark"},
        {"layer": "Real-perturbation activity closure", "evaluable": "4 locked axes", "supported": 0, "boundary": "cross-layer closure"},
    ]
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_5E_source.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(6.35, 2.15))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, len(source) + 1)
    ax.axis("off")
    ax.add_patch(Rectangle((0, len(source)), 1, 1, facecolor="#E8ECEC", edgecolor="none"))
    headers = [(0.02, "Evidence layer"), (0.57, "Evaluable"), (0.73, "Supported"), (0.84, "Frozen boundary")]
    for x, label in headers:
        ax.text(x, len(source) + 0.5, label, ha="left", va="center", fontsize=6.2, fontweight="bold", color=INK)
    for index, row in enumerate(source.itertuples(index=False)):
        y = len(source) - 1 - index
        if index % 2 == 1:
            ax.add_patch(Rectangle((0, y), 1, 1, facecolor=LIGHT, edgecolor="none"))
        ax.text(0.02, y + 0.5, row.layer, ha="left", va="center", fontsize=5.9, color=INK)
        ax.text(0.57, y + 0.5, row.evaluable, ha="left", va="center", fontsize=5.8, color=GRAY)
        ax.text(0.77, y + 0.5, str(row.supported), ha="center", va="center", fontsize=6.4, fontweight="bold",
                color=BLUE if row.supported > 0 else RED)
        ax.text(0.84, y + 0.5, row.boundary, ha="left", va="center", fontsize=5.5, color=GRAY)
        ax.plot([0, 1], [y, y], color="#D8DBDA", lw=0.45)
    ax.plot([0, 1], [0, 0], color="#D8DBDA", lw=0.45)
    return save_panel(fig, "Figure_5E_mechanistic_evidence_audit_Nicolle2019_hierarchy")


def remove_embedded_panel_letter(source_path: Path, old_letter: str) -> Path:
    """Redact the legacy assembly letter while retaining the vector panel."""
    output = PANELS / f"cleaned_{source_path.stem}.pdf"
    doc = fitz.open(source_path)
    page = doc[0]
    targets = []
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line.get("spans", []):
                if span["text"].strip() == old_letter and span["bbox"][0] < 20 and span["bbox"][1] < 20:
                    targets.append(fitz.Rect(span["bbox"]))
    if len(targets) != 1:
        raise RuntimeError(f"Expected one legacy {old_letter} label in {source_path}, found {len(targets)}")
    target = targets[0] + (-1.5, -1.5, 1.5, 1.5)
    page.add_redact_annot(target, fill=(1, 1, 1))
    page.apply_redactions()
    doc.save(output, garbage=4, deflate=True)
    doc.close()
    return output


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path]:
    placements = {"A": (5, 4, 77, 70), "B": (88, 4, 77, 70), "C": (5, 81, 77, 70), "D": (88, 81, 77, 70), "E": (6, 158, 158, 63)}
    letters = {"A": (1.5, 8), "B": (84.5, 8), "C": (1.5, 85), "D": (84.5, 85), "E": (1.5, 162)}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, path in panel_paths.items():
        source = fitz.open(path)
        x, y, w, h = placements[label]
        page.show_pdf_page(fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM), source, 0, keep_proportion=True)
        source.close()
    bold = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08))
    pdf = OUT / "Figure_5_170x225mm_JTM_wave34_association_not_mechanism_v1.pdf"
    png = OUT / "Figure_5_170x225mm_JTM_wave34_association_not_mechanism_v1.png"
    tiff = OUT / "Figure_5_170x225mm_JTM_wave34_association_not_mechanism_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    return pdf, png, tiff


def audit(panel_paths: dict[str, Path], outputs: tuple[Path, Path, Path]) -> None:
    doc = fitz.open(outputs[0])
    page = doc[0]
    rect = page.rect
    spans = [span for block in page.get_text("dict")["blocks"] for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1 or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted({font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    doc.close()
    forbidden = [pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"\bNA\b", r"[✕✖❌]"] if re.search(pattern, text, flags=re.I)]
    checks = {"width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2, "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
              "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"), "zero_text_spans_outside": len(outside) == 0,
              "all_fonts_embedded": len(unembedded) == 0, "zero_forbidden_markers": len(forbidden) == 0,
              "all_outputs_exist": all(path.exists() for path in outputs)}
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))
    prototypes = {"A": "Published faceted forest with shared effect scale", "B": "Xu et al. 2026 Figure 3C-F enrichment-bubble grammar",
                  "C": "Published color-only perturbation heatmap", "D": "Nicolle et al. 2019 Figure 4f table-forest",
                  "E": "Nicolle et al. 2019 ruled evidence-table hierarchy"}
    pd.DataFrame([{"panel": label, "source_pdf": str(path.relative_to(ROOT)), "source_sha256": sha256(path),
                   "published_prototype": prototypes[label], "analysis_values_changed": False} for label, path in panel_paths.items()]).to_csv(
                       RESULTS / "wave34_figure5_panel_manifest.tsv", sep="\t", index=False)
    (RESULTS / "wave34_figure5_build_metadata.json").write_text(json.dumps({"width_mm": WIDTH_MM, "height_mm": HEIGHT_MM,
        "panel_count": 5, "statistics_refit": False, "GRN_location": "Supplementary Figure S8", "CellOracle_location": "Supplementary Figure S9",
        "checks": checks, "outputs": [str(path.relative_to(ROOT)) for path in outputs]}, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    configure()
    panels = {"A": build_a(),
              "B": remove_embedded_panel_letter(ROOT / "figures/jtm_main_figure5_wave9/panels/Figure_5C_pathway_bubble_Xu2026_Fig3CF_relaxed.pdf", "C"),
              "C": remove_embedded_panel_letter(ROOT / "figures/jtm_main_figure5_wave9/panels/Figure_5E_real_perturbation_color_heatmap.pdf", "E"),
              "D": remove_embedded_panel_letter(ROOT / "figures/jtm_main_figure5_wave9/panels/Figure_5F_Core12_forest_Nicolle2019_Fig4f.pdf", "F"),
              "E": build_e()}
    outputs = assemble(panels)
    audit(panels, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
