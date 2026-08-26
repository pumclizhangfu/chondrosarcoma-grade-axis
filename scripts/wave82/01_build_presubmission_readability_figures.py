#!/usr/bin/env python3
"""Wave82 submission-readability rebuild for Figures 2, 5 and 6.

This script is display-only. It preserves every frozen statistic and the
published visual prototypes used in the accepted Wave65/Wave73 canvases.
Figure 2A is a family-level view of the complete 113-workflow registry; the
complete workflow-level display remains Supplementary Figure S5/Table S4.
Figures 5 and 6 retain their panel structures, palettes and plot grammars and
only receive a minimum-font/spacing pass.
"""

from __future__ import annotations

from contextlib import contextmanager
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave82_mplcache")

import fitz
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, font_manager
from matplotlib.lines import Line2D
from matplotlib.text import Text
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures" / "wave82_presubmission_readability"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave82_presubmission_readability"
PT_PER_MM = 72.0 / 25.4
MM = 1.0 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0

CANVAS = "#FFFFFF"
INK = "#222222"
SOFT = "#676767"
RULE = "#D9D9D9"
HEAT_LOW = "#2C7FB8"
HEAT_MID = "#F7F7F7"
HEAT_HIGH = "#D6604D"
MERGED_BAR = "#377EB8"


def configure() -> None:
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 6.0,
        "axes.titlesize": 6.8,
        "axes.labelsize": 5.8,
        "xtick.labelsize": 5.3,
        "ytick.labelsize": 5.3,
        "legend.fontsize": 5.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": CANVAS,
        "savefig.facecolor": CANVAS,
    })


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@contextmanager
def minimum_text_size(points: float):
    """Apply a display-only font floor while a locked panel is re-rendered."""
    original_set = Text.set_fontsize
    original_draw = Text.draw

    def floored(self, fontsize):
        try:
            fontsize = max(float(fontsize), points)
        except (TypeError, ValueError):
            pass
        return original_set(self, fontsize)

    def draw_floored(self, renderer):
        if self.get_text() and self.get_fontsize() < points:
            original_set(self, points)
        return original_draw(self, renderer)

    Text.set_fontsize = floored
    Text.draw = draw_floored
    try:
        yield
    finally:
        Text.set_fontsize = original_set
        Text.draw = original_draw


def save_fixed(fig: plt.Figure, stem: str, width_mm: float, height_mm: float) -> Path:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.set_size_inches(width_mm * MM, height_mm * MM)
    fig.savefig(pdf, facecolor=CANVAS)
    fig.savefig(png, dpi=600, facecolor=CANVAS)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, dpi=(600, 600), compression="tiff_lzw")
    return pdf


def render_figure2_family_summary() -> Path:
    source = pd.read_csv(
        ROOT / "results/figure_template_audit/wave1_sources/G5_F13_Xu2026_Fig5A_113_workflow_source.tsv",
        sep="\t",
    )
    registry = pd.read_csv(ROOT / "manuscript/Supplementary_Table_S4_113_workflow_registry.tsv", sep="\t")
    joined = source.merge(
        registry[["workflow_id", "classifier_family"]], on="workflow_id", how="left", validate="one_to_one"
    )
    if joined.classifier_family.isna().any() or len(joined) != 113:
        raise RuntimeError("The frozen 113-workflow registry could not be joined completely")
    blocks = ["R01-R05", "R06-R10", "R11-R15", "R16-R20"]
    summary = joined.groupby("classifier_family", as_index=False).agg(
        workflow_n=("workflow_id", "size"),
        **{f"{column}_median": (column, "median") for column in blocks},
        merged_auc_median=("Merged AUC", "median"),
        merged_auc_min=("Merged AUC", "min"),
        merged_auc_max=("Merged AUC", "max"),
    )
    summary = summary.sort_values(
        ["merged_auc_median", "classifier_family"], ascending=[True, True], kind="stable"
    ).reset_index(drop=True)
    summary.to_csv(RESULTS / "Figure_2A_113_workflow_family_summary.tsv", sep="\t", index=False)
    joined.to_csv(RESULTS / "Figure_2A_113_workflow_complete_joined_source.tsv", sep="\t", index=False)

    width_mm, height_mm = 160.0, 94.0
    fig = plt.figure(figsize=(width_mm * MM, height_mm * MM), facecolor=CANVAS)
    heat = fig.add_axes([0.245, 0.17, 0.325, 0.71])
    bar = fig.add_axes([0.635, 0.17, 0.335, 0.71], sharey=heat)
    cmap = colors.LinearSegmentedColormap.from_list(
        "xu_fig5a_family_auc", [HEAT_LOW, HEAT_MID, HEAT_HIGH], N=256
    )
    norm = colors.Normalize(vmin=0.55, vmax=0.85, clip=True)
    values = summary[[f"{column}_median" for column in blocks]].to_numpy()
    heat.imshow(values, aspect="auto", interpolation="none", cmap=cmap, norm=norm, origin="lower")
    heat.set_xticks(range(4), blocks, fontweight="bold")
    labels = [f"{row.classifier_family}  (n={int(row.workflow_n)})" for row in summary.itertuples()]
    heat.set_yticks(range(len(summary)), labels, fontweight="bold")
    heat.tick_params(axis="x", length=0, pad=3)
    heat.tick_params(axis="y", length=0, pad=4)
    heat.set_xticks(np.arange(-0.5, 4, 1), minor=True)
    heat.set_yticks(np.arange(-0.5, len(summary), 1), minor=True)
    heat.grid(which="minor", color=CANVAS, linewidth=0.7)
    heat.tick_params(which="minor", bottom=False, left=False)
    for spine in heat.spines.values():
        spine.set_visible(False)
    for row in range(len(summary)):
        for column in range(4):
            heat.text(column, row, f"{values[row, column]:.3f}", ha="center", va="center",
                      fontsize=5.2, fontweight="bold", color="#111111")

    y = np.arange(len(summary))
    median = summary.merged_auc_median.to_numpy()
    lower = median - summary.merged_auc_min.to_numpy()
    upper = summary.merged_auc_max.to_numpy() - median
    bar.barh(y, median, height=0.64, color=MERGED_BAR, edgecolor=CANVAS, linewidth=0.4, zorder=2)
    bar.errorbar(median, y, xerr=[lower, upper], fmt="none", ecolor="#173F5F",
                 elinewidth=0.8, capsize=1.7, capthick=0.8, zorder=3)
    bar.set_xlim(0.60, 0.84)
    bar.set_xticks([0.60, 0.70, 0.80])
    bar.set_xlabel("Merged AUC", fontweight="bold", labelpad=2)
    bar.tick_params(axis="x", length=2, pad=2)
    bar.tick_params(axis="y", left=False, labelleft=False)
    bar.spines[["top", "right", "left"]].set_visible(False)
    bar.spines["bottom"].set_linewidth(0.5)
    bar.grid(axis="x", color="#EEEEEE", linewidth=0.5, zorder=0)
    for row, value in enumerate(median):
        bar.text(value - 0.003, row, f"{value:.3f}", ha="right", va="center",
                 fontsize=5.0, fontweight="bold", color="white")

    fig.text(0.022, 0.965, "113-workflow performance by classifier family", ha="left", va="top",
             fontsize=7.0, fontweight="bold", color=INK)
    fig.text(0.022, 0.915, "Median repeated-block AUC; merged bars show median and complete workflow range",
             ha="left", va="top", fontsize=5.2, color=SOFT)
    cax = fig.add_axes([0.245, 0.055, 0.325, 0.018])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([0.55, 0.70, 0.85])
    cb.ax.tick_params(labelsize=5.0, length=1.5, pad=1)
    cb.outline.set_linewidth(0.4)
    cb.set_label("Block AUC", fontsize=5.2, fontweight="bold", labelpad=-12, x=-0.15)
    return save_fixed(fig, "Figure_2A_family_summary_Xu2026_Fig5A", width_mm, height_mm)


def rebuild_figure2_support_panels() -> dict[str, Path]:
    wave39 = load_module(ROOT / "scripts/wave39/01_build_figure2_split_113_literature_locked.py", "wave82_wave39")
    wave39.PANELS = PANELS
    wave39.RESULTS = RESULTS
    wave39.configure()
    with minimum_text_size(5.8):
        b = wave39.build_panel_b()[0][0]
    with minimum_text_size(5.0):
        c = wave39.build_panel_c()[0][0]
        d = wave39.build_panel_d()[0][0]

    wave40 = load_module(ROOT / "scripts/wave40/01_upgrade_figure2E_grouped_table_forest.py", "wave82_wave40")
    wave40.PANELS = PANELS
    wave40.RESULTS = RESULTS
    wave40.configure()
    with minimum_text_size(5.0):
        e = wave40.render_panel(wave40.read_source())[0]
    return {"A": render_figure2_family_summary(), "B": b, "C": c, "D": d, "E": e}


def rebuild_figure5_panels() -> dict[str, Path]:
    old = ROOT / "figures/jtm_main_figures_wave65_positive_core_candidate/panels"
    sources = {
        "A": old.parent.parent / "jtm_main_figure5_wave51/panels/Figure_5A_FOXM1_patient_violins_Barkley_Nicolle.pdf",
        "D": ROOT / "figures/gate23/publication_v10/G23_F03_WGCNA_preservation_dotmatrix_v10.pdf",
    }
    # The A path above is made explicit here to avoid relying on parent traversal.
    sources["A"] = ROOT / "figures/jtm_main_figure5_wave51/panels/Figure_5A_FOXM1_patient_violins_Barkley_Nicolle.pdf"

    wave50 = load_module(ROOT / "scripts/wave50/01_upgrade_figure5_literature_locked.py", "wave82_wave50")
    wave50.PANELS = PANELS
    wave50.RESULTS = RESULTS
    wave50.configure()
    with minimum_text_size(6.0):
        sources["B"] = wave50.build_b()

    wave51 = load_module(ROOT / "scripts/wave51/01_rebuild_figure5_six_panel_narrative.py", "wave82_wave51")
    wave51.PANELS = PANELS
    wave51.RESULTS = RESULTS
    wave51.configure()
    for filename in ["Figure_5E_Core12_fgsea_summary.tsv", "Figure_5E_Core12_running_enrichment_traces.tsv.gz"]:
        shutil.copy2(ROOT / "results/wave51_figure5" / filename, RESULTS / filename)
    with minimum_text_size(5.8):
        sources["C"] = wave51.build_c()
    with minimum_text_size(5.2):
        sources["E"] = wave51.build_e_v8_exact_facsimile()
    return sources


def render_figure6_forest() -> Path:
    frame = pd.read_csv(ROOT / "results/gate15_review/G15_F02C_source.tsv", sep="\t")
    plot_frame = frame.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot_frame))
    fig, axis = plt.subplots(figsize=(79 * MM, 58 * MM))
    fig.subplots_adjust(left=0.27, right=0.54, bottom=0.19, top=0.80)
    for index in range(len(plot_frame)):
        if index % 2 == 0:
            axis.axhspan(index - 0.48, index + 0.48, color="#EDEDED", zorder=0)
    for index, result in plot_frame.iterrows():
        primary = result.visual_role == "primary"
        colour = "#E31A1C" if primary else "#BEBEBE"
        axis.errorbar(result.hr, index,
                      xerr=[[result.hr - result.ci_low], [result.ci_high - result.hr]],
                      fmt="s", color=colour, ecolor=colour,
                      markersize=4.3 if primary else 3.7,
                      linewidth=0.9 if primary else 0.7, capsize=0, zorder=3)
        axis.text(1.07, index,
                  f"{result.hr:.2f} ({result.ci_low:.2f}, {result.ci_high:.2f}); P={result.p:.3f}",
                  transform=axis.get_yaxis_transform(), fontsize=5.0, va="center", ha="left",
                  color="#000000" if primary else "#666666")
    axis.axvline(1, color="#000000", linestyle="--", linewidth=0.65)
    axis.set_xscale("log")
    axis.set_xlim(0.05, 20)
    axis.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])
    axis.set_yticks(y, plot_frame.display_label)
    axis.set_xlabel("Hazard ratio (95% CI)", fontsize=5.2, labelpad=2)
    axis.spines[["top", "right"]].set_visible(False)
    axis.tick_params(labelsize=5.0, width=0.6, length=2, pad=1.5)
    fig.text(0.27, 0.94, "Univariable overall survival associations", ha="left", va="top",
             fontsize=6.2, fontweight="bold")
    fig.text(0.27, 0.865, "n=49; 12 deaths", ha="left", va="top", fontsize=5.0, color=SOFT)
    return save_fixed(fig, "Figure_6B_univariable_Cox_forest_Nicolle2019", 79, 58)


def rebuild_figure6_panels() -> dict[str, Path]:
    wave65 = load_module(ROOT / "scripts/wave65/01_build_positive_core_main_figures.py", "wave82_wave65")
    wave65.PANELS = PANELS
    wave65.RESULTS = RESULTS
    with minimum_text_size(5.0):
        a = wave65.render_core12_km_landscape()
        c = wave65.render_liana_landscape()
        e = wave65.render_cal78_core12_ranked_bar()
    return {
        "A": a,
        "B": render_figure6_forest(),
        "C": c,
        "D": ROOT / "figures/jtm_main_figure6_wave53/panels/Figure_6E_CAL78_dependency_probability_Bailey2023_grammar.pdf",
        "E": e,
    }


def mm_rect(x: float, y: float, w: float, h: float) -> fitz.Rect:
    return fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM)


def fitted_rect(source_rect: fitz.Rect, target: fitz.Rect) -> fitz.Rect:
    source_aspect = source_rect.width / source_rect.height
    target_aspect = target.width / target.height
    if source_aspect > target_aspect:
        width = target.width
        height = width / source_aspect
        return fitz.Rect(target.x0, target.y0 + (target.height - height) / 2,
                         target.x1, target.y0 + (target.height + height) / 2)
    height = target.height
    width = height * source_aspect
    return fitz.Rect(target.x0 + (target.width - width) / 2, target.y0,
                     target.x0 + (target.width + width) / 2, target.y1)


def compose(figure: int, sources: dict[str, Path], slots: dict[str, tuple[float, float, float, float]],
            letters: dict[str, tuple[float, float]]) -> tuple[Path, list[dict[str, object]]]:
    document = fitz.open()
    page = document.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    font_path = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    font_name = f"W82F{figure}Bold"
    page.insert_font(fontname=font_name, fontfile=font_path)
    rows: list[dict[str, object]] = []
    for panel in slots:
        path = sources[panel]
        source = fitz.open(path)
        target = mm_rect(*slots[panel])
        fitted = fitted_rect(source[0].rect, target)
        page.show_pdf_page(fitted, source, 0, keep_proportion=True, overlay=True)
        source.close()
        page.insert_text((letters[panel][0] * PT_PER_MM, letters[panel][1] * PT_PER_MM), panel,
                         fontsize=10.0, fontname=font_name, color=(0.07, 0.09, 0.12), overlay=True)
        rows.append({
            "figure": figure, "panel": panel, "source_pdf": str(path.relative_to(ROOT)),
            "source_sha256": sha256(path), "slot": ",".join(map(str, slots[panel])),
            "fitted_width_mm": fitted.width / PT_PER_MM, "fitted_height_mm": fitted.height / PT_PER_MM,
        })
    stem = OUT / f"Figure_{figure}_170x225mm_wave82_presubmission_v1"
    pdf = stem.with_suffix(".pdf")
    document.save(pdf, garbage=4, deflate=True)
    document.close()
    rendered = fitz.open(pdf)
    pix300 = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image300 = Image.frombytes("RGB", (pix300.width, pix300.height), pix300.samples)
    image300.save(stem.with_suffix(".png"), dpi=(300, 300))
    ImageOps.grayscale(image300).save(OUT / f"Figure_{figure}_wave82_grayscale_check.png", dpi=(300, 300))
    pix600 = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix600.width, pix600.height), pix600.samples).save(
        stem.with_suffix(".tiff"), dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf, rows


def audit(pdf: Path, expected_letters: str) -> dict[str, object]:
    document = fitz.open(pdf)
    page = document[0]
    rect = page.rect
    spans = [s for b in page.get_text("dict")["blocks"] for line in b.get("lines", [])
             for s in line.get("spans", []) if s.get("text", "").strip()]
    outside = [s for s in spans if s["bbox"][0] < -0.2 or s["bbox"][1] < -0.2
               or s["bbox"][2] > rect.width + 0.2 or s["bbox"][3] > rect.height + 0.2]
    text = page.get_text().replace("\u00ad", "-").replace("\u00a0", " ")
    row = {
        "file": str(pdf.relative_to(ROOT)),
        "single_page": document.page_count == 1,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "panel_letters_present": all(letter in text for letter in expected_letters),
        "out_of_bounds_text_count": len(outside),
        "minimum_text_pt": min(s["size"] for s in spans),
        "minimum_text_4_8pt_pass": min(s["size"] for s in spans) >= 4.8,
        "unembedded_font_count": sum(1 for font in page.get_fonts(full=True) if font[0] == 0 or font[2] in {"Type1", "MMType1"}),
        "forbidden_marker_count": sum(token.lower() in text.lower() for token in ["provisional", "Targeted spatial audit"]),
        "sha256": sha256(pdf),
    }
    document.close()
    return row


def main() -> None:
    configure()
    PANELS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    figure2 = rebuild_figure2_support_panels()
    figure5 = rebuild_figure5_panels()
    figure6 = rebuild_figure6_panels()
    specifications = {
        2: (figure2,
            {"A": (5, 4, 160, 94), "B": (5, 102, 53, 118), "C": (62, 103, 47, 49),
             "D": (114, 103, 51, 49), "E": (62, 158, 103, 62)},
            {"A": (1.5, 8), "B": (1.5, 106), "C": (58.5, 107), "D": (110.5, 107), "E": (58.5, 162)}),
        5: (figure5,
            {"A": (5, 4, 75, 58), "B": (85, 4, 80, 58), "C": (5, 65, 53, 55),
             "D": (62, 65, 103, 55), "E": (5, 124, 160, 96)},
            {"A": (1.5, 8), "B": (81.5, 8), "C": (1.5, 69), "D": (58.5, 69), "E": (1.5, 128)}),
        6: (figure6,
            {"A": (5, 4, 76, 58), "B": (86, 4, 79, 58), "C": (5, 65, 160, 74),
             "D": (5, 143, 77, 45), "E": (88, 143, 77, 77)},
            {"A": (1.5, 8), "B": (82.5, 8), "C": (1.5, 69), "D": (1.5, 147), "E": (84.5, 147)}),
    }
    layout_rows: list[dict[str, object]] = []
    qc_rows: list[dict[str, object]] = []
    for figure, (sources, slots, letters) in specifications.items():
        pdf, rows = compose(figure, sources, slots, letters)
        layout_rows.extend(rows)
        qc_rows.append(audit(pdf, "ABCDE"))

    review = fitz.open()
    for figure in [2, 5, 6]:
        source = fitz.open(OUT / f"Figure_{figure}_170x225mm_wave82_presubmission_v1.pdf")
        review.insert_pdf(source)
        source.close()
    review_path = OUT / "Figures_2_5_6_wave82_readability_review.pdf"
    review.save(review_path, garbage=4, deflate=True)
    review.close()

    qc = pd.DataFrame(qc_rows)
    pd.DataFrame(layout_rows).to_csv(RESULTS / "wave82_figure_layout.tsv", sep="\t", index=False)
    qc.to_csv(RESULTS / "wave82_figure_readability_qc.tsv", sep="\t", index=False)
    passed = (
        qc.single_page & qc.panel_letters_present & qc.out_of_bounds_text_count.eq(0)
        & qc.minimum_text_4_8pt_pass & qc.unembedded_font_count.eq(0)
        & qc.forbidden_marker_count.eq(0)
    ).all()
    metadata = {
        "status": "PASS" if passed else "FAIL",
        "statistics_refit": False,
        "palette_changed": False,
        "published_grammar_changed": False,
        "figure2_complete_113_registry_location": ["Supplementary Figure S5", "Supplementary Table S4"],
        "review_copy": str(review_path.relative_to(ROOT)),
        "review_copy_sha256": sha256(review_path),
        "qc": qc.to_dict(orient="records"),
    }
    (RESULTS / "wave82_readability_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metadata, indent=2))
    if not passed:
        raise RuntimeError(metadata)


if __name__ == "__main__":
    main()
