#!/usr/bin/env python3
"""Build Wave65 positive-core main Figures 3, 5 and 6.

The build is display-only. It reuses frozen statistics and published plot
grammars, promotes positive cross-platform, cross-omic, module, clinical and
functional evidence, and leaves all negative boundary analyses in the
supplementary record. Wave64 files are never overwritten.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import re
import shutil
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/chondrosarcoma_wave65_mplcache")

import fitz
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib import font_manager
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/jtm_main_figures_wave65_positive_core_candidate"
PANELS = OUT / "panels"
RESULTS = ROOT / "results/wave65_positive_core_figures"
LOCK = ROOT / "config/wave65_positive_core_figure_lock.tsv"
PT_PER_MM = 72.0 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
INK = (0.07, 0.09, 0.12)
NEAR_WHITE = "#F7F7F7"
VERSION = "v2"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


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


def place_pdf(page: fitz.Page, path: Path, slot: tuple[float, float, float, float]) -> dict[str, float]:
    source = fitz.open(path)
    target = mm_rect(*slot)
    fitted = fitted_rect(source[0].rect, target)
    page.show_pdf_page(fitted, source, 0, keep_proportion=True, overlay=True)
    source.close()
    return {
        "slot_x_mm": slot[0], "slot_y_mm": slot[1],
        "slot_width_mm": slot[2], "slot_height_mm": slot[3],
        "fitted_width_mm": fitted.width / PT_PER_MM,
        "fitted_height_mm": fitted.height / PT_PER_MM,
    }


def add_font(page: fitz.Page, name: str, weight: str = "normal") -> str:
    path = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight=weight),
        fallback_to_default=True,
    )
    font_name = f"{name}{weight.title()}"
    page.insert_font(fontname=font_name, fontfile=path)
    return font_name


def add_letter(page: fitz.Page, letter: str, x: float, y: float, font: str) -> None:
    page.insert_text((x * PT_PER_MM, y * PT_PER_MM), letter,
                     fontsize=10.0, fontname=font, color=INK, overlay=True)


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def render_chrome_patient_tracks() -> Path:
    """Render the existing Cardoso-style ordered-patient panel without a panel letter."""
    module = load_module(ROOT / "scripts/wave64/03_render_chrome_paired_figure.py", "wave64_chrome")
    paired = pd.read_csv(
        ROOT / "results/wave64_chrome_paired_analysis/wave64_paired_analysis_dataset.tsv",
        sep="\t", na_values="NA",
    )
    fig, axis = plt.subplots(figsize=(160 / 25.4, 82 / 25.4))
    fig.subplots_adjust(left=0.115, right=0.985, bottom=0.315, top=0.965)
    module.plot_patient_tracks(axis, paired)
    for artist in list(axis.texts):
        if artist.get_text() == "B":
            artist.remove()
    stem = PANELS / "Figure_3E_CHROME_patient_tracks_Cardoso2026"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches=None)
    fig.savefig(stem.with_suffix(".png"), facecolor="white", dpi=600, bbox_inches=None)
    plt.close(fig)
    return stem.with_suffix(".pdf")


def render_liana_landscape() -> Path:
    """Render frozen top-15 LIANA contrasts in the locked protocol-Figure-4 grammar."""
    frame = pd.read_csv(ROOT / "results/figure6_review/G19_F03B_source.tsv", sep="\t")
    frame = frame.sort_values(
        ["abs_median_delta", "n_evaluable_patients", "interaction"],
        ascending=[False, False, True],
    ).head(15).copy()
    contrast_order = list(dict.fromkeys(frame["contrast"].tolist()))
    contrast_labels = {
        "TME to malignant | myeloid": "TME→Mal\nMyeloid",
        "malignant to TME | myeloid": "Mal→TME\nMyeloid",
        "TME to malignant | fibroblast_stromal": "TME→Mal\nFibroblast",
        "malignant to TME | fibroblast_stromal": "Mal→TME\nFibroblast",
        "malignant to TME | pericyte": "Mal→TME\nPericyte",
    }
    y_levels = frame["interaction"].tolist()[::-1]
    x = [contrast_order.index(value) for value in frame["contrast"]]
    y = [y_levels.index(value) for value in frame["interaction"]]
    vmax = max(abs(frame["median_delta_strength"].min()), abs(frame["median_delta_strength"].max()))
    cmap = LinearSegmentedColormap.from_list("liana_protocol", ["#3B4CC0", NEAR_WHITE, "#B40426"])
    norm = colors.TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    fig, axis = plt.subplots(figsize=(160 / 25.4, 72 / 25.4))
    fig.subplots_adjust(left=0.285, right=0.955, bottom=0.245, top=0.88)
    scatter = axis.scatter(
        x, y,
        s=18 + 18 * frame["n_evaluable_patients"],
        c=frame["median_delta_strength"], cmap=cmap, norm=norm,
        edgecolor="white", linewidth=0.45,
    )
    axis.set_xticks(range(len(contrast_order)), [contrast_labels.get(v, v) for v in contrast_order])
    axis.set_yticks(range(len(y_levels)), [value.replace("_", "/") for value in y_levels])
    axis.tick_params(axis="x", length=0, labelsize=4.7, pad=2)
    axis.tick_params(axis="y", length=0, labelsize=4.55, pad=2)
    axis.grid(axis="both", color="#ECECEC", lw=0.4)
    axis.set_axisbelow(True)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.spines["left"].set_visible(False)
    axis.spines["bottom"].set_visible(False)
    axis.set_title("Patient-recurrent LIANA ligand–receptor contrasts", loc="left",
                   fontsize=6.2, fontweight="bold", pad=4)
    colorbar = fig.colorbar(scatter, ax=axis, fraction=0.024, pad=0.018, aspect=18)
    colorbar.set_label("median high−low strength", fontsize=4.5, labelpad=1)
    colorbar.ax.tick_params(labelsize=4.2, length=2, pad=1)
    handles = [
        Line2D([], [], marker="o", ls="none", markersize=np.sqrt(18 + 18 * n) / 1.35,
               markerfacecolor="#C8C8C8", markeredgecolor="white", label=f"n={n}")
        for n in [3, 4, 5, 6]
    ]
    axis.legend(handles=handles, title="patients", frameon=False, ncol=4,
                loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0,
                handletextpad=0.12, columnspacing=0.45, fontsize=4.2, title_fontsize=4.5)
    stem = PANELS / "Figure_6C_LIANA_landscape_protocol_Fig4"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches=None)
    fig.savefig(stem.with_suffix(".png"), facecolor="white", dpi=600, bbox_inches=None)
    plt.close(fig)
    return stem.with_suffix(".pdf")


def render_core12_km_landscape() -> Path:
    """Refit the frozen KM curve to its landscape slot without re-estimation."""
    curve = pd.read_csv(ROOT / "results/gate15/gate15_km_curve_source.tsv", sep="\t")
    risk = pd.read_csv(ROOT / "results/gate15/gate15_km_risk_table.tsv", sep="\t")
    summary = pd.read_csv(ROOT / "results/gate15/gate15_km_summary.tsv", sep="\t")
    values = dict(zip(summary["metric"], summary["value"]))
    palette = {"Low": "#2166AC", "High": "#A63C1C"}
    fig = plt.figure(figsize=(76 / 25.4, 58 / 25.4))
    survival = fig.add_axes([0.17, 0.36, 0.80, 0.59])
    risk_axis = fig.add_axes([0.17, 0.105, 0.80, 0.18], sharex=survival)
    for group in ["Low", "High"]:
        subset = curve.loc[curve["score_group"].eq(group)].sort_values("time")
        survival.step(subset["time"], subset["survival"], where="post",
                      color=palette[group], lw=1.15, label=group)
        censored = subset.loc[subset["n_censor"].gt(0)]
        survival.scatter(censored["time"], censored["survival"], marker="+",
                         s=9, color=palette[group], linewidths=0.65, zorder=3)
    survival.set_xlim(0, 144)
    survival.set_ylim(0, 1.02)
    survival.set_xticks([0, 24, 48, 72, 96, 120, 144])
    survival.set_yticks(np.linspace(0, 1, 6))
    survival.set_ylabel("Overall survival", fontsize=5.2, labelpad=2)
    survival.tick_params(axis="both", labelsize=4.4, length=2, width=0.55, pad=1.5)
    survival.tick_params(axis="x", labelbottom=False)
    survival.spines["top"].set_visible(False)
    survival.spines["right"].set_visible(False)
    survival.spines["left"].set_linewidth(0.6)
    survival.spines["bottom"].set_linewidth(0.6)
    survival.legend(frameon=False, fontsize=4.5, loc="upper right",
                    handlelength=1.6, borderaxespad=0.2, labelspacing=0.25)
    survival.text(0.98, 0.06, f"Log-rank P={float(values['logrank_p']):.3f}",
                  transform=survival.transAxes, ha="right", va="bottom", fontsize=4.5)

    times = [0, 24, 48, 72, 96, 120]
    for row_index, group in enumerate(["High", "Low"]):
        subset = risk.loc[risk["score_group"].eq(group)].set_index("time")
        y = 1 - row_index
        for time in times:
            risk_axis.text(time, y, str(int(subset.loc[time, "n_risk"])),
                           ha="left" if time == 0 else "center", va="center",
                           fontsize=4.3, color=palette[group])
    risk_axis.set_ylim(-0.55, 1.55)
    risk_axis.set_yticks([1, 0], ["High", "Low"])
    risk_axis.set_xticks([0, 24, 48, 72, 96, 120, 144])
    risk_axis.set_xlabel("Time (months)", fontsize=5.0, labelpad=1)
    risk_axis.tick_params(axis="x", labelsize=4.3, length=2, width=0.5, pad=1.5)
    risk_axis.tick_params(axis="y", labelsize=4.3, length=0, pad=2)
    for label, group in zip(risk_axis.get_yticklabels(), ["High", "Low"]):
        label.set_color(palette[group])
    for spine in risk_axis.spines.values():
        spine.set_visible(False)
    risk_axis.text(-0.16, 1.1, "At risk", transform=risk_axis.transAxes,
                   fontsize=4.4, ha="left", va="center")
    stem = PANELS / "Figure_6A_Core12_KM_Nicolle_landscape"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches=None)
    fig.savefig(stem.with_suffix(".png"), facecolor="white", dpi=600, bbox_inches=None)
    plt.close(fig)
    return stem.with_suffix(".pdf")


def render_cal78_core12_ranked_bar() -> Path:
    """Render the 12 frozen Core12 effects in the locked Xu ranked-bar grammar."""
    frame = pd.read_csv(
        ROOT / "results/gate12/gate12_cal78_fixed_gene_dependency.tsv", sep="\t"
    )
    frame = frame.loc[frame["gene_set"].eq("core12")].sort_values(
        ["gene_effect", "gene"], ascending=[True, True]
    )
    fig, axis = plt.subplots(figsize=(77 / 25.4, 77 / 25.4))
    fig.subplots_adjust(left=0.25, right=0.965, bottom=0.17, top=0.84)
    y = np.arange(len(frame))
    axis.barh(y, frame["gene_effect"], color="#CC6C6C",
              edgecolor="#202020", linewidth=0.38, height=0.65, zorder=2)
    axis.axvline(0, color="#202020", lw=0.65)
    axis.axvline(-0.5, color="#606060", ls="--", lw=0.55)
    axis.axvline(-1.0, color="#606060", ls=":", lw=0.6)
    axis.set_yticks(y, frame["gene"])
    axis.invert_yaxis()
    axis.set_xlim(-3.3, 0.15)
    axis.set_xticks([-3, -2, -1, 0])
    axis.set_xlabel("Chronos gene effect", fontsize=5.1, labelpad=2)
    axis.tick_params(axis="x", labelsize=4.5, length=2, width=0.5, pad=1.5)
    axis.tick_params(axis="y", labelsize=4.65, length=0, pad=2)
    axis.grid(axis="x", color="#EBEBEB", lw=0.4, zorder=0)
    axis.set_axisbelow(True)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.spines["left"].set_visible(False)
    axis.spines["bottom"].set_linewidth(0.55)
    axis.set_title("CAL-78 Core12 dependency", loc="left", fontsize=6.1,
                   fontweight="bold", pad=11)
    axis.text(0, 1.015, "7/12 robust; 5/12 strong dependencies",
              transform=axis.transAxes, ha="left", va="bottom", fontsize=4.5)
    axis.text(-0.5, -0.92, "robust", ha="center", va="bottom", fontsize=4.1,
              color="#606060")
    axis.text(-1.0, -0.92, "strong", ha="center", va="bottom", fontsize=4.1,
              color="#606060")
    stem = PANELS / "Figure_6E_CAL78_core12_ranked_bar_Xu2026"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches=None)
    fig.savefig(stem.with_suffix(".png"), facecolor="white", dpi=600, bbox_inches=None)
    plt.close(fig)
    return stem.with_suffix(".pdf")


def source_map(figure: int) -> dict[str, Path]:
    lock = pd.read_csv(LOCK, sep="\t")
    subset = lock.loc[lock["figure"].eq(figure)]
    return {row.panel: ROOT / row.source_asset for row in subset.itertuples(index=False)}


def compose(figure: int, slots: dict[str, tuple[float, float, float, float]],
            letters: dict[str, tuple[float, float]]) -> tuple[fitz.Document, list[dict[str, object]]]:
    sources = source_map(figure)
    document = fitz.open()
    page = document.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    bold = add_font(page, f"W65F{figure}", "bold")
    rows: list[dict[str, object]] = []
    for panel, slot in slots.items():
        source = sources[panel]
        row: dict[str, object] = {
            "figure": figure, "panel": panel,
            "source_pdf": str(source.relative_to(ROOT)),
        }
        row.update(place_pdf(page, source, slot))
        rows.append(row)
        add_letter(page, panel, *letters[panel], bold)
    return document, rows


def build_figure3() -> tuple[fitz.Document, list[dict[str, object]]]:
    slots = {
        "A": (5, 4, 76, 62), "B": (86, 4, 79, 62),
        "C": (5, 70, 76, 55), "D": (86, 70, 79, 55),
        "E": (5, 130, 160, 90),
    }
    letters = {"A": (1.5, 8), "B": (82.5, 8), "C": (1.5, 74),
               "D": (82.5, 74), "E": (1.5, 134)}
    return compose(3, slots, letters)


def build_figure5() -> tuple[fitz.Document, list[dict[str, object]]]:
    slots = {
        "A": (5, 4, 75, 58), "B": (85, 4, 80, 58),
        "C": (5, 65, 53, 55), "D": (62, 65, 103, 55),
        "E": (5, 124, 160, 96),
    }
    letters = {"A": (1.5, 8), "B": (81.5, 8), "C": (1.5, 69),
               "D": (58.5, 69), "E": (1.5, 128)}
    return compose(5, slots, letters)


def build_figure6() -> tuple[fitz.Document, list[dict[str, object]]]:
    slots = {
        "A": (5, 4, 76, 58), "B": (86, 4, 79, 58),
        "C": (5, 65, 160, 74),
        "D": (5, 143, 77, 45), "E": (88, 143, 77, 77),
    }
    letters = {"A": (1.5, 8), "B": (82.5, 8), "C": (1.5, 69),
               "D": (1.5, 147), "E": (84.5, 147)}
    return compose(6, slots, letters)


def export(document: fitz.Document, figure: int) -> tuple[Path, Path, Path, Path]:
    stem = OUT / f"Figure_{figure}_170x225mm_JTM_wave65_positive_core_{VERSION}"
    pdf, png, tiff = stem.with_suffix(".pdf"), stem.with_suffix(".png"), stem.with_suffix(".tiff")
    gray = OUT / f"Figure_{figure}_wave65_positive_core_{VERSION}_grayscale_check.png"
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


def audit(figure: int, pdf: Path, expected_letters: str) -> dict[str, object]:
    document = fitz.open(pdf)
    page = document[0]
    rect = page.rect
    spans = [
        span for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", []) for span in line.get("spans", [])
        if span.get("text", "").strip()
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.2 or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2 or span["bbox"][3] > rect.height + 0.2
    ]
    text = page.get_text().replace("\u00ad", "-").replace("\u00a0", " ")
    unembedded = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    minimum = min(span["size"] for span in spans)
    row = {
        "figure": figure,
        "single_page": document.page_count == 1,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "dimension_pass": abs(rect.width / PT_PER_MM - 170.0) < 0.05 and abs(rect.height / PT_PER_MM - 225.0) < 0.05,
        "panel_letters_present": all(letter in text for letter in expected_letters),
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "minimum_text_pt": minimum,
        "minimum_text_pass": minimum >= 3.8,
        "forbidden_marker_count": len(re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)),
        "audit_banner_count": sum(token in text for token in [
            "POST-HOC SENSITIVITY", "Targeted spatial audit", "FROZEN TOP-20",
            "INFERRED NOMINATION", "IN SILICO PERTURBATION",
        ]),
        "pdf_sha256": sha256(pdf),
    }
    document.close()
    return row


def copy_unchanged_figure(figure: int) -> None:
    source_stem = ROOT / "figures/jtm_main_figures_wave64_clean_candidate" / f"Figure_{figure}_170x225mm_JTM_wave64_clean_v2"
    target_stem = OUT / f"Figure_{figure}_170x225mm_JTM_wave65_positive_core_{VERSION}"
    for suffix in [".pdf", ".png", ".tiff"]:
        shutil.copy2(source_stem.with_suffix(suffix), target_stem.with_suffix(suffix))
    gray_source = ROOT / "figures/jtm_main_figures_wave64_clean_candidate" / f"Figure_{figure}_wave64_clean_v2_grayscale_check.png"
    gray_target = OUT / f"Figure_{figure}_wave65_positive_core_{VERSION}_grayscale_check.png"
    shutil.copy2(gray_source, gray_target)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    PANELS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    render_chrome_patient_tracks()
    render_liana_landscape()
    render_core12_km_landscape()
    render_cal78_core12_ranked_bar()
    for figure in [1, 2, 4]:
        copy_unchanged_figure(figure)
    builders = {3: build_figure3, 5: build_figure5, 6: build_figure6}
    layout_rows: list[dict[str, object]] = []
    qc_rows: list[dict[str, object]] = []
    for figure, builder in builders.items():
        document, rows = builder()
        layout_rows.extend(rows)
        pdf, _, _, _ = export(document, figure)
        qc_rows.append(audit(figure, pdf, "ABCDE"))
    review = fitz.open()
    for figure in range(1, 7):
        source = fitz.open(OUT / f"Figure_{figure}_170x225mm_JTM_wave65_positive_core_{VERSION}.pdf")
        review.insert_pdf(source)
        source.close()
    review_path = OUT / f"JTM_Main_Figures_1_to_6_wave65_positive_core_{VERSION}_review_copy.pdf"
    review.save(review_path, garbage=4, deflate=True)
    review.close()
    qc = pd.DataFrame(qc_rows)
    pd.DataFrame(layout_rows).to_csv(RESULTS / "wave65_positive_core_layout.tsv", sep="\t", index=False)
    qc.to_csv(RESULTS / "wave65_positive_core_qc.tsv", sep="\t", index=False)
    pass_mask = (
        qc["single_page"] & qc["dimension_pass"] & qc["panel_letters_present"]
        & qc["out_of_bounds_text_count"].eq(0)
        & qc["unembedded_fonts"].fillna("").eq("")
        & qc["minimum_text_pass"] & qc["forbidden_marker_count"].eq(0)
        & qc["audit_banner_count"].eq(0)
    )
    metadata = {
        "status": "PASS" if pass_mask.all() else "FAIL",
        "review_copy": str(review_path.relative_to(ROOT)),
        "review_copy_sha256": sha256(review_path),
        "statistics_refit": False,
        "prototype_lock": str(LOCK.relative_to(ROOT)),
        "wave64_overwritten": False,
        "promoted_evidence": ["CHROME patient tracks", "WGCNA module preservation", "overall survival", "LIANA recurrence", "CAL-78 dependency"],
        "moved_from_main_canvas": ["three-cohort heterogeneity forest", "virtual perturbation", "GeoMx", "GDSC/PRISM", "MR/colocalization"],
    }
    (RESULTS / "wave65_positive_core_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(review_path)
    print(qc.to_string(index=False))
    if not pass_mask.all():
        raise RuntimeError(qc.loc[~pass_mask].to_dict(orient="records"))


if __name__ == "__main__":
    main()
