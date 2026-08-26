#!/usr/bin/env python3
"""Rebuild Figure 6C-F using registered published visual grammars.

Panels A-B are reused from the accepted Wave34 vector assets. No model is
refitted and no numerical result, threshold, evidence tier or analysis unit is
changed.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment/matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
OUT = ROOT / "figures/jtm_main_figure6_wave53"
PANELS = OUT / "panels"
RESULTS = ROOT / "results/wave53_figure6_cdef"
LOCK = ROOT / "config/wave53_figure6_cdef_published_prototype_lock.tsv"
for path in [OUT, PANELS, RESULTS]:
    path.mkdir(parents=True, exist_ok=True)

A_ACCEPTED = ROOT / "figures/jtm_main_figure6_wave34/panels/Figure_6A_GeoMx_patient_region_Ao2026_grammar.pdf"
B_ACCEPTED = ROOT / "figures/jtm_main_figure6_wave34/panels/Figure_6B_observable_effect_heatmap_published_grammar.pdf"

PAPER = "#FFFFFF"
INK = "#202428"
CONTEXT = "#687075"
GRID = "#D9DEDF"
PALE = "#EEF1F1"
SLATE = "#4F7899"
DEEP_BLUE = "#2C6E9F"
DEEP_RED = "#8F2D2C"
SOFT_RED = "#C47668"
NEUTRAL = "#C8CDCC"
SIGNED = LinearSegmentedColormap.from_list("signed", ["#2C7FB8", "#F7F7F7", "#D6604D"])
SENSITIVITY = LinearSegmentedColormap.from_list("sensitivity", ["#2C7FB8", "#F7F7F7", "#D6604D"])

CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
SHORT_CASES = {"NMS22-289343": "NMS22", "NMS23-471": "NMS23", "S08-25548": "S08", "S10-479": "S10"}


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 6.3,
            "axes.titlesize": 7.4,
            "axes.labelsize": 6.6,
            "xtick.labelsize": 5.7,
            "ytick.labelsize": 5.7,
            "legend.fontsize": 5.4,
            "axes.linewidth": 0.55,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def clean(ax: plt.Axes) -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines["left"].set_color("#92999B")
    ax.spines["bottom"].set_color("#92999B")
    ax.tick_params(direction="out", length=2.0, pad=1.5)


def save_panel(fig: plt.Figure, stem: str) -> Path:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.035)
    fig.savefig(png, dpi=420, bbox_inches="tight", pad_inches=0.035)
    fig.savefig(tiff, dpi=600, bbox_inches="tight", pad_inches=0.035, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf


def build_c() -> Path:
    frame = pd.read_csv(
        ROOT / "results/wave34_geomx_proliferation/wave34_geomx_aoi_scores.tsv.gz",
        sep="\t",
    ).rename(
        columns={
            "SlideName": "case_id",
            "Region": "region",
            "overlap_free_proliferation_score": "score",
        }
    )
    frame = frame.loc[frame.case_id.isin(CASES) & frame.region.isin(["tumor", "peritumor"]), ["case_id", "region", "score"]].copy()
    frame["case_id"] = pd.Categorical(frame.case_id, categories=CASES, ordered=True)
    frame = frame.sort_values(["case_id", "region"])
    frame.to_csv(RESULTS / "Figure_6C_AOI_distribution_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 1.78))
    positions, datasets, colors = [], [], []
    for index, case in enumerate(CASES):
        for offset, region, color in [(-0.18, "tumor", DEEP_RED), (0.18, "peritumor", SLATE)]:
            values = frame.loc[(frame.case_id == case) & (frame.region == region), "score"].dropna().to_numpy(float)
            positions.append(index + offset)
            datasets.append(values)
            colors.append(color)
    violin = ax.violinplot(datasets, positions=positions, widths=0.31, showmeans=False, showmedians=False, showextrema=False, bw_method=0.35)
    for body, color in zip(violin["bodies"], colors):
        body.set_facecolor(color)
        body.set_edgecolor("none")
        body.set_alpha(0.88)
    for position, values in zip(positions, datasets):
        q1, median, q3 = np.quantile(values, [0.25, 0.5, 0.75])
        ax.plot([position, position], [q1, q3], color=PAPER, lw=2.1, solid_capstyle="round", zorder=3)
        ax.plot([position - 0.075, position + 0.075], [median, median], color=INK, lw=1.15, solid_capstyle="round", zorder=4)
    ax.axhline(0, color=GRID, lw=0.6, zorder=0)
    ax.set_xticks(range(4), [SHORT_CASES[case] for case in CASES])
    ax.set_ylabel("Overlap-free E2F/G2M score")
    ax.set_xlim(-0.55, 3.55)
    ax.grid(axis="y", color="#ECEEEE", lw=0.45, zorder=0)
    clean(ax)
    ax.legend(
        handles=[
            Line2D([], [], marker="s", linestyle="none", color=DEEP_RED, markersize=5.5, label="Tumor"),
            Line2D([], [], marker="s", linestyle="none", color=SLATE, markersize=5.5, label="Peritumor"),
        ],
        frameon=False,
        ncol=2,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.005),
        borderaxespad=0,
        columnspacing=0.9,
        handletextpad=0.25,
    )
    ax.text(1.0, 1.015, "1/4 tumor > peritumor", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.5, color=CONTEXT)
    return save_panel(fig, "Figure_6C_GeoMx_case_stratified_violin_Barkley_grammar")


def build_d() -> Path:
    source = pd.read_csv(ROOT / "results/wave34_figure6/Figure_6D_source.tsv", sep="\t")
    populations = ["B cells", "CD8 T cells", "Endothelial", "Fibroblast", "Monocyte/macrophage", "NK cells", "T-cell compartment"]
    questions = ["grade", "core12"]
    source["population"] = pd.Categorical(source.population, categories=populations, ordered=True)
    source["question"] = pd.Categorical(source.question, categories=questions, ordered=True)
    source = source.sort_values(["population", "question"])
    source.to_csv(RESULTS / "Figure_6D_TME_dot_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 1.55))
    norm = TwoSlopeNorm(vmin=-0.8, vcenter=0, vmax=0.8)
    x_map = {"grade": 0, "core12": 1}
    y_map = {population: len(populations) - 1 - i for i, population in enumerate(populations)}
    sizes = 18 + 17 * source.bh_hits_of_6.to_numpy(float)
    scatter = ax.scatter(
        [x_map[str(value)] for value in source.question],
        [y_map[str(value)] for value in source.population],
        s=sizes,
        c=source.median_standardized_beta,
        cmap=SIGNED,
        norm=norm,
        edgecolor=PAPER,
        linewidth=0.55,
    )
    ax.set_xticks([0, 1], ["Grade", "Core12"])
    ax.set_yticks(range(len(populations)), populations[::-1])
    ax.set_xlim(-0.55, 1.9)
    ax.set_ylim(-0.65, len(populations) - 0.35)
    ax.tick_params(axis="both", length=0, pad=1.5)
    ax.grid(axis="y", color="#ECEEEE", lw=0.45, zorder=0)
    ax.spines[:].set_visible(False)
    colorbar = fig.colorbar(scatter, ax=ax, fraction=0.05, pad=0.035, aspect=13, ticks=[-0.8, 0, 0.8])
    colorbar.set_label("Median β", fontsize=5.2, labelpad=1)
    colorbar.ax.tick_params(labelsize=4.8, length=1.8, pad=1)
    # Published dot-matrix size key, placed in the intentionally empty right
    # margin rather than competing with the signed-effect colorbar.
    ax.text(1.55, 6.48, "BH hits / 6", ha="center", va="center", fontsize=5.1, color=INK)
    for y_value, count in zip([5.55, 4.55, 3.45], [0, 1, 3]):
        ax.scatter(1.46, y_value, s=18 + 17 * count, color="#788589", edgecolor=PAPER, linewidth=0.5, zorder=3)
        ax.text(1.67, y_value, str(count), ha="left", va="center", fontsize=5.0, color=CONTEXT)
    ax.text(0.0, 1.02, "0/14 supported in both cohorts", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.4, color=CONTEXT)
    return save_panel(fig, "Figure_6D_TME_effect_dotplot_LIANA_grammar")


def build_e() -> Path:
    frame = pd.read_csv(ROOT / "results/figure7_review/figure7A_cal78_dependency_source.tsv", sep="\t")
    frame = frame.loc[frame.gene_set.eq("core12")].sort_values(["robust_dependency", "gene_effect"], ascending=[False, True]).reset_index(drop=True)
    frame.to_csv(RESULTS / "Figure_6E_CAL78_probability_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 1.55))
    ax.axvspan(-3.35, -0.5, ymin=0.5 / 1.05, ymax=1.0, color="#EAF2F6", zorder=0)
    ax.axvline(-0.5, color="#92999B", lw=0.65, ls="--", zorder=1)
    ax.axhline(0.5, color="#92999B", lw=0.65, ls="--", zorder=1)
    colors = [DEEP_BLUE if value else NEUTRAL for value in frame.robust_dependency]
    ax.scatter(frame.gene_effect, frame.dependency_probability, s=31, c=colors, edgecolor=PAPER, linewidth=0.6, zorder=3)
    label_positions = {
        "PLK1": (-2.98, 0.965), "TOP2A": (-2.18, 1.015), "CCNA2": (-1.64, 1.065),
        "SGO1": (-1.48, 0.885), "CDCA8": (-1.14, 1.025), "CENPE": (-0.83, 0.845),
        "KIF20A": (-0.50, 0.755), "CENPF": (-0.34, 0.445), "ASPM": (-0.08, 0.335),
        "CKAP2L": (-0.24, 0.185), "DEPDC1": (-0.12, 0.105), "NUSAP1": (-0.04, -0.015),
    }
    for row in frame.itertuples(index=False):
        x_text, y_text = label_positions[row.gene]
        ax.text(
            x_text,
            y_text,
            row.gene,
            ha="left" if x_text >= row.gene_effect else "right",
            va="center",
            fontsize=4.65,
            color=INK if row.robust_dependency else CONTEXT,
            fontweight="bold" if row.robust_dependency else "normal",
        )
    ax.set_xlim(-3.3, 0.22)
    ax.set_ylim(-0.055, 1.11)
    ax.set_xlabel("Chronos gene effect")
    ax.set_ylabel("Dependency probability")
    ax.set_xticks([-3, -2, -1, 0])
    ax.set_yticks([0, 0.5, 1])
    clean(ax)
    ax.text(0.02, 0.98, "robust dependency", transform=ax.transAxes, ha="left", va="top", fontsize=5.0, color=DEEP_BLUE)
    ax.text(1.0, 1.02, "7/12 pass", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.5, fontweight="bold", color=DEEP_BLUE)
    return save_panel(fig, "Figure_6E_CAL78_dependency_probability_Bailey2023_grammar")


def build_f() -> Path:
    frame = pd.read_csv(ROOT / "results/figure7_review/figure7B_cross_platform_source.tsv", sep="\t")
    top20 = pd.read_csv(ROOT / "results/gate12/gate12_gdsc_deterministic_top20.tsv", sep="\t")
    pathway_lookup = (
        top20.assign(
            pathway=top20.pathway_name_GDSC1.fillna(top20.pathway_name_GDSC2)
        )
        .set_index("normalized_drug_name")["pathway"]
        .to_dict()
    )
    frame["pathway"] = frame.drug.map(pathway_lookup)
    frame = frame.sort_values(["rank", "source"])
    frame.to_csv(RESULTS / "Figure_6F_cross_platform_top20_source.tsv", sep="\t", index=False)
    drugs = frame[["drug", "rank"]].drop_duplicates().sort_values("rank").drug.tolist()
    y_map = {drug: len(drugs) - 1 - index for index, drug in enumerate(drugs)}
    x_map = {"GDSC1": 0, "GDSC2": 0.72, "PRISM": 1.55}
    measured = frame.loc[frame.measurement_status.eq("MEASURED")].copy()

    fig, ax = plt.subplots(figsize=(6.35, 1.95))
    norm = Normalize(vmin=0, vmax=0.5)
    scatter = ax.scatter(
        [x_map[value] for value in measured.source],
        [y_map[value] for value in measured.drug],
        s=18 + 38 * measured.coverage_fraction.fillna(0).to_numpy(float),
        c=measured.median_auc_percentile,
        cmap=SENSITIVITY,
        norm=norm,
        edgecolor=PAPER,
        linewidth=0.55,
        zorder=3,
    )
    ax.axvline(1.15, color=GRID, lw=0.75)
    ax.set_xticks([0, 0.72, 1.55], ["GDSC1\n5 models", "GDSC2\n5 models", "PRISM\n4/20 measured"])
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(drugs)), drugs[::-1])
    ax.set_xlim(-0.42, 3.75)
    ax.set_ylim(-0.7, len(drugs) - 0.3)
    ax.tick_params(axis="both", length=0, pad=1.2)
    ax.grid(axis="y", color="#EEF0F0", lw=0.4, zorder=0)
    ax.spines[:].set_visible(False)
    colorbar = fig.colorbar(scatter, ax=ax, fraction=0.018, pad=0.018, aspect=24, ticks=[0, 0.25, 0.5])
    colorbar.set_label("Median AUC percentile\n(lower = more sensitive)", fontsize=5.2, labelpad=1)
    colorbar.ax.tick_params(labelsize=4.8, length=1.8, pad=1)
    # Coverage key occupies the unmeasured portion of the PRISM column; blanks
    # remain true non-measurements and are never replaced by X/NE glyphs.
    for drug in drugs:
        pathway = str(frame.loc[frame.drug.eq(drug), "pathway"].dropna().iloc[0])
        ax.text(2.05, y_map[drug], pathway, ha="left", va="center", fontsize=4.65, color=CONTEXT)
    ax.text(2.05, 19.62, "Pathway", ha="left", va="bottom", fontsize=5.6, fontweight="bold", color=INK)
    ax.text(3.31, 16.85, "Coverage", ha="center", va="center", fontsize=5.2, color=INK)
    for y_value, coverage in zip([15.7, 14.55], [0.5, 1.0]):
        ax.scatter(3.23, y_value, s=18 + 38 * coverage, color="#788589", edgecolor=PAPER, linewidth=0.5, zorder=3)
        ax.text(3.42, y_value, f"{coverage:.1f}", ha="left", va="center", fontsize=5.0, color=CONTEXT)
    ax.text(1.55, 18.8, "0 reached Tier 1/2", ha="center", va="center", fontsize=5.5, fontweight="bold", color=DEEP_RED)
    return save_panel(fig, "Figure_6F_cross_platform_drug_bubble_Xu2026_grammar")


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path]:
    placements = {
        "A": (6.0, 3.5, 158.0, 67.5),
        "B": (5.0, 76.5, 77.0, 45.5),
        "C": (88.0, 76.5, 77.0, 45.5),
        "D": (5.0, 127.0, 77.0, 38.0),
        "E": (88.0, 127.0, 77.0, 38.0),
        "F": (6.0, 170.0, 158.0, 51.0),
    }
    letters = {
        "A": (1.5, 7.0), "B": (1.5, 80.5), "C": (84.5, 80.5),
        "D": (1.5, 131.0), "E": (84.5, 131.0), "F": (1.5, 174.0),
    }
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label in "ABCDEF":
        source = fitz.open(panel_paths[label])
        x, y, width, height = placements[label]
        page.show_pdf_page(
            fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + width) * PT_PER_MM, (y + height) * PT_PER_MM),
            source,
            0,
            keep_proportion=True,
        )
        source.close()
    bold = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08))

    stem = OUT / "Figure_6_170x225mm_JTM_wave53_CDEF_published_grammars_v1"
    pdf, png, tiff = stem.with_suffix(".pdf"), stem.with_suffix(".png"), stem.with_suffix(".tiff")
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    image.save(png, dpi=(300, 300))
    ImageOps.grayscale(image).save(OUT / "Figure_6_wave53_grayscale_check.png", dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    return pdf, png, tiff


def audit(panel_paths: dict[str, Path], outputs: tuple[Path, Path, Path]) -> None:
    pdf, _, _ = outputs
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    text = page.get_text()
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
        if span.get("text", "").strip()
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1
        or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1
    ]
    unembedded = sorted({font[3] for font in page.get_fonts(full=True) if font[0] == 0})
    minimum_text = min(span["size"] for span in spans)
    checks = {
        "single_page": doc.page_count == 1,
        "width_170mm": abs(rect.width / PT_PER_MM - 170.0) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - 225.0) < 0.2,
        "panel_letters_A_to_F": all(re.search(rf"\b{letter}\b", text) for letter in "ABCDEF"),
        "minimum_text_at_least_4pt": minimum_text >= 4.0,
        "zero_text_spans_outside": not outside,
        "all_fonts_embedded": not unembedded,
        "zero_forbidden_markers": not re.search(r"\b(?:provisional|NE|NA)\b|[✕✖❌×]", text, flags=re.I),
        "all_outputs_exist": all(path.exists() for path in outputs),
        "prototype_lock_exists": LOCK.exists(),
    }
    doc.close()
    if not all(checks.values()):
        raise RuntimeError({"checks": checks, "minimum_text_pt": minimum_text, "outside": outside, "unembedded": unembedded})

    lock = pd.read_csv(LOCK, sep="\t").set_index("panel")
    manifest = []
    for label, path in panel_paths.items():
        if label in lock.index:
            prototype = f"{lock.loc[label, 'published_source']} ({lock.loc[label, 'figure_grammar']})"
        else:
            prototype = "Accepted Wave34 published prototype asset; reused byte-for-byte"
        manifest.append(
            {
                "panel": label,
                "source_pdf": str(path.relative_to(ROOT)),
                "source_sha256": sha256(path),
                "published_prototype": prototype,
                "analysis_values_changed": False,
            }
        )
    pd.DataFrame(manifest).to_csv(RESULTS / "wave53_figure6_panel_manifest.tsv", sep="\t", index=False)
    metadata = {
        "width_mm": WIDTH_MM,
        "height_mm": HEIGHT_MM,
        "panel_count": 6,
        "minimum_text_pt": minimum_text,
        "statistics_refit": False,
        "panels_A_B_reused": True,
        "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs],
    }
    (RESULTS / "wave53_figure6_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    configure()
    panels = {"A": A_ACCEPTED, "B": B_ACCEPTED, "C": build_c(), "D": build_d(), "E": build_e(), "F": build_f()}
    outputs = assemble(panels)
    audit(panels, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
