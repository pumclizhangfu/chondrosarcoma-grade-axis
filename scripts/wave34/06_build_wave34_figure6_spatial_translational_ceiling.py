#!/usr/bin/env python3
"""Build Wave34 Figure 6: spatial and translational evidence ceiling.

The figure consumes frozen Gate11/12/13/14/19 and Wave34 result tables.  It
does not refit any model, change a threshold, or assign a cross-module score.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
WIDTH_MM = 170.0
HEIGHT_MM = 225.0
OUT = ROOT / "figures" / "jtm_main_figure6_wave34"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave34_figure6"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

INK = "#202428"
GRAY = "#6E7478"
LIGHT = "#ECEEED"
GRID = "#D9DCDA"
BLUE = "#4F7899"
RED = "#8F2D2C"
MID = "#FFFFFF"
MUTED = "#A79A86"
CMAP = LinearSegmentedColormap.from_list("wave34_signed", [BLUE, MID, RED])

CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
REGIONS = ["tumor", "peritumor"]
GENE_GROUPS = {
    "Proliferation": ["CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC"],
    "Immune": ["PTPRC", "CD3D", "CD3E", "CD8A", "CD4", "CD68", "NKG7", "CXCL9", "CXCL10", "CCL5", "HLA-DRA"],
    "Cartilage": ["COL2A1", "COL11A2", "MIA", "SOX9", "COMP", "S100B"],
}
GENES = [gene for genes in GENE_GROUPS.values() for gene in genes]
OBSERVABLE = ["CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC"]


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.titlesize": 7.8,
            "axes.labelsize": 7.0,
            "xtick.labelsize": 6.0,
            "ytick.labelsize": 6.0,
            "legend.fontsize": 5.7,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def clean(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#9EA3A2")
    ax.spines["bottom"].set_color("#9EA3A2")
    ax.tick_params(direction="out", length=2.1, pad=1.6)


def save_panel(fig: plt.Figure, stem: str) -> tuple[Path, Path, Path]:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(tiff, dpi=600, bbox_inches="tight", pad_inches=0.04, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf, png, tiff


def build_a() -> Path:
    frame = pd.read_csv(ROOT / "results/figure6_review/G11_F01C_source.tsv", sep="\t")
    index = pd.MultiIndex.from_product([CASES, REGIONS], names=["case_id", "region"])
    matrix = frame.pivot(index=["case_id", "region"], columns="gene", values="gene_wise_z").reindex(index=index, columns=GENES).T
    source = matrix.stack(["case_id", "region"], future_stack=True).rename("gene_wise_z").reset_index()
    source.to_csv(RESULTS / "Figure_6A_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(6.35, 2.6))
    image = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest", cmap=CMAP,
                      norm=TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2))
    short = {"NMS22-289343": "NMS22", "NMS23-471": "NMS23", "S08-25548": "S08", "S10-479": "S10"}
    xlabels = [f"{short[case]}\n{'T' if region == 'tumor' else 'P'}" for case, region in matrix.columns]
    ax.set_xticks(np.arange(len(xlabels)), xlabels)
    ax.set_yticks(np.arange(len(GENES)), GENES)
    ax.tick_params(axis="both", length=0, pad=1.5)
    for boundary in [len(GENE_GROUPS["Proliferation"]) - 0.5,
                     len(GENE_GROUPS["Proliferation"]) + len(GENE_GROUPS["Immune"]) - 0.5]:
        ax.axhline(boundary, color="white", lw=1.2)
    for xi, (_, region) in enumerate(matrix.columns):
        ax.add_patch(Rectangle((xi - 0.38, -1.23), 0.76, 0.22,
                               facecolor=RED if region == "tumor" else BLUE,
                               edgecolor="none", clip_on=False))
    ax.set_ylim(len(GENES) - 0.5, -1.45)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = fig.colorbar(image, ax=ax, fraction=0.014, pad=0.012, aspect=24, ticks=[-2, 0, 2])
    cbar.set_label("gene-wise z", fontsize=5.7, labelpad=1)
    cbar.ax.tick_params(labelsize=5.2, length=2, pad=1)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="s", linestyle="none", color=RED, label="Tumor"),
            plt.Line2D([], [], marker="s", linestyle="none", color=BLUE, label="Peritumor"),
        ],
        frameon=False,
        ncol=2,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.0),
        borderaxespad=0,
        handletextpad=0.2,
        columnspacing=0.7,
    )
    ax.text(1.0, 1.015, "core12 coverage 4/12 genes", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=5.7, color=GRAY)
    return save_panel(fig, "Figure_6A_GeoMx_patient_region_Ao2026_grammar")[0]


def build_b() -> Path:
    gene = pd.read_csv(ROOT / "results/gate11/gate11_patient_gene_effects.tsv", sep="\t")
    gene = gene.loc[gene.gene.isin(OBSERVABLE), ["case_id", "gene", "tumor_minus_peritumor"]]
    partial = pd.read_csv(ROOT / "results/gate11/gate11_partial_core_patient_effects.tsv", sep="\t")
    partial = partial[["case_id", "tumor_minus_peritumor"]].assign(gene="Partial core/P7")
    source = pd.concat([gene, partial], ignore_index=True)
    order = OBSERVABLE + ["Partial core/P7"]
    source["gene"] = pd.Categorical(source.gene, categories=order, ordered=True)
    source = source.sort_values(["gene", "case_id"])
    source.to_csv(RESULTS / "Figure_6B_source.tsv", sep="\t", index=False)
    matrix = source.pivot(index="gene", columns="case_id", values="tumor_minus_peritumor").reindex(index=order, columns=CASES)

    fig, ax = plt.subplots(figsize=(3.18, 1.9))
    image = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest", cmap=CMAP,
                      norm=TwoSlopeNorm(vmin=-1.25, vcenter=0, vmax=1.25))
    ax.set_xticks(range(len(CASES)), ["NMS22", "NMS23", "S08", "S10"])
    ax.set_yticks(range(len(order)), order)
    ax.tick_params(axis="both", length=0, pad=1.4)
    for yi in range(matrix.shape[0]):
        for xi in range(matrix.shape[1]):
            value = float(matrix.iat[yi, xi])
            color = "white" if abs(value) > 0.72 else INK
            ax.text(xi, yi, f"{value:+.2f}", ha="center", va="center", fontsize=5.0, color=color)
    ax.axhline(len(OBSERVABLE) - 0.5, color="white", lw=1.2)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = fig.colorbar(image, ax=ax, fraction=0.035, pad=0.025, aspect=14, ticks=[-1, 0, 1])
    cbar.set_label("Tumor − peritumor", fontsize=5.2, labelpad=1)
    cbar.ax.tick_params(labelsize=4.8, length=2, pad=1)
    return save_panel(fig, "Figure_6B_observable_effect_heatmap_published_grammar")[0]


def build_c() -> Path:
    frame = pd.read_csv(ROOT / "results/wave34_geomx_proliferation/wave34_geomx_case_effects.tsv", sep="\t")
    frame = frame.loc[frame.analysis_set.eq("all_primary_aoi")].copy()
    order = CASES
    frame = frame.set_index("case_id").loc[order].reset_index()
    frame.to_csv(RESULTS / "Figure_6C_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 1.9))
    y = np.arange(len(frame))[::-1]
    for yi, row in zip(y, frame.itertuples(index=False)):
        value = row.tumor_minus_peritumor
        ax.plot([0, value], [yi, yi], color=LIGHT, lw=4.8, solid_capstyle="round", zorder=1)
        ax.scatter(value, yi, s=30, color=RED if value > 0 else BLUE, edgecolor="white", linewidth=0.55, zorder=3)
    median = float(frame.tumor_minus_peritumor.median())
    ax.scatter(median, -0.55, marker="D", s=28, color=INK, edgecolor="white", linewidth=0.45, zorder=3)
    ax.text(median, -0.86, f"median {median:+.3f}", ha="center", va="top", fontsize=5.3, color=INK)
    ax.axvline(0, color="#9EA3A2", lw=0.7, ls="--")
    ax.set_xlim(-2.55, 0.75)
    ax.set_ylim(-1.15, 3.55)
    ax.set_yticks(y, ["NMS22", "NMS23", "S08", "S10"])
    ax.set_xlabel("Overlap-free proliferation effect")
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    clean(ax)
    ax.text(0.01, 1.015, "120 CTA genes; 1/4 positive; exact P=0.9375", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=5.5, color=GRAY)
    return save_panel(fig, "Figure_6C_overlapfree_proliferation_patient_effects_Nicolle2019")[0]


def build_d() -> Path:
    frame = pd.read_csv(ROOT / "results/gate19/gate19_bulk_association_results.tsv", sep="\t")
    populations = ["B cells", "CD8 T cells", "Endothelial", "Fibroblast", "Monocyte/macrophage", "NK cells", "T-cell compartment"]
    questions = ["grade", "core12"]
    rows = []
    for population in populations:
        for question in questions:
            sub = frame.loc[frame.consensus_population.eq(population) & frame.question.eq(question)].copy()
            cohort_hits = sub.assign(hit=sub.p_bh.lt(0.05)).groupby("cohort").hit.any()
            rows.append(
                {
                    "population": population,
                    "question": question,
                    "median_standardized_beta": sub.beta.median(),
                    "bh_hits_of_6": int(sub.p_bh.lt(0.05).sum()),
                    "both_cohorts_supported": bool(cohort_hits.reindex(["E-MTAB-7264", "GSE299759"], fill_value=False).all()),
                }
            )
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_6D_source.tsv", sep="\t", index=False)
    matrix = source.pivot(index="population", columns="question", values="median_standardized_beta").reindex(index=populations, columns=questions)
    hits = source.pivot(index="population", columns="question", values="bh_hits_of_6").reindex(index=populations, columns=questions)

    fig, ax = plt.subplots(figsize=(3.18, 2.1))
    bound = max(0.5, float(np.nanmax(np.abs(matrix.to_numpy()))))
    image = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest", cmap=CMAP,
                      norm=TwoSlopeNorm(vmin=-bound, vcenter=0, vmax=bound))
    ax.set_xticks([0, 1], ["Grade", "core12"])
    ax.set_yticks(range(len(populations)), populations)
    ax.tick_params(axis="both", length=0, pad=1.5)
    for yi in range(len(populations)):
        for xi in range(2):
            value = float(matrix.iat[yi, xi])
            ax.text(xi, yi, f"{hits.iat[yi, xi]:.0f}/6", ha="center", va="center", fontsize=5.4,
                    color="white" if abs(value) > 0.55 * bound else INK)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = fig.colorbar(image, ax=ax, fraction=0.04, pad=0.03, aspect=15)
    cbar.set_label("median standardized β", fontsize=5.1, labelpad=1)
    cbar.ax.tick_params(labelsize=4.8, length=2, pad=1)
    ax.text(0.0, 1.015, "Cell text: BH hits / 6 tests", transform=ax.transAxes, ha="left", va="bottom", fontsize=5.3, color=GRAY)
    ax.text(1.0, 1.015, "0/14 supported in both cohorts", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.3, color=GRAY)
    return save_panel(fig, "Figure_6D_TME_consensus_Nicolle2019_Fig4b")[0]


def build_e() -> Path:
    frame = pd.read_csv(ROOT / "results/figure7_review/figure7A_cal78_dependency_source.tsv", sep="\t")
    frame = frame.loc[frame.gene_set.eq("core12")].sort_values("gene_effect").reset_index(drop=True)
    frame.to_csv(RESULTS / "Figure_6E_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 2.1))
    y = np.arange(len(frame))[::-1]
    colors = [BLUE if value else "#C8CCCA" for value in frame.robust_dependency]
    ax.barh(y, frame.gene_effect, color=colors, height=0.62, edgecolor="none")
    ax.axvline(-0.5, color="#9EA3A2", lw=0.65, ls="--")
    ax.axvline(0, color="#9EA3A2", lw=0.65)
    ax.set_xlim(-3.25, 0.25)
    ax.set_ylim(-0.65, len(frame) - 0.35)
    ax.set_yticks(y, frame.gene)
    ax.set_xlabel("Chronos gene effect")
    ax.grid(axis="x", color=GRID, lw=0.42, zorder=0)
    clean(ax)
    ax.text(0.0, 1.015, "CAL-78: 7/12 robust dependencies", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=5.5, color=GRAY)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="s", linestyle="none", color=BLUE, label="Robust"),
            plt.Line2D([], [], marker="s", linestyle="none", color="#C8CCCA", label="Other core12"),
        ],
        frameon=False,
        ncol=2,
        loc="lower right",
        bbox_to_anchor=(1.0, 1.0),
        borderaxespad=0,
        handletextpad=0.2,
        columnspacing=0.7,
    )
    return save_panel(fig, "Figure_6E_CAL78_dependency_Xu2026_Fig5b")[0]


def build_f() -> Path:
    mr = pd.read_csv(ROOT / "results/figure7_review/figure7D_mr_forest_source.tsv", sep="\t")
    coloc = pd.read_csv(ROOT / "results/gate14/gate14_coloc_summary.tsv", sep="\t")
    reversal = pd.read_csv(ROOT / "results/gate13/gate13_candidate_reversal_summary.tsv", sep="\t")
    rows = [
        {"evidence_layer": "Cross-platform drug Tier 1/2", "evaluable": "76 compounds", "passed": 0, "criterion": "Tier 1 or Tier 2"},
        {"evidence_layer": "Bidirectional transcriptional reversal", "evaluable": f"{int(reversal.evaluable_conditions.gt(0).sum())}/3 candidates", "passed": int(reversal.passing_conditions.gt(0).sum()), "criterion": "both disease arms"},
        {"evidence_layer": "core12 perturbational reversal", "evaluable": "7 conditions", "passed": 0, "criterion": "frozen reversal rule"},
        {"evidence_layer": "Single-instrument cis-MR", "evaluable": f"{len(mr)} tests", "passed": int(mr.BH_27_evaluable.lt(0.05).sum()), "criterion": "BH FDR < 0.05"},
        {"evidence_layer": "MR-colocalization", "evaluable": f"{int(coloc['PP.H4'].notna().sum())}/26 pairs", "passed": int(coloc.causal_upgrade_coloc_pass.astype(str).str.lower().eq("true").sum()), "criterion": "PP.H4 ≥ 0.70"},
    ]
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_6F_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(6.35, 1.22))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, len(source) + 1)
    ax.axis("off")
    columns = [(0.02, "Evidence layer"), (0.58, "Evaluable"), (0.74, "Passed"), (0.84, "Frozen criterion")]
    ax.add_patch(Rectangle((0, len(source)), 1, 1, facecolor="#E8ECEC", edgecolor="none"))
    for x, label in columns:
        ax.text(x, len(source) + 0.5, label, ha="left", va="center", fontsize=6.0, fontweight="bold", color=INK)
    for index, row in enumerate(source.itertuples(index=False)):
        y = len(source) - 1 - index
        if index % 2 == 1:
            ax.add_patch(Rectangle((0, y), 1, 1, facecolor="#F5F6F5", edgecolor="none"))
        ax.text(0.02, y + 0.5, row.evidence_layer, ha="left", va="center", fontsize=5.8, color=INK)
        ax.text(0.58, y + 0.5, row.evaluable, ha="left", va="center", fontsize=5.8, color=GRAY)
        ax.text(0.76, y + 0.5, str(row.passed), ha="center", va="center", fontsize=6.3, fontweight="bold", color=RED)
        ax.text(0.84, y + 0.5, row.criterion, ha="left", va="center", fontsize=5.4, color=GRAY)
        ax.plot([0, 1], [y, y], color="#D8DBDA", lw=0.45)
    ax.plot([0, 1], [0, 0], color="#D8DBDA", lw=0.45)
    return save_panel(fig, "Figure_6F_translational_evidence_table_Nicolle2019_hierarchy")[0]


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path]:
    placements = {
        "A": (6.0, 3.5, 158.0, 67.5),
        "B": (5.0, 77.0, 77.0, 48.5),
        "C": (88.0, 77.0, 77.0, 48.5),
        "D": (5.0, 132.0, 77.0, 52.0),
        "E": (88.0, 132.0, 77.0, 52.0),
        "F": (6.0, 190.0, 158.0, 31.0),
    }
    letters = {"A": (1.5, 7.0), "B": (1.5, 81.0), "C": (84.5, 81.0), "D": (1.5, 136.0), "E": (84.5, 136.0), "F": (1.5, 194.0)}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, source_path in panel_paths.items():
        source = fitz.open(source_path)
        x, y, w, h = placements[label]
        page.show_pdf_page(
            fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM),
            source,
            0,
            keep_proportion=True,
        )
        source.close()
    bold_font = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08))

    pdf = OUT / "Figure_6_170x225mm_JTM_wave34_spatial_translational_ceiling_v1.pdf"
    png = OUT / "Figure_6_170x225mm_JTM_wave34_spatial_translational_ceiling_v1.png"
    tiff = OUT / "Figure_6_170x225mm_JTM_wave34_spatial_translational_ceiling_v1.tiff"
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
    pdf, png, tiff = outputs
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
    ]
    outside = [
        span
        for span in spans
        if span["bbox"][0] < -0.1
        or span["bbox"][1] < -0.1
        or span["bbox"][2] > rect.width + 0.1
        or span["bbox"][3] > rect.height + 0.1
    ]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted({font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    doc.close()
    forbidden_patterns = [r"\bprovisional\b", r"\bNE\b", r"\bnot evaluable\b", r"[✕✖❌×]"]
    forbidden = [pattern for pattern in forbidden_patterns if re.search(pattern, text, flags=re.IGNORECASE)]
    checks = {
        "single_page": True,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_F": all(letter in text for letter in "ABCDEF"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
    }
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))
    prototypes = {
        "A": "Ao et al. 2026 GeoMx patient-region heatmap grammar",
        "B": "Published ordered case-effect heatmap grammar",
        "C": "Nicolle et al. 2019 patient-level table/forest grammar",
        "D": "Nicolle et al. 2019 Nature Communications Figure 4b annotated heatmap",
        "E": "Xu et al. 2026 Figure 5b horizontal ranked-bar grammar",
        "F": "Nicolle et al. 2019 ruled evidence-table hierarchy",
    }
    manifest = []
    for label, path in panel_paths.items():
        manifest.append(
            {
                "panel": label,
                "source_pdf": str(path.relative_to(ROOT)),
                "source_sha256": sha256(path),
                "published_prototype": prototypes[label],
                "analysis_values_changed": False,
            }
        )
    pd.DataFrame(manifest).to_csv(RESULTS / "wave34_figure6_panel_manifest.tsv", sep="\t", index=False)
    metadata = {
        "width_mm": WIDTH_MM,
        "height_mm": HEIGHT_MM,
        "panel_count": 6,
        "vector_pdf": True,
        "dpi_png": 300,
        "dpi_tiff": 600,
        "statistics_refit": False,
        "cross_module_score_created": False,
        "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs],
    }
    (RESULTS / "wave34_figure6_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    configure()
    panels = {"A": build_a(), "B": build_b(), "C": build_c(), "D": build_d(), "E": build_e(), "F": build_f()}
    outputs = assemble(panels)
    audit(panels, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
