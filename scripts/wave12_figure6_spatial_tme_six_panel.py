#!/usr/bin/env python3
"""Build the Wave 12 six-panel spatial–TME Figure 6 candidate.

All panels consume frozen Gate 11/19 source tables.  No model is refit and no
Visium/WTA coordinate map is synthesized from ROI-segment data.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "environment" / "matplotlib-cache"))

import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd


OUT = ROOT / "figures" / "jtm_main_figure6_wave12"
RESULTS = ROOT / "results" / "jtm_main_figure6_wave12"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
WIDTH_MM = 170
HEIGHT_MM = 225

CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
REGIONS = ["tumor", "peritumor"]
GENE_GROUPS = {
    "Proliferation": ["CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC"],
    "Immune": ["PTPRC", "CD3D", "CD3E", "CD8A", "CD4", "CD68", "NKG7", "CXCL9", "CXCL10", "CCL5", "HLA-DRA"],
    "Cartilage": ["COL2A1", "COL11A2", "MIA", "SOX9", "COMP", "S100B"],
}
GENES = [gene for group in GENE_GROUPS.values() for gene in group]
PAIR_GENES = ["CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC"]

BLUE = "#2C7FB8"
RED = "#D6604D"
NEAR_WHITE = "#FFFFFF"
PERITUMOR = "#9C6CB5"
TUMOR = "#72B36A"
INK = "#252525"
MID_GRAY = "#8E989C"
LIGHT_GRAY = "#E7E7E7"
MISSING = "#C8C8C8"


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 6.6,
            "axes.titlesize": 7.8,
            "axes.labelsize": 7.0,
            "xtick.labelsize": 5.9,
            "ytick.labelsize": 5.9,
            "legend.fontsize": 5.4,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def clean(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", pad=1.8)


def panel_label(ax: plt.Axes, letter: str, x: float = -0.10, y: float = 1.10) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10.2, fontweight="bold",
            ha="left", va="top", color="#000000", clip_on=False)


def panel_a(fig: plt.Figure, slot) -> None:
    source = pd.read_csv(ROOT / "results/figure6_review/G11_F01C_source.tsv", sep="\t")
    index = pd.MultiIndex.from_product([CASES, REGIONS], names=["case_id", "region"])
    matrix = (source.pivot(index=["case_id", "region"], columns="gene", values="gene_wise_z")
              .reindex(index=index, columns=GENES).T)
    ax = fig.add_subplot(slot)
    cmap = LinearSegmentedColormap.from_list("ao_spatial_z", [BLUE, NEAR_WHITE, RED])
    image = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest",
                      cmap=cmap, vmin=-2, vmax=2)
    column_labels = [f"{case}\n{'T' if region == 'tumor' else 'P'}" for case, region in matrix.columns]
    ax.set_xticks(np.arange(len(matrix.columns)), column_labels, rotation=38,
                  ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(len(GENES)), GENES)
    ax.tick_params(axis="x", length=0, pad=2, labelsize=4.9)
    ax.tick_params(axis="y", length=0, pad=2.5, labelsize=5.0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for xi, (_, region) in enumerate(matrix.columns):
        ax.add_patch(Rectangle((xi - 0.38, -1.18), 0.76, 0.23,
                               facecolor=TUMOR if region == "tumor" else PERITUMOR,
                               edgecolor="none", clip_on=False))
    for boundary in [len(GENE_GROUPS["Proliferation"]) - 0.5,
                     len(GENE_GROUPS["Proliferation"]) + len(GENE_GROUPS["Immune"]) - 0.5]:
        ax.axhline(boundary, color="#FFFFFF", lw=1.3)
    group_colors = ["#6C89A7", "#8A8A8A", "#B29A6E"]
    start = 0
    for (_, genes), color in zip(GENE_GROUPS.items(), group_colors):
        end = start + len(genes) - 1
        ax.plot([-0.75, -0.75], [start - 0.38, end + 0.38], color=color, lw=2.2, clip_on=False)
        start = end + 1
    ax.set_xlim(-0.5, len(matrix.columns) - 0.5)
    ax.set_ylim(len(GENES) - 0.5, -1.42)
    ax.set_title("GeoMx patient–region expression", loc="left", fontweight="bold", y=1.06, pad=0)
    cbar = fig.colorbar(image, ax=ax, fraction=0.012, pad=0.012, aspect=22)
    cbar.set_label("gene-wise z", fontsize=5.7, labelpad=1.5)
    cbar.ax.tick_params(labelsize=5.2, length=2, pad=1)
    handles = [Patch(facecolor=PERITUMOR, label="Peritumor"), Patch(facecolor=TUMOR, label="Tumor")]
    ax.legend(handles=handles, frameon=False, ncol=2, loc="lower right",
              bbox_to_anchor=(1.0, 1.015), handlelength=0.85, columnspacing=0.8,
              handletextpad=0.3, fontsize=5.3)
    panel_label(ax, "A", x=-0.20, y=1.11)


def panel_b(fig: plt.Figure, slot) -> None:
    source = pd.read_csv(ROOT / "results/gate11/gate11_patient_gene_effects.tsv", sep="\t")
    source = source.loc[source.gene.isin(PAIR_GENES)].copy()
    matrix = (source.pivot(index="gene", columns="case_id", values="tumor_minus_peritumor")
              .reindex(index=PAIR_GENES, columns=CASES))
    ax = fig.add_subplot(slot)
    cmap = LinearSegmentedColormap.from_list("case_effect", [BLUE, NEAR_WHITE, RED])
    bound = 0.65
    image = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest",
                      cmap=cmap, norm=TwoSlopeNorm(vmin=-bound, vcenter=0, vmax=bound))
    short_cases = ["NMS22\n289343", "NMS23\n471", "S08\n25548", "S10\n479"]
    ax.set_xticks(range(len(CASES)), short_cases)
    ax.set_yticks(range(len(PAIR_GENES)), PAIR_GENES)
    ax.tick_params(axis="both", length=0, pad=2, labelsize=5.1)
    for yi in range(matrix.shape[0]):
        for xi in range(matrix.shape[1]):
            value = matrix.iat[yi, xi]
            label = "0" if np.isclose(value, 0) else f"{value:.2f}"
            ax.text(xi, yi, label, ha="center", va="center", fontsize=4.65,
                    color="white" if abs(value) >= 0.38 else INK)
    ax.set_title("Case-specific GeoMx effects", loc="left", fontweight="bold", y=1.06, pad=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = fig.colorbar(image, ax=ax, fraction=0.040, pad=0.028, aspect=14,
                        ticks=[-0.6, 0, 0.6])
    cbar.set_label("Δ expression", fontsize=5.0, labelpad=1)
    cbar.ax.tick_params(labelsize=4.7, length=2, pad=1)
    panel_label(ax, "B", x=-0.20, y=1.11)


def panel_c(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/gate11/gate11_partial_core_aoi_scores.tsv.gz", sep="\t")
    effects = (frame.groupby(["case_id", "Region"], observed=True).partial_core_score.median()
               .unstack().reindex(CASES))
    peritumor_point = "#9A8EB8"
    peritumor_edge = "#74698F"
    tumor_point = "#8EAA94"
    tumor_edge = "#667F6D"
    peritumor_fill = "#F0EDF4"
    tumor_fill = "#EBF1EC"
    colors = {"peritumor": peritumor_edge, "tumor": tumor_edge}
    point_colors = {"peritumor": peritumor_point, "tumor": tumor_point}
    fills = {"peritumor": peritumor_fill, "tumor": tumor_fill}

    def vdc_sequence(n: int, base: int = 2) -> np.ndarray:
        sequence = []
        for index in range(1, n + 1):
            value, denominator, current = 0.0, 1.0, index
            while current:
                current, remainder = divmod(current, base)
                denominator *= base
                value += remainder / denominator
            sequence.append(value)
        return np.asarray(sequence)

    layout = slot.subgridspec(3, 2, height_ratios=[0.34, 1, 1], hspace=0.32, wspace=0.24)
    header = fig.add_subplot(layout[0, :])
    header.axis("off")
    header.text(0, 0.92, "GeoMx AOI distributions", ha="left", va="top",
                fontsize=7.8, fontweight="bold", color="#000000")
    panel_label(header, "C", x=-0.30, y=0.98)

    short_case = {
        "NMS22-289343": "NMS22",
        "NMS23-471": "NMS23",
        "S08-25548": "S08",
        "S10-479": "S10",
    }
    first_ax = None
    for index, case in enumerate(CASES):
        row, col = 1 + index // 2, index % 2
        ax = fig.add_subplot(layout[row, col], sharey=first_ax)
        if first_ax is None:
            first_ax = ax
        counts = []
        for xi, region in enumerate(["peritumor", "tumor"]):
            values = (frame.loc[frame.case_id.eq(case) & frame.Region.eq(region), "partial_core_score"]
                      .sort_values().to_numpy(float))
            counts.append(len(values))
            box = ax.boxplot([values], positions=[xi], widths=0.48, patch_artist=True,
                             showfliers=False, manage_ticks=False,
                             boxprops={"facecolor": fills[region], "edgecolor": colors[region],
                                       "linewidth": 0.85},
                             whiskerprops={"color": colors[region], "linewidth": 0.75},
                             capprops={"color": colors[region], "linewidth": 0.75},
                             medianprops={"color": INK, "linewidth": 1.0})
            _ = box
            jitter = (vdc_sequence(len(values)) - 0.5) * 0.24
            ax.scatter(xi + jitter, values, s=6.5, color=point_colors[region], alpha=0.62,
                       edgecolor="white", linewidth=0.18, zorder=3)
        delta = effects.loc[case, "tumor"] - effects.loc[case, "peritumor"]
        ax.text(0.98, 1.035, f"Δ {delta:+.2f}", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=4.35, color="#626262",
                clip_on=False)
        ax.set_title(short_case[case], loc="left", fontsize=5.5, fontweight="bold", pad=1.2)
        ax.set_xticks([0, 1], [f"P  n={counts[0]}", f"T  n={counts[1]}"])
        ax.get_xticklabels()[0].set_color(peritumor_edge)
        ax.get_xticklabels()[1].set_color(tumor_edge)
        ax.set_xlim(-0.48, 1.48)
        ax.set_ylim(-2.5, 1.35)
        ax.set_yticks([-2, -1, 0, 1])
        ax.axhline(0, color="#D7D7D7", lw=0.55, zorder=0)
        ax.grid(axis="y", color="#ECECEC", lw=0.38, zorder=0)
        ax.tick_params(axis="x", length=0, pad=1.3, labelsize=4.1)
        ax.tick_params(axis="y", length=2, pad=1, labelsize=4.1)
        clean(ax)
        ax.spines["left"].set_color("#A8A8A8")
        ax.spines["bottom"].set_color("#A8A8A8")
        if col == 1:
            ax.tick_params(labelleft=False)


def panel_d(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/gate11/gate11_dotplot_source.tsv", sep="\t")
    x_levels = [(region, compartment) for region in ["tumor", "peritumor"]
                for compartment in ["S100B", "CD3", "CD68"]]
    lookup = {(row.region, row.compartment3, row.gene): row for row in frame.itertuples(index=False)}
    ax = fig.add_subplot(slot)
    xs, ys, values, sizes = [], [], [], []
    for yi, gene in enumerate(GENES):
        for xi, (region, compartment) in enumerate(x_levels):
            row = lookup.get((region, compartment, gene))
            if row is None:
                continue
            xs.append(xi); ys.append(yi)
            values.append(row.patient_balanced_median_log2_q3)
            sizes.append(10 + 145 * np.sqrt(max(0, row.patient_balanced_fraction_above_loq)))
    norm = Normalize(vmin=np.nanquantile(values, 0.02), vmax=np.nanquantile(values, 0.98))
    scatter = ax.scatter(xs, ys, c=values, s=sizes, cmap="cividis", norm=norm,
                         edgecolor="#5D5D5D", lw=0.28)
    labels = [f"{'T' if region == 'tumor' else 'P'} · {compartment}" for region, compartment in x_levels]
    ax.set_xticks(range(len(x_levels)), labels)
    ax.set_yticks(range(len(GENES)), GENES)
    ax.set_ylim(len(GENES) - 0.5, -1.30)
    ax.set_xlim(-0.55, len(x_levels) - 0.45)
    ax.tick_params(axis="x", length=0, labelsize=5.5)
    ax.tick_params(axis="y", length=0, labelsize=5.0, pad=2)
    ax.axvline(2.5, color="#D7D7D7", lw=0.7)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("GeoMx region × morphology compartment", loc="left", fontweight="bold", pad=2)
    ax.plot([-0.35, 2.35], [-0.64, -0.64], color=TUMOR, lw=1.8, clip_on=False)
    ax.plot([2.65, 5.35], [-0.64, -0.64], color=PERITUMOR, lw=1.8, clip_on=False)
    ax.text(1.0, -0.90, "Tumor", ha="center", va="bottom", fontsize=5.5, color=TUMOR)
    ax.text(4.0, -0.90, "Peritumor", ha="center", va="bottom", fontsize=5.5, color=PERITUMOR)
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.012, pad=0.014, aspect=26)
    cbar.set_label("patient-balanced median log2(Q3)", fontsize=5.4, labelpad=1)
    cbar.ax.tick_params(labelsize=4.9, length=2, pad=1)
    size_handles = [plt.scatter([], [], s=10 + 145 * np.sqrt(frac), facecolors="none",
                                edgecolors="#555555", linewidths=0.55, label=f"{int(frac*100)}%")
                    for frac in [0.25, 0.50, 0.75]]
    ax.legend(handles=size_handles, title="Above LOQ", frameon=False, ncol=3,
              loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0,
              handletextpad=0.2, columnspacing=0.65, fontsize=4.9, title_fontsize=5.1)
    panel_label(ax, "D", x=-0.095, y=1.08)


def panel_e(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/gate19/gate19_bulk_association_results.tsv", sep="\t")
    populations = ["B cells", "CD8 T cells", "Endothelial", "Fibroblast",
                   "Monocyte/macrophage", "NK cells", "T-cell compartment"]
    questions = ["grade", "core12"]
    cohorts = ["E-MTAB-7264", "GSE299759"]
    methods = ["EPIC", "MCPcounter", "xCell"]
    row_levels = [(population, question) for population in populations for question in questions]
    col_levels = [(cohort, method) for cohort in cohorts for method in methods]
    lookup = frame.set_index(["consensus_population", "question", "cohort", "method"])
    beta = np.full((len(row_levels), len(col_levels)), np.nan)
    sig = np.zeros_like(beta, dtype=bool)
    for yi, (population, question) in enumerate(row_levels):
        for xi, (cohort, method) in enumerate(col_levels):
            row = lookup.loc[(population, question, cohort, method)]
            beta[yi, xi] = float(row.beta)
            sig[yi, xi] = float(row.p_bh) < 0.05
    ax = fig.add_subplot(slot)
    cmap = LinearSegmentedColormap.from_list("bulk_signed", [BLUE, NEAR_WHITE, RED])
    image = ax.imshow(beta, aspect="auto", interpolation="nearest", cmap=cmap,
                      norm=TwoSlopeNorm(vmin=-0.9, vcenter=0, vmax=0.9))
    for yi in range(beta.shape[0]):
        for xi in range(beta.shape[1]):
            if sig[yi, xi]:
                ax.text(xi, yi, "*", ha="center", va="center", fontsize=6.0,
                        fontweight="bold", color="white" if abs(beta[yi, xi]) > 0.48 else INK)
    question_labels = {"grade": "Grade", "core12": "Core12"}
    population_labels = {
        "B cells": "B cells", "CD8 T cells": "CD8 T cells", "Endothelial": "Endothelial",
        "Fibroblast": "Fibroblast", "Monocyte/macrophage": "Mono./macrophage",
        "NK cells": "NK cells", "T-cell compartment": "T-cell comp.",
    }
    ax.set_xticks(range(len(col_levels)), [method if method != "MCPcounter" else "MCP" for _, method in col_levels],
                  rotation=38, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(row_levels)),
                  [f"{population_labels[p]}  {question_labels[q]}" for p, q in row_levels])
    ax.tick_params(axis="x", length=0, pad=2, labelsize=4.5)
    ax.tick_params(axis="y", length=0, pad=2, labelsize=4.15)
    for boundary in np.arange(1.5, len(row_levels), 2):
        ax.axhline(boundary, color="white", lw=1.15)
    ax.axvline(2.5, color="white", lw=1.4)
    ax.text(1.0, -1.28, "E-MTAB-7264", ha="center", va="center", fontsize=5.0,
            fontweight="bold", color="#4A4A4A", clip_on=False)
    ax.text(4.0, -1.28, "GSE299759", ha="center", va="center", fontsize=5.0,
            fontweight="bold", color="#4A4A4A", clip_on=False)
    ax.plot([-0.35, 2.35], [-0.88, -0.88], color="#6C89A7", lw=1.5, clip_on=False)
    ax.plot([2.65, 5.35], [-0.88, -0.88], color="#B29A6E", lw=1.5, clip_on=False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("Bulk TME method–cohort evidence", loc="left", fontweight="bold", y=1.08, pad=0)
    cbar = fig.colorbar(image, ax=ax, fraction=0.026, pad=0.020, aspect=18,
                        ticks=[-0.8, 0, 0.8])
    cbar.set_label("standardized β", fontsize=4.8, labelpad=1)
    cbar.ax.tick_params(labelsize=4.5, length=2, pad=1)
    panel_label(ax, "E", x=-0.24, y=1.13)


def panel_f(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/figure6_review/G19_F03B_source.tsv", sep="\t")
    frame = frame.sort_values(["abs_median_delta", "interaction"], ascending=[False, True]).head(15).copy()
    contrast_order = list(dict.fromkeys(frame.contrast.tolist()))
    contrast_labels = {
        "TME to malignant | myeloid": "TME→Mal\nMyeloid",
        "malignant to TME | myeloid": "Mal→TME\nMyeloid",
        "TME to malignant | fibroblast_stromal": "TME→Mal\nFibroblast",
        "malignant to TME | fibroblast_stromal": "Mal→TME\nFibroblast",
        "malignant to TME | pericyte": "Mal→TME\nPericyte",
    }
    y_levels = frame.interaction.tolist()[::-1]
    x = [contrast_order.index(value) for value in frame.contrast]
    y = [y_levels.index(value) for value in frame.interaction]
    vmax = max(abs(frame.median_delta_strength.min()), abs(frame.median_delta_strength.max()))
    cmap = LinearSegmentedColormap.from_list("liana_signed", ["#3B4CC0", NEAR_WHITE, "#B40426"])
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    ax = fig.add_subplot(slot)
    scatter = ax.scatter(x, y, s=18 + 18 * frame.n_evaluable_patients,
                         c=frame.median_delta_strength, cmap=cmap, norm=norm,
                         edgecolor="white", linewidth=0.45)
    ax.set_xticks(range(len(contrast_order)), [contrast_labels.get(v, v) for v in contrast_order])
    # LIANA uses underscores for multi-subunit complexes.  Slash notation is a
    # shorter display-only equivalent that preserves every component name and
    # prevents the longest interaction label from touching the page edge.
    ax.set_yticks(range(len(y_levels)), [value.replace("_", "/") for value in y_levels])
    ax.tick_params(axis="x", length=0, labelsize=4.8, pad=2)
    ax.tick_params(axis="y", length=0, labelsize=4.7, pad=2)
    ax.grid(axis="both", color="#ECECEC", lw=0.4)
    ax.set_axisbelow(True)
    clean(ax)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.set_title("Recurrent LIANA ligand–receptor contrasts", loc="left", fontweight="bold", y=1.06, pad=0)
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.025, pad=0.020, aspect=20)
    cbar.set_label("median high−low strength", fontsize=5.0, labelpad=1)
    cbar.ax.tick_params(labelsize=4.7, length=2, pad=1)
    size_handles = [Line2D([], [], marker="o", ls="none", markersize=np.sqrt(18 + 18*n)/1.35,
                           markerfacecolor="#C8C8C8", markeredgecolor="white", label=f"n={n}")
                    for n in [3, 4, 5]]
    ax.legend(handles=size_handles, title="patients", frameon=False, ncol=3,
              loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0,
              handletextpad=0.15, columnspacing=0.6, fontsize=4.8, title_fontsize=5.0)
    panel_label(ax, "F", x=-0.09, y=1.10)


def write_manifest(pdf: Path, png: Path, tiff: Path) -> None:
    rows = [
        ("A", "gene-by-case ordered annotation heatmap", "Ao et al. 2026 GeoMx patient-region grammar", "results/figure6_review/G11_F01C_source.tsv", "ROI-segment context; 4/12 core genes measurable"),
        ("B", "annotated case-by-gene signed heatmap", "published ordered effect-heatmap grammar", "results/gate11/gate11_patient_gene_effects.tsv", "All 24 case-gene effects; white is zero; no clustering"),
        ("C", "case-faceted box-and-AOI plot", "Nature Communications 2025 Fig. 2b GeoMx AOI boxplot grammar", "results/gate11/gate11_partial_core_aoi_scores.tsv.gz", "All 141 AOIs displayed descriptively; boxes are IQR/median; no pooled-AOI inference"),
        ("D", "expression/coverage dot plot", "published single-cell/spatial dot-plot grammar", "results/gate11/gate11_dotplot_source.tsv", "Color=patient-balanced expression; size=above-LOQ fraction"),
        ("E", "annotated method–cohort signed heatmap", "published multi-method evidence-matrix grammar", "results/gate19/gate19_bulk_association_results.tsv", "All 84 prespecified tests; star=within-family BH q<0.05; 0/14 replicate across cohorts"),
        ("F", "multi-sample LIANA dot plot", "LIANA tensor-cell2cell protocol Fig. 4", "results/figure6_review/G19_F03B_source.tsv", "Top 15 by frozen absolute-effect ranking; descriptive recurrence"),
    ]
    pd.DataFrame(rows, columns=["panel", "plot_type", "published_prototype", "frozen_source", "evidence_boundary"]).to_csv(
        RESULTS / "wave12_figure6_panel_manifest.tsv", sep="\t", index=False)
    doc = fitz.open(pdf)
    page = doc[0]
    metadata = {
        "candidate_only": True,
        "registered_main_figure_replaced": False,
        "width_mm": round(page.rect.width * 25.4 / 72, 3),
        "height_mm": round(page.rect.height * 25.4 / 72, 3),
        "panel_count": 6,
        "vector_pdf": True,
        "dpi_png": 300,
        "dpi_tiff": 600,
        "statistics_refit": False,
        "synthetic_spatial_coordinates": False,
        "pdf": str(pdf.relative_to(ROOT)),
        "png": str(png.relative_to(ROOT)),
        "tiff": str(tiff.relative_to(ROOT)),
    }
    doc.close()
    (RESULTS / "wave12_figure6_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def main() -> None:
    configure()
    fig = plt.figure(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))
    outer = fig.add_gridspec(4, 1, height_ratios=[58, 38, 64, 55], hspace=0.31,
                             left=0.170, right=0.958, top=0.958, bottom=0.052)
    row1 = outer[0].subgridspec(1, 2, width_ratios=[104, 63], wspace=0.46)
    row2 = outer[1].subgridspec(1, 2, width_ratios=[62, 105], wspace=0.48)
    panel_a(fig, row1[0])
    panel_b(fig, row1[1])
    panel_c(fig, row2[0])
    panel_e(fig, row2[1])
    panel_d(fig, outer[2])
    panel_f(fig, outer[3])
    pdf = OUT / "Figure_6_170x225mm_JTM_wave12_six_panel_candidate_v19.pdf"
    png = OUT / "Figure_6_170x225mm_JTM_wave12_six_panel_candidate_v19.png"
    tiff = OUT / "Figure_6_170x225mm_JTM_wave12_six_panel_candidate_v19.tiff"
    fig.savefig(pdf)
    fig.savefig(png, dpi=300)
    fig.savefig(tiff, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    write_manifest(pdf, png, tiff)
    print(pdf)
    print(png)
    print(tiff)


if __name__ == "__main__":
    main()
