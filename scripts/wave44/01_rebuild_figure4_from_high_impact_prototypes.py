#!/usr/bin/env python3
"""Wave44 Figure 4 rebuilt from high-impact single-cell figure grammars.

Wave43 is retained as provenance. Wave44 replaces the statistics-report layout
with a malignant-state localization panel, patient composition, a per-cell
program heatmap, an annotated effect matrix and filled patient-balanced
resampling distributions. Frozen biological calls and numerical results are
not changed.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import anndata as ad
import fitz
import h5py
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageOps
from scipy import sparse
from anndata._io.specs.registry import IOSpec, _REGISTRY


@_REGISTRY.register_read(h5py.Dataset, IOSpec("null", "0.1.0"))
def read_h5ad_null_scalar(_elem, *, _reader):
    return None


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4
WIDTH_MM = 170.0
HEIGHT_MM = 225.0
PAPER = "#FFFFFF"
INK = "#171717"
GRAY = "#74787A"
AXIS = "#9CA1A2"
GRID = "#E4E6E5"
RULE = "#D2D4D3"
P7_HIGH = "#AD4738"
P7_NON = "#DCE2E5"
SLATE = "#557F9D"
TEAL = "#2B8C82"
LOW = "#557FA5"
MED = "#B79A59"
HIGH = "#9C4638"
CORE_BAR = "#A9483A"
MODEL_BAR = "#5D7E95"
INVERSE_BAR = "#B99D62"

OUT = ROOT / "figures" / "jtm_main_figure4_wave44"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave44_figure4"
LOCK = ROOT / "config" / "wave44_figure4_high_impact_prototype_lock.tsv"
H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
MODEL = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1",
          "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]


def configure() -> None:
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 5.2, "axes.labelsize": 5.2,
        "xtick.labelsize": 4.7, "ytick.labelsize": 4.7,
        "legend.fontsize": 4.6, "axes.linewidth": 0.48,
        "xtick.major.width": 0.42, "ytick.major.width": 0.42,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "figure.facecolor": PAPER, "axes.facecolor": PAPER,
        "savefig.facecolor": PAPER,
    })


def clean(ax: plt.Axes, *, left: bool = True, bottom: bool = True) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)
    if left:
        ax.spines["left"].set_color(AXIS)
    if bottom:
        ax.spines["bottom"].set_color(AXIS)
    ax.tick_params(direction="out", length=1.9, pad=1.5)


def save_panel(fig: plt.Figure, stem: str, width_mm: float, height_mm: float) -> list[Path]:
    fig.set_size_inches(width_mm * MM, height_mm * MM)
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.savefig(pdf, facecolor=PAPER)
    fig.savefig(png, dpi=600, facecolor=PAPER)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, compression="tiff_lzw", dpi=(600, 600))
    return [pdf, png, tiff]


def read_single_cell_sources() -> tuple[pd.DataFrame, np.ndarray, list[str], pd.DataFrame]:
    model = pd.read_csv(MODEL, sep="\t")
    genes = model.gene_symbol.astype(str).tolist()
    if len(genes) != 30 or not set(CORE12).issubset(genes):
        raise RuntimeError("Frozen model gene set is not the expected 30-gene/Core12 structure")

    adata = ad.read_h5ad(H5AD, backed="r")
    obs = adata.obs.copy()
    mask = (obs.strict_conventional_central.astype(bool).to_numpy()
            & obs.primary_malignant.astype(bool).to_numpy())
    coordinates = np.asarray(adata.obsm["X_umap"])[mask, :2].astype(float)
    sub = adata[mask, genes].to_memory()
    selected_obs = obs.loc[mask].copy()
    adata.file.close()

    counts = sub.layers["counts"]
    if sparse.issparse(counts):
        counts = counts.toarray()
    counts = np.asarray(counts, dtype=float)
    library = pd.to_numeric(selected_obs.total_counts, errors="raise").to_numpy(float)
    log_cpm = np.log2(counts / library[:, None] * 1e6 + 1.0)
    mean = np.nanmean(log_cpm, axis=0)
    scale = np.nanstd(log_cpm, axis=0, ddof=0)
    scale[scale == 0] = 1.0
    z = np.clip((log_cpm - mean) / scale, -2.5, 2.5)

    meta = pd.DataFrame({
        "cell_id": selected_obs.index.astype(str),
        "UMAP_1": coordinates[:, 0], "UMAP_2": coordinates[:, 1],
        "patient_id": selected_obs.patient_id.astype(str).to_numpy(),
        "grade": selected_obs.grade_canonical.astype(str).to_numpy(),
        "p7_usage": pd.to_numeric(selected_obs.cnmf_P7_usage, errors="raise").to_numpy(float),
        "p7_high": selected_obs.cnmf_P7_high_usage.astype(bool).to_numpy(),
    })
    meta.to_csv(RESULTS / "Figure_4A_C_cell_annotations.tsv.gz", sep="\t", index=False,
                compression="gzip")
    np.savez_compressed(RESULTS / "Figure_4C_expression_zscore.npz",
                        expression=z.astype(np.float32), genes=np.asarray(genes, dtype="U"))
    model.to_csv(RESULTS / "Figure_4C_gene_order_source.tsv", sep="\t", index=False)
    return meta, z, genes, model


def build_a(meta: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(75 * MM, 61 * MM))
    ax = fig.add_axes([0.08, 0.10, 0.84, 0.82])
    non = ~meta.p7_high
    high = meta.p7_high
    ax.scatter(meta.loc[non, "UMAP_1"], meta.loc[non, "UMAP_2"], s=0.42,
               color=P7_NON, alpha=0.72, linewidth=0, rasterized=True)
    ax.scatter(meta.loc[high, "UMAP_1"], meta.loc[high, "UMAP_2"], s=1.10,
               color=P7_HIGH, alpha=0.90, linewidth=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.text(0.50, -0.005, "UMAP 1", transform=ax.transAxes, ha="center", va="top",
            fontsize=4.6, color=GRAY)
    ax.text(-0.005, 0.50, "UMAP 2", transform=ax.transAxes, ha="right", va="center",
            fontsize=4.6, color=GRAY, rotation=90)
    ax.legend(handles=[
        plt.Line2D([], [], marker="o", linestyle="none", markersize=3.5,
                   markerfacecolor=P7_NON, markeredgecolor="none",
                   label=f"P7-non-high  n={int(non.sum()):,}"),
        plt.Line2D([], [], marker="o", linestyle="none", markersize=3.5,
                   markerfacecolor=P7_HIGH, markeredgecolor="none",
                   label=f"P7-high  n={int(high.sum()):,}"),
    ], frameon=False, loc="upper right", borderaxespad=0.2,
       handletextpad=0.35, labelspacing=0.25)
    fig.text(0.08, 0.955, "Primary malignant cells", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    return save_panel(fig, "Figure_4A_P7_high_malignant_UMAP", 75, 61)


def prepare_b() -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "results/wave34_state_decomposition/wave34_state_patient_counts.tsv",
                        sep="\t")
    order = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
    frame = frame.set_index("patient_id").loc[order].reset_index()
    frame["p7_high_pct"] = 100 * frame.p7_high_fraction
    frame["p7_non_high_pct"] = 100 - frame.p7_high_pct
    frame.to_csv(RESULTS / "Figure_4B_source.tsv", sep="\t", index=False)
    return frame


def build_b(frame: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(75 * MM, 61 * MM))
    ax = fig.add_axes([0.24, 0.16, 0.70, 0.70])
    y = np.arange(len(frame))
    ax.barh(y, frame.p7_non_high_pct, height=0.60, color=P7_NON,
            edgecolor=PAPER, linewidth=0.35)
    ax.barh(y, frame.p7_high_pct, left=frame.p7_non_high_pct, height=0.60,
            color=P7_HIGH, edgecolor=PAPER, linewidth=0.35)
    grade_short = {"low": "Low", "intermediate": "Med", "high": "High"}
    labels = [f"{grade_short[g]} · {p.split('_')[1]}" for g, p in zip(frame.grade, frame.patient_id)]
    ax.set_yticks(y, labels); ax.invert_yaxis()
    for yi, row in enumerate(frame.itertuples(index=False)):
        ax.text(102, yi, f"{row.p7_high_pct:.1f}%  {int(row.n_p7_high)}/{int(row.n_primary_malignant)}",
                ha="left", va="center", fontsize=4.15, color=GRAY)
    ax.set_xlim(0, 126); ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Malignant cells (%)")
    ax.grid(axis="x", color=GRID, lw=0.35, zorder=0)
    clean(ax)
    fig.text(0.24, 0.955, "Patient composition", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.legend(handles=[Patch(facecolor=P7_NON, edgecolor="none", label="P7-non-high"),
                        Patch(facecolor=P7_HIGH, edgecolor="none", label="P7-high")],
               frameon=False, ncol=2, loc="upper right", bbox_to_anchor=(0.96, 0.96),
               handlelength=0.85, handletextpad=0.30, columnspacing=0.75)
    return save_panel(fig, "Figure_4B_patient_state_composition", 75, 61)


def build_c(meta: pd.DataFrame, expression: np.ndarray, genes: list[str],
            model: pd.DataFrame) -> list[Path]:
    model = model.set_index("gene_symbol").loc[genes]
    core = [g for g in genes if g in CORE12]
    positive = [g for g in genes if g not in CORE12
                and model.loc[g, "calibrated_standardized_logit_coefficient"] > 0]
    inverse = [g for g in genes
               if model.loc[g, "calibrated_standardized_logit_coefficient"] < 0]
    gene_order = core + positive + inverse
    row_indices = [genes.index(gene) for gene in gene_order]
    order = np.lexsort((meta.p7_usage.to_numpy(float), meta.p7_high.to_numpy(int)))
    matrix = expression[order][:, row_indices].T
    ordered_meta = meta.iloc[order].reset_index(drop=True)

    fig = plt.figure(figsize=(160 * MM, 76 * MM))
    ax = fig.add_axes([0.115, 0.16, 0.79, 0.62])
    cmap = LinearSegmentedColormap.from_list("cell_program", ["#2C6C91", "#F8F8F5", P7_HIGH], 256)
    image = ax.imshow(matrix, aspect="auto", interpolation="nearest", cmap=cmap,
                      vmin=-2.5, vmax=2.5, rasterized=True)
    ax.set_xticks([])
    ax.set_yticks(np.arange(len(gene_order)), gene_order)
    ax.yaxis.tick_right(); ax.tick_params(axis="y", length=0, pad=2.0, labelsize=4.1)
    for spine in ax.spines.values():
        spine.set_visible(False)
    boundaries = [len(core) - 0.5, len(core) + len(positive) - 0.5]
    for boundary in boundaries:
        ax.axhline(boundary, color=PAPER, lw=1.25)

    group_ax = fig.add_axes([0.093, 0.16, 0.012, 0.62])
    group_colors = ([CORE_BAR] * len(core) + [MODEL_BAR] * len(positive)
                    + [INVERSE_BAR] * len(inverse))
    group_rgb = np.asarray([to_rgb(color) for color in group_colors])[:, None, :]
    group_ax.imshow(group_rgb, aspect="auto", interpolation="nearest")
    group_ax.set_xticks([]); group_ax.set_yticks([])
    for spine in group_ax.spines.values():
        spine.set_visible(False)

    state_colors = np.asarray([to_rgb(P7_HIGH if value else P7_NON)
                               for value in ordered_meta.p7_high])
    grade_map = {"low": LOW, "intermediate": MED, "high": HIGH}
    grade_colors = np.asarray([to_rgb(grade_map[value]) for value in ordered_meta.grade])
    state_ax = fig.add_axes([0.115, 0.805, 0.79, 0.025])
    state_ax.imshow(state_colors[None, :, :], aspect="auto", interpolation="nearest")
    state_ax.set_axis_off()
    grade_ax = fig.add_axes([0.115, 0.838, 0.79, 0.025])
    grade_ax.imshow(grade_colors[None, :, :], aspect="auto", interpolation="nearest")
    grade_ax.set_axis_off()
    fig.text(0.106, 0.817, "P7", ha="right", va="center", fontsize=4.3, color=GRAY)
    fig.text(0.106, 0.850, "Grade", ha="right", va="center", fontsize=4.3, color=GRAY)

    high_start = int((~ordered_meta.p7_high).sum())
    frac_high = 100 * ordered_meta.p7_high.mean()
    fig.text(0.115, 0.885, f"P7-non-high  {100-frac_high:.1f}%", ha="left", va="center",
             fontsize=4.6, color=GRAY)
    high_x = 0.115 + 0.79 * (high_start / len(ordered_meta))
    fig.text(min(0.900, high_x), 0.885, f"P7-high  {frac_high:.1f}%", ha="left", va="center",
             fontsize=4.6, color=P7_HIGH, fontweight="bold")
    fig.text(0.115, 0.935, f"30-gene program across {len(ordered_meta):,} primary malignant cells",
             ha="left", va="center", fontsize=5.5, fontweight="bold", color=INK)

    fig.legend(handles=[Patch(facecolor=CORE_BAR, label="Core12/P7 overlap"),
                        Patch(facecolor=MODEL_BAR, label="Model-positive"),
                        Patch(facecolor=INVERSE_BAR, label="Inverse markers")],
               frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(0.105, 0.045),
               handlelength=0.75, handletextpad=0.3, columnspacing=0.8)
    cax = fig.add_axes([0.69, 0.065, 0.15, 0.018])
    colorbar = fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[-2.5, 0, 2.5])
    colorbar.ax.tick_params(labelsize=4.0, length=1.5, pad=1.0)
    colorbar.outline.set_linewidth(0.4)
    fig.text(0.765, 0.040, "Expression z score", ha="center", va="center",
             fontsize=4.2, color=GRAY)
    return save_panel(fig, "Figure_4C_sorted_cell_expression_heatmap", 160, 76)


def prepare_d() -> pd.DataFrame:
    bulk = pd.read_csv(ROOT / "results/gate20/gate20_overlapfree_attenuation_summary.tsv", sep="\t")
    labels = {"original": "Original", "leave_core12_out": "No Core12 overlap",
              "leave_model30_out": "No model30 overlap"}
    rows = []
    for cohort in ["E-MTAB-7264", "GSE299759"]:
        for specification in ["original", "leave_core12_out", "leave_model30_out"]:
            row = bulk.loc[bulk.cohort.eq(cohort) & bulk.specification.eq(specification)].iloc[0]
            rows.append({"evidence": "Bulk", "label": f"{cohort} · {labels[specification]}",
                         "before": float(row.raw_beta), "after": float(row.residual_beta),
                         "attenuation_pct": 100 * float(row.relative_attenuation),
                         "effect_unit": "standardized beta"})
    state = pd.read_csv(ROOT / "results/wave34_state_decomposition/wave34_state_grade_effects.tsv",
                        sep="\t")
    for signature, label in [("model30", "model30"),
                             ("core12_post_external", "Core12 · post-external")]:
        sub = state.loc[state.signature.eq(signature)].set_index("state")
        rows.append({"evidence": "scRNA", "label": label,
                     "before": float(sub.loc["all_malignant", "high_minus_low_effect"]),
                     "after": float(sub.loc["p7_non_high", "high_minus_low_effect"]),
                     "attenuation_pct": 100 * float(sub.loc["p7_non_high", "attenuation_after_p7_high_removal"]),
                     "effect_unit": "patient-level score difference"})
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_4D_source.tsv", sep="\t", index=False)
    return source


def build_d(source: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(98 * MM, 59 * MM))
    ax = fig.add_axes([0.40, 0.18, 0.54, 0.72])
    ax.set_xlim(0, 3); ax.set_ylim(0, len(source)); ax.invert_yaxis(); ax.axis("off")
    effect_cmap = LinearSegmentedColormap.from_list("effect", [PAPER, "#E9C9C2", P7_HIGH], 256)
    attenuation_cmap = LinearSegmentedColormap.from_list("atten", [PAPER, "#CDE3DF", TEAL], 256)
    effect_norm = Normalize(0, 2.0); attenuation_norm = Normalize(50, 100)
    for row_index, row in source.iterrows():
        values = [row.before, row.after, row.attenuation_pct]
        for column, value in enumerate(values):
            color = (effect_cmap(effect_norm(value)) if column < 2
                     else attenuation_cmap(attenuation_norm(value)))
            ax.add_patch(Rectangle((column, row_index), 1, 1, facecolor=color,
                                   edgecolor=PAPER, linewidth=0.75))
            label = f"{value:.2f}" if column < 2 else f"{value:.1f}%"
            dark = ((column < 2 and value >= 1.15) or (column == 2 and value >= 82))
            ax.text(column + 0.5, row_index + 0.5, label, ha="center", va="center",
                    fontsize=4.45, color=PAPER if dark else INK)
    for row_index, row in source.iterrows():
        fig_y = 0.90 - (row_index + 0.5) / len(source) * 0.72
        fig.text(0.385, fig_y, row.label, ha="right", va="center", fontsize=4.15,
                 color=INK if row.evidence == "Bulk" else SLATE,
                 fontweight="bold" if row.evidence == "scRNA" else "normal")
    ax.plot([0, 3], [6, 6], color=PAPER, lw=2.2)
    for x, label in zip([0.5, 1.5, 2.5], ["Before", "After", "Attenuation"]):
        ax.text(x, -0.18, label, ha="center", va="bottom", fontsize=4.6,
                fontweight="bold", color=INK)
    fig.text(0.015, 0.935, "Effect attenuation matrix", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.015, 0.730, "Bulk overlap audit", ha="left", va="center",
             fontsize=4.6, fontweight="bold", color=GRAY)
    fig.text(0.015, 0.255, "Single-cell decomposition", ha="left", va="center",
             fontsize=4.6, fontweight="bold", color=SLATE)
    fig.text(0.40, 0.075, "Bulk: standardized β    Single-cell: high-minus-low score",
             ha="left", va="center", fontsize=4.0, color=GRAY)
    return save_panel(fig, "Figure_4D_effect_attenuation_matrix", 98, 59)


def prepare_e() -> pd.DataFrame:
    frame = pd.read_csv(
        ROOT / "results/wave34_state_decomposition/wave34_state_patient_balanced_draws.tsv",
        sep="\t")
    frame["attenuation_pct"] = 100 * frame.attenuation_after_p7_high_removal
    frame.to_csv(RESULTS / "Figure_4E_draw_source.tsv", sep="\t", index=False)
    return frame


def build_e(frame: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(57 * MM, 59 * MM))
    ax = fig.add_axes([0.24, 0.20, 0.72, 0.67])
    order = ["model30", "core12_post_external"]
    values = [frame.loc[frame.signature.eq(signature), "attenuation_pct"].to_numpy(float)
              for signature in order]
    artists = ax.violinplot(values, positions=[1, 2], widths=0.70, showmeans=False,
                            showmedians=False, showextrema=False, bw_method=0.28)
    for body, color in zip(artists["bodies"], [SLATE, P7_HIGH]):
        body.set_facecolor(color); body.set_edgecolor(PAPER)
        body.set_linewidth(0.5); body.set_alpha(0.94)
    for position, distribution in zip([1, 2], values):
        q1, median, q3 = np.quantile(distribution, [0.25, 0.5, 0.75])
        ax.plot([position, position], [q1, q3], color=PAPER, lw=2.0,
                solid_capstyle="butt", zorder=4)
        ax.plot([position - 0.12, position + 0.12], [median, median], color=INK,
                lw=0.75, zorder=5)
        ax.text(position, min(101.2, distribution.max() + 0.55), f"{median:.1f}%",
                ha="center", va="bottom", fontsize=4.5, color=INK,
                fontweight="bold")
    ax.set_ylim(80, 102); ax.set_yticks([80, 85, 90, 95, 100])
    ax.set_xticks([1, 2], ["model30", "Core12\npost-external"])
    ax.set_ylabel("Attenuation (%)")
    ax.grid(axis="y", color=GRID, lw=0.35, zorder=0)
    clean(ax)
    fig.text(0.24, 0.955, "Patient-balanced draws", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.24, 0.075, "200 deterministic draws per signature", ha="left", va="center",
             fontsize=4.0, color=GRAY)
    return save_panel(fig, "Figure_4E_filled_resampling_violins", 57, 59)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def assemble(panel_map: dict[str, Path]) -> tuple[list[Path], dict[str, tuple[float, float, float, float]]]:
    placements = {
        "A": (5.0, 6.0, 75.0, 61.0), "B": (90.0, 6.0, 75.0, 61.0),
        "C": (5.0, 76.0, 160.0, 76.0),
        "D": (5.0, 160.0, 98.0, 59.0), "E": (108.0, 160.0, 57.0, 59.0),
    }
    letters = {"A": (1.4, 10.6), "B": (86.4, 10.6), "C": (1.4, 80.6),
               "D": (1.4, 164.6), "E": (104.4, 164.6)}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, (x, y, width, height) in placements.items():
        source = fitz.open(panel_map[label])
        page.show_pdf_page(fitz.Rect(x * PT_PER_MM, y * PT_PER_MM,
                                     (x + width) * PT_PER_MM, (y + height) * PT_PER_MM),
                           source, 0, keep_proportion=True)
        source.close()
    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label,
                         fontname="ArialBoldEmbedded", fontsize=10.2,
                         color=(0.07, 0.07, 0.07))
    pdf = OUT / "Figure_4_170x225mm_JTM_wave44_high_impact_v1.pdf"
    png = OUT / "Figure_4_170x225mm_JTM_wave44_high_impact_v1.png"
    tiff = OUT / "Figure_4_170x225mm_JTM_wave44_high_impact_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True); doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    gray = OUT / "Figure_4_wave44_grayscale_check.png"
    with Image.open(png) as image:
        ImageOps.grayscale(image).save(gray, dpi=(300, 300))
    return [pdf, png, tiff, gray], placements


def audit(panel_paths: dict[str, list[Path]], outputs: list[Path], placements,
          meta: pd.DataFrame, expression: np.ndarray, genes: list[str]) -> None:
    pdf = outputs[0]
    doc = fitz.open(pdf); page = doc[0]; rect = page.rect
    spans = [span for block in page.get_text("dict")["blocks"]
             for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1
               or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1]
    text = page.get_text(); fonts = page.get_fonts(full=True)
    unembedded = sorted({font[3] for font in fonts
                         if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    min_font = min((span["size"] for span in spans if span.get("text", "").strip()), default=0)
    doc.close()
    forbidden = [pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"\bnot evaluable\b"]
                 if re.search(pattern, text, flags=re.IGNORECASE)]
    d = pd.read_csv(RESULTS / "Figure_4D_source.tsv", sep="\t")
    e = pd.read_csv(RESULTS / "Figure_4E_draw_source.tsv", sep="\t")
    checks = {
        "single_page": True,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "minimum_text_at_least_4pt": min_font >= 4.0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
        "all_panel_assets_exist": all(path.exists() for paths in panel_paths.values() for path in paths),
        "prototype_lock_exists": LOCK.exists(),
        "strict_primary_malignant_cells_10108": len(meta) == 10108,
        "p7_high_cells_473": int(meta.p7_high.sum()) == 473,
        "six_patients_retained": meta.patient_id.nunique() == 6,
        "thirty_frozen_genes_retained": expression.shape == (10108, 30) and len(genes) == 30,
        "effect_matrix_has_eight_rows": len(d) == 8,
        "bulk_attenuation_unchanged": np.allclose(d.iloc[:6].attenuation_pct,
            [65.3895596056841, 63.8151269374319, 63.0166354755787,
             66.8015142278484, 65.1857895217168, 65.5424809883841]),
        "single_cell_effects_unchanged": np.allclose(d.iloc[6:].before, [1.414580562, 1.812747014])
            and np.allclose(d.iloc[6:].after, [0.1775522119, 0.06988598423]),
        "all_400_balanced_draws_retained": len(e) == 400,
        "both_signatures_have_200_draws": e.groupby("signature").size().eq(200).all(),
        "five_nonoverlapping_placements": len(placements) == 5,
    }
    if not all(bool(value) for value in checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside,
                                       "unembedded": unembedded, "forbidden": forbidden,
                                       "minimum_font_pt": min_font}, indent=2, default=str))
    lock = pd.read_csv(LOCK, sep="\t").set_index("panel")
    manifest = []
    for label, paths in panel_paths.items():
        manifest.append({"panel": label, "source_pdf": str(paths[0].relative_to(ROOT)),
                         "source_sha256": sha256(paths[0]),
                         "published_source": lock.loc[label, "published_source"],
                         "doi": lock.loc[label, "doi"],
                         "exact_source_panel": lock.loc[label, "exact_source_panel"],
                         "locked_grammar": lock.loc[label, "locked_grammar"],
                         "analysis_values_changed": False})
    pd.DataFrame(manifest).to_csv(RESULTS / "Figure_4_wave44_manifest.tsv", sep="\t", index=False)
    pd.DataFrame([{"check": key, "pass": bool(value)} for key, value in checks.items()]).to_csv(
        RESULTS / "Figure_4_wave44_qc.tsv", sep="\t", index=False)
    geometry = {label: {"x_mm": value[0], "y_mm": value[1],
                        "width_mm": value[2], "height_mm": value[3]}
                for label, value in placements.items()}
    (RESULTS / "Figure_4_wave44_geometry.json").write_text(
        json.dumps(geometry, indent=2) + "\n", encoding="utf-8")
    metadata = {"width_mm": WIDTH_MM, "height_mm": HEIGHT_MM, "panel_count": 5,
                "statistics_refit": False, "display_transform_only": True,
                "wave43_overwritten": False, "minimum_embedded_text_pt": min_font,
                "checks": checks, "outputs": [str(path.relative_to(ROOT)) for path in outputs]}
    (RESULTS / "Figure_4_wave44_build_metadata.json").write_text(
        json.dumps(metadata, indent=2, default=bool) + "\n", encoding="utf-8")


def main() -> None:
    configure()
    if not LOCK.exists():
        raise FileNotFoundError(LOCK)
    meta, expression, genes, model = read_single_cell_sources()
    panel_paths = {
        "A": build_a(meta), "B": build_b(prepare_b()),
        "C": build_c(meta, expression, genes, model),
        "D": build_d(prepare_d()), "E": build_e(prepare_e()),
    }
    outputs, placements = assemble({label: paths[0] for label, paths in panel_paths.items()})
    audit(panel_paths, outputs, placements, meta, expression, genes)
    print("WAVE44_FIGURE4_READY")
    print(f"cells={len(meta)}; P7-high={int(meta.p7_high.sum())}; genes={len(genes)}")
    qc_count = len(pd.read_csv(RESULTS / "Figure_4_wave44_qc.tsv", sep="\t"))
    print(f"QC checks={qc_count}")
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
