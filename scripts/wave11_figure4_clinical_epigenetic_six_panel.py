#!/usr/bin/env python3
"""Build the Wave 11 six-panel JTM Figure 4 candidate.

The panel grammars and palette roles are literal adaptations of:
  * Nicolle et al., Nat Commun 2019, Fig. 4b/e/f
  * Shimada et al., Br J Cancer 2022, Fig. 2a-b

No statistical model is refit here. Every visual consumes frozen Gate 15/16
source tables and preserves the registered evidence boundaries.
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
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd


OUT = ROOT / "figures" / "jtm_main_figure4_wave11"
RESULTS = ROOT / "results" / "jtm_main_figure4_wave11"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
WIDTH_MM = 170
HEIGHT_MM = 225

BLUE = "#1F78B4"
RED = "#E31A1C"
ROW_GRAY = "#EDEDED"
MISSING_GRAY = "#BEBEBE"
INK = "#231F20"
MUT_GREEN = "#238B45"
COL2A1_PURPLE = "#6A51A3"
CDKN2A_BLUE = "#80B1D3"
TP53_SALMON = "#FB8072"
G2_SALMON = "#EB6F68"
G3_CYAN = "#00B2B6"
OUTLINE = "#36383A"


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.titlesize": 8.2,
            "axes.labelsize": 7.4,
            "xtick.labelsize": 6.6,
            "ytick.labelsize": 6.6,
            "legend.fontsize": 6.3,
            "axes.linewidth": 0.65,
            "xtick.major.width": 0.65,
            "ytick.major.width": 0.65,
            "xtick.major.size": 2.8,
            "ytick.major.size": 2.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )


def clean(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", pad=1.8)


def label_panel(ax: plt.Axes, letter: str, x: float = -0.12, y: float = 1.08) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10.5, fontweight="bold",
            ha="left", va="top", clip_on=False, color="#000000")


def panel_a(fig: plt.Figure, slot) -> None:
    curve = pd.read_csv(ROOT / "results/gate15/gate15_km_curve_source.tsv", sep="\t")
    risk = pd.read_csv(ROOT / "results/gate15/gate15_km_risk_table.tsv", sep="\t")
    sub = slot.subgridspec(2, 1, height_ratios=[4.25, 1.25], hspace=0.08)
    ax = fig.add_subplot(sub[0])
    rt = fig.add_subplot(sub[1], sharex=ax)
    colors = {"Low": BLUE, "High": RED}
    for group in ["Low", "High"]:
        dat = curve.loc[curve.score_group.eq(group)].sort_values("time")
        ax.step(dat.time, dat.survival, where="post", color=colors[group], lw=1.25, label=group)
        cens = dat.loc[dat.n_censor.gt(0)]
        ax.scatter(cens.time, cens.survival, marker="+", s=17, color=colors[group], lw=0.75)
        rr = risk.loc[risk.score_group.eq(group)]
        y = 0 if group == "Low" else 1
        for row in rr.itertuples(index=False):
            display_time = 3.0 if row.time == 0 else row.time
            rt.text(display_time, y, str(row.n_risk), color=colors[group], ha="center", va="center", fontsize=6.2)
    ax.set_xlim(0, 132)
    ax.set_ylim(0, 1.025)
    ax.set_xticks([0, 24, 48, 72, 96, 120])
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel("Overall survival")
    ax.set_title("Frozen core12 strata", loc="left", fontweight="bold", pad=2)
    ax.text(0.98, 0.08, "Log-rank P=0.0247", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.4)
    ax.legend(frameon=False, loc="upper right", ncol=2, handlelength=1.8, columnspacing=0.8)
    clean(ax)
    plt.setp(ax.get_xticklabels(), visible=False)
    ax.tick_params(axis="x", length=0)

    rt.set_ylim(-0.62, 1.68)
    rt.set_yticks([0, 1], ["Low", "High"])
    for tick, color in zip(rt.get_yticklabels(), [BLUE, RED]):
        tick.set_color(color)
    rt.set_xlabel("Time (months)")
    rt.text(0, 1.56, "Number at risk", ha="left", va="center", fontsize=6.2)
    rt.spines["top"].set_visible(False)
    rt.spines["right"].set_visible(False)
    rt.spines["left"].set_visible(False)
    rt.tick_params(axis="y", length=0, pad=2)
    rt.tick_params(axis="x", pad=1.5)
    label_panel(ax, "A", x=-0.18, y=1.11)


def panel_b(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/gate15_review/G15_F02C_source.tsv", sep="\t").sort_values("display_order")
    sub = slot.subgridspec(1, 2, width_ratios=[1.34, 1.05], wspace=0.04)
    ax = fig.add_subplot(sub[0])
    table = fig.add_subplot(sub[1], sharey=ax)
    y = np.arange(len(frame))[::-1]
    for index, yy in enumerate(y):
        if index % 2:
            ax.axhspan(yy - 0.5, yy + 0.5, color=ROW_GRAY, zorder=0)
            table.axhspan(yy - 0.5, yy + 0.5, color=ROW_GRAY, zorder=0)
    ax.axvline(1, color="#000000", ls="--", lw=0.7)
    for yy, row in zip(y, frame.itertuples(index=False)):
        primary = row.visual_role == "primary"
        color = RED if primary else MISSING_GRAY
        ax.hlines(yy, row.ci_low, row.ci_high, color=color, lw=1.0 if primary else 0.8)
        ax.scatter(row.hr, yy, marker="s", s=26 if primary else 19, color=color, zorder=3)
        ptxt = f"P={row.p:.3f}" if row.p >= 0.001 else "P<0.001"
        table.text(0.02, yy, f"{row.hr:.2f} ({row.ci_low:.2f}–{row.ci_high:.2f})\n{ptxt}",
                   ha="left", va="center", fontsize=6.05,
                   color="#000000" if primary else "#666666")
    ax.set_xscale("log")
    ax.set_xlim(0.05, 20)
    ax.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])
    ax.set_ylim(-0.55, len(frame) - 0.25)
    ax.set_yticks(y, frame.display_label)
    ax.set_xlabel("Hazard ratio (95% CI)")
    ax.set_title("Separate univariable Cox models\nn=49; 12 deaths", loc="left", fontweight="bold", pad=2)
    clean(ax)
    table.set_xlim(0, 1)
    table.set_ylim(ax.get_ylim())
    table.set_xticks([])
    table.tick_params(left=False, labelleft=False)
    for spine in table.spines.values():
        spine.set_visible(False)
    table.text(0.02, 1.015, "HR (95% CI)", transform=table.transAxes, fontsize=6.2, fontweight="bold", va="bottom")
    table.text(0.98, -0.09, "All genomic BH q≥0.082", transform=table.transAxes,
               fontsize=5.8, color="#666666", va="top", ha="right")
    label_panel(ax, "B", x=-0.55, y=1.11)


def panel_c(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/gate15/gate15_alteration_heatmap_source.tsv", sep="\t")
    sample_order = sorted(frame.sample_order.unique())
    states = frame.pivot(index="feature", columns="sample_order", values="state").reindex(columns=sample_order)
    sample_ids = (frame.loc[frame.feature.eq("Core12 group"), ["sampleID", "sample_order"]]
                  .drop_duplicates().sort_values("sample_order").sampleID.tolist())
    scores = (pd.read_csv(ROOT / "results/gate17/gate17_development_feature_scores.tsv", sep="\t")
              .set_index("sample_id").reindex(sample_ids))
    if scores.core12_score.isna().any() or len(scores) != 56:
        raise RuntimeError("Panel C continuous core12 score mapping is incomplete")

    # Compact clinical-track grammar adapted from TCGA SARC Cell 2017 Fig. 1A.
    # The source matrix is sparse, so frequency bars and a separate bar-chart
    # axis are intentionally omitted rather than visually inflating five events.
    grade_colors = {"G2": "#B8E0E0", "G3": "#E08090"}
    mutation_color = "#F0E088"
    loss_color = "#70A8E8"
    missing_color = MISSING_GRAY
    event_rows = ["IDH1", "IDH2", "TP53", "COL2A1", "CDKN2A loss"]
    event_colors = {row: mutation_color for row in event_rows}
    event_colors["CDKN2A loss"] = loss_color

    ax = fig.add_subplot(slot)
    values = scores.core12_score.to_numpy(float)
    score_cmap = LinearSegmentedColormap.from_list("nicolle_score", [BLUE, "#F7F7F7", RED])
    max_abs = np.nanmax(np.abs(values))
    score_norm = mpl.colors.Normalize(vmin=-max_abs, vmax=max_abs)
    row_y = {"core12 score": 0.0, "Grade": 1.0}
    row_y.update({feature: 2.45 + idx for idx, feature in enumerate(event_rows)})

    # Full-width clinical ribbons; no cell borders, matching the restrained
    # annotation tracks used in the published sarcoma landscape.
    for xi, value in enumerate(values):
        ax.add_patch(Rectangle((xi - 0.5, row_y["core12 score"] - 0.34), 1.0, 0.68,
                               facecolor=score_cmap(score_norm(value)), edgecolor="none"))
    for xi, grade in enumerate(scores.grade):
        ax.add_patch(Rectangle((xi - 0.5, row_y["Grade"] - 0.34), 1.0, 0.68,
                               facecolor=grade_colors[grade], edgecolor="none"))

    # Sparse genomic events are inset on a white field so that absence remains
    # quiet and the handful of observed events can be read without a heavy grid.
    for yi, feature in enumerate(event_rows):
        for xi, state in enumerate(states.loc[feature].to_numpy()):
            if state == "missing":
                ax.add_patch(Rectangle((xi - 0.36, row_y[feature] - 0.29), 0.72, 0.58,
                                       facecolor=missing_color, edgecolor="none"))
            elif state == "present":
                ax.add_patch(Rectangle((xi - 0.31, row_y[feature] - 0.25), 0.62, 0.50,
                                       facecolor=event_colors[feature], edgecolor="none"))

    # A single hairline separates clinical annotation from genomic events.
    ax.axhline(1.72, color="#D9D9D9", lw=0.55)
    ax.set_xlim(-0.5, len(sample_ids) - 0.5)
    ax.set_ylim(row_y[event_rows[-1]] + 0.48, -0.48)
    labels = ["core12 score", "Grade"] + event_rows
    ax.set_yticks([row_y[label] for label in labels], labels)
    ax.tick_params(axis="y", length=0, pad=3, labelsize=5.9)
    ax.set_xticks([])
    ax.set_xlabel("56 tumors ordered by continuous core12 score  (low → high)", labelpad=2)
    ax.set_title("Clinical and genomic context", loc="left", fontweight="bold", pad=5)
    for spine in ax.spines.values():
        spine.set_visible(False)

    handles = [Patch(facecolor=grade_colors["G2"], label="G2"),
               Patch(facecolor=grade_colors["G3"], label="G3"),
               Patch(facecolor=mutation_color, label="Mutation"),
               Patch(facecolor=loss_color, label="CDKN2A loss"),
               Patch(facecolor=missing_color, label="Missing")]
    ax.legend(handles=handles, frameon=False, ncol=5, loc="lower right",
              bbox_to_anchor=(1.0, 1.015), handlelength=0.9, handleheight=0.65,
              columnspacing=0.72, handletextpad=0.28, fontsize=5.4)
    label_panel(ax, "C", x=-0.105, y=1.18)


def panel_d(fig: plt.Figure, slot) -> None:
    heat = pd.read_csv(ROOT / "results/gate16/gate16_multiomics_heatmap_source.tsv", sep="\t")
    ann = pd.read_csv(ROOT / "results/gate16/gate16_multiomics_annotation_source.tsv", sep="\t")
    modality_order = ["Expression", "Promoter methylation"]
    genes = heat.loc[heat.modality.eq("Expression"), "gene"].drop_duplicates().tolist()
    rows = pd.MultiIndex.from_product([modality_order, genes], names=["modality", "gene"])
    cols = sorted(heat.sample_order.unique())
    matrix = heat.pivot(index=["modality", "gene"], columns="sample_order", values="z").reindex(index=rows, columns=cols)
    ann_order = ["Grade", "IDH", "CDKN2A loss"]
    ann_pivot = ann.pivot(index="feature", columns="sample_order", values="fill").reindex(index=ann_order, columns=cols)
    ann_rgba = np.asarray([[mpl.colors.to_rgba(value) for value in row] for row in ann_pivot.to_numpy()])

    sub = slot.subgridspec(2, 1, height_ratios=[3.0, 24.0], hspace=0.05)
    aa = fig.add_subplot(sub[0])
    ax = fig.add_subplot(sub[1], sharex=aa)
    aa.imshow(ann_rgba, aspect="auto", interpolation="nearest")
    aa.set_yticks(np.arange(len(ann_order)), ann_order)
    aa.set_xticks([])
    aa.tick_params(axis="y", length=0, pad=2.5, labelsize=5.9)
    aa.set_title("Matched expression–promoter methylation profiles", loc="left", fontweight="bold", pad=2)
    for spine in aa.spines.values():
        spine.set_visible(False)

    cmap = LinearSegmentedColormap.from_list("nicolle_multiomics", [BLUE, "#F7F7F7", RED])
    im = ax.imshow(matrix.to_numpy(), aspect="auto", interpolation="nearest", cmap=cmap, vmin=-2.5, vmax=2.5)
    labels = [("E | " if idx[0] == "Expression" else "M | ") + idx[1] for idx in matrix.index]
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_xticks([])
    ax.tick_params(axis="y", length=0, pad=2.2, labelsize=5.6)
    ax.set_xlabel("55 matched G2/G3 tumors ordered by the frozen core12 expression score", labelpad=2)
    ax.axhline(len(genes) - 0.5, color="#FFFFFF", lw=1.6)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cbar = fig.colorbar(im, ax=[aa, ax], fraction=0.014, pad=0.012, aspect=28)
    cbar.set_label("row z", fontsize=6.0, labelpad=2)
    cbar.ax.tick_params(labelsize=5.7, pad=1)
    label_panel(aa, "D", x=-0.105, y=1.22)


def panel_e(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/gate16_review/G16_F04_correlation_forest_source.tsv", sep="\t")
    plot = frame.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot))
    ok = plot.status.eq("EVALUABLE")
    sub = slot.subgridspec(1, 2, width_ratios=[0.61, 0.39], wspace=0.035)
    ax = fig.add_subplot(sub[0])
    table = fig.add_subplot(sub[1], sharey=ax)
    for index, yy in enumerate(y):
        if index % 2:
            ax.axhspan(yy - 0.5, yy + 0.5, color=ROW_GRAY, alpha=0.38, zorder=0)
            table.axhspan(yy - 0.5, yy + 0.5, color=ROW_GRAY, alpha=0.38, zorder=0)
    ax.axvline(0, color=INK, ls="--", lw=0.7)
    ax.errorbar(plot.loc[ok, "rho"], y[ok],
                xerr=np.vstack([plot.loc[ok, "rho"] - plot.loc[ok, "ci_low"],
                                plot.loc[ok, "ci_high"] - plot.loc[ok, "rho"]]),
                fmt="o", color=BLUE, ecolor=BLUE, ms=3.6, lw=0.85, capsize=1.8,
                capthick=0.85, zorder=3)
    ax.scatter(np.zeros((~ok).sum()), y[~ok], marker="x", color="#C8C7C7", s=18, lw=0.9)
    ax.set_yticks(y, plot.gene)
    ax.set_xlim(-0.52, 0.50)
    ax.set_ylim(-0.55, 12.05)
    ax.set_xticks([-0.4, -0.2, 0, 0.2, 0.4])
    ax.set_xlabel("Spearman rho (bootstrap 95% CI)")
    ax.set_title("Promoter methylation–expression coupling",
                 loc="left", fontweight="bold", pad=2)
    ax.text(-0.52, 11.72, "11/12 evaluable · 0/11 passed BH q<0.05",
            ha="left", va="center", fontsize=5.65, color="#666666")
    for yy, row in plot.iterrows():
        if row.status == "EVALUABLE":
            estimate = f"{row.rho:.2f} ({row.ci_low:.2f}, {row.ci_high:.2f})"
            table.text(0.025, yy, estimate, ha="left", va="center", fontsize=5.45, color="#4F4F4F")
            table.text(0.975, yy, f"{row.bh_q:.2f}", ha="right", va="center", fontsize=5.45,
                       color="#4F4F4F")
        else:
            table.text(0.025, yy, "NE (no promoter probe)", ha="left", va="center",
                       fontsize=5.35, color="#8A8A8A")
    ax.grid(axis="x", color="#DEDEDE", lw=0.42)
    clean(ax)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=2.5)

    table.set_xlim(0, 1)
    table.set_ylim(ax.get_ylim())
    table.set_xticks([])
    table.tick_params(left=False, labelleft=False)
    for spine in table.spines.values():
        spine.set_visible(False)
    table.text(0.025, 11.72, "rho (95% CI)", fontsize=5.65, fontweight="bold",
               ha="left", va="center")
    table.text(0.975, 11.72, "BH q", fontsize=5.65, fontweight="bold",
               ha="right", va="center")
    table.axhline(11.43, color="#C9C9C9", lw=0.45)
    label_panel(ax, "E", x=-0.23, y=1.10)


def panel_f(fig: plt.Figure, slot) -> None:
    frame = pd.read_csv(ROOT / "results/gate16/gate16_idh_boxplot_source.tsv", sep="\t")
    stats = pd.read_csv(ROOT / "results/gate16/gate16_idh_hypermethylation_positive_control.tsv", sep="\t").iloc[0]
    colors = {"wt": G2_SALMON, "mut": G3_CYAN}
    rng = np.random.default_rng(160019)
    ax = fig.add_subplot(slot)
    for i, group in enumerate(["wt", "mut"]):
        values = frame.loc[frame.IDH.eq(group), "global_island_beta"].to_numpy(float)
        q1, median, q3 = np.quantile(values, [0.25, 0.5, 0.75])
        iqr = q3 - q1
        low = values[values >= q1 - 1.5 * iqr].min()
        high = values[values <= q3 + 1.5 * iqr].max()
        ax.add_patch(Rectangle((i - 0.27, q1), 0.54, q3 - q1, facecolor=colors[group],
                               edgecolor=OUTLINE, lw=0.7))
        ax.plot([i - 0.27, i + 0.27], [median, median], color=OUTLINE, lw=0.95)
        ax.plot([i, i], [low, q1], color=OUTLINE, lw=0.65)
        ax.plot([i, i], [q3, high], color=OUTLINE, lw=0.65)
        ax.scatter(i + rng.uniform(-0.10, 0.10, len(values)), values, s=11, color=colors[group],
                   edgecolor=OUTLINE, lw=0.3, zorder=3)
    ax.set_xticks([0, 1], [f"wt\n(n={int(stats.wt_n)})", f"mut\n(n={int(stats.mut_n)})"])
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylabel("Median CpG-island beta")
    ax.set_title("IDH hypermethylation\npositive control", loc="left", fontweight="bold", pad=2)
    ax.text(0.04, 0.96, "Δβ=+0.0097\nP=1.22×10$^{-4}$", transform=ax.transAxes,
            ha="left", va="top", fontsize=6.2)
    clean(ax)
    label_panel(ax, "F", x=-0.28, y=1.10)


def write_manifest(pdf_path: Path, png_path: Path, tiff_path: Path) -> None:
    doc = fitz.open(pdf_path)
    page = doc[0]
    width_mm = page.rect.width * 25.4 / 72
    height_mm = page.rect.height * 25.4 / 72
    doc.close()
    manifest = pd.DataFrame(
        [
            ("A", "Kaplan–Meier curve with risk table", "Nicolle et al. 2019 Fig. 4e", "Gate 15 KM curve/risk tables", "Descriptive frozen-median strata; not an optimized cut-point"),
            ("B", "table–forest", "Nicolle et al. 2019 Fig. 4f", "Gate 15 separate univariable Cox models", "Only core12 is the prespecified primary coefficient; not multivariable/independent prognosis"),
            ("C", "ordered clinical annotation heatmap", "TCGA Research Network, Cell 2017 Fig. 1A clinical tracks", "Gate 15 alteration source plus frozen continuous core12 scores", "Compact score/grade/event tracks; frequency bars omitted because the matrix is sparse; no new inference"),
            ("D", "matched multiomics heatmap", "Nicolle et al. 2019 Fig. 4b", "Gate 16 expression/methylation source", "Row-z display; SGO1 methylation is non-evaluable"),
            ("E", "table–forest", "Nicolle et al. 2019 Fig. 4f", "Gate 16 paired-patient bootstrap correlations", "Effect and BH q columns are separated from the forest; 0/11 evaluable genes passed family BH q<0.05"),
            ("F", "boxplot with raw observations", "Shimada et al. 2022 Fig. 2a-b", "Gate 16 IDH positive-control source", "Positive control only; not core12 methylation convergence"),
        ],
        columns=["panel", "plot_type", "published_prototype", "frozen_source", "evidence_boundary"],
    )
    manifest["nicolle_doi"] = "10.1038/s41467-019-12525-7"
    manifest["shimada_doi"] = "10.1038/s41416-021-01695-1"
    manifest["tcga_sarc_doi"] = "10.1016/j.cell.2017.10.014"
    manifest.to_csv(RESULTS / "wave11_figure4_panel_manifest.tsv", sep="\t", index=False)
    metadata = {
        "candidate_only": True,
        "registered_main_figure_replaced": False,
        "width_mm": round(width_mm, 3),
        "height_mm": round(height_mm, 3),
        "panel_count": 6,
        "dpi_png": 300,
        "dpi_tiff": 600,
        "vector_pdf": True,
        "pdf": str(pdf_path.relative_to(ROOT)),
        "png": str(png_path.relative_to(ROOT)),
        "tiff": str(tiff_path.relative_to(ROOT)),
        "palette_sources": ["config/gate15_published_palette.tsv", "config/gate16_published_palette.tsv",
                            "config/wave11_figure4c_tcga_cell2017_palette.tsv"],
        "statistics_refit": False,
    }
    (RESULTS / "wave11_figure4_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def main() -> None:
    configure()
    fig = plt.figure(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))
    outer = fig.add_gridspec(4, 1, height_ratios=[60, 26, 75, 60], hspace=0.30,
                             left=0.095, right=0.975, top=0.968, bottom=0.047)
    top = outer[0].subgridspec(1, 2, width_ratios=[78, 89], wspace=0.50)
    bottom = outer[3].subgridspec(1, 2, width_ratios=[105, 62], wspace=0.40)
    panel_a(fig, top[0])
    panel_b(fig, top[1])
    panel_c(fig, outer[1])
    panel_d(fig, outer[2])
    panel_e(fig, bottom[0])
    panel_f(fig, bottom[1])

    pdf = OUT / "Figure_4_170x225mm_JTM_wave11_six_panel_candidate_v8.pdf"
    png = OUT / "Figure_4_170x225mm_JTM_wave11_six_panel_candidate_v8.png"
    tiff = OUT / "Figure_4_170x225mm_JTM_wave11_six_panel_candidate_v8.tiff"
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
