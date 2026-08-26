#!/usr/bin/env python3
"""Render the joint-review P0 panels at their final JBO physical dimensions.

This is a presentation-only release script.  It reads frozen source tables and
uses the plot grammars and palette roles already registered for the source gates.
No estimate, ordering rule, threshold, plot type, or color role is changed.
"""

from __future__ import annotations

import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize, TwoSlopeNorm
import numpy as np
import pandas as pd


OUT = ROOT / "figures" / "jbo_final" / "panels"
OUT.mkdir(parents=True, exist_ok=True)
MM = 1 / 25.4

GATE5 = {
    "nested": "#B2182B",
    "pca": "#2166AC",
    "posthoc": "#737373",
}


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.titlesize": 7.5,
            "axes.labelsize": 7.0,
            "xtick.labelsize": 6.5,
            "ytick.labelsize": 6.5,
            "legend.fontsize": 6.5,
            "legend.title_fontsize": 6.5,
            "axes.linewidth": 0.65,
            "xtick.major.width": 0.65,
            "ytick.major.width": 0.65,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def page(width_mm: float, height_mm: float) -> tuple[plt.Figure, plt.Axes]:
    return plt.subplots(figsize=(width_mm * MM, height_mm * MM))


def save(fig: plt.Figure, figure: int, panel: str) -> None:
    base = OUT / f"Figure_{figure}_{panel}"
    fig.savefig(base.with_suffix(".pdf"), bbox_inches=None, pad_inches=0)
    fig.savefig(base.with_suffix(".png"), dpi=600, bbox_inches=None, pad_inches=0)
    plt.close(fig)


def clean_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=2.3, pad=1.5)


def frozen_vlag() -> ListedColormap:
    source = ROOT / "results/gate3/figures/GSE184118_cnmf_top_gene_heatmap.png"
    image = plt.imread(source)[..., :3]
    start = int(image.shape[1] * 0.85)
    candidates: list[tuple[int, int]] = []
    for x in range(start, image.shape[1]):
        column = image[:, x, :]
        nonwhite = np.any(column < 0.995, axis=1)
        unique = len(np.unique(np.round(column[nonwhite], 4), axis=0))
        if nonwhite.sum() > image.shape[0] * 0.45:
            candidates.append((unique, x))
    x = max(candidates)[1]
    column = image[:, x, :]
    indices = np.flatnonzero(np.any(column < 0.995, axis=1))
    runs = np.split(indices, np.where(np.diff(indices) != 1)[0] + 1)
    run = max(runs, key=len)
    return ListedColormap(column[run][::-1], name="gate3_frozen_vlag")


def figure1c() -> None:
    source = pd.read_csv(
        ROOT / "results/gate3_review/G3_F11_compact_cnmf_heatmap_source.tsv", sep="\t"
    )
    programs = [f"P{x}" for x in range(1, 8)]
    genes = (
        source[["gene", "gene_order"]]
        .drop_duplicates()
        .sort_values("gene_order")["gene"]
        .tolist()
    )
    matrix = source.pivot(index="program", columns="gene", values="program_z_score").loc[programs, genes]
    values = matrix.to_numpy()
    bound = float(np.nanmax(np.abs(values)))
    fig, ax = page(110, 58)
    im = ax.imshow(
        values,
        aspect="auto",
        interpolation="nearest",
        cmap=frozen_vlag(),
        norm=TwoSlopeNorm(vmin=-bound, vcenter=0, vmax=bound),
    )
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90)
    ax.set_yticks(np.arange(7), programs)
    ax.set_ylabel("cNMF program")
    ax.set_xlabel("Top five genes per program (frozen rank)")
    ax.set_title("Patient-balanced K=7 cNMF program spectra", loc="left", fontweight="bold", pad=2)
    for boundary in range(5, len(genes), 5):
        ax.axvline(boundary - 0.5, color="white", linewidth=0.8)
    cbar = fig.colorbar(im, ax=ax, fraction=0.027, pad=0.012)
    cbar.set_label("Program z score", fontsize=6.5)
    cbar.ax.tick_params(labelsize=6.5, pad=1)
    fig.subplots_adjust(left=0.115, right=0.965, top=0.89, bottom=0.35)
    save(fig, 1, "C")


def figure1f() -> None:
    frame = pd.read_csv(ROOT / "results/gate7/gate7_signature_cnmf_top50_overlap.tsv", sep="\t")
    plot = frame.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot))
    neglog = -np.log10(np.maximum(plot.BH_FDR.to_numpy(float), 1e-300))
    fig, ax = page(62, 58)
    scatter = ax.scatter(plot.overlap_count, y, s=18 + 15 * plot.overlap_count,
                         c=neglog, cmap="viridis", edgecolors="black", linewidths=0.35)
    ax.set_yticks(y, plot.program)
    ax.set_xlim(-0.6, 13.2)
    ax.set_xticks([0, 4, 8, 12])
    ax.set_xlabel("30-gene overlap with program top 50")
    ax.set_ylabel("cNMF program")
    ax.set_title("30-gene model overlap;\nP7 intersection defines core12", loc="left",
                 fontweight="bold", pad=2)
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.045, pad=0.025)
    cbar.set_label("−log10(BH FDR)", fontsize=6.5)
    cbar.ax.tick_params(labelsize=6.5, pad=1)
    clean_axes(ax)
    fig.subplots_adjust(left=0.25, right=0.85, top=0.81, bottom=0.22)
    save(fig, 1, "F")


def figure2b() -> None:
    source = pd.read_csv(ROOT / "results/gate5_review/G5_F11_source.tsv", sep="\t")
    labels = {
        "Nested 113 selection": ("Nested 113", GATE5["nested"], "-", 1.5),
        "PCA5+Ridge": ("PCA5+Ridge", GATE5["pca"], "-", 1.5),
        "glmBoost (post-hoc fixed benchmark; not selected model)":
            ("glmBoost (post-hoc)", GATE5["posthoc"], "--", 0.8),
    }
    fig, ax = page(86, 68)
    for model, group in source.groupby("model", sort=False):
        short, color, style, width = labels[model]
        auc = float(group.auc.iloc[0])
        ax.plot(group.fpr, group.tpr, color=color, linestyle=style, linewidth=width,
                label=f"{short}  {auc:.3f}")
    ax.plot([0, 1], [0, 1], color=GATE5["posthoc"], linestyle="--", linewidth=0.65)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 − Specificity", ylabel="Sensitivity")
    ax.set_title("Repeated out-of-fold discrimination", loc="left", fontweight="bold", pad=2)
    ax.legend(title="Model  AUROC", frameon=False, loc="lower right", handlelength=2.0,
              borderaxespad=0.3, labelspacing=0.35)
    clean_axes(ax)
    fig.subplots_adjust(left=0.18, right=0.97, top=0.90, bottom=0.18)
    save(fig, 2, "B")


def figure3b() -> None:
    frame = pd.read_csv(ROOT / "results/gate6/gate6_external_evaluated_predictions.tsv", sep="\t")
    fig, ax = page(88, 66)
    rng = np.random.default_rng(20260820)
    colors = {"G2": "#67A9CF", "G3": "#EF8A62"}
    for index, grade in enumerate(["G2", "G3"]):
        values = frame.loc[frame.grade_canonical.eq(grade), "calibrated_probability_G3"].to_numpy()
        q1, median, q3 = np.quantile(values, [0.25, 0.50, 0.75])
        low = values[values >= q1 - 1.5 * (q3 - q1)].min()
        high = values[values <= q3 + 1.5 * (q3 - q1)].max()
        ax.add_patch(plt.Rectangle((index - 0.22, q1), 0.44, q3 - q1,
                                  facecolor="white", edgecolor="black", linewidth=0.75))
        ax.plot([index - 0.22, index + 0.22], [median, median], color="black", linewidth=0.9)
        ax.plot([index, index], [low, q1], color="black", linewidth=0.65)
        ax.plot([index, index], [q3, high], color="black", linewidth=0.65)
        jitter = rng.uniform(-0.13, 0.13, len(values))
        ax.scatter(index + jitter, values, s=9, color=colors[grade], alpha=0.85,
                   edgecolor="white", linewidth=0.2, zorder=3)
    threshold = 0.525304
    ax.axhline(threshold, color="#B2182B", linestyle="--", linewidth=0.9,
               label="Frozen threshold 0.525")
    ax.set_xticks([0, 1], ["G2\n(n=29)", "G3\n(n=18)"])
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Frozen calibrated probability of G3")
    ax.set_title("Locked external probabilities", loc="left", fontweight="bold", pad=2)
    ax.text(0.03, 0.97, "Sensitivity  5/18 = 0.278\nSpecificity  26/29 = 0.897",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.5)
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.80), handlelength=1.8)
    clean_axes(ax)
    fig.subplots_adjust(left=0.22, right=0.97, top=0.89, bottom=0.20)
    save(fig, 3, "B")


def figure3d() -> None:
    source = pd.read_csv(ROOT / "results/gate20/gate20_single_sample_rank_roc_source.tsv", sep="\t")
    fig, ax = page(88, 57)
    ax.plot(source.fpr, source.tpr, color="#2166AC", linewidth=1.5,
            label="Rank score  0.684")
    ax.plot([0, 1], [0, 1], color="#737373", linestyle="--", linewidth=0.65)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 − Specificity", ylabel="Sensitivity")
    ax.set_title("Post-hoc within-sample rank sensitivity", loc="left", fontweight="bold", pad=2)
    ax.legend(title="Score  AUROC", frameon=False, loc="lower right", handlelength=2.0)
    clean_axes(ax)
    fig.subplots_adjust(left=0.18, right=0.97, top=0.88, bottom=0.21)
    save(fig, 3, "D")


def au_palette() -> dict[str, str]:
    data = pd.read_csv(ROOT / "config/gate8_published_palette.tsv", sep="\t")
    return dict(zip(data.palette_id, data.hex))


def figure5a(pal: dict[str, str]) -> None:
    top = pd.read_csv(ROOT / "results/gate8/gate8_tf_prior_two_resource_consensus_top50.tsv", sep="\t")
    shown = top.head(20).sort_values("consensus_score")
    fig, ax = page(55, 62)
    ax.barh(shown.tf, shown.consensus_score, color=pal["AU2026_bar"],
            edgecolor=pal["AU2026_text"], linewidth=0.35)
    ax.set_xlim(0, max(1.0, float(shown.consensus_score.max()) * 1.03))
    ax.set_xlabel("Two-resource consensus score")
    ax.set_title("ChIP-supported\nTF candidates", loc="left", fontweight="bold", pad=2)
    clean_axes(ax)
    fig.subplots_adjust(left=0.31, right=0.97, top=0.85, bottom=0.17)
    save(fig, 5, "A")


def figure5b(pal: dict[str, str]) -> None:
    score = pd.read_csv(ROOT / "results/gate8/gate8_grnboost2_edge_recurrence.tsv", sep="\t")
    prior = pd.read_csv(ROOT / "results/gate8/gate8_tf_prior_two_resource_consensus_top50.tsv", sep="\t")
    gate = pd.read_csv(ROOT / "results/gate8/gate8_tf_expression_gate.tsv", sep="\t")
    passed = set(gate.loc[gate.expression_gate_pass, "tf"])
    order = [x for x in prior.sort_values("eligible_consensus_rank").tf if x in passed]
    core = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
            "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
    matrix = score.pivot(index="TF", columns="target", values="combined_recurrence_score").reindex(
        index=order, columns=core).fillna(0)
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_blue_white_red",
        [pal["AU2026_heat_low"], pal["AU2026_heat_mid"], pal["AU2026_heat_high"]],
    )
    fig, ax = page(117, 62)
    im = ax.imshow(matrix.to_numpy(), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(core)), core, rotation=45, ha="right")
    ax.set_yticks(np.arange(len(order)), order)
    ax.set_xlabel("Frozen 12-gene proliferation core")
    ax.set_ylabel("ChIP-prior TF")
    ax.set_title("GRNBoost2 seed and patient recurrence", loc="left", fontweight="bold", pad=2)
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = float(matrix.iat[i, j])
            color = pal["AU2026_canvas"] if value >= 0.72 or value <= 0.18 else pal["AU2026_text"]
            ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=6.5, color=color)
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.012)
    cbar.set_label("Pooled/patient recurrence", fontsize=6.5)
    cbar.ax.tick_params(labelsize=6.5, pad=1)
    fig.subplots_adjust(left=0.13, right=0.965, top=0.88, bottom=0.27)
    save(fig, 5, "B")


def figure5c(pal: dict[str, str]) -> None:
    frame = pd.read_csv(ROOT / "results/figure5_review/G8_F07B_source.tsv", sep="\t")
    patient_ids = sorted({
        y.removesuffix(" FOXM1") for y in frame.analysis
        if y not in {"Pooled FOXM1", "Pooled MYC"}
    })
    order = ["Pooled FOXM1", "Pooled MYC"] + [f"{x} FOXM1" for x in patient_ids]
    cap = max(1.0, float(np.quantile(frame.minus_log10_fdr, 0.95)))
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_enrich",
        [pal["AU2026_enrich_low"], pal["AU2026_enrich_mid"], pal["AU2026_enrich_high"]],
    )
    fig, ax = page(82, 62)
    for row in frame.itertuples(index=False):
        ax.scatter(row.top_n, order.index(row.analysis), s=10 + 15 * row.overlap_n,
                   c=[cmap(min(row.minus_log10_fdr / cap, 1.0))],
                   edgecolors=pal["AU2026_text"], linewidths=0.3)
    ax.set_xticks([100, 200, 500])
    ax.set_xlabel("Top perturbed genes")
    ax.set_yticks(range(len(order)), order)
    ax.invert_yaxis()
    ax.set_title("IN SILICO virtual KO: core enrichment", loc="left", fontweight="bold", pad=2)
    cbar = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(0, cap), cmap=cmap),
                        ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("−log10(BH FDR)", fontsize=6.5)
    cbar.ax.tick_params(labelsize=6.5, pad=1)
    for n in [4, 8, 12]:
        ax.scatter([], [], s=10 + 15 * n, c=pal["AU2026_canvas"],
                   edgecolors=pal["AU2026_text"], linewidths=0.3, label=str(n))
    ax.legend(title="Core overlap", frameon=False, loc="lower right",
              borderaxespad=0.2, labelspacing=0.25, handletextpad=0.3)
    clean_axes(ax)
    fig.subplots_adjust(left=0.31, right=0.89, top=0.88, bottom=0.18)
    save(fig, 5, "C")


def figure5d(pal: dict[str, str]) -> None:
    frame = pd.read_csv(ROOT / "results/figure5_review/G10_F02B_source.tsv", sep="\t")
    frame = frame.sort_values(["aligned_effect", "label"])
    fig, ax = page(90, 62)
    bars = ax.barh(frame.label, frame.aligned_effect, color=pal["AU2026_bar"],
                   edgecolor=pal["AU2026_text"], linewidth=0.5)
    ax.axvline(0, color=pal["AU2026_text"], linewidth=0.7)
    span = max(float(np.max(np.abs(frame.aligned_effect))), 1e-6)
    for bar, row in zip(bars, frame.itertuples(index=False)):
        status = "PASS" if row.real_exceeds_randomized else "FAIL"
        ax.text(0.985, bar.get_y() + bar.get_height() / 2,
                f"{row.expected_direction_patient_n}/6 | rnd {status}",
                transform=ax.get_yaxis_transform(), va="center", ha="right", fontsize=6.5)
    ax.set_xlim(-span * 0.08, span * 1.43)
    ax.set_xlabel("Expected-direction patient-median core effect")
    ax.set_title("IN SILICO CellOracle gate: NOT PASSED", loc="left", fontweight="bold", pad=2)
    clean_axes(ax)
    fig.subplots_adjust(left=0.24, right=0.98, top=0.88, bottom=0.19)
    save(fig, 5, "D")


def figure5e(pal: dict[str, str]) -> None:
    frame = pd.read_csv(ROOT / "results/figure5_review/G9_F05_source.tsv", sep="\t")
    plot = frame.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot))
    max_sig = max(1, int(frame.signature_gene_n.max()))
    sizes = 18 + 90 * np.sqrt(plot.signature_gene_n / max_sig)
    vmax = max(1.0, float(frame.minus_log10_fdr.max()))
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_enrich",
        [pal["AU2026_enrich_low"], pal["AU2026_enrich_mid"], pal["AU2026_enrich_high"]],
    )
    fig, ax = page(175, 68)
    scatter = ax.scatter(plot.core_overlap_n, y, s=sizes, c=plot.minus_log10_fdr,
                         cmap=cmap, vmin=0, vmax=vmax, edgecolor=pal["AU2026_text"], linewidth=0.4)
    ax.set_yticks(y, plot.display_label)
    ax.set_xlim(-0.5, 12.5)
    ax.set_xticks(range(0, 13, 2))
    ax.set_xlabel("Core overlap (of 12)")
    ax.set_title("Nonredundant public TF-perturbation signatures", loc="left", fontweight="bold", pad=2)
    clean_axes(ax)
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.018, pad=0.012)
    cbar.set_label("−log10(BH FDR)", fontsize=6.5)
    cbar.ax.tick_params(labelsize=6.5, pad=1)
    representative = sorted({max(1, int(frame.signature_gene_n.quantile(q))) for q in (0.25, 0.50, 0.75)})
    handles = [ax.scatter([], [], s=18 + 90 * math.sqrt(v / max_sig), facecolor=pal["AU2026_canvas"],
                          edgecolor=pal["AU2026_text"], linewidth=0.4) for v in representative]
    ax.legend(handles, [str(v) for v in representative], title="Signature genes",
              frameon=False, loc="lower right", ncol=3, handletextpad=0.2, columnspacing=0.6)
    ax.text(0.99, 0.99, "GSE59819/GSE66789: one identical-signature evidence unit",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
    fig.subplots_adjust(left=0.27, right=0.95, top=0.88, bottom=0.17)
    save(fig, 5, "E")


def figure6c() -> None:
    frame = pd.read_csv(ROOT / "results/figure6_review/G19_F02B_source.tsv", sep="\t")
    populations = ["B cells", "CD8 T cells", "Endothelial", "Fibroblast",
                   "Monocyte/macrophage", "NK cells", "T-cell compartment"]
    questions = ["grade", "core12"]
    matrix = frame.pivot(index="consensus_population", columns="question", values="consensus_direction").loc[
        populations, questions]
    cmap = LinearSegmentedColormap.from_list("nicolle_heat", ["#1F78B4", "#FFFFFF", "#E31A1C"])
    fig, ax = page(78, 72)
    im = ax.imshow(matrix.to_numpy(), cmap=cmap, vmin=-1, vmax=1, aspect="auto")
    for i, population in enumerate(populations):
        for j, question in enumerate(questions):
            row = frame.loc[(frame.consensus_population.eq(population)) & frame.question.eq(question)].iloc[0]
            symbol = "↓" if row.consensus_direction < 0 else "↑" if row.consensus_direction > 0 else "0"
            ax.text(j, i, f"{symbol}\nBH hits {int(row.n_method_cohort_fdr)}/6",
                    ha="center", va="center", fontsize=6.5,
                    color="white" if abs(row.consensus_direction) == 1 else "black")
    ax.set_xticks([0, 1], ["Grade", "core12"])
    ax.set_yticks(range(len(populations)), populations)
    ax.set_title("Directional consensus\nFDR in both cohorts: 0/14", loc="left", fontweight="bold", pad=2)
    ax.spines[:].set_visible(False)
    cbar = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.025, ticks=[-1, 0, 1])
    cbar.ax.set_yticklabels(["negative", "none", "positive"])
    cbar.ax.tick_params(labelsize=6.5, pad=1)
    fig.subplots_adjust(left=0.38, right=0.87, top=0.88, bottom=0.14)
    save(fig, 6, "C")


def main() -> None:
    configure()
    figure1c()
    figure1f()
    figure2b()
    figure3b()
    figure3d()
    pal = au_palette()
    figure5a(pal)
    figure5b(pal)
    figure5c(pal)
    figure5d(pal)
    figure5e(pal)
    figure6c()
    print(f"Rendered {len(list(OUT.glob('Figure_*_*.pdf')))} final-size panels to {OUT}")


if __name__ == "__main__":
    main()
