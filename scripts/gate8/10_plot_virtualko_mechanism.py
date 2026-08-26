#!/usr/bin/env python3
"""Gate 8 mechanism figures restricted to published Xu et al. prototypes."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/chondrosarcoma_gate8_mpl")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Wedge
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "results/gate8"
PRIMARY = RESULT / "virtualko_primary"
PATIENT = RESULT / "virtualko_patient_sensitivity"
FIG = ROOT / "figures/gate8"
PALETTE = ROOT / "config/gate8_published_palette.tsv"
CORE = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]


def save(fig: plt.Figure, stem: Path) -> None:
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(fig)


def point(theta_deg: float, radius: float = 1.0) -> np.ndarray:
    theta = np.deg2rad(theta_deg)
    return np.array([radius * np.cos(theta), radius * np.sin(theta)])


def chord_ribbon(ax, a: float, b: float, width: float, color: str, edge: str) -> None:
    s1, s2 = point(a - width), point(a + width)
    t1, t2 = point(b + width), point(b - width)
    verts = [s1, [0, 0], t1, t2, [0, 0], s2, s1]
    codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3, MplPath.LINETO,
             MplPath.CURVE3, MplPath.CURVE3, MplPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=color, edgecolor=edge,
                           linewidth=0.25, alpha=0.58))


def main() -> None:
    pal_df = pd.read_csv(PALETTE, sep="\t")
    pal = dict(zip(pal_df["palette_id"], pal_df["hex"]))
    mpl.rcParams.update(
        {
            "font.family": "Arial", "font.size": 7,
            "text.color": pal["AU2026_text"], "axes.labelcolor": pal["AU2026_text"],
            "xtick.color": pal["AU2026_text"], "ytick.color": pal["AU2026_text"],
            "figure.facecolor": pal["AU2026_canvas"], "axes.facecolor": pal["AU2026_canvas"],
            "pdf.fonttype": 42, "ps.fonttype": 42,
        }
    )
    candidates = pd.read_csv(RESULT / "gate8_virtualko_candidates.tsv", sep="\t").sort_values("candidate_final_rank")
    candidate_names = candidates["TF"].tolist()
    pooled = pd.read_csv(RESULT / "gate8_grnboost2_pooled_stability.tsv", sep="\t")
    stable = pooled.loc[pooled["pooled_stable"] & pooled["TF"].isin(candidate_names)].copy()

    # G8_F03: standard chord diagram, Xu et al. Fig. 5C.
    nodes = candidate_names + CORE
    angles = dict(zip(nodes, np.linspace(95, 95 - 360, len(nodes), endpoint=False)))
    arc_colors = [
        pal["AU2026_bar"], pal["AU2026_grade_low"], pal["AU2026_dot_low"],
        pal["AU2026_dot_mid"], pal["AU2026_dot_high"], pal["AU2026_venn_blue"],
        pal["AU2026_network_low"], pal["AU2026_network_mid"], pal["AU2026_network_high"],
        pal["AU2026_grade_high"], pal["AU2026_enrich_low"], pal["AU2026_enrich_mid"],
        pal["AU2026_enrich_high"], pal["AU2026_venn_salmon"],
    ]
    fig, ax = plt.subplots(figsize=(7.0, 7.0))
    for idx, node in enumerate(nodes):
        theta = angles[node]
        ax.add_patch(Wedge((0, 0), 1.08, theta - 8, theta + 8, width=0.10,
                           facecolor=arc_colors[idx % len(arc_colors)],
                           edgecolor=pal["AU2026_text"], linewidth=0.5))
        label_xy = point(theta, 1.23)
        rotation = theta if -90 <= theta <= 90 else theta + 180
        ax.text(*label_xy, node, ha="center", va="center", rotation=rotation,
                rotation_mode="anchor", fontsize=7)
    for _, row in stable.iterrows():
        chord_ribbon(ax, angles[row["TF"]], angles[row["target"]], 1.8,
                     pal["AU2026_chord_ribbon"], pal["AU2026_text"])
    ax.set_xlim(-1.42, 1.42); ax.set_ylim(-1.42, 1.42); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Pooled-stable TF–proliferation-core links", fontsize=10)
    fig.text(0.01, 0.01, "Visual prototype and ribbon treatment: Xu et al. 2026, Fig. 5C; only pooled-stable GRNBoost2 links are drawn.", fontsize=5.5)
    save(fig, FIG / "G8_F03_candidate_core_chord")

    # G8_F06: ranked distance bars, Xu et al. Fig. 5B.
    fig, axes = plt.subplots(1, len(candidate_names), figsize=(5.0 * len(candidate_names), 5.3))
    axes = np.atleast_1d(axes)
    for ax, tf in zip(axes, candidate_names):
        diff = pd.read_csv(PRIMARY / f"{tf}_virtualko_differential_regulation.tsv", sep="\t")
        shown = diff.loc[diff["gene"] != tf].nlargest(20, "distance").sort_values("distance")
        ax.barh(shown["gene"], shown["distance"], color=pal["AU2026_bar"],
                edgecolor=pal["AU2026_text"], linewidth=0.3)
        ax.set_title(f"{tf} virtual KO")
        ax.set_xlabel("Network perturbation distance")
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    fig.suptitle("Top network-perturbed genes (distance only)", y=0.99, fontsize=10)
    fig.subplots_adjust(bottom=0.12, top=0.88, wspace=0.45)
    fig.text(0.01, 0.01, "Visual prototype and salmon bars: Xu et al. 2026, Fig. 5B; bars have no up/down direction.", fontsize=5.5)
    save(fig, FIG / "G8_F06_virtualko_ranked_distance_bars")

    # G8_F07: enrichment bubble plot, Xu et al. Fig. 3C-F.
    primary_enrich = pd.read_csv(PRIMARY / "gate8_primary_virtualko_core_enrichment.tsv", sep="\t")
    primary_enrich["analysis"] = "Pooled " + primary_enrich["candidate"]
    patient_enrich = pd.read_csv(PATIENT / "gate8_FOXM1_patient_core_enrichment.tsv", sep="\t")
    patient_enrich["analysis"] = patient_enrich["patient_id"] + " FOXM1"
    bubble = pd.concat(
        [primary_enrich[["analysis", "top_n", "overlap_n", "fdr_bh"]],
         patient_enrich[["analysis", "top_n", "overlap_n", "fdr_bh"]]],
        ignore_index=True,
    )
    analysis_order = ["Pooled FOXM1", "Pooled MYC"] + [f"{x} FOXM1" for x in sorted(patient_enrich["patient_id"].unique())]
    bubble["minus_log10_fdr"] = -np.log10(np.clip(bubble["fdr_bh"].to_numpy(float), 1e-300, 1.0))
    cap = max(1.0, float(np.quantile(bubble["minus_log10_fdr"], 0.95)))
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_blue_gray_salmon",
        [pal["AU2026_enrich_low"], pal["AU2026_enrich_mid"], pal["AU2026_enrich_high"]],
    )
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    for _, row in bubble.iterrows():
        ax.scatter([row["top_n"]], [analysis_order.index(row["analysis"])],
                   s=25 + 32 * row["overlap_n"],
                   c=[cmap(min(row["minus_log10_fdr"] / cap, 1.0))],
                   edgecolors=pal["AU2026_text"], linewidths=0.3)
    ax.set_xticks([100, 200, 500]); ax.set_xlabel("Top perturbed genes")
    ax.set_yticks(range(len(analysis_order))); ax.set_yticklabels(analysis_order); ax.invert_yaxis()
    ax.set_title("Frozen 12-gene core enrichment")
    norm = Normalize(vmin=0, vmax=cap)
    cbar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, fraction=0.04, pad=0.04)
    cbar.set_label("−log10(BH FDR)")
    for n in [1, 4, 8, 12]:
        ax.scatter([], [], s=25 + 32 * n, c=pal["AU2026_canvas"],
                   edgecolors=pal["AU2026_text"], linewidths=0.3, label=str(n))
    ax.legend(title="Core overlap", bbox_to_anchor=(1.27, 0.5), loc="center left", frameon=False)
    fig.subplots_adjust(bottom=0.15, right=0.72)
    fig.text(0.01, 0.01, "Visual prototype and blue-gray-salmon scale: Xu et al. 2026, Fig. 3C-F.", fontsize=5.5)
    save(fig, FIG / "G8_F07_virtualko_core_enrichment_bubble")

    # G8_F08: circular interaction network, Xu et al. Fig. 8C-E.
    edge_score = pd.read_csv(RESULT / "gate8_grnboost2_edge_recurrence.tsv", sep="\t")
    edge_score = edge_score.merge(stable[["TF", "target"]], on=["TF", "target"], how="inner")
    node_angles = dict(zip(nodes, np.linspace(np.pi / 2, np.pi / 2 - 2 * np.pi, len(nodes), endpoint=False)))
    degree = {node: 0 for node in nodes}
    for _, row in edge_score.iterrows():
        degree[row["TF"]] += 1; degree[row["target"]] += 1
    dmax = max(degree.values())
    net_cmap = LinearSegmentedColormap.from_list(
        "AU2026_yellow_orange_brown",
        [pal["AU2026_network_low"], pal["AU2026_network_mid"], pal["AU2026_network_high"]],
    )
    fig, ax = plt.subplots(figsize=(7.0, 7.0))
    for _, row in edge_score.iterrows():
        a = np.array([np.cos(node_angles[row["TF"]]), np.sin(node_angles[row["TF"]])])
        b = np.array([np.cos(node_angles[row["target"]]), np.sin(node_angles[row["target"]])])
        ax.plot([a[0], b[0]], [a[1], b[1]], color=pal["AU2026_network_edge"],
                linewidth=0.35 + 1.7 * row["combined_recurrence_score"], alpha=0.65, zorder=1)
    for node in nodes:
        xy = np.array([np.cos(node_angles[node]), np.sin(node_angles[node])])
        ax.scatter(*xy, s=120 + 25 * degree[node], c=[net_cmap(degree[node] / dmax)],
                   edgecolors=pal["AU2026_text"], linewidths=0.5, zorder=2)
        label_xy = xy * 1.17
        ax.text(*label_xy, node, ha="center", va="center", fontsize=7)
    ax.set_xlim(-1.35, 1.35); ax.set_ylim(-1.35, 1.35); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title("Pooled-stable candidate–core interaction network", fontsize=10)
    fig.text(0.01, 0.01, "Visual prototype, yellow-orange-brown nodes, and gray edges: Xu et al. 2026, Fig. 8C-E.", fontsize=5.5)
    save(fig, FIG / "G8_F08_candidate_core_circular_network")


if __name__ == "__main__":
    main()
