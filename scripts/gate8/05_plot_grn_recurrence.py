#!/usr/bin/env python3
"""Render the frozen Gate 8 GRN recurrence heatmap using Xu et al. Fig. 5A."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/chondrosarcoma_gate8_mpl")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SCORE = ROOT / "results/gate8/gate8_grnboost2_edge_recurrence.tsv"
PRIOR = ROOT / "results/gate8/gate8_tf_prior_two_resource_consensus_top50.tsv"
GATE = ROOT / "results/gate8/gate8_tf_expression_gate.tsv"
PALETTE = ROOT / "config/gate8_published_palette.tsv"
FIG = ROOT / "figures/gate8"
CORE = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]


def main() -> None:
    pal_df = pd.read_csv(PALETTE, sep="\t")
    pal = dict(zip(pal_df["palette_id"], pal_df["hex"]))
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7,
            "axes.edgecolor": pal["AU2026_text"],
            "axes.labelcolor": pal["AU2026_text"],
            "text.color": pal["AU2026_text"],
            "xtick.color": pal["AU2026_text"],
            "ytick.color": pal["AU2026_text"],
            "figure.facecolor": pal["AU2026_canvas"],
            "axes.facecolor": pal["AU2026_canvas"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    score = pd.read_csv(SCORE, sep="\t")
    prior = pd.read_csv(PRIOR, sep="\t")
    gate = pd.read_csv(GATE, sep="\t")
    passed = set(gate.loc[gate["expression_gate_pass"], "tf"])
    tf_order = [x for x in prior.sort_values("eligible_consensus_rank")["tf"] if x in passed]
    matrix = (
        score.pivot(index="TF", columns="target", values="combined_recurrence_score")
        .reindex(index=tf_order, columns=CORE)
        .fillna(0.0)
    )
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_blue_white_red",
        [pal["AU2026_heat_low"], pal["AU2026_heat_mid"], pal["AU2026_heat_high"]],
    )
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    image = ax.imshow(matrix.to_numpy(), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    ax.set_xticks(np.arange(len(matrix.columns)))
    ax.set_xticklabels(matrix.columns, rotation=45, ha="right")
    ax.set_yticks(np.arange(len(matrix.index)))
    ax.set_yticklabels(matrix.index)
    ax.set_xlabel("Frozen 12-gene proliferation core")
    ax.set_ylabel("ChIP-prior TF")
    ax.set_title("GRNBoost2 seed and patient recurrence")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix.iat[i, j]
            text_color = pal["AU2026_canvas"] if value >= 0.72 or value <= 0.18 else pal["AU2026_text"]
            ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=4.5, color=text_color)
    cbar = fig.colorbar(image, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("0.5 × pooled-seed recurrence + 0.5 × patient recurrence")
    fig.subplots_adjust(bottom=0.22)
    fig.text(
        0.01,
        0.02,
        "Visual prototype and blue-white-red scale: Xu et al. 2026, Fig. 5A; row/column order is frozen, not outcome-clustered.",
        fontsize=5.5,
    )
    stem = FIG / "G8_F02_grn_seed_patient_recurrence_heatmap"
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
