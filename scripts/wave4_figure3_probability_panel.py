#!/usr/bin/env python3
"""Render the external grade-probability panel for positive-focused Figure 3.

The patient-level box-and-point grammar and color roles reproduce Guler et al.,
Nature Communications 2020, Figure 4c/f. All 47 locked external predictions are
shown. The group comparison is descriptive and contains the same ranking
information as the external AUROC; it is not treated as independent validation.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "results/gate6/gate6_external_evaluated_predictions.tsv"
PALETTE = ROOT / "config/guler2020_fig4_probability_palette.tsv"
OUT = ROOT / "figures/jtm_main_figure3_wave4/top_panels"
SOURCE = ROOT / "results/figure_template_audit/wave4_sources"
MM = 1 / 25.4
LOCKED_THRESHOLD = 0.525304
SEED = 20260822


def read_palette() -> dict[str, str]:
    table = pd.read_csv(PALETTE, sep="\t")
    return dict(zip(table["role"], table["hex"]))


def main() -> None:
    pal = read_palette()
    data = pd.read_csv(INPUT, sep="\t")
    data = data.loc[data["grade_canonical"].isin(["G2", "G3"])].copy()
    data["grade_canonical"] = pd.Categorical(
        data["grade_canonical"], categories=["G2", "G3"], ordered=True
    )
    groups = [
        data.loc[data["grade_canonical"] == grade, "calibrated_probability_G3"].to_numpy()
        for grade in ["G2", "G3"]
    ]
    test = mannwhitneyu(groups[0], groups[1], alternative="two-sided", method="asymptotic")

    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 6.2,
        "axes.labelsize": 6.8,
        "xtick.labelsize": 6.0,
        "ytick.labelsize": 6.0,
        "axes.linewidth": 0.75,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": pal["paper"],
        "savefig.facecolor": pal["paper"],
    })

    fig, ax = plt.subplots(figsize=(53 * MM, 53 * MM))
    fig.subplots_adjust(left=0.22, right=0.97, bottom=0.255, top=0.96)
    bp = ax.boxplot(
        groups,
        positions=[0, 1],
        widths=0.48,
        patch_artist=True,
        showfliers=False,
        whis=1.5,
        boxprops={"linewidth": 0.8, "edgecolor": pal["ink"]},
        medianprops={"linewidth": 1.0, "color": pal["ink"]},
        whiskerprops={"linewidth": 0.75, "color": pal["ink"]},
        capprops={"linewidth": 0.75, "color": pal["ink"]},
    )
    for patch, color in zip(bp["boxes"], [pal["G2_fill"], pal["G3_fill"]]):
        patch.set_facecolor(color)
        patch.set_alpha(1.0)

    rng = np.random.default_rng(SEED)
    for position, values in enumerate(groups):
        jitter = rng.uniform(-0.15, 0.15, size=len(values))
        ax.scatter(
            np.full(len(values), position) + jitter,
            values,
            s=7.5,
            facecolors=pal["point"],
            edgecolors="none",
            alpha=0.72,
            zorder=3,
        )

    ax.axhline(
        LOCKED_THRESHOLD,
        color=pal["threshold"],
        linestyle=(0, (3, 2)),
        linewidth=0.8,
        zorder=1,
    )
    ax.text(
        0.03,
        0.88,
        "Frozen threshold 0.525",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.0,
        color=pal["point"],
    )
    ax.text(
        0.5,
        0.98,
        f"Descriptive $P$={test.pvalue:.3f}",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=6.0,
        color=pal["ink"],
    )
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(0, 1.02)
    ax.set_xticks([0, 1], ["G2\n($n$=29)", "G3\n($n$=18)"])
    ax.set_xlabel("Histological grade", labelpad=1.5)
    ax.set_ylabel("Frozen probability of G3")
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(width=0.7, length=2.4, color=pal["ink"])

    OUT.mkdir(parents=True, exist_ok=True)
    SOURCE.mkdir(parents=True, exist_ok=True)
    stem = "Figure_3A_external_probability_Guler2020_Fig4cf"
    fig.savefig(OUT / f"{stem}.pdf")
    fig.savefig(OUT / f"{stem}.png", dpi=600)
    plt.close(fig)

    export = data[[
        "sample_id", "grade_canonical", "calibrated_probability_G3",
        "outcome_G3", "predicted_G3_at_frozen_threshold",
    ]].copy()
    export["frozen_threshold"] = LOCKED_THRESHOLD
    export.to_csv(SOURCE / "Figure_3A_external_probability_source.tsv", sep="\t", index=False)
    summary = []
    for grade, values in zip(["G2", "G3"], groups):
        summary.append({
            "grade": grade,
            "n": len(values),
            "median": np.median(values),
            "q1": np.quantile(values, 0.25),
            "q3": np.quantile(values, 0.75),
            "mann_whitney_u": test.statistic,
            "two_sided_asymptotic_p": test.pvalue,
            "interpretation": "descriptive_same_ranking_information_as_external_AUROC",
        })
    pd.DataFrame(summary).to_csv(
        SOURCE / "Figure_3A_external_probability_summary.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    main()
