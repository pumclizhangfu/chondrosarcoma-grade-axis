#!/usr/bin/env python3
"""Render the reviewed Gate 15 univariable Cox forest."""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


RED = "#E31A1C"
GRAY = "#BEBEBE"
INK = "#000000"
ROW = "#EDEDED"


def main() -> None:
    primary = pd.read_csv(ROOT / "results" / "gate15" / "gate15_primary_and_grade_cox.tsv", sep="\t")
    genomic = pd.read_csv(ROOT / "results" / "gate15" / "gate15_clinical_genomic_cox.tsv", sep="\t")
    frame = pd.concat([primary, genomic], ignore_index=True)
    labels = {
        "core12_score": "core12 score (per SD)",
        "grade": "Grade G3 vs G2",
        "IDH": "IDH mutant",
        "COL2A1": "COL2A1 mutant",
        "TP53": "TP53 mutant",
        "CDKN2A": "CDKN2A loss",
    }
    frame["display_label"] = frame.variable.map(labels)
    frame["display_order"] = frame.variable.map({value: index for index, value in enumerate(labels)})
    frame = frame.sort_values("display_order").reset_index(drop=True)
    frame["visual_role"] = np.where(frame.variable.eq("core12_score"), "primary", "separate comparator")

    output = ROOT / "results" / "gate15_review"
    figures = ROOT / "figures" / "gate15"
    output.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output / "G15_F02C_source.tsv", sep="\t", index=False)

    plot_frame = frame.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot_frame))
    figure, axis = plt.subplots(figsize=(7.2, 3.55))
    for index in range(len(plot_frame)):
        if index % 2 == 0:
            axis.axhspan(index - 0.48, index + 0.48, color=ROW, zorder=0)
    for index, result in plot_frame.iterrows():
        color = RED if result.visual_role == "primary" else GRAY
        axis.errorbar(
            result.hr,
            index,
            xerr=[[result.hr - result.ci_low], [result.ci_high - result.hr]],
            fmt="s",
            color=color,
            ecolor=color,
            markersize=5.5 if result.visual_role == "primary" else 4.5,
            linewidth=1.2 if result.visual_role == "primary" else 0.9,
            capsize=0,
            zorder=3,
        )
        axis.text(
            1.02,
            index,
            f"{result.hr:.2f} ({result.ci_low:.2f}, {result.ci_high:.2f}); P={result.p:.3f}",
            transform=axis.get_yaxis_transform(),
            fontsize=6.8,
            va="center",
            ha="left",
            color=INK if result.visual_role == "primary" else "#666666",
        )
    axis.axvline(1, color=INK, linestyle="--", linewidth=0.8)
    axis.set_xscale("log")
    axis.set_xlim(0.05, 20)
    axis.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])
    axis.set_yticks(y, plot_frame.display_label)
    axis.set_xlabel("Hazard ratio (95% CI)")
    axis.set_ylabel("")
    axis.text(
        0,
        1.035,
        "Separate univariable Cox models; n=49, 12 deaths",
        transform=axis.transAxes,
        fontsize=7.5,
        fontweight="bold",
        ha="left",
        va="bottom",
    )
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.tick_params(labelsize=7, width=0.7)
    axis.xaxis.label.set_size(8)
    figure.subplots_adjust(left=0.25, right=0.62, bottom=0.16, top=0.88)
    base = figures / "G15_F02C_separate_univariable_cox_forest"
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(figure)

    manifest = pd.DataFrame(
        [
            {
                "figure_id": "G15_F02C",
                "source_table": "results/gate15_review/G15_F02C_source.tsv",
                "published_visual_prototype": "Nicolle et al. Nature Communications 2019 Fig.4f forest-table grammar",
                "palette_rule": "Frozen Gate 15 Nicolle roles: primary red #E31A1C, comparator/missing gray #BEBEBE, alternating row #EDEDED",
                "review_action": "Panel title states separate univariable models; primary core12 row is emphasized and comparators are gray",
            }
        ]
    )
    manifest.to_csv(output / "gate15_review_figure_provenance_manifest.tsv", sep="\t", index=False)
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
