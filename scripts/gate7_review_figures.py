#!/usr/bin/env python3
"""Render the reviewed patient-level Gate 7 main-text panel."""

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
import pandas as pd


def main() -> None:
    source = ROOT / "results" / "gate7" / "gate7_patient_malignant_pseudobulk_scores.tsv"
    stats = ROOT / "results" / "gate7" / "gate7_locked_statistics.tsv"
    frame = pd.read_csv(source, sep="\t")
    locked = pd.read_csv(stats, sep="\t")
    output = ROOT / "results" / "gate7_review"
    figures = ROOT / "figures" / "gate7"
    output.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)

    order = ["low", "intermediate", "high"]
    palette = {"low": "#4C78A8", "intermediate": "#F2CF5B", "high": "#D62728"}
    x_lookup = {value: index for index, value in enumerate(order)}
    frame["x_position"] = frame.grade.map(x_lookup)
    frame["point_color"] = frame.grade.map(palette)

    exact = locked.loc[locked.analysis.eq("pseudobulk_high_minus_low"), "p_value"]
    exact_p = float(exact.iloc[0]) if len(exact) else 0.1

    figure, axis = plt.subplots(figsize=(4.15, 3.65))
    for grade in order:
        subset = frame.loc[frame.grade.eq(grade)]
        axis.scatter(
            subset.x_position,
            subset.score,
            s=38,
            color=palette[grade],
            edgecolor="black",
            linewidth=0.45,
            zorder=3,
        )
        for _, row in subset.iterrows():
            axis.annotate(
                row.patient_id,
                (row.x_position, row.score),
                xytext=(5, 0),
                textcoords="offset points",
                fontsize=7,
                va="center",
            )
    axis.axhline(0, color="#737373", linewidth=0.7, linestyle="--", zorder=1)
    axis.text(
        0.02,
        0.98,
        f"low vs high exact two-sided P={exact_p:.2f}",
        transform=axis.transAxes,
        fontsize=7,
        va="top",
        ha="left",
        color="#4D4D4D",
    )
    axis.set_xticks(range(3), ["Low\n(n=3)", "Intermediate\n(n=1)", "High\n(n=2)"])
    axis.set_xlim(-0.35, 2.45)
    margin = (frame.score.max() - frame.score.min()) * 0.18
    axis.set_ylim(frame.score.min() - margin, frame.score.max() + margin)
    axis.set_xlabel("Source histologic-grade label")
    axis.set_ylabel("Frozen-weight malignant pseudobulk score")
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.tick_params(labelsize=7, width=0.7)
    axis.xaxis.label.set_size(8)
    axis.yaxis.label.set_size(8)
    figure.tight_layout()
    base = figures / "G7_F03B_patient_pseudobulk_raw_dots"
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(figure)

    frame.to_csv(output / "G7_F03B_source.tsv", sep="\t", index=False)
    manifest = pd.DataFrame(
        [
            {
                "figure_id": "G7_F03B",
                "source_table": "results/gate7/gate7_patient_malignant_pseudobulk_scores.tsv",
                "published_visual_prototype": "Published patient-level pseudobulk raw-dot group-comparison convention; strip layer retained from frozen G7_F03",
                "palette_rule": "Exact frozen G7_F03 ordinal palette: low #4C78A8, intermediate #F2CF5B, high #D62728",
                "review_action": "Removed box summary because each source-grade group has n=1-3; every patient remains visible and labeled",
            }
        ]
    )
    manifest.to_csv(output / "gate7_review_figure_provenance_manifest.tsv", sep="\t", index=False)
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
