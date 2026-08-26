#!/usr/bin/env python3
"""Compact Gate 17 cross-cohort effect summary requested by external review."""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/gate17/gate17_forest_plot_source.tsv"
OUT = ROOT / "results/gate17_review"
FIG = ROOT / "figures/gate17"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def main() -> None:
    palette = pd.read_csv(ROOT / "config/gate17_published_palette.tsv", sep="\t")
    pal = dict(zip(palette["role"], palette["hex"]))
    data = pd.read_csv(SOURCE, sep="\t")
    keep = data[data["feature"].isin(["core12_score", "P7_top30_score"])].copy()
    feature_order = ["core12_score", "P7_top30_score"]
    row_order = ["E-MTAB-7264", "GSE299759", "REML (HK)"]
    keep["feature_order"] = keep["feature"].map({x: i for i, x in enumerate(feature_order)})
    keep["row_order"] = keep["cohort"].map({x: i for i, x in enumerate(row_order)})
    keep = keep.sort_values(["feature_order", "row_order"]).reset_index(drop=True)
    keep.to_csv(OUT / "gate17_compact_forest_source.tsv", sep="\t", index=False)

    # Cochrane forest grammar: black study CIs, blue weighted squares, blue
    # pooled diamonds, and a gray dashed null line.  Only the prespecified
    # composite scores are retained in the main panel.
    fig, ax = plt.subplots(figsize=(5.0, 3.7))
    positions = {
        ("core12_score", "E-MTAB-7264"): 5,
        ("core12_score", "GSE299759"): 4,
        ("core12_score", "REML (HK)"): 3,
        ("P7_top30_score", "E-MTAB-7264"): 1.5,
        ("P7_top30_score", "GSE299759"): 0.5,
        ("P7_top30_score", "REML (HK)"): -0.5,
    }
    ax.axvline(0, color=pal["null_line"], linestyle="--", linewidth=0.7, zorder=0)
    for _, row in keep.iterrows():
        y = positions[(row["feature"], row["cohort"])]
        if row["row_type"] == "study":
            ax.hlines(y, row["ci_low"], row["ci_high"], color=pal["study_ci"], linewidth=0.85)
            size = 26 + 45 * float(row["weight"])
            ax.scatter(row["hedges_g"], y, marker="s", s=size,
                       color=pal["study_square"], zorder=3)
        else:
            half_height = 0.16
            diamond = Polygon(
                [[row["ci_low"], y], [row["hedges_g"], y + half_height],
                 [row["ci_high"], y], [row["hedges_g"], y - half_height]],
                closed=True, facecolor=pal["pooled_diamond"],
                edgecolor=pal["pooled_diamond"], zorder=3,
            )
            ax.add_patch(diamond)

    yticks = [5, 4, 3, 1.5, 0.5, -0.5]
    ylabels = ["E-MTAB-7264", "GSE299759", "REML (HK)"] * 2
    ax.set_yticks(yticks, ylabels)
    ax.text(-5.15, 5.72, "Core12 score", ha="left", va="bottom", fontsize=8.5,
            fontweight="bold")
    ax.text(-5.15, 2.22, "P7 top-30 score", ha="left", va="bottom", fontsize=8.5,
            fontweight="bold")
    ax.axhline(2.25, color="#E6E6E6", linewidth=0.7)
    ax.set_xlim(-5.25, 7.0)
    ax.set_ylim(-1.05, 6.1)
    ax.set_xlabel("Hedges g (G3 minus G2), 95% CI")
    ax.set_ylabel("")
    ax.set_title("Directional reproduction; two-study HK intervals cross zero",
                 loc="left", fontsize=9.5, fontweight="bold", pad=8)
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.55, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=7.5, width=0.65)
    fig.tight_layout()

    pdf = FIG / "G17_F03_compact_composite_meta_forest.pdf"
    png = FIG / "G17_F03_compact_composite_meta_forest.png"
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, dpi=420, bbox_inches="tight")
    plt.close(fig)
    pd.DataFrame(
        [{
            "figure_id": "G17_F03",
            "pdf": str(pdf.relative_to(ROOT)),
            "png": str(png.relative_to(ROOT)),
            "plot_grammar": "Cochrane Review Manager standard forest layout",
            "palette": "gate17_published_palette.tsv unchanged",
            "source_table": str(SOURCE.relative_to(ROOT)),
            "source_sha256": sha256(SOURCE),
            "rows_retained": 6,
            "features_retained": "core12_score;P7_top30_score",
        }]
    ).to_csv(OUT / "gate17_review_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
