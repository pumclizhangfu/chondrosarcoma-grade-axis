#!/usr/bin/env python3
"""Render the frozen 30-gene localization score using Su 2024 Figure 3c."""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
CELLS = ROOT / "results/gate7/gate7_cellular_localization_scores.tsv.gz"
SUMMARY = ROOT / "results/gate7/gate7_celltype_localization_summary.tsv"
OUT = ROOT / "figures/gate7/published_template_wave2"
SOURCE_OUT = ROOT / "results/figure_template_audit/wave2_sources"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE_OUT.mkdir(parents=True, exist_ok=True)

LABELS = {
    "cartilage_lineage": "cartilage lineage",
    "cycling": "proliferating",
    "endothelial": "endothelial",
    "fibroblast_stromal": "fibroblast/stromal",
    "myeloid": "myeloid",
    "osteogenic_stromal": "osteogenic stromal",
    "pericyte": "pericyte",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def main() -> None:
    use = ["cell_id", "patient_id", "cell_type_broad", "umap_1", "umap_2", "gate7_localization_score"]
    cells = pd.read_csv(CELLS, sep="\t", usecols=use)
    summary = pd.read_csv(SUMMARY, sep="\t")
    summary = summary.loc[summary["cell_type_broad"].isin(LABELS)].copy()
    summary = summary.sort_values("patient_balanced_median_score", ascending=False)

    values = cells["gate7_localization_score"].to_numpy(float)
    bound = float(max(abs(np.nanquantile(values, 0.01)), abs(np.nanquantile(values, 0.99))))
    norm = Normalize(vmin=-bound, vmax=bound)
    cmap = mpl.colormaps["viridis"]
    draw_order = np.argsort(values)

    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 8,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })
    fig = plt.figure(figsize=(8.0, 3.65))
    grid = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.15, 0.075], wspace=0.12)
    ax = fig.add_subplot(grid[0, 0])
    ax.scatter(
        cells["umap_1"].to_numpy()[draw_order],
        cells["umap_2"].to_numpy()[draw_order],
        c=values[draw_order], cmap=cmap, norm=norm,
        s=1.45, linewidths=0, rasterized=True,
    )
    ax.set_title("30-gene localization score", fontsize=10, fontweight="bold", pad=4)
    ax.set_xlabel("UMAP_1")
    ax.set_ylabel("UMAP_2")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=3, width=0.8, labelsize=7)
    ax.set_aspect("equal", adjustable="box")

    annotation = fig.add_subplot(grid[0, 1])
    y = np.arange(len(summary))[::-1]
    medians = summary["patient_balanced_median_score"].to_numpy(float)
    annotation.scatter(
        np.zeros(len(summary)), y, c=medians, cmap=cmap, norm=norm,
        s=20, linewidths=0,
    )
    for yi, (_, row) in zip(y, summary.iterrows()):
        annotation.text(
            0.08, yi, LABELS[row["cell_type_broad"]],
            va="center", ha="left", fontsize=8,
        )
    annotation.set_xlim(-0.04, 1.35)
    annotation.set_ylim(-0.8, len(summary) - 0.2)
    annotation.set_title("patient-balanced cell-type medians", loc="left",
                         fontsize=9, fontweight="bold", pad=5)
    annotation.axis("off")

    cax = fig.add_subplot(grid[0, 2])
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, cax=cax)
    cbar.set_label("score", fontsize=8)
    cbar.ax.tick_params(labelsize=7, length=2)
    cbar.outline.set_linewidth(0.5)

    pdf = OUT / "G7_F21_localization_Su2024_Fig3c.pdf"
    png = OUT / "G7_F21_localization_Su2024_Fig3c.png"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=420, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    cells.to_csv(SOURCE_OUT / "G7_F21_Su2024_Fig3c_cell_source.tsv.gz",
                 sep="\t", index=False, compression="gzip")
    summary.to_csv(SOURCE_OUT / "G7_F21_Su2024_Fig3c_annotation_source.tsv",
                   sep="\t", index=False)
    pd.DataFrame([{
        "figure_id": "F1D",
        "pdf": str(pdf.relative_to(ROOT)),
        "png": str(png.relative_to(ROOT)),
        "exact_prototype": "Su et al. 2024 Communications Biology Figure 3c",
        "score": "frozen weighted 30-gene localization score",
        "annotation": "patient-balanced median score by broad cell type",
        "display_limit": bound,
        "cell_source_sha256": sha256(CELLS),
        "summary_source_sha256": sha256(SUMMARY),
    }]).to_csv(
        ROOT / "results/figure_template_audit/wave2_gate7_manifest.tsv", sep="\t", index=False
    )
    print(f"Wrote {pdf}")


if __name__ == "__main__":
    main()

