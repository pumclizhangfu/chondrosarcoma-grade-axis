#!/usr/bin/env python3
"""Render 30-gene/cNMF overlap using Xu 2026 JTM Figure 3c-f."""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/gate7/gate7_signature_cnmf_top50_overlap.tsv"
OUT = ROOT / "figures/gate7/published_template_wave2"
SOURCE_OUT = ROOT / "results/figure_template_audit/wave2_sources"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE_OUT.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def main() -> None:
    full = pd.read_csv(SOURCE, sep="\t")
    full["GeneRatio"] = full["overlap_count"] / full["signature_size"]
    full["minus_log10_adjusted_p"] = -np.log10(full["BH_FDR"].clip(lower=np.finfo(float).tiny))
    full.to_csv(SOURCE_OUT / "G7_F22_Xu2026_Fig3_bubble_source.tsv", sep="\t", index=False)
    shown = full.loc[full["overlap_count"] > 0].copy()
    if shown.empty:
        raise RuntimeError("No non-zero cNMF overlap is available for the enrichment bubble")
    shown["display_label"] = shown["program"] + "  " + shown["program_label"]

    # Blue-grey-red gradient sampled from Xu 2026 JTM Figure 3c-f.
    xu_cmap = LinearSegmentedColormap.from_list(
        "xu2026_fig3", ["#5AA6C2", "#AEB5C3", "#D96B69"]
    )
    color_values = shown["minus_log10_adjusted_p"].to_numpy(float)
    cmin = 0.0
    cmax = float(color_values.max()) + 1.0
    norm = Normalize(cmin, cmax)

    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })
    fig = plt.figure(figsize=(6.25, 1.95), constrained_layout=True)
    outer = fig.add_gridspec(1, 3, width_ratios=[4.2, 0.18, 0.72], wspace=0.15)
    ax = fig.add_subplot(outer[0, 0])
    y = np.arange(len(shown))
    sizes = 18 + shown["overlap_count"].to_numpy(float) * 18
    points = ax.scatter(
        shown["GeneRatio"], y, s=sizes,
        c=color_values, cmap=xu_cmap, norm=norm,
        edgecolor="#7F7F7F", linewidth=0.5,
    )
    ax.set_yticks(y, shown["display_label"])
    xmin = max(0, float(shown["GeneRatio"].min()) - 0.09)
    xmax = min(1, float(shown["GeneRatio"].max()) + 0.09)
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-0.48, max(0.48, len(shown) - 0.52))
    ax.set_xlabel("Gene Ratio")
    ax.set_title("30-gene model overlap with cNMF programs",
                 fontsize=8.8, fontweight="bold", pad=4)
    ax.grid(True, color="#E5E5E5", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, labelsize=7.5)
    for yi, (_, row) in zip(y, shown.iterrows()):
        ax.text(row["GeneRatio"] + 0.012, yi,
                f'{int(row["overlap_count"])}/30', va="center", ha="left", fontsize=7)

    cax = fig.add_subplot(outer[0, 1])
    cbar = fig.colorbar(points, cax=cax)
    cbar.set_label("−log10(adjusted P)", fontsize=7)
    cbar.ax.tick_params(labelsize=6.5, length=2)
    count = int(shown["overlap_count"].max())
    legend_ax = fig.add_subplot(outer[0, 2])
    legend_ax.set_xlim(0, 1)
    legend_ax.set_ylim(0, 1)
    legend_ax.axis("off")
    legend_ax.text(0.0, 0.36, "Gene Count", ha="left", va="bottom",
                   fontsize=7, fontweight="bold")
    legend_ax.scatter([0.22], [0.22], s=18 + count * 18,
                      facecolor="black", edgecolor="black")
    legend_ax.text(0.58, 0.22, str(count), ha="left", va="center", fontsize=7)

    pdf = OUT / "G7_F22_overlap_Xu2026_Fig3.pdf"
    png = OUT / "G7_F22_overlap_Xu2026_Fig3.png"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=420, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    pd.DataFrame([{
        "figure_id": "F1F",
        "pdf": str(pdf.relative_to(ROOT)),
        "png": str(png.relative_to(ROOT)),
        "exact_prototype": "Xu et al. 2026 Journal of Translational Medicine Figure 3c-f",
        "x": "GeneRatio=overlap_count/30",
        "size": "overlap_count",
        "colour": "-log10(BH_FDR)",
        "display_filter": "overlap_count > 0",
        "source_sha256": sha256(SOURCE),
    }]).to_csv(
        ROOT / "results/figure_template_audit/wave2_gate7_overlap_manifest.tsv",
        sep="\t", index=False,
    )
    print(f"Wrote {pdf}")


if __name__ == "__main__":
    main()
