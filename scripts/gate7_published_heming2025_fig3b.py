#!/usr/bin/env python3
"""Render the frozen 30-gene score using Heming et al. 2025 Figure 3B."""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, to_rgb
import numpy as np
import pandas as pd
from skimage.color import lab2rgb, rgb2lab


ROOT = Path(__file__).resolve().parents[1]
CELLS = ROOT / "results/gate7/gate7_cellular_localization_scores.tsv.gz"
SUMMARY = ROOT / "results/gate7/gate7_celltype_localization_summary.tsv"
OUT = ROOT / "figures/gate7/published_template_wave2"
SOURCE_OUT = ROOT / "results/figure_template_audit/wave2_sources"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE_OUT.mkdir(parents=True, exist_ok=True)

# Exact endpoints and zero midpoint from the authors' public Figure 3B code:
# scale_colour_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0)
LOW = "#2166AC"
MID = "#FFFFFF"
HIGH = "#B2182B"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def ggplot_lab_gradient(low: str, mid: str, high: str, n: int = 256) -> LinearSegmentedColormap:
    """Reproduce ggplot2 gradient2's default CIE Lab interpolation."""
    anchors = np.asarray([to_rgb(low), to_rgb(mid), to_rgb(high)], dtype=float)
    anchor_lab = rgb2lab(anchors.reshape(1, 3, 3)).reshape(3, 3)
    half = n // 2
    left = np.linspace(anchor_lab[0], anchor_lab[1], half, endpoint=False)
    right = np.linspace(anchor_lab[1], anchor_lab[2], n - half, endpoint=True)
    lab = np.vstack([left, right])
    rgb = np.clip(lab2rgb(lab.reshape(1, n, 3)).reshape(n, 3), 0, 1)
    return LinearSegmentedColormap.from_list("heming_fig3b_lab", rgb, N=n)


def main() -> None:
    use = ["cell_id", "patient_id", "cell_type_broad", "umap_1", "umap_2", "gate7_localization_score"]
    cells = pd.read_csv(CELLS, sep="\t", usecols=use)
    summary = pd.read_csv(SUMMARY, sep="\t")

    values = cells["gate7_localization_score"].to_numpy(float)
    q01, q99 = np.nanquantile(values, [0.01, 0.99])
    bound = float(max(abs(q01), abs(q99)))
    norm = TwoSlopeNorm(vmin=-bound, vcenter=0.0, vmax=bound)
    cmap = ggplot_lab_gradient(LOW, MID, HIGH)

    # Near-zero cells are drawn first so both signed tails remain legible.
    draw_order = np.argsort(np.abs(values), kind="stable")

    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 8,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })

    fig, ax = plt.subplots(figsize=(4.15, 3.55))
    ax.scatter(
        cells["umap_1"].to_numpy()[draw_order],
        cells["umap_2"].to_numpy()[draw_order],
        c=values[draw_order],
        cmap=cmap,
        norm=norm,
        s=1.15,
        alpha=0.58,
        linewidths=0,
        rasterized=True,
    )
    ax.set_title("30-gene localization score", fontsize=10, fontweight="normal", pad=7)
    ax.set_xlabel("UMAP_1", fontsize=8)
    ax.set_ylabel("UMAP_2", fontsize=8)
    ax.set_aspect("equal", adjustable="box")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)

    # Compact in-panel legend follows Heming et al. Figure 3B.
    cax = ax.inset_axes([0.925, 0.66, 0.028, 0.25])
    sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, cax=cax, ticks=[-bound, 0.0, bound])
    cbar.ax.set_yticklabels([f"−{bound:.2f}", "0", f"{bound:.2f}"])
    cbar.ax.tick_params(labelsize=6.5, length=1.8, width=0.5, pad=1.5)
    cbar.outline.set_linewidth(0.45)
    cbar.ax.set_title("Score", fontsize=6.5, pad=2)

    pdf = OUT / "G7_F23_localization_Heming2025_Fig3b.pdf"
    png = OUT / "G7_F23_localization_Heming2025_Fig3b.png"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    cells.to_csv(
        SOURCE_OUT / "G7_F23_Heming2025_Fig3b_cell_source.tsv.gz",
        sep="\t", index=False, compression="gzip",
    )
    summary.to_csv(
        SOURCE_OUT / "G7_F23_Heming2025_Fig3b_celltype_summary.tsv",
        sep="\t", index=False,
    )
    pd.DataFrame([{
        "figure_id": "F1D",
        "pdf": str(pdf.relative_to(ROOT)),
        "png": str(png.relative_to(ROOT)),
        "exact_prototype": "Heming et al. 2025 Nature Communications Figure 3B",
        "score": "frozen weighted 30-gene localization score",
        "palette": f"{LOW}|{MID}|{HIGH}; CIE Lab interpolation; zero midpoint",
        "display_limit": bound,
        "cell_source_sha256": sha256(CELLS),
        "summary_source_sha256": sha256(SUMMARY),
    }]).to_csv(
        ROOT / "results/figure_template_audit/wave2_gate7_manifest.tsv",
        sep="\t", index=False,
    )
    print(f"Wrote {pdf}")
    print(f"Symmetric display limits: {-bound:.6f} to {bound:.6f}; midpoint: 0")


if __name__ == "__main__":
    main()
