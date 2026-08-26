#!/usr/bin/env python3
"""Compact published-cNMF heatmap for main Figure 1C."""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, TwoSlopeNorm
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
TOP = ROOT / "results/gate3/gse184118_cnmf_program_top_genes.tsv"
SPECTRA = ROOT / "results/gate3/cnmf/GSE184118_balanced/GSE184118_balanced.gene_spectra_score.k_7.dt_0_5.txt"
FIG = ROOT / "results/gate3/figures"
ORIGINAL_HEATMAP = FIG / "GSE184118_cnmf_top_gene_heatmap.png"
OUT = ROOT / "results/gate3_review"
OUT.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def original_vlag_colormap() -> ListedColormap:
    """Recover the exact rendered vlag gradient from the frozen Gate 3 heatmap.

    This avoids a new palette and avoids making seaborn a release-time dependency.
    The right-side colorbar is the authoritative palette source produced by the
    original, frozen Gate 3 script.
    """
    image = plt.imread(ORIGINAL_HEATMAP)[..., :3]
    start = int(image.shape[1] * 0.85)
    best_x = start
    best_unique = -1
    for x in range(start, image.shape[1]):
        column = image[:, x, :]
        nonwhite = np.any(column < 0.995, axis=1)
        unique = len(np.unique(np.round(column[nonwhite], 4), axis=0))
        if nonwhite.sum() > image.shape[0] * 0.45 and unique > best_unique:
            best_x, best_unique = x, unique
    column = image[:, best_x, :]
    nonwhite = np.any(column < 0.995, axis=1)
    indices = np.flatnonzero(nonwhite)
    runs = np.split(indices, np.where(np.diff(indices) != 1)[0] + 1)
    run = max(runs, key=len)
    if len(run) < image.shape[0] * 0.45:
        raise RuntimeError("Could not recover the frozen Gate 3 colorbar")
    # The source colorbar runs high/red to low/blue; matplotlib needs low-to-high.
    return ListedColormap(column[run][::-1], name="gate3_frozen_vlag")


def main() -> None:
    top = pd.read_csv(TOP, sep="\t")
    spectra = pd.read_csv(SPECTRA, sep="\t", index_col=0)
    chosen: list[str] = []
    for program in [f"P{x}" for x in range(1, 8)]:
        genes = top[(top["program"] == program) & (top["rank"] <= 5)].sort_values("rank")["gene"]
        for gene in genes.astype(str):
            if gene not in chosen:
                chosen.append(gene)
    heat = spectra.loc[range(1, 8), chosen].copy()
    heat.index = [f"P{x}" for x in range(1, 8)]
    heat = heat.apply(lambda col: (col - col.mean()) / (col.std(ddof=0) or 1), axis=0)
    source = heat.reset_index(names="program").melt(
        id_vars="program", var_name="gene", value_name="program_z_score"
    )
    source["gene_order"] = source["gene"].map({g: i + 1 for i, g in enumerate(chosen)})
    source.to_csv(OUT / "G3_F11_compact_cnmf_heatmap_source.tsv", sep="\t", index=False)

    mpl.rcParams.update({"font.size": 8, "axes.facecolor": "white", "figure.facecolor": "white"})
    fig, ax = plt.subplots(figsize=(7.0, 3.15))
    max_abs = float(np.nanmax(np.abs(heat.to_numpy())))
    plotted = ax.imshow(
        heat.to_numpy(), aspect="auto", interpolation="nearest",
        cmap=original_vlag_colormap(),
        norm=TwoSlopeNorm(vmin=-max_abs, vcenter=0, vmax=max_abs),
    )
    ax.set_xticks(np.arange(len(chosen)), labels=chosen)
    ax.set_yticks(np.arange(7), labels=heat.index)
    cbar = fig.colorbar(plotted, ax=ax, shrink=0.75, pad=0.02)
    cbar.set_label("Program z score")
    for boundary in range(5, len(chosen), 5):
        ax.axvline(boundary, color="white", linewidth=1.2)
    ax.set_xlabel("Top five genes per program (frozen rank)")
    ax.set_ylabel("cNMF program")
    ax.tick_params(axis="x", labelrotation=90, labelsize=7)
    ax.tick_params(axis="y", labelrotation=0, labelsize=8)
    ax.set_title("Patient-balanced K=7 cNMF program spectra", loc="left",
                 fontsize=9.5, fontweight="bold", pad=7)
    fig.tight_layout()
    pdf = FIG / "G3_F11_compact_cnmf_top5_heatmap.pdf"
    png = FIG / "G3_F11_compact_cnmf_top5_heatmap.png"
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, dpi=420, bbox_inches="tight")
    plt.close(fig)
    pd.DataFrame(
        [{
            "figure_id": "G3_F11",
            "pdf": str(pdf.relative_to(ROOT)),
            "png": str(png.relative_to(ROOT)),
            "plot_grammar": "Kotliar et al. 2019 cNMF program heatmap",
            "palette": "Exact original Gate 3 seaborn vlag palette",
            "source_top_genes": str(TOP.relative_to(ROOT)),
            "source_spectra": str(SPECTRA.relative_to(ROOT)),
            "palette_source": str(ORIGINAL_HEATMAP.relative_to(ROOT)),
            "top_genes_sha256": sha256(TOP),
            "spectra_sha256": sha256(SPECTRA),
            "palette_source_sha256": sha256(ORIGINAL_HEATMAP),
            "programs": 7,
            "genes": len(chosen),
        }]
    ).to_csv(OUT / "gate3_review_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
