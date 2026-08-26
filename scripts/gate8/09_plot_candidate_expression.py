#!/usr/bin/env python3
"""Gate 8 candidate expression figures using Xu et al. Fig. 1B/1C prototypes."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/chondrosarcoma_gate8_mpl")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import anndata as ad
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[2]
H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
CANDIDATES = ROOT / "results/gate8/gate8_virtualko_candidates.tsv"
PALETTE = ROOT / "config/gate8_published_palette.tsv"
FIG = ROOT / "figures/gate8"


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def save(fig: plt.Figure, stem: Path) -> None:
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    pal_df = pd.read_csv(PALETTE, sep="\t")
    pal = dict(zip(pal_df["palette_id"], pal_df["hex"]))
    candidates = pd.read_csv(CANDIDATES, sep="\t").sort_values("candidate_final_rank")
    genes = candidates["TF"].tolist()
    mpl.rcParams.update(
        {
            "font.family": "Arial", "font.size": 8,
            "text.color": pal["AU2026_text"], "axes.labelcolor": pal["AU2026_text"],
            "xtick.color": pal["AU2026_text"], "ytick.color": pal["AU2026_text"],
            "figure.facecolor": pal["AU2026_canvas"], "axes.facecolor": pal["AU2026_canvas"],
            "pdf.fonttype": 42, "ps.fonttype": 42,
        }
    )
    adata = ad.read_h5ad(H5AD, backed="r")
    embedding = np.asarray(adata.obsm["X_umap"])
    x = dense(adata[:, genes].X).astype(np.float32)
    primary_rows = np.flatnonzero(adata.obs["primary_malignant"].astype(bool).to_numpy())
    primary = adata[primary_rows, genes].to_memory()
    adata.file.close()

    expr_cmap = LinearSegmentedColormap.from_list(
        "AU2026_gray_salmon", [pal["AU2026_expr_zero"], pal["AU2026_expr_high"]]
    )
    fig, axes = plt.subplots(1, len(genes), figsize=(4.0 * len(genes), 3.8))
    axes = np.atleast_1d(axes)
    for j, (ax, gene) in enumerate(zip(axes, genes)):
        values = x[:, j]
        order = np.argsort(values, kind="mergesort")
        upper = float(np.quantile(values[values > 0], 0.99)) if np.any(values > 0) else 1.0
        im = ax.scatter(
            embedding[order, 0], embedding[order, 1], c=values[order],
            cmap=expr_cmap, vmin=0, vmax=max(upper, 1e-6), s=1.5, linewidths=0,
            rasterized=True,
        )
        ax.set_title(gene)
        ax.set_xticks([]); ax.set_yticks([])
        for spine in ax.spines.values(): spine.set_visible(False)
        cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.01)
        cbar.set_label("log1p expression", fontsize=6)
    fig.suptitle("Candidate TF expression on the frozen atlas UMAP", y=0.99, fontsize=10)
    fig.text(0.01, 0.01, "Visual prototype and gray-to-salmon scale: Xu et al. 2026, Fig. 1B; existing UMAP only.", fontsize=5.5)
    fig.subplots_adjust(bottom=0.12, top=0.88, wspace=0.16)
    save(fig, FIG / "G8_F04_candidate_tf_expression_umap")

    programs = [f"P{i}" for i in range(1, 8)]
    obs = primary.obs.copy()
    obs["program"] = obs["cnmf_dominant_program"].astype(str)
    px = dense(primary.X).astype(np.float32)
    counts = dense(primary.layers["counts"])
    dot_rows = []
    for program in programs:
        idx = np.flatnonzero(obs["program"].to_numpy() == program)
        for j, gene in enumerate(genes):
            dot_rows.append(
                {
                    "program": program, "gene": gene, "n_cells": len(idx),
                    "detected_fraction": float((counts[idx, j] > 0).mean()) if len(idx) else 0.0,
                    "mean_log1p_expression": float(px[idx, j].mean()) if len(idx) else 0.0,
                }
            )
    dots = pd.DataFrame(dot_rows)
    dots.to_csv(ROOT / "results/gate8/gate8_candidate_expression_by_cnmf_program.tsv", sep="\t", index=False)
    dots["scaled_mean"] = dots.groupby("gene")["mean_log1p_expression"].transform(
        lambda z: (z - z.min()) / (z.max() - z.min()) if z.max() > z.min() else 0.0
    )
    dot_cmap = LinearSegmentedColormap.from_list(
        "AU2026_purple_green_yellow",
        [pal["AU2026_dot_low"], pal["AU2026_dot_mid"], pal["AU2026_dot_high"]],
    )
    fig, ax = plt.subplots(figsize=(6.0, 5.0))
    for _, row in dots.iterrows():
        xx = genes.index(row["gene"])
        yy = programs.index(row["program"])
        ax.scatter(
            xx, yy, s=20 + 430 * row["detected_fraction"],
            c=[dot_cmap(row["scaled_mean"])], edgecolors=pal["AU2026_text"], linewidths=0.25,
        )
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=45, ha="right")
    ax.set_yticks(range(len(programs))); ax.set_yticklabels(programs)
    ax.invert_yaxis()
    ax.set_xlabel(""); ax.set_ylabel("Frozen cNMF dominant program")
    ax.set_title("Candidate TF expression across malignant programs")
    for fraction, xpos in zip([0.01, 0.25, 0.50, 0.75], np.linspace(0, 1, 4)):
        ax.scatter([], [], s=20 + 430 * fraction, c=pal["AU2026_canvas"],
                   edgecolors=pal["AU2026_text"], linewidths=0.4, label=f"{fraction:.0%}")
    ax.set_position([0.12, 0.18, 0.34, 0.68])
    ax.legend(title="Detected cells", bbox_to_anchor=(0.53, 0.53),
              bbox_transform=fig.transFigure, loc="center left", frameon=False)
    norm = mpl.colors.Normalize(vmin=0, vmax=1)
    cax = fig.add_axes([0.82, 0.28, 0.035, 0.45])
    cbar = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=dot_cmap), cax=cax)
    cbar.set_label("Scaled mean expression")
    fig.text(0.01, 0.01, "Visual prototype and purple-green-yellow scale: Xu et al. 2026, Fig. 1C.", fontsize=5.5)
    save(fig, FIG / "G8_F05_candidate_tf_program_dotplot")


if __name__ == "__main__":
    main()
