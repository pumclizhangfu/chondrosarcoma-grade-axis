#!/usr/bin/env python3
"""Figure 1C: fixed-order 30-gene by seven-program membership heatmap.

The geometry follows the prespecified-gene heatmap grammar of Kotliar et al.
2019 Figure 3d/e.  It uses the frozen Xu-style overlap source but displays all
seven tested programs rather than only the single enriched term.  No clustering
or statistical recomputation is performed.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from PIL import Image


MM = 1 / 25.4
WIDTH_MM = 97.0
HEIGHT_MM = 36.0
NO_OVERLAP = "#F1F3F2"
OVERLAP = "#B24745"  # JAMA deep muted red; avoids the purple cast of wine red
GRID = "#FFFFFF"
INK = "#242424"

OUT = ROOT / "figures/gate7/published_template_wave3"
RESULTS = ROOT / "results/figure_template_audit/wave3_sources"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

MODEL_SOURCE = (
    ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
)
OVERLAP_SOURCE = (
    ROOT / "results/figure_template_audit/wave2_sources/G7_F22_Xu2026_Fig3_bubble_source.tsv"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build_source() -> tuple[pd.DataFrame, pd.DataFrame, list[str], list[str]]:
    model = pd.read_csv(MODEL_SOURCE, sep="\t").sort_values(
        "absolute_smd_rank", kind="stable"
    )
    genes = model["gene_symbol"].tolist()
    if len(genes) != 30 or len(set(genes)) != 30:
        raise RuntimeError("The frozen model must contain 30 unique genes")

    overlap = pd.read_csv(OVERLAP_SOURCE, sep="\t")
    programs = [f"P{i}" for i in range(1, 8)]
    overlap = overlap.set_index("program").loc[programs].reset_index()
    matrix = pd.DataFrame(0, index=programs, columns=genes, dtype=int)
    long_rows = []
    for _, row in overlap.iterrows():
        members = {
            gene for gene in str(row["overlap_genes"]).split(";")
            if gene and gene.lower() != "nan"
        }
        for gene in genes:
            membership = int(gene in members)
            matrix.loc[row["program"], gene] = membership
            long_rows.append({
                "program": row["program"],
                "program_label": row["program_label"],
                "gene_symbol": gene,
                "absolute_smd_rank": int(model.loc[model.gene_symbol == gene, "absolute_smd_rank"].iloc[0]),
                "overlap_membership": membership,
                "overlap_count": int(row["overlap_count"]),
                "BH_FDR": float(row["BH_FDR"]),
            })
    long = pd.DataFrame(long_rows)
    if matrix.to_numpy().sum() != 12 or matrix.loc["P7"].sum() != 12:
        raise RuntimeError("Frozen overlap must contain 12 P7 genes and no other memberships")
    return matrix, overlap, programs, genes


def render(matrix: pd.DataFrame, overlap: pd.DataFrame, programs: list[str], genes: list[str]):
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 5.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })
    fig = plt.figure(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))
    grid = fig.add_gridspec(
        1, 2, width_ratios=[30, 4.2], wspace=0.10,
        left=0.095, right=0.985, top=0.79, bottom=0.23,
    )
    ax = fig.add_subplot(grid[0, 0])
    cmap = ListedColormap([NO_OVERLAP, OVERLAP])
    norm = BoundaryNorm([-0.5, 0.5, 1.5], cmap.N)
    ax.imshow(matrix.to_numpy(), cmap=cmap, norm=norm, aspect="auto", interpolation="none")
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90, ha="center", va="top", fontsize=3.45)
    ax.set_yticks(np.arange(len(programs)), programs, fontsize=4.8)
    ax.tick_params(axis="both", length=0, pad=1.1)
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(programs), 1), minor=True)
    ax.grid(which="minor", color=GRID, linewidth=0.38)
    ax.tick_params(which="minor", bottom=False, left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_title("30-gene × cNMF top-50 membership", loc="left", fontsize=6.4,
                 fontweight="bold", pad=2.5, color=INK)

    count_ax = fig.add_subplot(grid[0, 1], sharey=ax)
    counts = overlap.set_index("program").loc[programs, "overlap_count"].to_numpy(float)
    count_ax.barh(np.arange(len(programs)), counts, color="#777777", height=0.58)
    count_ax.set_xlim(0, 13)
    count_ax.set_xticks([0, 12])
    count_ax.tick_params(axis="x", labelsize=4.0, length=1.5, pad=1)
    count_ax.tick_params(axis="y", left=False, labelleft=False)
    count_ax.spines[["top", "right", "left"]].set_visible(False)
    count_ax.spines["bottom"].set_color("#A0A0A0")
    count_ax.spines["bottom"].set_linewidth(0.4)
    count_ax.set_title("Count", fontsize=4.7, pad=2)
    count_ax.text(12, 6, "12", ha="right", va="center", fontsize=4.3,
                  color="white", fontweight="bold")

    q = float(overlap.loc[overlap.program == "P7", "BH_FDR"].iloc[0])
    fig.text(0.985, 0.885, f"P7 BH q={q:.1e}", ha="right", va="center",
             fontsize=4.7, color=INK)
    fig.legend(
        handles=[Patch(facecolor=OVERLAP, edgecolor="none", label="top-50 member"),
                 Patch(facecolor=NO_OVERLAP, edgecolor="#D0D0D0", linewidth=0.35,
                       label="not a member")],
        loc="upper left", bbox_to_anchor=(0.095, 0.91), frameon=False, ncol=2,
        fontsize=4.4, handlelength=0.9, handleheight=0.7, columnspacing=0.8,
        borderaxespad=0,
    )

    pdf = OUT / "G7_F24_overlap_membership_heatmap_Kotliar2019_v1.pdf"
    png = OUT / "G7_F24_overlap_membership_heatmap_Kotliar2019_v1.png"
    tiff = OUT / "G7_F24_overlap_membership_heatmap_Kotliar2019_v1.tiff"
    fig.savefig(pdf)
    fig.savefig(png, dpi=600)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, dpi=(600, 600), compression="tiff_lzw")
    return pdf, png, tiff


def main() -> None:
    matrix, overlap, programs, genes = build_source()
    long = matrix.stack().rename("overlap_membership").reset_index()
    long.columns = ["program", "gene_symbol", "overlap_membership"]
    long = long.merge(
        overlap[["program", "program_label", "overlap_count", "BH_FDR"]],
        on="program", how="left", validate="many_to_one",
    )
    long["gene_rank"] = long["gene_symbol"].map({g: i + 1 for i, g in enumerate(genes)})
    long.to_csv(RESULTS / "G7_F24_overlap_membership_heatmap_source.tsv", sep="\t", index=False)
    pdf, png, tiff = render(matrix, overlap, programs, genes)
    metadata = {
        "prototype": "Kotliar et al. eLife 2019 Figure 3d/e fixed-order heatmap grammar",
        "overlap_statistics_source": str(OVERLAP_SOURCE.relative_to(ROOT)),
        "model_gene_source": str(MODEL_SOURCE.relative_to(ROOT)),
        "model_gene_sha256": sha256(MODEL_SOURCE),
        "overlap_source_sha256": sha256(OVERLAP_SOURCE),
        "clustering": False,
        "row_order": programs,
        "column_order": "frozen absolute_smd_rank 1-30",
        "no_overlap_color": NO_OVERLAP,
        "overlap_color": OVERLAP,
        "statistics_refit": False,
        "pdf": str(pdf.relative_to(ROOT)),
        "png": str(png.relative_to(ROOT)),
        "tiff": str(tiff.relative_to(ROOT)),
    }
    (RESULTS / "G7_F24_overlap_membership_heatmap_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    print(pdf)
    print(png)
    print(tiff)


if __name__ == "__main__":
    main()
