#!/usr/bin/env python3
"""Render frozen cNMF spectra using Kotliar et al. 2019 Figure 3d/e."""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
TOP = ROOT / "results/gate3/gse184118_cnmf_program_top_genes.tsv"
SPECTRA = ROOT / "results/gate3/cnmf/GSE184118_balanced/GSE184118_balanced.gene_spectra_score.k_7.dt_0_5.txt"
OUT = ROOT / "figures/gate3/published_template_wave2"
SOURCE_OUT = ROOT / "results/figure_template_audit/wave2_sources"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE_OUT.mkdir(parents=True, exist_ok=True)

SELECTED = ["P2", "P6", "P7"]
OTHER = ["P1", "P3", "P4", "P5"]
PROGRAM_LABELS = {
    "P1": "Translation–hypoxia/stress",
    "P2": "PRRX1–VCAN mesenchymal",
    "P3": "Ribosomal–collagen remodelling",
    "P4": "FRZB–CYTL1 differentiation",
    "P5": "ACAN–MATN cartilage matrix",
    "P6": "AP-1/ECM stress response",
    "P7": "Cell cycle/proliferation",
}
DISPLAY_LABELS = {
    "P1": "P1  Translation–stress",
    "P2": "P2  PRRX1–VCAN",
    "P3": "P3  Ribosomal–collagen",
    "P4": "P4  FRZB–CYTL1",
    "P5": "P5  ACAN–MATN",
    "P6": "P6  AP-1/ECM stress",
    "P7": "P7  Cell cycle",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def main() -> None:
    top = pd.read_csv(TOP, sep="\t")
    spectra = pd.read_csv(SPECTRA, sep="\t", index_col=0)
    spectra.index = [f"P{int(value)}" for value in spectra.index]

    genes: list[str] = []
    owners: list[str] = []
    for program in SELECTED:
        block = top.loc[(top["program"] == program) & (top["rank"] <= 10)].sort_values("rank")
        for gene in block["gene"].astype(str):
            if gene not in genes:
                genes.append(gene)
                owners.append(program)

    order = SELECTED + OTHER
    heat = spectra.loc[order, genes].copy()
    heat = heat.apply(lambda x: (x - x.mean()) / (x.std(ddof=0) or 1), axis=0).clip(-3, 3)
    source = heat.reset_index(names="program").melt(
        id_vars="program", var_name="gene", value_name="z_score"
    )
    source["program_label"] = source["program"].map(PROGRAM_LABELS)
    source["gene_owner_program"] = source["gene"].map(dict(zip(genes, owners)))
    source.to_csv(SOURCE_OUT / "G3_F21_Kotliar2019_Fig3de_source.tsv", sep="\t", index=False)

    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 7.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })
    fig, ax = plt.subplots(figsize=(7.15, 2.82))
    plotted = ax.imshow(
        heat.to_numpy(), aspect="auto", interpolation="nearest",
        cmap="RdBu_r", vmin=-3, vmax=3,
    )
    ax.set_xticks(np.arange(len(genes)), genes, rotation=90)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=2, labelsize=6.5)
    ax.set_yticks(np.arange(len(order)), [DISPLAY_LABELS[p] for p in order])
    ax.tick_params(axis="y", length=0, pad=4, labelsize=7.2)
    ax.axhline(2.5, color="white", linewidth=5)
    boundaries = [i - 0.5 for i in range(1, len(genes)) if owners[i] != owners[i - 1]]
    for boundary in boundaries:
        ax.axvline(boundary, color="white", linewidth=1.4)
    for spine in ax.spines.values():
        spine.set_visible(False)

    # Kotliar Figure 3d/e labels only genes above the matrix and marks the
    # compressed lower block as "Other GEPs"; no extra column-group title is added.
    ax.text(-0.285, 0.285, "Other GEPs", rotation=90, ha="center", va="center",
            fontsize=7.5, fontweight="bold", transform=ax.transAxes, clip_on=False)

    cbar = fig.colorbar(plotted, ax=ax, fraction=0.025, pad=0.02, ticks=[-3, 0, 3])
    cbar.set_label("gene z-score", fontsize=7)
    cbar.ax.tick_params(labelsize=6.5, length=2)
    cbar.outline.set_linewidth(0.5)
    fig.subplots_adjust(left=0.255, right=0.94, top=0.73, bottom=0.08)

    pdf = OUT / "G3_F21_cNMF_Kotliar2019_Fig3de.pdf"
    png = OUT / "G3_F21_cNMF_Kotliar2019_Fig3de.png"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=420, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    pd.DataFrame([{
        "figure_id": "F1C",
        "pdf": str(pdf.relative_to(ROOT)),
        "png": str(png.relative_to(ROOT)),
        "exact_prototype": "Kotliar et al. 2019 eLife Figure 3d/e",
        "selected_programs": ";".join(SELECTED),
        "other_programs": ";".join(OTHER),
        "scaling": "gene-wise z-score across seven programs; clipped to +/-3",
        "clustering": "none; prespecified order",
        "top_gene_source_sha256": sha256(TOP),
        "spectra_source_sha256": sha256(SPECTRA),
    }]).to_csv(
        ROOT / "results/figure_template_audit/wave2_gate3_manifest.tsv", sep="\t", index=False
    )
    print(f"Wrote {pdf}")


if __name__ == "__main__":
    main()
