#!/usr/bin/env python3
"""Build Figure 6E using the Sharifnia Nature Medicine drug-screen grammar."""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


MM = 1 / 25.4
TOP20 = ROOT / "results/gate12/gate12_gdsc_deterministic_top20.tsv"
COLLAPSED = ROOT / "results/gate12/gate12_gdsc_collapsed.tsv.gz"
OUTDIR = ROOT / "figures/jtm_main_figure6_wave56/panels"
RESULTDIR = ROOT / "results/wave56_figure6E"

DATASETS = ["GDSC1", "GDSC2"]
MODELS = ["CAL-78", "CHSA0011", "CHSA0108", "CHSA8926", "CS1"]

# Dominant pixels recovered from the official Nature Medicine Figure 2a.
POTENT = "#3953A4"
MID_DARK = "#8D8EC5"
MID_LIGHT = "#DAD7EC"
WEAK = "#F7F7FB"
INK = "#2E2E2E"
SEPARATOR = "#B8B8B8"
MISSING = "#E2E2E2"


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)

    top = pd.read_csv(TOP20, sep="\t")
    collapsed = pd.read_csv(COLLAPSED, sep="\t")
    if len(top) != 20 or top["normalized_drug_name"].nunique() != 20:
        raise ValueError("Frozen deterministic top20 must contain exactly 20 drugs")

    drug_order = top["normalized_drug_name"].tolist()
    display_names = (
        top.set_index("normalized_drug_name")["drug_name_GDSC1"]
        .fillna(top.set_index("normalized_drug_name")["drug_name_GDSC2"])
        .to_dict()
    )
    columns = [(dataset, model) for dataset in DATASETS for model in MODELS]
    matrix = np.full((len(drug_order), len(columns)), np.nan, dtype=float)
    records: list[dict] = []

    for i, drug in enumerate(drug_order):
        meta = top.loc[top["normalized_drug_name"].eq(drug)].iloc[0]
        for j, (dataset, model) in enumerate(columns):
            sub = collapsed.loc[
                collapsed["normalized_drug_name"].eq(drug)
                & collapsed["dataset"].eq(dataset)
                & collapsed["model_name"].eq(model)
            ]
            if len(sub) > 1:
                raise ValueError(f"Expected at most one value for {drug}, {dataset}, {model}; observed {len(sub)}")
            measured = len(sub) == 1
            row = sub.iloc[0] if measured else None
            value = float(row["auc_percentile"]) if measured else np.nan
            matrix[i, j] = value
            records.append(
                {
                    "drug": str(display_names[drug]),
                    "normalized_drug_name": drug,
                    "drug_order": i + 1,
                    "dataset": dataset,
                    "model": model,
                    "column_order": j + 1,
                    "measurement_status": "MEASURED" if measured else "NOT_MEASURED_IN_SOURCE",
                    "auc_percentile": value,
                    "AUC": float(row["AUC"]) if measured else np.nan,
                    "LN_IC50": float(row["LN_IC50"]) if measured else np.nan,
                    "Z_SCORE": float(row["Z_SCORE"]) if measured else np.nan,
                    "top_decile": bool(row["top_decile"]) if measured else False,
                    "pathway": str(row["pathway_name"]) if measured else str(meta["pathway_name_" + dataset]),
                    "putative_target": str(row["putative_target"]) if measured else str(meta["putative_target_" + dataset]),
                    "replicated_top_decile": bool(meta["replicated_top_decile"]),
                    "strict_z_support": bool(meta["strict_z_support"]),
                    "published_prototype": "Sharifnia et al. 2019 Figure 2a",
                    "prototype_doi": "10.1038/s41591-018-0312-3",
                }
            )

    source = pd.DataFrame(records)
    if source.shape[0] != 200:
        raise ValueError("The main GDSC heatmap source must retain all 20 x 10 combinations")
    source.to_csv(RESULTDIR / "Figure_6E_source.tsv", sep="\t", index=False)

    cmap = LinearSegmentedColormap.from_list(
        "sharifnia_fig2a_potency", [POTENT, MID_DARK, MID_LIGHT, WEAK], N=256
    )
    cmap.set_bad(MISSING)
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.linewidth": 0.65,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig = plt.figure(figsize=(150 * MM, 108 * MM), facecolor="white")
    ax = fig.add_axes([0.23, 0.19, 0.63, 0.72])
    x = np.arange(matrix.shape[1] + 1)
    y = np.arange(matrix.shape[0] + 1)
    mesh = ax.pcolormesh(
        x,
        y,
        matrix,
        cmap=cmap,
        vmin=0,
        vmax=1,
        shading="flat",
        edgecolors="white",
        linewidth=0.38,
        rasterized=False,
    )
    ax.set_xlim(0, matrix.shape[1])
    ax.set_ylim(matrix.shape[0], 0)
    ax.set_xticks(np.arange(matrix.shape[1]) + 0.5)
    ax.set_xticklabels(
        [model for _, model in columns], rotation=52, ha="right", rotation_mode="anchor", fontsize=6.8
    )
    ax.set_yticks(np.arange(matrix.shape[0]) + 0.5)
    ax.set_yticklabels([display_names[d] for d in drug_order], fontsize=7.0)
    ax.tick_params(axis="both", length=0, pad=3, colors=INK)
    for spine in ax.spines.values():
        spine.set_visible(False)

    # Two aligned dataset blocks mirror the filtered heatmap in Sharifnia Fig. 2a.
    ax.axvline(5, color="white", lw=3.2, zorder=4)
    ax.axvline(5, color=SEPARATOR, lw=0.55, zorder=5)
    ax.text(0.25, 1.025, "GDSC1", transform=ax.transAxes, ha="center", va="bottom", fontsize=8.3)
    ax.text(0.75, 1.025, "GDSC2", transform=ax.transAxes, ha="center", va="bottom", fontsize=8.3)

    cax = fig.add_axes([0.895, 0.38, 0.018, 0.34])
    cbar = fig.colorbar(mesh, cax=cax, ticks=[0, 0.5, 1])
    cbar.ax.invert_yaxis()
    cbar.ax.tick_params(labelsize=6.5, width=0.5, length=2.5)
    cbar.outline.set_linewidth(0.55)
    cbar.set_label("AUC percentile\nlower = more sensitive", fontsize=7.0, labelpad=5)
    missing_legend = [Patch(facecolor=MISSING, edgecolor="#BEBEBE", linewidth=0.45, label="Not\nmeasured")]
    fig.legend(
        handles=missing_legend,
        loc="upper left",
        bbox_to_anchor=(0.882, 0.315),
        frameon=False,
        fontsize=6.5,
        handlelength=1.05,
        handleheight=0.8,
        borderaxespad=0,
    )

    stem = OUTDIR / "Figure_6E_GDSC_top20_Sharifnia2019_Fig2a_v1"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(
        stem.with_suffix(".tiff"),
        dpi=600,
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)

    manifest = pd.DataFrame(
        [
            {
                "panel": "Figure 6E candidate",
                "status": "CANDIDATE_NOT_ACTIVATED",
                "published_prototype": "Sharifnia et al. Nature Medicine 2019 Figure 2a",
                "prototype_doi": "10.1038/s41591-018-0312-3",
                "plot_type": "filtered compound-by-model potency heatmap",
                "n_drugs": len(drug_order),
                "n_models_per_dataset": len(MODELS),
                "n_datasets": len(DATASETS),
                "n_observed_cells": int(np.isfinite(matrix).sum()),
                "n_not_measured_cells": int(np.isnan(matrix).sum()),
                "n_replicated_top_decile_drugs": int(top["replicated_top_decile"].sum()),
                "n_strict_z_supported_drugs": int(top["strict_z_support"].sum()),
                "main_figure_policy": "activate only after visual approval",
            }
        ]
    )
    manifest.to_csv(RESULTDIR / "wave56_figure6E_candidate_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
