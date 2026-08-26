#!/usr/bin/env python3
"""Build Figure 6D from the published chordoma CRISPR distribution grammar.

The candidate follows Bailey et al., Nature Communications 2023, Figure 1c:
neutral pan-cancer dependency distributions with the disease-model position
overlaid.  It replaces the non-replicating TME matrix in the main-figure
candidate; that TME result remains available for supplementary reporting.
"""

from __future__ import annotations

import hashlib
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


MM = 1 / 25.4
RAW = ROOT / "data/external/depmap_24q4/CRISPRGeneEffect.csv"
FIXED = ROOT / "results/figure7_review/figure7A_cal78_dependency_source.tsv"
OUTDIR = ROOT / "figures/jtm_main_figure6_wave55/panels"
RESULTDIR = ROOT / "results/wave55_figure6D"

EXPECTED_MD5 = "6edf7ade09b9b34199210b559d4745d3"
CORE12 = [
    "ASPM",
    "CCNA2",
    "CDCA8",
    "CENPE",
    "CENPF",
    "CKAP2L",
    "DEPDC1",
    "KIF20A",
    "NUSAP1",
    "PLK1",
    "SGO1",
    "TOP2A",
]
CAL78 = "ACH-000516"

# Exact dominant colors recovered from the official Nature Figure 1 PNG.
PAN_CANCER = "#C6C6C5"
CAL78_BLUE = "#4A5CA8"
GRID = "#EAEAEA"
INK = "#2E2E2E"


def md5sum(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def symbol(label: str) -> str:
    match = re.match(r"^(.*) \(\d+\)$", str(label))
    return match.group(1) if match else str(label)


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)
    if not RAW.exists():
        raise FileNotFoundError(f"Missing frozen DepMap input: {RAW}")
    observed_md5 = md5sum(RAW)
    if observed_md5 != EXPECTED_MD5:
        raise ValueError(f"DepMap MD5 mismatch: {observed_md5}")

    fixed = pd.read_csv(FIXED, sep="\t")
    fixed = fixed.loc[fixed["gene"].isin(CORE12)].copy()
    if set(fixed["gene"]) != set(CORE12):
        missing = sorted(set(CORE12).difference(fixed["gene"]))
        raise ValueError(f"Missing frozen core genes: {missing}")

    # Bailey Figure 1c orders dependencies by selectivity.  The precomputed
    # pan-cancer effect percentile supplies the corresponding fixed ordering:
    # lower percentile means CAL-78 lies further into the dependency tail.
    fixed = fixed.sort_values(
        ["pan_cancer_effect_percentile", "gene"], ascending=[True, True], kind="stable"
    ).reset_index(drop=True)
    order = fixed["gene"].tolist()

    header = pd.read_csv(RAW, nrows=0)
    model_col = header.columns[0]
    selected_columns = [
        column for column in header.columns if column == model_col or symbol(column) in set(CORE12)
    ]
    wide = pd.read_csv(RAW, usecols=selected_columns)
    rename = {column: symbol(column) for column in wide.columns if column != model_col}
    wide = wide.rename(columns=rename)
    if set(CORE12).difference(wide.columns):
        raise ValueError(f"Raw matrix is missing: {sorted(set(CORE12).difference(wide.columns))}")

    long = wide.melt(id_vars=[model_col], value_vars=order, var_name="gene", value_name="gene_effect")
    long = long.dropna(subset=["gene_effect"]).copy()
    long["model_role"] = np.where(long[model_col].eq(CAL78), "CAL-78", "Pan-cancer")
    long["published_prototype"] = "Bailey et al. 2023 Figure 1c"
    long["prototype_doi"] = "10.1038/s41467-023-37593-8"
    long.to_csv(RESULTDIR / "Figure_6D_pan_cancer_source.tsv.gz", sep="\t", index=False)

    cal78_raw = long.loc[long[model_col].eq(CAL78), ["gene", "gene_effect"]].copy()
    check = fixed[["gene", "gene_effect", "dependency_probability", "robust_dependency"]].merge(
        cal78_raw, on="gene", suffixes=("_frozen", "_raw"), validate="one_to_one"
    )
    check["absolute_replay_error"] = (
        check["gene_effect_frozen"] - check["gene_effect_raw"]
    ).abs()
    check["replay_pass"] = check["absolute_replay_error"] <= 1e-12
    check.to_csv(RESULTDIR / "Figure_6D_CAL78_replay_audit.tsv", sep="\t", index=False)
    if not bool(check["replay_pass"].all()):
        raise ValueError("CAL-78 raw-matrix replay did not reproduce the frozen effects")

    distributions = [
        long.loc[(long["gene"] == gene) & long["gene_effect"].notna(), "gene_effect"].to_numpy(float)
        for gene in order
    ]
    cal78_values = fixed.set_index("gene").loc[order, "gene_effect"].to_numpy(float)

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.linewidth": 0.65,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    fig, ax = plt.subplots(figsize=(164 * MM, 76 * MM), facecolor="white")
    positions = np.arange(len(order), dtype=float)
    parts = ax.violinplot(
        distributions,
        positions=positions,
        widths=0.72,
        showmeans=False,
        showmedians=False,
        showextrema=False,
        bw_method="scott",
    )
    for body in parts["bodies"]:
        body.set_facecolor(PAN_CANCER)
        body.set_edgecolor("none")
        body.set_alpha(1.0)
        body.set_zorder(1)

    ax.scatter(
        positions,
        cal78_values,
        s=29,
        marker="D",
        c=CAL78_BLUE,
        edgecolors="white",
        linewidths=0.55,
        zorder=4,
    )
    ax.axhline(0, color="#B6B6B6", lw=0.70, zorder=0)
    ax.axhline(-0.5, color=CAL78_BLUE, lw=0.70, ls=(0, (4, 3)), alpha=0.80, zorder=0)
    ax.yaxis.grid(True, color=GRID, linewidth=0.65, zorder=0)
    ax.xaxis.grid(False)

    ax.set_xlim(-0.65, len(order) - 0.35)
    ax.set_ylim(-3.35, 1.05)
    ax.set_xticks(positions)
    ax.set_xticklabels(order, rotation=62, ha="right", rotation_mode="anchor", fontsize=7.0)
    ax.set_yticks([-3, -2, -1, 0, 1])
    ax.set_ylabel("Chronos gene effect", fontsize=8.2, labelpad=6)
    ax.tick_params(axis="y", labelsize=7.0, width=0.65, length=3.2, colors=INK)
    ax.tick_params(axis="x", width=0, length=0, pad=4, colors=INK)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_visible(False)

    legend = [
        Line2D(
            [0],
            [0],
            marker="D",
            color="none",
            markerfacecolor=CAL78_BLUE,
            markeredgecolor="white",
            markeredgewidth=0.55,
            markersize=5.2,
            label="CAL-78",
        )
    ]
    ax.legend(
        handles=legend,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.005),
        frameon=False,
        fontsize=7.2,
        handletextpad=0.35,
        borderaxespad=0,
    )

    fig.subplots_adjust(left=0.075, right=0.995, bottom=0.28, top=0.94)
    stem = OUTDIR / "Figure_6D_CAL78_pan_cancer_dependency_Bailey2023_Fig1c_v1"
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
                "panel": "Figure 6D candidate",
                "status": "CANDIDATE_NOT_ACTIVATED",
                "published_prototype": "Bailey et al. Nature Communications 2023 Figure 1c",
                "prototype_doi": "10.1038/s41467-023-37593-8",
                "plot_type": "pan-cancer dependency violins with disease-model overlay",
                "n_pan_cancer_models": int(wide[model_col].nunique()),
                "n_core_genes": len(CORE12),
                "n_robust_core_dependencies": int(fixed["robust_dependency"].sum()),
                "replaces_in_candidate": "non-replicating TME consensus dot matrix",
                "main_figure_policy": "activate only after visual approval",
            }
        ]
    )
    manifest.to_csv(RESULTDIR / "wave55_figure6D_candidate_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
