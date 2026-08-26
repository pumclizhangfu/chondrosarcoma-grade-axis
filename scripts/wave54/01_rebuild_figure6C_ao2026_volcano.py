#!/usr/bin/env python3
"""Build a standalone Figure 6C candidate from the disease-matched Ao 2026 grammar.

The panel is intentionally not assembled into the frozen six-figure release.  It
uses patient-level tumor-minus-peritumor effects and one-sample paired inference
from Gate 11, while following the visual structure of Ao et al. Figure 1C.
"""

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
import numpy as np
import pandas as pd


MM = 1 / 25.4
INPUT = ROOT / "results/figure_template_audit/wave1_sources/G11_F02_spatial_Ao2026_Fig1C_source.tsv"
OUTDIR = ROOT / "figures/jtm_main_figure6_wave54/panels"
RESULTDIR = ROOT / "results/wave54_figure6C"

# Directly retain the two directional hues used in the disease-matched Ao grammar.
PERITUMOR = "#9565B0"
TUMOR = "#69AE63"
NEUTRAL = "#D1D1D1"
AXIS = "#2D2D2D"
GUIDE = "#A7A7A7"


def spread(values: np.ndarray, minimum_gap: float, lower: float, upper: float) -> np.ndarray:
    """Deterministically separate label y positions while preserving their order."""
    order = np.argsort(values)
    out = values.astype(float).copy()
    for idx in range(1, len(order)):
        prev = order[idx - 1]
        cur = order[idx]
        out[cur] = max(out[cur], out[prev] + minimum_gap)
    overflow = out.max(initial=upper) - upper
    if overflow > 0:
        out -= overflow
    underflow = lower - out.min(initial=lower)
    if underflow > 0:
        out += underflow
    return out


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)

    data = pd.read_csv(INPUT, sep="\t")
    required = {
        "gene",
        "mean_tumor_minus_peritumor",
        "paired_t_p",
        "minus_log10_p",
        "n_cases",
    }
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    # Fixed descriptive display rule inherited from the prior Ao template:
    # show the five smallest paired P values on each directional arm. This is
    # explicitly a label-selection rule, not an additional inferential filter.
    left = data.loc[data["mean_tumor_minus_peritumor"] < 0].nsmallest(5, "paired_t_p").copy()
    right = data.loc[data["mean_tumor_minus_peritumor"] > 0].nsmallest(5, "paired_t_p").copy()
    data["display_class"] = "Background"
    data.loc[data["gene"].isin(left["gene"]), "display_class"] = "Peritumor"
    data.loc[data["gene"].isin(right["gene"]), "display_class"] = "Tumor"
    data["display_label"] = data["display_class"].ne("Background")
    data["published_prototype"] = "Ao et al. 2026 Figure 1C"
    data["prototype_doi"] = "10.1158/2326-6066.CIR-25-1016"
    data["inference_unit"] = "patient"
    data.to_csv(RESULTDIR / "Figure_6C_source.tsv", sep="\t", index=False)

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.linewidth": 0.65,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig, ax = plt.subplots(figsize=(112 * MM, 76 * MM), facecolor="white")
    ax.scatter(
        data["mean_tumor_minus_peritumor"],
        data["minus_log10_p"],
        s=9,
        c=NEUTRAL,
        alpha=0.72,
        edgecolors="none",
        rasterized=True,
        zorder=1,
    )
    for frame, color in ((left, PERITUMOR), (right, TUMOR)):
        ax.scatter(
            frame["mean_tumor_minus_peritumor"],
            frame["minus_log10_p"],
            s=25,
            c=color,
            edgecolors="white",
            linewidths=0.45,
            zorder=4,
        )

    # The reference panel uses short leader lines and colored gene labels.
    left_order = left.sort_values("minus_log10_p", ascending=False, kind="stable")
    left_y = spread(left_order["minus_log10_p"].to_numpy(float), 0.16, 1.95, 2.95)
    for (_, row), y_text in zip(left_order.iterrows(), left_y):
        x = float(row["mean_tumor_minus_peritumor"])
        y = float(row["minus_log10_p"])
        ax.annotate(
            str(row["gene"]),
            xy=(x, y),
            xytext=(-0.275, float(y_text)),
            ha="right",
            va="center",
            fontsize=7.0,
            color=PERITUMOR,
            arrowprops={"arrowstyle": "-", "color": PERITUMOR, "lw": 0.70},
            zorder=5,
        )

    right_order = right.sort_values("minus_log10_p", ascending=False, kind="stable")
    right_y = spread(right_order["minus_log10_p"].to_numpy(float), 0.15, 0.96, 1.52)
    for (_, row), y_text in zip(right_order.iterrows(), right_y):
        x = float(row["mean_tumor_minus_peritumor"])
        y = float(row["minus_log10_p"])
        ax.annotate(
            str(row["gene"]),
            xy=(x, y),
            xytext=(0.245, float(y_text)),
            ha="left",
            va="center",
            fontsize=7.0,
            color=TUMOR,
            arrowprops={"arrowstyle": "-", "color": TUMOR, "lw": 0.70},
            zorder=5,
        )

    ax.axvline(0, color="#777777", lw=0.75, ls=(0, (4, 3)), zorder=0)
    ax.axhline(-np.log10(0.05), color=GUIDE, lw=0.65, zorder=0)
    ax.text(-0.67, 3.08, "Peritumor", color=PERITUMOR, fontsize=8.5, ha="left", va="top")
    ax.text(1.10, 3.08, "Tumor", color=TUMOR, fontsize=8.5, ha="right", va="top")

    ax.set_xlim(-0.71, 1.14)
    ax.set_ylim(-0.10, 3.16)
    ax.set_xlabel("Tumor − peritumor effect", fontsize=8.2, labelpad=6)
    ax.set_ylabel(r"$- \log_{10}$ paired $P$ value", fontsize=8.2, labelpad=6)
    ax.tick_params(axis="both", labelsize=7.0, width=0.65, length=3.2, colors=AXIS)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(AXIS)
    ax.spines["bottom"].set_color(AXIS)
    ax.grid(False)

    fig.subplots_adjust(left=0.12, right=0.985, bottom=0.18, top=0.985)
    stem = OUTDIR / "Figure_6C_GeoMx_region_effect_Ao2026_Fig1C_v1"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

    manifest = pd.DataFrame(
        [
            {
                "panel": "Figure 6C candidate",
                "status": "CANDIDATE_NOT_ACTIVATED",
                "published_prototype": "Ao et al. 2026 Figure 1C",
                "prototype_doi": "10.1158/2326-6066.CIR-25-1016",
                "plot_type": "patient-balanced regional differential volcano",
                "replaces_in_candidate": "Wave53 case-stratified violin",
                "main_figure_policy": "activate only after visual approval",
            }
        ]
    )
    manifest.to_csv(RESULTDIR / "wave54_figure6C_candidate_manifest.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
