#!/usr/bin/env python3
"""Render Gate 11 spatial panels using disease-matched Ao et al. 2026.

Panel A follows Ao Figure 2A: paired peritumor/tumor small multiples.
Panel B follows Ao Figure 1C: region differential volcano plot.
No histology image or spatial coordinate is synthesized.
"""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp


MM = 1 / 25.4
INPUT = ROOT / "results/gate11/gate11_patient_gene_effects.tsv"
OUTDIR = ROOT / "figures/gate11/published_template_wave1"
SOURCEDIR = ROOT / "results/figure_template_audit/wave1_sources"
GENES = ["CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC"]
PERITUMOR = "#E9787D"
TUMOR = "#53B8AE"
GRAY = "#B8B8B8"
PURPLE = "#9C6CB5"
GREEN = "#72B36A"


def configure():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    SOURCEDIR.mkdir(parents=True, exist_ok=True)
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def significance(p):
    if p < 0.005:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""


def paired_panel(data):
    frame = data.loc[data["gene"].isin(GENES)].copy()
    frame["paired_t_p"] = frame.groupby("gene")["tumor_minus_peritumor"].transform(
        lambda x: ttest_1samp(x, 0).pvalue if x.std(ddof=1) > 0 else 1.0
    )
    frame["template_article"] = "Ao et al., Cancer Immunology Research, 2026"
    frame["template_doi"] = "10.1158/2326-6066.CIR-25-1016"
    frame["template_panel"] = "Figure 2A"
    frame.to_csv(SOURCEDIR / "G11_F01_spatial_Ao2026_Fig2A_source.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 3, figsize=(170 * MM, 104 * MM), facecolor="white")
    for ax, gene in zip(axes.flat, GENES):
        sub = frame.loc[frame["gene"] == gene].sort_values("case_id", kind="stable")
        values = sub[["peritumor", "tumor"]].to_numpy(float)
        for pair in values:
            ax.plot([0, 1], pair, color="#555555", lw=0.65, zorder=1)
        ax.scatter(np.zeros(len(sub)), sub["peritumor"], s=22, c=PERITUMOR, edgecolors="white", linewidth=0.35, zorder=3)
        ax.scatter(np.ones(len(sub)), sub["tumor"], s=22, c=TUMOR, edgecolors="white", linewidth=0.35, zorder=3)
        ax.set_xlim(-0.35, 1.35)
        ymin = float(values.min())
        ymax = float(values.max())
        pad = max(0.08, (ymax - ymin) * 0.23)
        ax.set_ylim(ymin - pad, ymax + pad * 1.25)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Peritumor", "Tumor"], rotation=38, ha="right", fontsize=6.4)
        ax.set_title(gene, fontsize=8, weight="bold", pad=5)
        ax.tick_params(axis="both", labelsize=6.2, width=0.55, length=2.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(0.6)
        ax.spines["bottom"].set_linewidth(0.6)
        p = float(sub["paired_t_p"].iloc[0])
        stars = significance(p)
        if stars:
            y_bar = ymax + pad * 0.55
            ax.plot([0, 0, 1, 1], [y_bar - pad * 0.10, y_bar, y_bar, y_bar - pad * 0.10], color="#222222", lw=0.6)
            ax.text(0.5, y_bar + pad * 0.05, stars, ha="center", va="bottom", fontsize=7, weight="bold")
        if ax in axes[:, 0]:
            ax.set_ylabel("Normalized expression", fontsize=7)
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.15, top=0.94, wspace=0.38, hspace=0.62)
    stem = OUTDIR / "G11_F01_spatial_Ao2026_Fig2A"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def volcano_panel(data):
    rows = []
    for gene, sub in data.groupby("gene", sort=False):
        effects = sub["tumor_minus_peritumor"].to_numpy(float)
        p = ttest_1samp(effects, 0).pvalue if np.std(effects, ddof=1) > 0 else 1.0
        rows.append(
            {
                "gene": gene,
                "mean_tumor_minus_peritumor": float(np.mean(effects)),
                "median_tumor_minus_peritumor": float(np.median(effects)),
                "paired_t_p": float(p),
                "n_cases": len(effects),
            }
        )
    frame = pd.DataFrame(rows)
    frame["minus_log10_p"] = -np.log10(frame["paired_t_p"].clip(lower=np.finfo(float).tiny))
    frame["direction"] = np.select(
        [frame["mean_tumor_minus_peritumor"] < 0, frame["mean_tumor_minus_peritumor"] > 0],
        ["Peritumor", "Tumor"],
        default="No difference",
    )
    frame["template_article"] = "Ao et al., Cancer Immunology Research, 2026"
    frame["template_doi"] = "10.1158/2326-6066.CIR-25-1016"
    frame["template_panel"] = "Figure 1C"
    frame.to_csv(SOURCEDIR / "G11_F02_spatial_Ao2026_Fig1C_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(85 * MM, 78 * MM), facecolor="white")
    ax.scatter(
        frame["mean_tumor_minus_peritumor"],
        frame["minus_log10_p"],
        s=7,
        c="#BDBDBD",
        alpha=0.65,
        linewidths=0,
        zorder=1,
    )

    # Mirror the reference: label the strongest genes on each directional arm.
    label_sets = []
    for direction in ("Peritumor", "Tumor"):
        candidates = frame.loc[frame["direction"] == direction].nsmallest(5, "paired_t_p")
        label_sets.append(candidates)
        ax.scatter(
            candidates["mean_tumor_minus_peritumor"],
            candidates["minus_log10_p"],
            s=13,
            c=PURPLE if direction == "Peritumor" else GREEN,
            edgecolors="white",
            linewidths=0.25,
            zorder=3,
        )
    for candidates in label_sets:
        candidates = candidates.sort_values("minus_log10_p", ascending=False, kind="stable")
        is_left = float(candidates["mean_tumor_minus_peritumor"].median()) < 0
        observed_y = candidates["minus_log10_p"].to_numpy(float)
        if is_left:
            label_y = observed_y
            label_x = float(candidates["mean_tumor_minus_peritumor"].min()) - 0.08
        else:
            label_y = np.linspace(max(observed_y) + 0.14, min(observed_y) - 0.02, len(candidates))
            label_x = float(candidates["mean_tumor_minus_peritumor"].max()) + 0.08
        for (_, rec), y_text in zip(candidates.iterrows(), label_y):
            x = float(rec["mean_tumor_minus_peritumor"])
            y = float(rec["minus_log10_p"])
            color = PURPLE if is_left else GREEN
            ax.annotate(
                rec["gene"],
                (x, y),
                xytext=(label_x, float(y_text)),
                textcoords="data",
                ha="right" if is_left else "left",
                va="center",
                fontsize=5.7,
                color=color,
                arrowprops={"arrowstyle": "-", "color": color, "lw": 0.45},
            )

    ax.axvline(0, color="#777777", lw=0.7, ls=(0, (3, 2)), zorder=0)
    ax.axhline(-np.log10(0.05), color="#D0D0D0", lw=0.65, zorder=0)
    ax.set_xlabel(r"Tumor − peritumor effect", fontsize=7.5)
    ax.set_ylabel(r"$-\log_{10}$ paired $P$ value", fontsize=7.5)
    ax.tick_params(axis="both", labelsize=6.5, width=0.55, length=3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.6)
    ax.spines["bottom"].set_linewidth(0.6)
    ymax = float(frame["minus_log10_p"].max())
    ax.set_ylim(-0.15, ymax + 0.34)
    xmin, xmax = ax.get_xlim()
    ax.text(xmin + 0.02 * (xmax - xmin), ymax + 0.27, "Peritumor", ha="left", va="top", color=PURPLE, fontsize=6.5)
    ax.text(xmax - 0.02 * (xmax - xmin), ymax + 0.27, "Tumor", ha="right", va="top", color=GREEN, fontsize=6.5)
    fig.subplots_adjust(left=0.16, right=0.98, bottom=0.15, top=0.98)
    stem = OUTDIR / "G11_F02_spatial_Ao2026_Fig1C"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main():
    configure()
    data = pd.read_csv(INPUT, sep="\t")
    paired_panel(data)
    volcano_panel(data)


if __name__ == "__main__":
    main()
