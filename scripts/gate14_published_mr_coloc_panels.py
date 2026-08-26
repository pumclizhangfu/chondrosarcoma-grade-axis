#!/usr/bin/env python3
"""Render Gate 14 MR/colocalization panels from literal published grammars.

Panel D follows Xu et al. 2025 Figure 2 (six-column table-forest).
Panel E follows Jiang et al. 2025 Figure 3E (gene-by-evidence bubble chart),
using the single evidence row available in this project. No PWAS row is drawn.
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
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd


MM = 1 / 25.4
MR_INPUT = ROOT / "results/figure7_review/figure7D_mr_forest_source.tsv"
COLOC_INPUT = ROOT / "results/figure7_review/figure7E_coloc_pph4_source.tsv"
OUTDIR = ROOT / "figures/gate14/published_template_wave1"
SOURCEDIR = ROOT / "results/figure_template_audit/wave1_sources"
BLUE = "#4479B8"
ROW_FILL = "#E9EFEE"
TEXT = "#111111"


def setup():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    SOURCEDIR.mkdir(parents=True, exist_ok=True)
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.65,
        }
    )


def p_text(value):
    if not np.isfinite(value):
        return "NE"
    if value < 0.001:
        exponent = int(np.floor(np.log10(value)))
        mantissa = value / 10**exponent
        return rf"${mantissa:.2f}\times10^{{{exponent}}}$"
    return f"{value:.3f}"


def make_mr_forest(mr):
    # Preserve the frozen biological family order, then rank within family by P.
    frame = mr.sort_values(["family_order", "p_wald", "gene_symbol"], kind="stable").reset_index(drop=True)
    frame["No. of SNP"] = 1
    frame["Method"] = "Wald ratio"
    frame["effect_text"] = frame.apply(
        lambda r: f'{r["OR"]:.3f} ({r["CI_low"]:.3f}, {r["CI_high"]:.3f})', axis=1
    )
    frame["p_text"] = frame["p_wald"].map(p_text)
    frame["template_article"] = "Xu et al., Discover Oncology, 2025"
    frame["template_doi"] = "10.1007/s12672-025-02654-5"
    frame["template_panel"] = "Figure 2"
    frame.to_csv(SOURCEDIR / "G14_F01_MR_Xu2025_Fig2_source.tsv", sep="\t", index=False)

    n = len(frame)
    fig = plt.figure(figsize=(180 * MM, (20 + 7.2 * n) * MM), facecolor="white")
    gs = fig.add_gridspec(
        1,
        6,
        width_ratios=[2.2, 0.62, 0.95, 2.10, 1.45, 0.78],
        left=0.015,
        right=0.995,
        bottom=0.11,
        top=0.90,
        wspace=0.02,
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(6)]
    headers = ["Exposure", "No. of SNP", "Method", "OR (95% CI)", "", r"$P$"]
    y = np.arange(n)[::-1]

    for j, ax in enumerate(axes):
        ax.set_ylim(-0.8, n - 0.2)
        ax.set_yticks([])
        ax.set_xticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_facecolor("white")
        ax.set_title(headers[j], loc="left" if j in (0, 3) else "center", fontsize=8.7, weight="bold", pad=8)
        for row in range(n):
            if row % 2 == 0:
                ax.axhspan(row - 0.5, row + 0.5, color=ROW_FILL, lw=0, zorder=0)

    for pos, (_, rec) in zip(y, frame.iterrows()):
        axes[0].text(0.01, pos, rec["gene_symbol"], ha="left", va="center", fontsize=6.7, color=TEXT)
        axes[1].text(0.5, pos, "1", ha="center", va="center", fontsize=6.7, color=TEXT)
        axes[2].text(0.5, pos, "Wald ratio", ha="center", va="center", fontsize=6.7, color=TEXT)
        axes[3].text(0.01, pos, rec["effect_text"], ha="left", va="center", fontsize=6.45, color=TEXT)
        axes[5].text(0.98, pos, rec["p_text"], ha="right", va="center", fontsize=6.55, color=TEXT)

    forest = axes[4]
    forest.set_xscale("log")
    lo = max(0.008, float(frame["CI_low"].min()) * 0.75)
    hi = min(25.0, float(frame["CI_high"].max()) * 1.25)
    forest.set_xlim(lo, hi)
    forest.set_xticks([0.01, 0.1, 1, 10])
    forest.get_xaxis().set_major_formatter(mpl.ticker.FormatStrFormatter("%g"))
    forest.get_xaxis().set_minor_formatter(mpl.ticker.NullFormatter())
    forest.tick_params(axis="x", labelsize=6.2, width=0.6, length=3)
    forest.axvline(1, color="#3A3A3A", lw=0.8, ls=(0, (4, 3)), zorder=1)
    for pos, (_, rec) in zip(y, frame.iterrows()):
        x = float(rec["OR"])
        left = x - float(rec["CI_low"])
        right = float(rec["CI_high"]) - x
        forest.errorbar(
            x,
            pos,
            xerr=np.array([[left], [right]]),
            fmt="o",
            ms=3.2,
            color=BLUE,
            ecolor=BLUE,
            elinewidth=1.0,
            capsize=2.0,
            capthick=0.8,
            zorder=3,
            clip_on=True,
        )
    forest.spines["bottom"].set_visible(True)
    forest.spines["bottom"].set_color("#333333")
    forest.spines["bottom"].set_linewidth(0.6)

    stem = OUTDIR / "G14_F01_MR_Xu2025_Fig2"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def make_coloc_bubble(mr, coloc):
    # Literal one-row subset of Jiang Fig. 3E. The project contains no PWAS.
    best = (
        coloc.sort_values(["gene_symbol", "PP.H4"], ascending=[True, False], kind="stable")
        .groupby("gene_symbol", as_index=False)
        .first()[["gene_symbol", "tissue", "PP.H4"]]
        .rename(columns={"tissue": "best_coloc_tissue", "PP.H4": "max_PPH4"})
    )
    frame = mr[["gene_symbol", "family_order", "p_wald"]].merge(best, on="gene_symbol", how="left")
    frame = frame.sort_values(["family_order", "gene_symbol"], kind="stable").reset_index(drop=True)
    frame["minus_log10_p"] = -np.log10(frame["p_wald"].clip(lower=np.finfo(float).tiny))
    frame["template_article"] = "Jiang et al., Human Molecular Genetics, 2025"
    frame["template_doi"] = "10.1093/hmg/ddae159"
    frame["template_panel"] = "Figure 3E (single available evidence row)"
    frame.to_csv(SOURCEDIR / "G14_F06_coloc_Jiang2025_Fig3E_source.tsv", sep="\t", index=False)

    cmap = LinearSegmentedColormap.from_list("jiang_pph4", ["#0828E8", "#6A00C8", "#E00063"])
    norm = Normalize(vmin=0, vmax=0.8)
    sizes = 16 + 50 * (frame["minus_log10_p"] / max(1.0, frame["minus_log10_p"].max()))

    fig, ax = plt.subplots(figsize=(170 * MM, 54 * MM), facecolor="white")
    ax.set_facecolor("#EBEBEB")
    x = np.arange(len(frame))
    colors = [cmap(norm(v)) if np.isfinite(v) else "#B7B7B7" for v in frame["max_PPH4"]]
    ax.scatter(x, np.zeros(len(frame)), s=sizes, c=colors, edgecolors="none", zorder=3)
    ax.set_xlim(-0.6, len(frame) - 0.4)
    ax.set_ylim(-0.6, 0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(frame["gene_symbol"], rotation=45, ha="right", fontsize=6.6)
    ax.set_yticks([0])
    ax.set_yticklabels(["Wald MR"], fontsize=7)
    ax.set_ylabel("Evidence", fontsize=7.5)
    ax.grid(True, axis="both", color="white", linewidth=0.8)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(axis="x", length=2.5, width=0.55, color="#333333")
    ax.tick_params(axis="y", length=0)

    # The reference has two compact legends at the right: size above, PPH4 below.
    size_levels = [0.5, 1.0, 1.5]
    size_handles = [
        ax.scatter([], [], s=16 + 50 * (v / max(1.0, frame["minus_log10_p"].max())), c="black", edgecolors="none")
        for v in size_levels
    ]
    legend = ax.legend(
        size_handles,
        [f"{v:g}" for v in size_levels],
        title=r"$-\log_{10}(P)$",
        loc="center left",
        bbox_to_anchor=(1.01, 0.72),
        frameon=False,
        fontsize=6.2,
        title_fontsize=6.5,
        labelspacing=0.7,
        handletextpad=0.55,
    )
    ax.add_artist(legend)
    cax = fig.add_axes([0.905, 0.18, 0.018, 0.28])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=norm, orientation="vertical")
    cb.set_ticks([0, 0.4, 0.8])
    cb.ax.tick_params(labelsize=6, width=0.5, length=2)
    cb.outline.set_linewidth(0.5)
    cb.ax.set_title("PPH4", fontsize=6.5, pad=4)

    fig.subplots_adjust(left=0.10, right=0.88, bottom=0.34, top=0.96)
    stem = OUTDIR / "G14_F06_coloc_Jiang2025_Fig3E"
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main():
    setup()
    mr = pd.read_csv(MR_INPUT, sep="\t")
    coloc = pd.read_csv(COLOC_INPUT, sep="\t")
    make_mr_forest(mr)
    make_coloc_bubble(mr, coloc)


if __name__ == "__main__":
    main()
