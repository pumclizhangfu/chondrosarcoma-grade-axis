#!/usr/bin/env python3
"""Render Gate 23 WGCNA preservation using Li et al. 2015 Fig. 1B/C.

This script intentionally keeps the published two-panel grammar: module size on
the x-axis, medianRank and Zsummary on separate axes, direct module labels, and
the published Zsummary thresholds. The two preservation directions are shown
as rows because combining them into a new glyph would depart from the source.
"""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


INPUT = ROOT / "results/gate23/gate23_wgcna_module_preservation.tsv"
OUTDIR = ROOT / "figures/gate23/published_template_wave1"
SOURCEDIR = ROOT / "results/figure_template_audit/wave1_sources"
STEM = "G23_F03_WGCNA_Li2015_Fig1BC"

MM = 1 / 25.4
COLORS = {"Core12": "#E41A1C", "P7_top30": "#40CFC4"}
DISPLAY = {"Core12": "Core12", "P7_top30": "P7-top30"}
DIRECTIONS = [
    "E-MTAB-7264_to_GSE299759",
    "GSE299759_to_E-MTAB-7264",
]
DIRECTION_DISPLAY = {
    "E-MTAB-7264_to_GSE299759": "E-MTAB-7264 reference  →  GSE299759 test",
    "GSE299759_to_E-MTAB-7264": "GSE299759 reference  →  E-MTAB-7264 test",
}


def style_axis(ax):
    ax.set_facecolor("white")
    for spine in ax.spines.values():
        spine.set_color("#333333")
        spine.set_linewidth(0.65)
    ax.tick_params(axis="both", width=0.6, length=3, color="#333333", labelsize=7)
    ax.grid(False)


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    SOURCEDIR.mkdir(parents=True, exist_ok=True)

    data = pd.read_csv(INPUT, sep="\t")
    required = {"module", "direction", "module_size", "Zsummary", "medianRank"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required fields: {sorted(missing)}")

    data = data.loc[data["direction"].isin(DIRECTIONS)].copy()
    data["template_article"] = "Li et al., Scientific Reports, 2015"
    data["template_doi"] = "10.1038/srep15258"
    data["template_panel"] = "Figure 1B/C"
    data.to_csv(SOURCEDIR / f"{STEM}_source.tsv", sep="\t", index=False)

    mpl.rcParams.update(
        {
            # Bundled Matplotlib font avoids macOS font-registry calls in the
            # reproducible project environment; final assembly can substitute
            # journal-required Arial without changing geometry.
            "font.family": "DejaVu Sans",
            "font.size": 7,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig, axes = plt.subplots(
        2,
        2,
        figsize=(170 * MM, 108 * MM),
        gridspec_kw={"hspace": 0.50, "wspace": 0.30},
    )

    for row, direction in enumerate(DIRECTIONS):
        sub = data.loc[data["direction"] == direction].copy()
        if sub.empty:
            raise ValueError(f"No values for {direction}")

        ax_rank, ax_z = axes[row]
        style_axis(ax_rank)
        style_axis(ax_z)

        for _, rec in sub.iterrows():
            module = rec["module"]
            color = COLORS.get(module, "#777777")
            label = DISPLAY.get(module, module)
            x = float(rec["module_size"])

            ax_rank.scatter(
                x,
                float(rec["medianRank"]),
                s=58,
                facecolor=color,
                edgecolor="#222222",
                linewidth=0.7,
                zorder=3,
            )
            ax_rank.annotate(
                label,
                (x, float(rec["medianRank"])),
                xytext=(0, 7),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7,
                color="#222222",
            )

            ax_z.scatter(
                x,
                float(rec["Zsummary"]),
                s=58,
                facecolor=color,
                edgecolor="#222222",
                linewidth=0.7,
                zorder=3,
            )
            z_value = float(rec["Zsummary"])
            z_above = z_value <= 9.5
            ax_z.annotate(
                label,
                (x, z_value),
                xytext=(0, 7 if z_above else -9),
                textcoords="offset points",
                ha="center",
                va="bottom" if z_above else "top",
                fontsize=7,
                color="#222222",
            )

        for ax in (ax_rank, ax_z):
            ax.set_xscale("log")
            ax.set_xlim(9, 40)
            ax.set_xticks([10, 20, 30, 40])
            ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
            ax.get_xaxis().set_minor_formatter(mpl.ticker.NullFormatter())
            ax.set_xlabel("Module size")

        # Li et al. place the best (lowest) rank at the top of the panel.
        ax_rank.set_ylim(1.7, 0.3)
        ax_rank.set_yticks([0.5, 1.0, 1.5])
        ax_rank.set_ylabel("Preservation median rank")

        ax_z.set_ylim(0, 12)
        ax_z.set_yticks([0, 2, 5, 10])
        ax_z.set_ylabel("Preservation Zsummary")
        ax_z.axhline(2, color="#5664A9", lw=0.8, ls=(0, (3, 2)), zorder=1)
        ax_z.axhline(10, color="#4B8B57", lw=0.8, ls=(0, (3, 2)), zorder=1)

        if row == 0:
            ax_rank.set_title("Preservation median rank", weight="bold", pad=9)
            ax_z.set_title("Preservation Zsummary", weight="bold", pad=9)

        ax_rank.text(
            0.02,
            0.96,
            DIRECTION_DISPLAY[direction],
            transform=ax_rank.transAxes,
            ha="left",
            va="top",
            fontsize=6.6,
            color="#555555",
        )

    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.10, top=0.92)
    for ext in ("pdf", "png"):
        fig.savefig(
            OUTDIR / f"{STEM}.{ext}",
            dpi=600 if ext == "png" else None,
            facecolor="white",
            bbox_inches="tight",
        )
    plt.close(fig)


if __name__ == "__main__":
    main()
