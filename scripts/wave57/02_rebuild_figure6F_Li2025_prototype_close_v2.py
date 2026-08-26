#!/usr/bin/env python3
"""Build the compact prototype-close Figure 6F evidence matrix (v3).

This version follows Li et al., Nature Communications 2025, Figure 5A at the
level of visual grammar: pale cyan cells, a numeric evidence-count column,
fixed-size colored circles, grouped brackets, and no per-cell decimals or
continuous color bars. Colocalization coverage and support share two columns:
pale green means evaluable below threshold, saturated green means pass. The
joint endpoint is a single merged count rather than an empty per-gene column.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


MM = 1 / 25.4
MR_FILE = ROOT / "results/figure7_review/figure7D_mr_forest_source.tsv"
COLOC_FILE = ROOT / "results/gate14/gate14_coloc_summary.tsv"
OUTDIR = ROOT / "figures/jtm_main_figure6_wave57/panels"
RESULTDIR = ROOT / "results/wave57_figure6F"

# Dominant colors sampled from the official Figure 5 PNG.
CELL_BG = "#D8EDEE"
COUNT_BG = "#B8DFF0"
COVERAGE = "#509AC0"
MR_SUPPORT = "#F08939"
COLOC_SUPPORT = "#80AA2F"
COLOC_EVALUABLE = "#9CC352"
JOINT_SUPPORT = "#A92B2B"
JOINT_BG = "#F5E8E8"
MISSING = "#D9D9D9"
INK = "#262626"
MUTED = "#737373"
WHITE = "#FFFFFF"


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)

    mr = pd.read_csv(MR_FILE, sep="\t")
    coloc = pd.read_csv(COLOC_FILE, sep="\t")
    if len(mr) != 13 or mr["gene_symbol"].nunique() != 13:
        raise ValueError("Expected the frozen set of 13 cis-MR targets")
    if coloc.duplicated(["gene_symbol", "tissue"]).any():
        raise ValueError("Duplicate gene-tissue colocalization rows")

    pp = coloc.pivot(index="gene_symbol", columns="tissue", values="PP.H4")
    frame = mr[["gene_symbol", "frozen_family", "p_wald", "BH_27_evaluable"]].copy()
    frame["mr_evaluable"] = True
    frame["fibroblast_evaluable"] = frame["gene_symbol"].map(pp["GTEx_fibroblast"]).notna()
    frame["muscle_evaluable"] = frame["gene_symbol"].map(pp["GTEx_muscle"]).notna()
    frame["fibroblast_pp_h4"] = frame["gene_symbol"].map(pp["GTEx_fibroblast"])
    frame["muscle_pp_h4"] = frame["gene_symbol"].map(pp["GTEx_muscle"])
    frame["mr_nominal"] = frame["p_wald"] < 0.05
    frame["mr_fdr"] = frame["BH_27_evaluable"] < 0.05
    frame["fibroblast_coloc"] = frame["gene_symbol"].map(pp["GTEx_fibroblast"]).ge(0.70)
    frame["muscle_coloc"] = frame["gene_symbol"].map(pp["GTEx_muscle"]).ge(0.70)
    frame["joint_upgrade"] = frame["mr_fdr"] & (
        frame["fibroblast_coloc"] | frame["muscle_coloc"]
    )
    # Count independent screen flags, not nested stages: nominal MR plus the
    # two tissue-specific colocalization passes.  The label is deliberately
    # 'Signal count', not 'Evidence count', because nominal MR is not causal support.
    frame["signal_count"] = (
        frame["mr_nominal"].astype(int)
        + frame["fibroblast_coloc"].astype(int)
        + frame["muscle_coloc"].astype(int)
    )
    frame["published_prototype"] = "Li et al. 2025 Figure 5A"
    frame["prototype_doi"] = "10.1038/s41467-025-59155-w"
    frame["candidate_version"] = "v3_compact_coloc_status"
    frame.to_csv(RESULTDIR / "Figure_6F_compact_status_source.tsv", sep="\t", index=False)

    columns = [
        ("signal_count", "Signal\ncount", "count"),
        ("mr_evaluable", "Tested", "coverage"),
        ("mr_nominal", "Nominal", "mr"),
        ("mr_fdr", "FDR", "mr"),
        ("fibroblast_pp_h4", "Fib", "coloc"),
        ("muscle_pp_h4", "Muscle", "coloc"),
    ]
    dot_colors = {
        "coverage": COVERAGE,
        "mr": MR_SUPPORT,
    }

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(158 * MM, 92 * MM), facecolor="white")
    ax = fig.add_axes([0.145, 0.18, 0.82, 0.62])
    n_rows, n_cols = len(frame), len(columns)
    total_columns = n_cols + 1
    ax.set_xlim(0, total_columns)
    ax.set_ylim(n_rows, 0)
    # The source panel uses wide rectangular cells rather than square tiles.
    ax.set_aspect(0.32)

    for row_index, row in frame.iterrows():
        for column_index, (field, _label, kind) in enumerate(columns):
            value = row[field]
            if kind == "count":
                bg = COUNT_BG
            elif kind == "coloc" and pd.isna(value):
                bg = MISSING
            else:
                bg = CELL_BG
            ax.add_patch(
                Rectangle(
                    (column_index, row_index),
                    1,
                    1,
                    facecolor=bg,
                    edgecolor=WHITE,
                    linewidth=1.15,
                )
            )
            if kind == "count":
                ax.text(
                    column_index + 0.5,
                    row_index + 0.5,
                    str(int(row[field])),
                    ha="center",
                    va="center",
                    fontsize=7.0,
                    fontweight="bold",
                    color=INK,
                )
            elif kind == "coloc" and not pd.isna(value):
                color = COLOC_SUPPORT if float(value) >= 0.70 else COLOC_EVALUABLE
                ax.scatter(
                    column_index + 0.5,
                    row_index + 0.5,
                    s=42,
                    marker="o",
                    c=color,
                    edgecolors="none",
                    zorder=5,
                )
            elif kind != "coloc" and bool(value):
                # scatter uses typographic points, so circles remain circular
                # even though the source figure's cells are wide rectangles.
                ax.scatter(
                    column_index + 0.5,
                    row_index + 0.5,
                    s=42,
                    marker="o",
                    c=dot_colors[kind],
                    edgecolors="none",
                    zorder=5,
                )

    # A merged joint column reports the global endpoint once instead of
    # presenting 13 visually empty cells.
    joint_x = n_cols + 0.08
    joint_width = 0.84

    ax.set_xticks(np.arange(n_cols) + 0.5, [label for _, label, _ in columns], fontsize=6.6)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=5, colors=INK)
    ax.set_yticks(np.arange(n_rows) + 0.5, frame["gene_symbol"], fontsize=7.2)
    ax.tick_params(axis="y", length=0, pad=5, colors=INK)
    for label in ax.get_yticklabels():
        label.set_fontstyle("italic")
    for spine in ax.spines.values():
        spine.set_visible(False)

    # Evidence-family separators and brackets match the source figure's hierarchy.
    for x in [1, 4, 6]:
        ax.axvline(x, color=WHITE, lw=3.1, zorder=8)
    for y in [6, 7, 12]:
        ax.axhline(y, color=WHITE, lw=3.1, zorder=8)

    # Draw the merged summary after the row separators so it remains a single
    # uninterrupted endpoint block.
    ax.add_patch(
        Rectangle(
            (joint_x, 0),
            joint_width,
            n_rows,
            facecolor=JOINT_BG,
            edgecolor=WHITE,
            linewidth=1.2,
            zorder=10,
        )
    )
    ax.text(
        joint_x + joint_width / 2,
        n_rows / 2 - 0.20,
        f"{int(frame['joint_upgrade'].sum())}/{len(frame)}",
        ha="center",
        va="center",
        fontsize=9.2,
        fontweight="bold",
        color=JOINT_SUPPORT,
        zorder=11,
    )
    ax.text(
        joint_x + joint_width / 2,
        n_rows / 2 + 0.55,
        "upgraded",
        ha="center",
        va="center",
        fontsize=5.7,
        color=MUTED,
        zorder=11,
    )

    bracket_y = -2.18
    groups = [
        (1, 4, "MR", MR_SUPPORT),
        (4, 6, "Coloc", COLOC_SUPPORT),
        (joint_x, joint_x + joint_width, "Joint", JOINT_SUPPORT),
    ]
    for left, right, label, color in groups:
        ax.plot(
            [left + 0.10, right - 0.10],
            [bracket_y, bracket_y],
            color=color,
            lw=1.05,
            clip_on=False,
        )
        ax.plot(
            [left + 0.10, left + 0.10],
            [bracket_y, bracket_y + 0.20],
            color=color,
            lw=1.05,
            clip_on=False,
        )
        ax.plot(
            [right - 0.10, right - 0.10],
            [bracket_y, bracket_y + 0.20],
            color=color,
            lw=1.05,
            clip_on=False,
        )
        ax.text(
            (left + right) / 2,
            bracket_y - 0.19,
            label,
            ha="center",
            va="bottom",
            fontsize=7.3 if right - left > 1 else 6.8,
            color=INK,
        )

    legend_handles = [
        Line2D([], [], marker="o", linestyle="none", markerfacecolor=COLOC_EVALUABLE,
               markeredgecolor="none", markersize=4.5, label="Evaluable; PP.H4 < 0.70"),
        Line2D([], [], marker="o", linestyle="none", markerfacecolor=COLOC_SUPPORT,
               markeredgecolor="none", markersize=4.5, label="PP.H4 ≥ 0.70"),
        Rectangle((0, 0), 1, 1, facecolor=MISSING, edgecolor="none", label="Not evaluable"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.61, 0.055),
        ncol=3,
        frameon=False,
        fontsize=6.0,
        handletextpad=0.35,
        columnspacing=1.15,
        borderaxespad=0,
    )

    stem = OUTDIR / "Figure_6F_MR_coloc_evidence_Li2025_Fig5a_compact_status_v3"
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
                "panel": "Figure 6F candidate v3",
                "status": "CANDIDATE_NOT_ACTIVATED",
                "published_prototype": "Li et al. Nature Communications 2025 Figure 5A",
                "prototype_doi": "10.1038/s41467-025-59155-w",
                "plot_type": "compact categorical gene-evidence matrix with merged joint endpoint",
                "n_targets": int(len(frame)),
                "n_nominal_mr": int(frame["mr_nominal"].sum()),
                "n_fdr_mr": int(frame["mr_fdr"].sum()),
                "n_fibroblast_evaluable": int(frame["fibroblast_evaluable"].sum()),
                "n_muscle_evaluable": int(frame["muscle_evaluable"].sum()),
                "n_fibroblast_coloc_pass": int(frame["fibroblast_coloc"].sum()),
                "n_muscle_coloc_pass": int(frame["muscle_coloc"].sum()),
                "n_joint_upgrade": int(frame["joint_upgrade"].sum()),
                "statistics_refit": False,
                "main_figure_policy": "activate only after visual approval",
            }
        ]
    )
    manifest.to_csv(
        RESULTDIR / "wave57_figure6F_compact_status_v3_manifest.tsv", sep="\t", index=False
    )
    with (RESULTDIR / "wave57_figure6F_compact_status_v3_metadata.json").open(
        "w", encoding="utf-8"
    ) as handle:
        json.dump(manifest.iloc[0].to_dict(), handle, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
