#!/usr/bin/env python3
"""Wave46: replace Wave45 B/D and restore the accepted Wave44 E."""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment/matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

WAVE45_SCRIPT = ROOT / "scripts/wave45/01_refine_figure4_BDE_published_grammars.py"
spec = importlib.util.spec_from_file_location("wave45_scaffold", WAVE45_SCRIPT)
w45 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(w45)
base = w45.base
wave44_e = base.build_e

base.OUT = ROOT / "figures/jtm_main_figure4_wave46"
base.PANELS = base.OUT / "panels"
base.RESULTS = ROOT / "results/wave46_figure4"
base.LOCK = ROOT / "config/wave46_figure4_BD_grouped_bar_prototype_lock.tsv"
base.OUT.mkdir(parents=True, exist_ok=True)
base.PANELS.mkdir(parents=True, exist_ok=True)
base.RESULTS.mkdir(parents=True, exist_ok=True)

PAPER = "#FFFFFF"
INK = "#20282C"
MUTED = "#737A7D"
GRID = "#E2E6E7"
SLATE = "#55788E"
SLATE_LIGHT = "#AFC1CB"
SAND = "#B59A61"
TERRACOTTA = "#A64D3E"
GRADE = {"low": SLATE, "intermediate": SAND, "high": TERRACOTTA}


def build_b(frame: pd.DataFrame) -> list[Path]:
    """Direct patient bar chart; no denominator field and no heatmap cells."""
    fig = plt.figure(figsize=(75 * base.MM, 61 * base.MM))
    ax = fig.add_axes([0.13, 0.22, 0.82, 0.65])
    x = np.arange(len(frame))
    values = frame.p7_high_pct.to_numpy(float)
    colors = [GRADE[g] for g in frame.grade]
    bars = ax.bar(x, values, width=0.58, color=colors, edgecolor=PAPER,
                  linewidth=0.45, zorder=3)
    ax.set_ylim(0, 22.3)
    ax.set_yticks([0, 5, 10, 15, 20])
    ax.set_ylabel("P7-high malignant cells (%)")
    labels = [f"{p.split('_')[1]}\n{int(nh)}/{int(nt)}"
              for p, nh, nt in zip(frame.patient_id, frame.n_p7_high,
                                   frame.n_primary_malignant)]
    ax.set_xticks(x, labels)
    ax.tick_params(axis="x", length=0, pad=2.0, labelsize=4.15)
    ax.grid(axis="y", color=GRID, lw=0.38, zorder=0)
    base.clean(ax)
    for bar, value in zip(bars, values):
        ax.text(bar.get_x() + bar.get_width() / 2, max(value + 0.45, 0.60),
                f"{value:.1f}%", ha="center", va="bottom", fontsize=4.35,
                color=INK, fontweight="bold")
    fig.text(0.13, 0.955, "P7-high burden across patients", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.legend(handles=[Patch(facecolor=SLATE, edgecolor="none", label="Low"),
                        Patch(facecolor=SAND, edgecolor="none", label="Intermediate"),
                        Patch(facecolor=TERRACOTTA, edgecolor="none", label="High")],
               frameon=False, ncol=3, loc="upper right", bbox_to_anchor=(0.965, 0.955),
               handlelength=0.75, handletextpad=0.25, columnspacing=0.65)
    fig.text(0.54, 0.085, "Patient  |  P7-high / primary malignant cells",
             ha="center", va="center", fontsize=4.0, color=MUTED)
    return base.save_panel(fig, "Figure_4B_patient_P7_high_direct_bars", 75, 61)


def _style_effect_axis(ax: plt.Axes, xmax: float, xlabel: str) -> None:
    ax.set_xlim(0, xmax)
    ax.grid(axis="x", color=GRID, lw=0.35, zorder=0)
    ax.set_xlabel(xlabel)
    ax.set_yticks([])
    base.clean(ax, left=False, bottom=True)


def build_d(source: pd.DataFrame) -> list[Path]:
    """Grouped before/after bars with separate bulk and single-cell scales."""
    fig = plt.figure(figsize=(98 * base.MM, 59 * base.MM))
    bulk = source.loc[source.evidence.eq("Bulk")].reset_index(drop=True)
    single = source.loc[source.evidence.eq("scRNA")].reset_index(drop=True)

    ax_bulk = fig.add_axes([0.35, 0.43, 0.47, 0.43])
    yb = np.arange(len(bulk))
    height = 0.27
    ax_bulk.barh(yb - 0.15, bulk.before, height=height, color=SLATE,
                 edgecolor=PAPER, linewidth=0.35, label="Before")
    ax_bulk.barh(yb + 0.15, bulk.after, height=height, color=SLATE_LIGHT,
                 edgecolor=PAPER, linewidth=0.35, label="After")
    ax_bulk.set_ylim(-0.65, len(bulk) - 0.35); ax_bulk.invert_yaxis()
    ax_bulk.set_xticks([0, 0.5, 1.0, 1.5])
    _style_effect_axis(ax_bulk, 1.50, "Standardized β")
    bulk_labels = ["E-MTAB-7264 | Original", "E-MTAB-7264 | No Core12",
                   "E-MTAB-7264 | No model30", "GSE299759 | Original",
                   "GSE299759 | No Core12", "GSE299759 | No model30"]
    for yi, label, row in zip(yb, bulk_labels, bulk.itertuples(index=False)):
        ax_bulk.text(-0.035, yi, label, ha="right", va="center", clip_on=False,
                     fontsize=4.0, color=INK)
        ax_bulk.text(1.54, yi, f"−{row.attenuation_pct:.1f}%", ha="left", va="center",
                     clip_on=False, fontsize=4.0, color=TERRACOTTA,
                     fontweight="bold")

    ax_sc = fig.add_axes([0.35, 0.13, 0.47, 0.17])
    ys = np.arange(len(single))
    ax_sc.barh(ys - 0.15, single.before, height=height, color=SLATE,
               edgecolor=PAPER, linewidth=0.35)
    ax_sc.barh(ys + 0.15, single.after, height=height, color=SLATE_LIGHT,
               edgecolor=PAPER, linewidth=0.35)
    ax_sc.set_ylim(-0.55, len(single) - 0.45); ax_sc.invert_yaxis()
    ax_sc.set_xticks([0, 1, 2])
    _style_effect_axis(ax_sc, 2.0, "High−low score difference")
    single_labels = ["model30", "Core12 | post-external"]
    for yi, label, row in zip(ys, single_labels, single.itertuples(index=False)):
        ax_sc.text(-0.045, yi, label, ha="right", va="center", clip_on=False,
                   fontsize=4.05, color=SLATE, fontweight="bold")
        ax_sc.text(2.05, yi, f"−{row.attenuation_pct:.1f}%", ha="left", va="center",
                   clip_on=False, fontsize=4.0, color=TERRACOTTA,
                   fontweight="bold")

    fig.text(0.012, 0.950, "Effect before and after P7 adjustment", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.012, 0.715, "Bulk overlap audit", ha="left", va="center",
             fontsize=4.4, color=MUTED, fontweight="bold")
    fig.text(0.012, 0.225, "Single-cell decomposition", ha="left", va="center",
             fontsize=4.4, color=SLATE, fontweight="bold")
    fig.legend(handles=[Patch(facecolor=SLATE, edgecolor="none", label="Before"),
                        Patch(facecolor=SLATE_LIGHT, edgecolor="none", label="After")],
               frameon=False, ncol=2, loc="upper right", bbox_to_anchor=(0.985, 0.96),
               handlelength=0.75, handletextpad=0.3, columnspacing=0.7)
    return base.save_panel(fig, "Figure_4D_grouped_before_after_bars", 98, 59)


def assemble(panel_map):
    outputs, placements = w45.assemble(panel_map)
    renamed = []
    for path in outputs:
        new_name = path.name.replace("wave45_BDE_refined_v1", "wave46_BD_replaced_E_restored_v1")
        new_name = new_name.replace("wave45_grayscale", "wave46_grayscale")
        new_path = path.with_name(new_name)
        path.replace(new_path)
        renamed.append(new_path)
    return renamed, placements


def main() -> None:
    base.build_b = build_b
    base.build_d = build_d
    base.build_e = wave44_e
    base.assemble = assemble
    base.main()
    renames = {
        "Figure_4_wave44_qc.tsv": "Figure_4_wave46_qc.tsv",
        "Figure_4_wave44_manifest.tsv": "Figure_4_wave46_manifest.tsv",
        "Figure_4_wave44_geometry.json": "Figure_4_wave46_geometry.json",
        "Figure_4_wave44_build_metadata.json": "Figure_4_wave46_build_metadata.json",
    }
    for old_name, new_name in renames.items():
        old = base.RESULTS / old_name
        if old.exists():
            old.replace(base.RESULTS / new_name)
    provenance = {
        "wave": 46,
        "wave45_rejected": True,
        "B": "direct patient P7-high percentage bars",
        "D": "grouped before-after bars with separate bulk and scRNA axes",
        "E": "restored exactly to Wave44 full violin grammar",
        "analysis_values_changed": False,
    }
    (base.RESULTS / "Figure_4_wave46_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print("WAVE46_FIGURE4_READY")


if __name__ == "__main__":
    main()
