#!/usr/bin/env python3
"""Wave48: upgrade only Figure 4D to absolute effect-decomposition bars."""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment/matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

WAVE47_SCRIPT = ROOT / "scripts/wave47/01_replace_figure4B_with_patient_ridges.py"
spec = importlib.util.spec_from_file_location("wave47_scaffold", WAVE47_SCRIPT)
w47 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(w47)
base = w47.base

base.OUT = ROOT / "figures/jtm_main_figure4_wave48"
base.PANELS = base.OUT / "panels"
base.RESULTS = ROOT / "results/wave48_figure4"
base.LOCK = ROOT / "config/wave48_figure4D_decomposition_prototype_lock.tsv"
base.OUT.mkdir(parents=True, exist_ok=True)
base.PANELS.mkdir(parents=True, exist_ok=True)
base.RESULTS.mkdir(parents=True, exist_ok=True)

PAPER = "#FFFFFF"
INK = "#222A2E"
MUTED = "#737B7E"
GRID = "#E1E5E6"
RESIDUAL = "#C9D7DC"
REMOVED = "#9E4B3D"
SLATE = "#55788E"


def _effect_decomposition(ax: plt.Axes, frame: pd.DataFrame, labels: list[str],
                          xmax: float, ticks: list[float], xlabel: str,
                          label_color: str = INK) -> None:
    y = np.arange(len(frame))
    after = frame.after.to_numpy(float)
    removed = frame.before.to_numpy(float) - after
    ax.barh(y, after, height=0.58, color=RESIDUAL, edgecolor=PAPER,
            linewidth=0.45, zorder=3)
    ax.barh(y, removed, left=after, height=0.58, color=REMOVED,
            edgecolor=PAPER, linewidth=0.45, zorder=3)
    ax.set_xlim(0, xmax); ax.set_ylim(-0.65, len(frame) - 0.35); ax.invert_yaxis()
    ax.set_xticks(ticks); ax.set_xlabel(xlabel); ax.set_yticks([])
    ax.grid(axis="x", color=GRID, lw=0.35, zorder=0)
    base.clean(ax, left=False, bottom=True)
    for yi, label, row, residual_width, removed_width in zip(
            y, labels, frame.itertuples(index=False), after, removed):
        ax.text(-0.035 * xmax, yi, label, ha="right", va="center", clip_on=False,
                fontsize=4.0, color=label_color,
                fontweight="bold" if label_color != INK else "normal")
        if residual_width >= 0.16 * xmax:
            ax.text(residual_width / 2, yi, f"{residual_width:.2f}",
                    ha="center", va="center", fontsize=4.05, color=INK)
        ax.text(residual_width + removed_width / 2, yi,
                f"{row.attenuation_pct:.1f}%", ha="center", va="center",
                fontsize=4.1, color=PAPER, fontweight="bold")
        ax.text(row.before + 0.025 * xmax, yi, f"{row.before:.2f}",
                ha="left", va="center", clip_on=False, fontsize=4.05,
                color=MUTED)


def build_d(source: pd.DataFrame) -> list[Path]:
    fig = plt.figure(figsize=(98 * base.MM, 59 * base.MM))
    bulk = source.loc[source.evidence.eq("Bulk")].reset_index(drop=True)
    single = source.loc[source.evidence.eq("scRNA")].reset_index(drop=True)

    ax_bulk = fig.add_axes([0.35, 0.43, 0.47, 0.43])
    bulk_labels = ["E-MTAB-7264 | Original", "E-MTAB-7264 | No Core12",
                   "E-MTAB-7264 | No model30", "GSE299759 | Original",
                   "GSE299759 | No Core12", "GSE299759 | No model30"]
    _effect_decomposition(ax_bulk, bulk, bulk_labels, 1.45,
                          [0, 0.5, 1.0, 1.5], "Standardized β")

    ax_sc = fig.add_axes([0.35, 0.13, 0.47, 0.17])
    _effect_decomposition(ax_sc, single,
                          ["model30", "Core12 | post-external"], 2.0,
                          [0, 1, 2], "High−low score difference", SLATE)

    fig.text(0.012, 0.950, "Effect decomposition after P7 adjustment",
             ha="left", va="top", fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.012, 0.715, "Bulk overlap audit", ha="left", va="center",
             fontsize=4.4, color=MUTED, fontweight="bold")
    fig.text(0.012, 0.225, "Single-cell decomposition", ha="left", va="center",
             fontsize=4.4, color=SLATE, fontweight="bold")
    fig.legend(handles=[Patch(facecolor=RESIDUAL, edgecolor="none",
                              label="Effect after adjustment"),
                        Patch(facecolor=REMOVED, edgecolor="none",
                              label="Effect removed")],
               frameon=False, ncol=2, loc="upper right", bbox_to_anchor=(0.985, 0.96),
               handlelength=0.75, handletextpad=0.28, columnspacing=0.65)
    return base.save_panel(fig, "Figure_4D_absolute_effect_decomposition", 98, 59)


def assemble(panel_map):
    outputs, placements = w47.assemble(panel_map)
    renamed = []
    for path in outputs:
        new_name = path.name.replace("wave47_B_ridge_v1", "wave48_D_decomposition_v1")
        new_name = new_name.replace("wave47_grayscale", "wave48_grayscale")
        new_path = path.with_name(new_name)
        path.replace(new_path)
        renamed.append(new_path)
    return renamed, placements


def main() -> None:
    base.build_b = w47.build_b
    base.build_d = build_d
    base.build_e = w47.w46.wave44_e
    base.assemble = assemble
    base.main()
    renames = {
        "Figure_4_wave44_qc.tsv": "Figure_4_wave48_qc.tsv",
        "Figure_4_wave44_manifest.tsv": "Figure_4_wave48_manifest.tsv",
        "Figure_4_wave44_geometry.json": "Figure_4_wave48_geometry.json",
        "Figure_4_wave44_build_metadata.json": "Figure_4_wave48_build_metadata.json",
    }
    for old_name, new_name in renames.items():
        old = base.RESULTS / old_name
        if old.exists():
            old.replace(base.RESULTS / new_name)
    provenance = {
        "wave": 48,
        "panels_changed": ["D"],
        "panels_unchanged_from_wave47": ["A", "B", "C", "E"],
        "D_display": "absolute effect decomposed into adjusted residual and removed component",
        "bulk_and_scrna_axes_separate": True,
        "normalization_to_100_percent": False,
        "analysis_values_changed": False,
    }
    (base.RESULTS / "Figure_4_wave48_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print("WAVE48_FIGURE4_READY")


if __name__ == "__main__":
    main()
