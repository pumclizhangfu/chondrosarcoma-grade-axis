#!/usr/bin/env python3
"""Wave47: replace only Figure 4B with patient-stratified P7-usage ridges."""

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
from scipy.stats import gaussian_kde

WAVE46_SCRIPT = ROOT / "scripts/wave46/01_replace_figure4_BD_restore_E.py"
spec = importlib.util.spec_from_file_location("wave46_scaffold", WAVE46_SCRIPT)
w46 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(w46)
base = w46.base

base.OUT = ROOT / "figures/jtm_main_figure4_wave47"
base.PANELS = base.OUT / "panels"
base.RESULTS = ROOT / "results/wave47_figure4"
base.LOCK = ROOT / "config/wave47_figure4B_ridge_prototype_lock.tsv"
base.OUT.mkdir(parents=True, exist_ok=True)
base.PANELS.mkdir(parents=True, exist_ok=True)
base.RESULTS.mkdir(parents=True, exist_ok=True)

PAPER = "#FFFFFF"
INK = "#222A2E"
MUTED = "#737B7E"
RULE = "#DDE1E2"
SLATE = "#55788E"
SAND = "#B59A61"
TERRACOTTA = "#A64D3E"
GRADE = {"low": SLATE, "intermediate": SAND, "high": TERRACOTTA}
PATIENT_ORDER = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]


def build_b(frame: pd.DataFrame) -> list[Path]:
    """Descriptive KDE ridges of continuous P7 usage, stratified by patient."""
    annotations = pd.read_csv(base.RESULTS / "Figure_4A_C_cell_annotations.tsv.gz", sep="\t")
    frame = frame.set_index("patient_id").loc[PATIENT_ORDER].reset_index()

    fig = plt.figure(figsize=(75 * base.MM, 61 * base.MM))
    ax = fig.add_axes([0.18, 0.18, 0.64, 0.70])
    xgrid = np.linspace(-3.0, np.log10(1.001), 360)
    threshold_x = np.log10(0.101)
    ax.axvspan(threshold_x, xgrid.max(), color="#F4E8E4", alpha=0.78, zorder=0)

    baselines = np.arange(len(PATIENT_ORDER))[::-1].astype(float)
    for baseline, row in zip(baselines, frame.itertuples(index=False)):
        values = annotations.loc[annotations.patient_id.eq(row.patient_id), "p7_usage"].to_numpy(float)
        transformed = np.log10(values + 0.001)
        density = gaussian_kde(transformed, bw_method=0.18)(xgrid)
        density = density / density.max() * 0.82
        color = GRADE[row.grade]
        ax.fill_between(xgrid, baseline, baseline + density, color=color,
                        alpha=0.82, linewidth=0, zorder=2)
        ax.plot(xgrid, baseline + density, color=color, lw=0.50, zorder=3)
        ax.plot([xgrid.min(), xgrid.max()], [baseline, baseline], color=RULE,
                lw=0.32, zorder=1)
        patient = row.patient_id.split("_")[1]
        grade = "Intermediate" if row.grade == "intermediate" else row.grade.title()
        ax.text(xgrid.min() - 0.08, baseline + 0.20, f"{patient}", ha="right",
                va="center", fontsize=4.45, color=color, fontweight="bold",
                clip_on=False)
        ax.text(xgrid.min() - 0.08, baseline - 0.05, grade, ha="right", va="center",
                fontsize=4.1, color=MUTED, clip_on=False)
        ax.text(xgrid.max() + 0.08, baseline + 0.18,
                f"{row.p7_high_pct:.1f}%", ha="left", va="center",
                fontsize=4.35, color=INK, fontweight="bold", clip_on=False)
        ax.text(xgrid.max() + 0.08, baseline - 0.07,
                f"{int(row.n_p7_high)}/{int(row.n_primary_malignant)}",
                ha="left", va="center", fontsize=4.1, color=MUTED, clip_on=False)

    ax.set_xlim(xgrid.min(), xgrid.max())
    ax.set_ylim(-0.25, baselines.max() + 1.02)
    tick_values = [0, 0.01, 0.1, 1.0]
    tick_positions = [np.log10(value + 0.001) for value in tick_values]
    ax.set_xticks(tick_positions, ["0", "0.01", "0.1", "1.0"])
    ax.set_xlabel("P7 usage (log scale)")
    ax.set_yticks([])
    base.clean(ax, left=False, bottom=True)
    ax.text((threshold_x + xgrid.max()) / 2, baselines.max() + 0.90,
            "P7-high", ha="center", va="center", fontsize=4.0,
            color=TERRACOTTA, fontweight="bold")
    fig.text(0.18, 0.955, "P7 program distributions by patient", ha="left", va="top",
             fontsize=5.5, fontweight="bold", color=INK)
    fig.text(0.82, 0.955, "P7-high\nn/N", ha="left", va="top",
             fontsize=4.0, color=MUTED)
    fig.text(0.18, 0.075, "Descriptive cell distributions; no cell-level inference",
             ha="left", va="center", fontsize=4.0, color=MUTED)
    return base.save_panel(fig, "Figure_4B_patient_P7_usage_ridges", 75, 61)


def assemble(panel_map):
    outputs, placements = w46.w45.assemble(panel_map)
    renamed = []
    for path in outputs:
        new_name = path.name.replace("wave45_BDE_refined_v1", "wave47_B_ridge_v1")
        new_name = new_name.replace("wave45_grayscale", "wave47_grayscale")
        new_path = path.with_name(new_name)
        path.replace(new_path)
        renamed.append(new_path)
    return renamed, placements


def main() -> None:
    base.build_b = build_b
    base.build_d = w46.build_d
    base.build_e = w46.wave44_e
    base.assemble = assemble
    base.main()
    renames = {
        "Figure_4_wave44_qc.tsv": "Figure_4_wave47_qc.tsv",
        "Figure_4_wave44_manifest.tsv": "Figure_4_wave47_manifest.tsv",
        "Figure_4_wave44_geometry.json": "Figure_4_wave47_geometry.json",
        "Figure_4_wave44_build_metadata.json": "Figure_4_wave47_build_metadata.json",
    }
    for old_name, new_name in renames.items():
        old = base.RESULTS / old_name
        if old.exists():
            old.replace(base.RESULTS / new_name)
    provenance = {
        "wave": 47,
        "panels_changed": ["B"],
        "panels_unchanged_from_wave46": ["A", "C", "D", "E"],
        "B_display": "patient-stratified P7-usage ridge distributions",
        "transform": "log10(P7 usage + 0.001), labelled on original usage scale",
        "kde_bandwidth": 0.18,
        "cell_level_inference": False,
        "analysis_values_changed": False,
    }
    (base.RESULTS / "Figure_4_wave47_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print("WAVE47_FIGURE4_READY")


if __name__ == "__main__":
    main()
