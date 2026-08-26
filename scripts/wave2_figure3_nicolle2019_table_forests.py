#!/usr/bin/env python3
"""Redraw Figure 3B/C using Nicolle et al. 2019 Figure 4f grammar.

The renderer deliberately reproduces the published table-forest structure:
outer rules, alternating neutral rows, nested labels, a compact central forest,
right-aligned numerical estimates, and a final P-value column. Figure 3B adds
the standard published meta-analysis diamond for the pre-specified REML-HK row.
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
import numpy as np
import pandas as pd
from scipy.stats import norm


ROOT = Path(__file__).resolve().parents[1]
PALETTE_FILE = ROOT / "config/nicolle2019_fig4f_table_forest_palette.tsv"
MODULE_FILE = ROOT / "results/gate23/gate23_module_effect_forest_source.tsv"
META_FILE = ROOT / "results/gate21/gate21_three_study_meta_results.tsv"
RESIDUAL_FILE = ROOT / "results/gate20/gate20_overlapfree_forest_source.tsv"
ATTENUATION_FILE = ROOT / "results/gate20/gate20_overlapfree_attenuation_summary.tsv"

OUT_B = ROOT / "figures/gate23/published_template_wave2"
OUT_C = ROOT / "figures/gate20/published_template_wave2"
SOURCE_DIR = ROOT / "results/figure_template_audit/wave2_sources"

MM = 1 / 25.4
FONT = "Arial"


def load_palette() -> dict[str, str]:
    x = pd.read_csv(PALETTE_FILE, sep="\t")
    return dict(zip(x["role"], x["hex"]))


PAL = load_palette()

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": [FONT, "Helvetica", "DejaVu Sans"],
        "font.size": 7.2,
        "axes.linewidth": 0.7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": PAL["paper"],
        "figure.facecolor": PAL["paper"],
    }
)


def p_label(p: float) -> str:
    if not np.isfinite(p):
        return "—"
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}"


def draw_diamond(ax, x_mid, y_mid, x_low, x_high, height, color):
    ax.add_patch(
        Polygon(
            [(x_low, y_mid), (x_mid, y_mid + height),
             (x_high, y_mid), (x_mid, y_mid - height)],
            closed=True, facecolor=color, edgecolor=color, linewidth=0.5,
            zorder=5,
        )
    )


def data_to_table_x(value, xmin, xmax, left, right):
    return left + (value - xmin) / (xmax - xmin) * (right - left)


def base_table(ax, n_rows, column_edges, row_height=1.0):
    """Set up the exact Nicolle-style ruled table and alternating row bands."""
    header_h = 0.92
    y_top = n_rows * row_height + header_h
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.38, y_top + 0.04)
    ax.axis("off")

    for i in range(n_rows):
        y0 = i * row_height
        if (n_rows - 1 - i) % 2 == 0:
            ax.add_patch(Rectangle((0, y0), 1, row_height,
                                   facecolor=PAL["row_band"], edgecolor="none",
                                   zorder=0))

    # Nicolle Fig. 4f uses one enclosing black box plus vertical column rules.
    ax.add_patch(Rectangle((0, 0), 1, y_top, facecolor="none",
                           edgecolor=PAL["ink"], linewidth=0.85, zorder=10))
    ax.plot([0, 1], [n_rows * row_height, n_rows * row_height],
            color=PAL["ink"], lw=0.75, zorder=10)
    for x in column_edges:
        ax.plot([x, x], [0, y_top], color=PAL["ink"], lw=0.75, zorder=10)
    return y_top, header_h


def draw_axis_ticks(ax, xmin, xmax, forest_left, forest_right, ticks, labels=None):
    labels = labels or [str(t) for t in ticks]
    for tick, label in zip(ticks, labels):
        x = data_to_table_x(tick, xmin, xmax, forest_left, forest_right)
        ax.plot([x, x], [-0.07, 0], color=PAL["ink"], lw=0.65, clip_on=False)
        ax.text(x, -0.20, label, ha="center", va="top", fontsize=6.2,
                rotation=20 if abs(tick) >= 3 else 0, color=PAL["ink"])


def prepare_module_data() -> pd.DataFrame:
    study = pd.read_csv(MODULE_FILE, sep="\t")
    meta = pd.read_csv(META_FILE, sep="\t")
    module_names = {"Core12": "Core12", "P7_top30": "P7 top-30"}
    feature_to_module = {"core12_score": "Core12", "P7_top30_score": "P7_top30"}
    study["row_type"] = np.where(
        study["cohort"].eq("scRNA_patient_pseudobulk"), "context", "study"
    )
    study["p_value"] = 2 * norm.sf(np.abs(study["g"] / study["se"]))
    study["n_label"] = study["n_low"].astype(str) + "/" + study["n_high"].astype(str)

    pooled = pd.DataFrame(
        {
            "module": meta["feature"].map(feature_to_module),
            "cohort": "REML–HK (3 bulk cohorts)",
            "context_role": "three_study_random_effects",
            "n_low": np.nan,
            "n_high": np.nan,
            "g": meta["reml"],
            "variance": np.nan,
            "se": meta["se_hk"],
            "ci_low": meta["ci_low_hk"],
            "ci_high": meta["ci_high_hk"],
            "row_type": "pooled",
            "p_value": meta["p_hk"],
            "n_label": "k=3",
            "I2_percent": meta["I2_percent"],
        }
    )
    study["I2_percent"] = np.nan
    out = pd.concat([study, pooled], ignore_index=True, sort=False)
    cohort_order = [
        "E-MTAB-7264", "GSE299759", "GSE303334",
        "scRNA_patient_pseudobulk", "REML–HK (3 bulk cohorts)",
    ]
    out["module_order"] = out["module"].map({"Core12": 0, "P7_top30": 1})
    out["cohort_order"] = out["cohort"].map({v: i for i, v in enumerate(cohort_order)})
    out = out.sort_values(["module_order", "cohort_order"]).reset_index(drop=True)
    out["module_label"] = out["module"].map(module_names)
    out["cohort_label"] = out["cohort"].replace(
        {
            "GSE303334": "GSE303334†",
            "scRNA_patient_pseudobulk": "scRNA patient pseudobulk†",
        }
    )
    out["effect_label"] = out.apply(
        lambda z: f"{z.g:.2f} ({z.ci_low:.2f}, {z.ci_high:.2f})", axis=1
    )
    out["p_label"] = out["p_value"].map(p_label)
    return out


def render_module_forest(df: pd.DataFrame, size_mm=(180, 96)):
    fig, ax = plt.subplots(figsize=(size_mm[0] * MM, size_mm[1] * MM))
    n = len(df)
    variable_right, n_right, effect_right = 0.315, 0.395, 0.885
    y_top, _ = base_table(ax, n, [variable_right, n_right, effect_right])

    ax.text(0.018, n + 0.46, "Variable", ha="left", va="center", fontsize=7.3)
    ax.text((variable_right + n_right) / 2, n + 0.46, "n low/high",
            ha="center", va="center", fontsize=7.3)
    ax.text((n_right + effect_right) / 2, n + 0.46, "Hedges g",
            ha="center", va="center", fontsize=7.3)
    ax.text((effect_right + 1) / 2, n + 0.46, "P",
            ha="center", va="center", fontsize=7.3, style="italic")

    xmin, xmax = -3.0, 6.0
    forest_left, forest_right = 0.415, 0.645
    numeric_x = 0.666
    null_x = data_to_table_x(0, xmin, xmax, forest_left, forest_right)
    ax.plot([null_x, null_x], [0, n], color=PAL["reference_line"],
            lw=0.65, ls=(0, (4, 3)), zorder=2)

    finite_var = df.loc[df["row_type"].eq("study"), "variance"].dropna()
    precisions = 1 / finite_var
    pmin, pmax = precisions.min(), precisions.max()

    for idx, row in df.iterrows():
        y = n - idx - 0.5
        first_in_module = idx == 0 or df.loc[idx - 1, "module"] != row["module"]
        if first_in_module:
            ax.text(0.025, y, row["module_label"], ha="left", va="center",
                    fontsize=6.9, color=PAL["ink"])
        label_color = PAL["context_ink"] if row["row_type"] == "context" else PAL["ink"]
        ax.text(0.118, y, row["cohort_label"], ha="left", va="center",
                fontsize=6.8, color=label_color,
                weight="bold" if row["row_type"] == "pooled" else "normal")
        ax.text((variable_right + n_right) / 2, y, row["n_label"],
                ha="center", va="center", fontsize=6.7, color=label_color)

        xlo = data_to_table_x(row["ci_low"], xmin, xmax, forest_left, forest_right)
        xhi = data_to_table_x(row["ci_high"], xmin, xmax, forest_left, forest_right)
        xm = data_to_table_x(row["g"], xmin, xmax, forest_left, forest_right)
        if row["row_type"] == "pooled":
            draw_diamond(ax, xm, y, xlo, xhi, 0.17, PAL["ink"])
        else:
            ax.plot([xlo, xhi], [y, y], color=label_color, lw=0.8,
                    solid_capstyle="butt", zorder=3)
            if row["row_type"] == "study":
                precision = 1 / row["variance"]
                size = 3.7 if pmax == pmin else 3.2 + 1.2 * (precision - pmin) / (pmax - pmin)
                ax.plot(xm, y, marker="s", ms=size, mfc=PAL["ink"],
                        mec=PAL["ink"], mew=0.5, zorder=4)
            else:
                ax.plot(xm, y, marker="s", ms=3.7, mfc=PAL["paper"],
                        mec=PAL["context_ink"], mew=0.8, zorder=4)

        effect = row["effect_label"]
        if row["row_type"] == "pooled":
            effect += f"; I²={row['I2_percent']:.1f}%"
        ax.text(numeric_x, y, effect, ha="left", va="center", fontsize=6.45,
                color=label_color, weight="bold" if row["row_type"] == "pooled" else "normal")
        ax.text(0.982, y, row["p_label"], ha="right", va="center",
                fontsize=6.6, color=label_color)

    draw_axis_ticks(ax, xmin, xmax, forest_left, forest_right,
                    [-2, 0, 2, 4, 6])
    fig.subplots_adjust(left=0.012, right=0.994, top=0.99, bottom=0.055)
    return fig


def prepare_residual_data() -> pd.DataFrame:
    x = pd.read_csv(RESIDUAL_FILE, sep="\t")
    att = pd.read_csv(ATTENUATION_FILE, sep="\t")
    att = att[["cohort", "specification", "relative_attenuation"]]
    x = x.merge(att, on=["cohort", "specification"], how="left")
    order = ["raw", "original", "leave_core12_out", "leave_model30_out"]
    x["cohort_order"] = x["cohort"].map({"E-MTAB-7264": 0, "GSE299759": 1})
    x["spec_order"] = x["specification"].map({v: i for i, v in enumerate(order)})
    x = x.sort_values(["cohort_order", "spec_order"]).reset_index(drop=True)
    x["n_label"] = x["cohort"].map({"E-MTAB-7264": "56", "GSE299759": "47"})
    x["short_label"] = x["specification"].map(
        {
            "raw": "Raw Core12",
            "original": "Original residual",
            "leave_core12_out": "Residual, Core12 removed",
            "leave_model30_out": "Residual, model-30 removed",
        }
    )
    x["effect_label"] = x.apply(
        lambda z: f"{z.standardized_beta:.2f} ({z.ci_low:.2f}, {z.ci_high:.2f})"
        + ("" if not np.isfinite(z.relative_attenuation)
           else f"; {100*z.relative_attenuation:.0f}% atten."),
        axis=1,
    )
    x["p_label"] = x["p_bh_gate20"].map(p_label)
    return x


def render_residual_forest(df: pd.DataFrame, size_mm=(180, 82)):
    fig, ax = plt.subplots(figsize=(size_mm[0] * MM, size_mm[1] * MM))
    n = len(df)
    variable_right, n_right, effect_right = 0.355, 0.415, 0.890
    base_table(ax, n, [variable_right, n_right, effect_right])

    ax.text(0.018, n + 0.46, "Variable", ha="left", va="center", fontsize=7.3)
    ax.text((variable_right + n_right) / 2, n + 0.46, "N",
            ha="center", va="center", fontsize=7.3)
    ax.text((n_right + effect_right) / 2, n + 0.46, "Standardized β",
            ha="center", va="center", fontsize=7.3)
    ax.text((effect_right + 1) / 2, n + 0.46, "FDR P",
            ha="center", va="center", fontsize=7.3, style="italic")

    xmin, xmax = -0.65, 1.85
    forest_left, forest_right = 0.435, 0.630
    numeric_x = 0.648
    null_x = data_to_table_x(0, xmin, xmax, forest_left, forest_right)
    ax.plot([null_x, null_x], [0, n], color=PAL["reference_line"],
            lw=0.65, ls=(0, (4, 3)), zorder=2)

    for idx, row in df.iterrows():
        y = n - idx - 0.5
        first_in_cohort = idx == 0 or df.loc[idx - 1, "cohort"] != row["cohort"]
        if first_in_cohort:
            ax.text(0.025, y, row["cohort"], ha="left", va="center",
                    fontsize=6.8, color=PAL["ink"])
        ax.text(0.145, y, row["short_label"], ha="left", va="center",
                fontsize=6.55, color=PAL["ink"])
        ax.text((variable_right + n_right) / 2, y, row["n_label"],
                ha="center", va="center", fontsize=6.6, color=PAL["ink"])

        xlo = data_to_table_x(row["ci_low"], xmin, xmax, forest_left, forest_right)
        xhi = data_to_table_x(row["ci_high"], xmin, xmax, forest_left, forest_right)
        xm = data_to_table_x(row["standardized_beta"], xmin, xmax,
                             forest_left, forest_right)
        ax.plot([xlo, xhi], [y, y], color=PAL["ink"], lw=0.8,
                solid_capstyle="butt", zorder=3)
        ax.plot(xm, y, marker="s", ms=3.9, mfc=PAL["ink"],
                mec=PAL["ink"], mew=0.5, zorder=4)
        ax.text(numeric_x, y, row["effect_label"], ha="left", va="center",
                fontsize=6.25, color=PAL["ink"])
        ax.text(0.982, y, row["p_label"], ha="right", va="center",
                fontsize=6.55, color=PAL["ink"])

    draw_axis_ticks(ax, xmin, xmax, forest_left, forest_right,
                    [-0.5, 0, 0.5, 1.0, 1.5],
                    ["−0.5", "0", "0.5", "1.0", "1.5"])
    fig.subplots_adjust(left=0.012, right=0.994, top=0.99, bottom=0.060)
    return fig


def save_figure(fig, out_dir: Path, stem: str):
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(out_dir / f"{stem}.png", dpi=600, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


def main():
    OUT_B.mkdir(parents=True, exist_ok=True)
    OUT_C.mkdir(parents=True, exist_ok=True)
    SOURCE_DIR.mkdir(parents=True, exist_ok=True)

    module = prepare_module_data()
    residual = prepare_residual_data()
    module.to_csv(SOURCE_DIR / "G23_F21_module_effect_table_forest_source.tsv",
                  sep="\t", index=False)
    residual.to_csv(SOURCE_DIR / "G20_F21_overlapfree_table_forest_source.tsv",
                    sep="\t", index=False)

    save_figure(
        render_module_forest(module), OUT_B,
        "G23_F21_module_effect_table_forest_Nicolle2019_Fig4f",
    )
    save_figure(
        render_residual_forest(residual), OUT_C,
        "G20_F21_overlapfree_table_forest_Nicolle2019_Fig4f",
    )


if __name__ == "__main__":
    main()
