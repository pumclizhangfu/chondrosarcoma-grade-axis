#!/usr/bin/env python3
"""Build Figure 6F using the grouped MR-colocalization evidence grammar.

The visual prototype is Li et al., Nature Communications 2025, Figure 5A
(doi:10.1038/s41467-025-59155-w): genes are rows and distinct human-genetic
evidence layers are grouped as aligned columns.  Unlike the prototype's binary
hit matrix, the present panel retains the frozen continuous estimates because
no target passed the preregistered upgrade thresholds.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


MM = 1 / 25.4
MR_FILE = ROOT / "results/figure7_review/figure7D_mr_forest_source.tsv"
COLOC_FILE = ROOT / "results/gate14/gate14_coloc_summary.tsv"
OUTDIR = ROOT / "figures/jtm_main_figure6_wave57/panels"
RESULTDIR = ROOT / "results/wave57_figure6F"

# Exact dominant colors recovered from the official Nature Communications
# Figure 5 PNG.  Blue is also present in the same panel for evidence classes.
PAPER_BG = "#E4F2EF"
PAPER_GRID = "#FFFFFF"
PAPER_BLUE = "#509AC0"
PAPER_ORANGE = "#F08939"
PAPER_GREEN = "#80AA2F"
MISSING = "#D9D9D9"
INK = "#262626"
MUTED = "#737373"

TISSUE_COLUMNS = {
    "GTEx_fibroblast": "Fibroblast\nPP.H4",
    "GTEx_muscle": "Muscle\nPP.H4",
}


def _cell_text_color(rgb: tuple[float, float, float, float]) -> str:
    luminance = 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]
    return "white" if luminance < 0.54 else INK


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)

    mr = pd.read_csv(MR_FILE, sep="\t")
    coloc = pd.read_csv(COLOC_FILE, sep="\t")
    if len(mr) != 13 or mr["gene_symbol"].nunique() != 13:
        raise ValueError("Frozen cis-MR source must contain exactly 13 unique targets")
    if set(coloc["tissue"].unique()) != set(TISSUE_COLUMNS):
        raise ValueError("Unexpected colocalization tissue set")

    duplicate = coloc.duplicated(["gene_symbol", "tissue"], keep=False)
    if duplicate.any():
        raise ValueError("Colocalization source has duplicate gene-tissue rows")

    # Preserve the frozen MR display order: core12, drug-target families, ADK.
    gene_order = mr["gene_symbol"].tolist()
    coloc_wide = coloc.pivot(index="gene_symbol", columns="tissue", values="PP.H4")
    status_wide = coloc.pivot(index="gene_symbol", columns="tissue", values="coloc_status")
    frame = mr[
        [
            "gene_symbol",
            "frozen_family",
            "beta_wald",
            "p_wald",
            "BH_27_evaluable",
            "fdr_status",
        ]
    ].copy()
    for tissue in TISSUE_COLUMNS:
        frame[tissue] = frame["gene_symbol"].map(coloc_wide[tissue])
        frame[f"{tissue}_status"] = frame["gene_symbol"].map(status_wide[tissue])
    frame["nominal_mr"] = frame["p_wald"] < 0.05
    frame["fdr_mr"] = frame["BH_27_evaluable"] < 0.05
    frame["max_pp_h4"] = frame[list(TISSUE_COLUMNS)].max(axis=1, skipna=True)
    frame["coloc_pass"] = frame["max_pp_h4"] >= 0.70
    frame["causal_upgrade"] = frame["fdr_mr"] & frame["coloc_pass"]
    frame["published_prototype"] = "Li et al. 2025 Figure 5A"
    frame["prototype_doi"] = "10.1038/s41467-025-59155-w"
    frame.to_csv(RESULTDIR / "Figure_6F_gene_level_source.tsv", sep="\t", index=False)

    coloc_source = coloc.copy()
    coloc_source["published_prototype"] = "Li et al. 2025 Figure 5A"
    coloc_source["prototype_doi"] = "10.1038/s41467-025-59155-w"
    coloc_source.to_csv(RESULTDIR / "Figure_6F_coloc_pair_source.tsv", sep="\t", index=False)

    beta_values = frame["beta_wald"].to_numpy(float)
    q_values = frame["BH_27_evaluable"].to_numpy(float)
    neglog_q = -np.log10(q_values)
    h4_values = frame[list(TISSUE_COLUMNS)].to_numpy(float)

    beta_bound = max(1.4, float(np.nanmax(np.abs(beta_values))))
    beta_cmap = LinearSegmentedColormap.from_list(
        "paper_beta", [PAPER_BLUE, "#F8F8F6", PAPER_ORANGE], N=256
    )
    q_cmap = LinearSegmentedColormap.from_list(
        "paper_q", [PAPER_BG, PAPER_ORANGE], N=256
    )
    h4_cmap = LinearSegmentedColormap.from_list(
        "paper_h4", [PAPER_BG, PAPER_GREEN], N=256
    )
    beta_norm = TwoSlopeNorm(vmin=-beta_bound, vcenter=0, vmax=beta_bound)
    q_norm = Normalize(vmin=0, vmax=-math.log10(0.05))
    h4_norm = Normalize(vmin=0, vmax=0.70)

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(158 * MM, 92 * MM), facecolor="white")
    ax = fig.add_axes([0.18, 0.15, 0.54, 0.68])
    ax.set_xlim(0, 4)
    ax.set_ylim(len(frame), 0)
    ax.set_facecolor("white")

    for row_index, row in frame.iterrows():
        cell_specs = [
            (float(row["beta_wald"]), beta_cmap, beta_norm, f"{row['beta_wald']:+.2f}"),
            (
                float(-math.log10(row["BH_27_evaluable"])),
                q_cmap,
                q_norm,
                f"{row['BH_27_evaluable']:.3f}",
            ),
        ]
        for tissue in TISSUE_COLUMNS:
            value = row[tissue]
            label = "" if pd.isna(value) else f"{value:.3f}"
            cell_specs.append((value, h4_cmap, h4_norm, label))

        for column_index, (value, cmap, norm, label) in enumerate(cell_specs):
            if pd.isna(value):
                facecolor = MISSING
                text_color = MUTED
            else:
                facecolor = cmap(norm(value))
                text_color = _cell_text_color(facecolor)
            rect = plt.Rectangle(
                (column_index, row_index),
                1,
                1,
                facecolor=facecolor,
                edgecolor=PAPER_GRID,
                linewidth=1.0,
            )
            ax.add_patch(rect)
            if label:
                ax.text(
                    column_index + 0.5,
                    row_index + 0.5,
                    label,
                    ha="center",
                    va="center",
                    fontsize=6.1,
                    color=text_color,
                )

    ax.set_xticks(
        np.arange(4) + 0.5,
        ["Wald β", "BH q", *TISSUE_COLUMNS.values()],
        fontsize=6.8,
    )
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=5, colors=INK)
    ax.set_yticks(np.arange(len(frame)) + 0.5, frame["gene_symbol"], fontsize=7.0)
    ax.tick_params(axis="y", length=0, pad=5, colors=INK)
    for label in ax.get_yticklabels():
        label.set_fontstyle("italic")
    for spine in ax.spines.values():
        spine.set_visible(False)

    # Bracketed evidence-family headers reproduce the published grouped grammar.
    bracket_y = -1.42
    for left, right, label in [(0, 2, "Mendelian randomization"), (2, 4, "Colocalization")]:
        ax.plot([left + 0.08, right - 0.08], [bracket_y, bracket_y], color=PAPER_BLUE, lw=0.9, clip_on=False)
        ax.plot([left + 0.08, left + 0.08], [bracket_y, bracket_y + 0.20], color=PAPER_BLUE, lw=0.9, clip_on=False)
        ax.plot([right - 0.08, right - 0.08], [bracket_y, bracket_y + 0.20], color=PAPER_BLUE, lw=0.9, clip_on=False)
        ax.text((left + right) / 2, bracket_y - 0.18, label, ha="center", va="bottom", fontsize=7.6, color=INK)

    # Separate frozen target families without adding extra glyphs or annotations.
    family_breaks = [6, 7, 12]
    for y in family_breaks:
        ax.axhline(y, color="white", lw=3.0, zorder=8)

    # Compact, non-overlapping legends.  Raw values remain printed in cells.
    cax_beta = fig.add_axes([0.785, 0.68, 0.17, 0.025])
    cax_q = fig.add_axes([0.785, 0.48, 0.17, 0.025])
    cax_h4 = fig.add_axes([0.785, 0.28, 0.17, 0.025])
    sm_beta = mpl.cm.ScalarMappable(norm=beta_norm, cmap=beta_cmap)
    sm_q = mpl.cm.ScalarMappable(norm=q_norm, cmap=q_cmap)
    sm_h4 = mpl.cm.ScalarMappable(norm=h4_norm, cmap=h4_cmap)
    cb_beta = fig.colorbar(sm_beta, cax=cax_beta, orientation="horizontal", ticks=[-beta_bound, 0, beta_bound])
    cb_q = fig.colorbar(sm_q, cax=cax_q, orientation="horizontal", ticks=[0, -math.log10(0.05)])
    cb_h4 = fig.colorbar(sm_h4, cax=cax_h4, orientation="horizontal", ticks=[0, 0.35, 0.70])
    cb_beta.ax.set_xticklabels([f"−{beta_bound:.1f}", "0", f"+{beta_bound:.1f}"])
    cb_q.ax.set_xticklabels(["1", "0.05"])
    cb_h4.ax.set_xticklabels(["0", "0.35", "0.70"])
    for cb, title in [
        (cb_beta, "MR effect β"),
        (cb_q, "BH q  (lower = stronger)"),
        (cb_h4, "PP.H4  (0.70 threshold)"),
    ]:
        cb.outline.set_linewidth(0.45)
        cb.ax.tick_params(labelsize=5.8, width=0.45, length=2.0, pad=1.5)
        cb.ax.set_title(title, fontsize=6.5, loc="left", pad=4, color=INK)

    fig.legend(
        handles=[Patch(facecolor=MISSING, edgecolor="none", label="Not evaluable")],
        loc="upper left",
        bbox_to_anchor=(0.78, 0.145),
        frameon=False,
        fontsize=6.4,
        handlelength=1.1,
        borderaxespad=0,
    )

    stem = OUTDIR / "Figure_6F_MR_coloc_evidence_Li2025_Fig5a_v1"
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
                "panel": "Figure 6F candidate",
                "status": "CANDIDATE_NOT_ACTIVATED",
                "published_prototype": "Li et al. Nature Communications 2025 Figure 5A",
                "prototype_doi": "10.1038/s41467-025-59155-w",
                "plot_type": "grouped gene-by-human-genetic-evidence heatmap",
                "n_mr_targets": int(len(frame)),
                "n_nominal_mr": int(frame["nominal_mr"].sum()),
                "n_fdr_mr": int(frame["fdr_mr"].sum()),
                "n_coloc_pairs": int(len(coloc)),
                "n_evaluable_coloc_pairs": int(coloc["PP.H4"].notna().sum()),
                "max_pp_h4": float(coloc["PP.H4"].max(skipna=True)),
                "n_coloc_pass": int(coloc["causal_upgrade_coloc_pass"].astype(str).str.lower().eq("true").sum()),
                "n_causal_upgrades": int(frame["causal_upgrade"].sum()),
                "statistics_refit": False,
                "main_figure_policy": "activate only after visual approval",
            }
        ]
    )
    manifest.to_csv(RESULTDIR / "wave57_figure6F_candidate_manifest.tsv", sep="\t", index=False)
    with (RESULTDIR / "wave57_figure6F_build_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(manifest.iloc[0].to_dict(), handle, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
