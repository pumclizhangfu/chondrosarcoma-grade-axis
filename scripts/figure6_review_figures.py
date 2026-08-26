#!/usr/bin/env python3
"""Render externally reviewed coverage, TME-consensus and LIANA panels for Figure 6."""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as colors
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
REGIONS = ["tumor", "peritumor"]
FIXED_PANEL = [
    "CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC", "PTPRC", "CD3D", "CD3E", "CD8A", "CD4",
    "CD68", "NKG7", "CXCL9", "CXCL10", "CCL5", "HLA-DRA", "COL2A1", "COL11A2", "MIA", "SOX9", "COMP", "S100B",
]


def save(figure: plt.Figure, base: Path) -> None:
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(figure)


def geomx_coverage_panel() -> pd.DataFrame:
    data = pd.read_csv(ROOT / "results" / "gate11" / "gate11_patient_region_gene_medians.tsv.gz", sep="\t")
    sub = data.loc[data.gene.isin(FIXED_PANEL)].copy()
    table = sub.pivot(index=["case_id", "region"], columns="gene", values="median_log2_q3")
    table = table.reindex(pd.MultiIndex.from_product([CASES, REGIONS], names=["case_id", "region"]))
    table = table.reindex(columns=FIXED_PANEL)
    z = (table - table.mean(axis=0)) / table.std(axis=0, ddof=0).replace(0, np.nan)
    cmap = LinearSegmentedColormap.from_list("xu_heat", ["#2C7FB8", "#F7F7F7", "#D6604D"])
    figure, axis = plt.subplots(figsize=(9.0, 5.4))
    image = axis.imshow(z.to_numpy(), aspect="auto", cmap=cmap, vmin=-2, vmax=2)
    axis.set_xticks(np.arange(len(FIXED_PANEL)), FIXED_PANEL, rotation=90)
    axis.set_yticks(np.arange(len(table)), [f"{case} | {region}" for case, region in table.index])
    axis.set_title("4 cases; 4/12 core genes measurable", fontsize=10, fontweight="bold")
    axis.set_xlabel("Locked observable genes and positive controls")
    axis.set_ylabel("Case | author region")
    axis.tick_params(labelsize=7)
    colorbar = figure.colorbar(image, ax=axis, fraction=0.025, pad=0.02)
    colorbar.set_label("Gene-wise z score", fontsize=8)
    figure.tight_layout()
    save(figure, ROOT / "figures" / "gate11" / "G11_F01C_patient_region_heatmap_coverage_labeled")
    source = z.stack(dropna=False).rename("gene_wise_z").reset_index()
    return source


def compact_tme_consensus() -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "results" / "gate19" / "gate19_bulk_consensus_results.tsv", sep="\t")
    populations = [
        "B cells", "CD8 T cells", "Endothelial", "Fibroblast", "Monocyte/macrophage", "NK cells", "T-cell compartment"
    ]
    questions = ["grade", "core12"]
    matrix = frame.pivot(index="consensus_population", columns="question", values="consensus_direction").loc[populations, questions]
    cmap = LinearSegmentedColormap.from_list("nicolle_heat", ["#1F78B4", "#FFFFFF", "#E31A1C"])
    figure, axis = plt.subplots(figsize=(5.6, 4.25))
    image = axis.imshow(matrix.to_numpy(), cmap=cmap, vmin=-1, vmax=1, aspect="auto")
    for row_index, population in enumerate(populations):
        for column_index, question in enumerate(questions):
            result = frame.loc[(frame.consensus_population.eq(population)) & (frame.question.eq(question))].iloc[0]
            symbol = "↓" if result.consensus_direction < 0 else "↑" if result.consensus_direction > 0 else "0"
            label = f"{symbol}\nBH hits {int(result.n_method_cohort_fdr)}/6\nboth: no"
            text_color = "white" if abs(result.consensus_direction) == 1 else "black"
            axis.text(column_index, row_index, label, ha="center", va="center", fontsize=6.5, color=text_color)
    axis.set_xticks([0, 1], ["Grade", "core12"])
    axis.set_yticks(range(len(populations)), populations)
    axis.set_title("Directional consensus; FDR in both cohorts: 0/14", fontsize=9, fontweight="bold")
    axis.tick_params(labelsize=7)
    axis.spines[:].set_visible(False)
    colorbar = figure.colorbar(image, ax=axis, fraction=0.045, pad=0.03, ticks=[-1, 0, 1])
    colorbar.ax.set_yticklabels(["negative", "none", "positive"])
    figure.tight_layout()
    save(figure, ROOT / "figures" / "gate19" / "G19_F02B_compact_tme_consensus_heatmap")
    return frame


def compact_liana() -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "results" / "gate19" / "gate19_liana_dotplot_source.tsv", sep="\t")
    selected = frame.sort_values(
        ["abs_median_delta", "n_evaluable_patients", "interaction"],
        ascending=[False, False, True],
    ).head(15).copy()
    selected["contrast"] = selected.direction.str.replace("_", " ") + " | " + selected.tme_group
    selected["display_interaction"] = selected.interaction + " | " + selected.contrast
    figure_height = max(4.6, 0.28 * len(selected) + 1.5)
    figure, axis = plt.subplots(figsize=(7.2, figure_height))
    x_levels = list(dict.fromkeys(selected.contrast.tolist()))
    y_levels = selected.display_interaction.tolist()[::-1]
    x = [x_levels.index(value) for value in selected.contrast]
    y = [y_levels.index(value) for value in selected.display_interaction]
    norm = colors.TwoSlopeNorm(
        vcenter=0,
        vmin=min(-1e-6, selected.median_delta_strength.min()),
        vmax=max(1e-6, selected.median_delta_strength.max()),
    )
    cmap = LinearSegmentedColormap.from_list("liana_published", ["#3B4CC0", "#FFFFFF", "#B40426"])
    scatter = axis.scatter(
        x,
        y,
        s=25 + 30 * selected.n_evaluable_patients,
        c=selected.median_delta_strength,
        cmap=cmap,
        norm=norm,
        edgecolor="black",
        linewidth=0.35,
    )
    axis.set_xticks(range(len(x_levels)), x_levels, rotation=30, ha="right")
    axis.set_yticks(range(len(y_levels)), y_levels)
    axis.set_xlabel("")
    axis.set_ylabel("")
    axis.set_title("Top 15 recurrent LIANA contrasts by frozen absolute-effect ranking", fontsize=8.5)
    axis.tick_params(labelsize=6.7)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    figure.colorbar(scatter, ax=axis, label="Median high-minus-low consensus strength")
    figure.tight_layout()
    save(figure, ROOT / "figures" / "gate19" / "G19_F03B_liana_top15_recurrent_dotplot")
    return selected


def main() -> None:
    output = ROOT / "results" / "figure6_review"
    output.mkdir(parents=True, exist_ok=True)
    geomx = geomx_coverage_panel()
    tme = compact_tme_consensus()
    liana = compact_liana()
    geomx.to_csv(output / "G11_F01C_source.tsv", sep="\t", index=False)
    tme.to_csv(output / "G19_F02B_source.tsv", sep="\t", index=False)
    liana.to_csv(output / "G19_F03B_source.tsv", sep="\t", index=False)
    manifest = pd.DataFrame(
        [
            ("G11_F01C", "results/figure6_review/G11_F01C_source.tsv", "Xu et al. 2026 Fig.5A", "annotated heatmap", "Exact frozen AU2026 heat palette", "Coverage limitation added inside panel; source rows unchanged"),
            ("G19_F02B", "results/figure6_review/G19_F02B_source.tsv", "Nicolle et al. 2019 Fig.4b", "annotated heatmap", "Exact frozen Gate 19 Nicolle heat palette", "Seven populations compressed to consensus direction, BH-hit count and cross-cohort FDR status"),
            ("G19_F03B", "results/figure6_review/G19_F03B_source.tsv", "Dimitrov et al. 2022 LIANA consensus figures", "ligand-receptor dot plot", "Exact frozen LIANA blue-white-red endpoints", "Top 15 by the existing frozen absolute-effect ranking; complete 287-row result retained in tables"),
        ],
        columns=["figure_id", "source_table", "published_prototype", "plot_type", "palette_rule", "review_action"],
    )
    manifest.to_csv(output / "figure6_review_provenance_manifest.tsv", sep="\t", index=False)
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
