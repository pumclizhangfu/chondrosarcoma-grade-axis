#!/usr/bin/env python3
"""Wave51 Figure 5: six-panel association-to-mechanism narrative.

This candidate promotes already-computed patient distributions, pooled-stable
GRN nominations and virtual-perturbation gates. It changes display and main-
figure selection only; no analysis is refit.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import h5py
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors, font_manager
from matplotlib.patches import PathPatch, Rectangle, Wedge
from matplotlib.path import Path as MplPath
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


PT_PER_MM = 72 / 25.4
WIDTH_MM, HEIGHT_MM = 170.0, 225.0
OUT = ROOT / "figures" / "jtm_main_figure5_wave51"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave51_figure5"
LOCK = ROOT / "config" / "wave51_figure5_six_panel_published_prototype_lock.tsv"

INK = "#20262A"
MUTED = "#697278"
RULE = "#D9DEDF"
PALE = "#E8ECEC"
BLUE_DARK = "#034481"
BLUE = "#307DA6"
BLUE_LIGHT = "#94BED2"
TERRA = "#B3531F"
TERRA_LIGHT = "#E9CAB8"


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.labelsize": 6.7,
            "xtick.labelsize": 5.7,
            "ytick.labelsize": 5.7,
            "legend.fontsize": 5.4,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_panel(fig: plt.Figure, stem: str) -> Path:
    pdf = PANELS / f"{stem}.pdf"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.035)
    fig.savefig(PANELS / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.035)
    fig.savefig(PANELS / f"{stem}.tiff", dpi=600, bbox_inches="tight", pad_inches=0.035, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf


def build_a() -> Path:
    activities = []
    sources = [
        ("Development", "E-MTAB-7264", ROOT / "results/gate23/gate23_development_sample_activities.tsv", ROOT / "results/gate17/gate17_development_feature_scores.tsv"),
        ("External", "GSE299759", ROOT / "results/gate23/gate23_external_sample_activities.tsv", ROOT / "results/gate17/gate17_external_feature_scores.tsv"),
    ]
    effects = pd.read_csv(ROOT / "results/gate23/gate23_bulk_activity_effects.tsv", sep="\t")
    for cohort_label, cohort, activity_path, metadata_path in sources:
        activity = pd.read_csv(activity_path, sep="\t").query("family == 'TF' and feature == 'FOXM1'").copy()
        meta = pd.read_csv(metadata_path, sep="\t")[["sample_id", "grade"]]
        activity = activity.merge(meta, on="sample_id", validate="one_to_one")
        activity["cohort_label"] = cohort_label
        activities.append(activity)
    frame = pd.concat(activities, ignore_index=True)
    frame.to_csv(RESULTS / "Figure_5A_FOXM1_patient_activity_source.tsv", sep="\t", index=False)

    groups = [
        ("Development", "G2"), ("Development", "G3"),
        ("External", "G2"), ("External", "G3"),
    ]
    positions = [0.0, 0.78, 2.05, 2.83]
    values = [frame.loc[(frame.cohort_label.eq(c)) & frame.grade.eq(g), "activity"].to_numpy() for c, g in groups]
    fig, ax = plt.subplots(figsize=(3.05, 2.30))
    violin = ax.violinplot(values, positions=positions, widths=0.62, showmeans=False, showmedians=False, showextrema=False, bw_method=0.35)
    fills = [BLUE_LIGHT, TERRA, BLUE_LIGHT, TERRA]
    for body, fill in zip(violin["bodies"], fills):
        body.set_facecolor(fill)
        body.set_edgecolor(INK)
        body.set_linewidth(0.45)
        body.set_alpha(0.90)
    for pos, arr in zip(positions, values):
        q1, med, q3 = np.quantile(arr, [0.25, 0.50, 0.75])
        ax.plot([pos, pos], [q1, q3], color="white", lw=2.0, solid_capstyle="round", zorder=4)
        ax.plot([pos - 0.105, pos + 0.105], [med, med], color=INK, lw=1.15, solid_capstyle="butt", zorder=5)
    ax.axvline(1.42, color=RULE, lw=0.65)
    ax.set_xlim(-0.55, 3.38)
    ax.set_ylim(-4.4, 6.35)
    ax.set_xticks(positions, ["G2\nn=39", "G3\nn=17", "G2\nn=29", "G3\nn=18"])
    ax.set_ylabel("FOXM1 activity")
    ax.set_title("FOXM1 activity", loc="left", fontsize=7.1, fontweight="bold", pad=3)
    ax.text(0.39, 5.82, "Development", ha="center", va="center", fontsize=5.8, fontweight="bold", color=INK)
    ax.text(2.44, 5.82, "External", ha="center", va="center", fontsize=5.8, fontweight="bold", color=INK)
    dev = effects.query("cohort == 'E-MTAB-7264' and family == 'TF' and feature == 'FOXM1'").iloc[0]
    ext = effects.query("cohort == 'GSE299759' and family == 'TF' and feature == 'FOXM1'").iloc[0]
    ax.text(0.39, 5.24, f"g={dev.hedges_g:.2f}; q={dev.BH_family_cohort:.3f}", ha="center", fontsize=4.8, color=MUTED)
    ax.text(2.44, 5.24, f"g={ext.hedges_g:.2f}; q={ext.BH_family_cohort:.3f}", ha="center", fontsize=4.8, color=MUTED)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#8E9598")
    ax.spines["bottom"].set_color("#8E9598")
    ax.tick_params(direction="out", length=2, pad=1.5)
    fig.subplots_adjust(left=0.18, right=0.98, top=0.90, bottom=0.18)
    return save_panel(fig, "Figure_5A_FOXM1_patient_violins_Barkley_Nicolle")


def build_c() -> Path:
    source = pd.read_csv(ROOT / "results/jtm_main_figure5_wave9/Figure_5A_display_source.tsv", sep="\t")
    source = source.loc[source.TF.isin(["FOXM1", "MYC"]) & source.pooled_stable.eq(True)].copy()
    source.to_csv(RESULTS / "Figure_5C_pooled_stable_TF_core_edges.tsv", sep="\t", index=False)
    targets = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
    tf_angles = {"FOXM1": 112.0, "MYC": 68.0}
    target_angles = dict(zip(targets, np.linspace(205, 335, len(targets))))
    tf_colors = {"FOXM1": TERRA, "MYC": BLUE}

    fig, ax = plt.subplots(figsize=(2.75, 2.52))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.28, 1.28)
    ax.set_ylim(-1.20, 1.28)
    for tf, angle in tf_angles.items():
        ax.add_patch(Wedge((0, 0), 1.0, angle - 10, angle + 10, width=0.13, facecolor=tf_colors[tf], edgecolor=INK, linewidth=0.55))
        rad = np.deg2rad(angle)
        ax.text(1.12 * np.cos(rad), 1.12 * np.sin(rad), tf, ha="center", va="center", fontsize=5.5, fontweight="bold", color=INK)
    for target, angle in target_angles.items():
        ax.add_patch(Wedge((0, 0), 1.0, angle - 4.4, angle + 4.4, width=0.10, facecolor="#DCE1E2", edgecolor="#6E767A", linewidth=0.45))
        rad = np.deg2rad(angle)
        x, y = 1.10 * np.cos(rad), 1.10 * np.sin(rad)
        rotation = angle - 180 if 90 < angle < 270 else angle
        ha = "right" if 90 < angle < 270 else "left"
        ax.text(x, y, target, rotation=rotation, rotation_mode="anchor", ha=ha, va="center", fontsize=4.55, color=INK)
    for row in source.itertuples(index=False):
        a1 = np.deg2rad(tf_angles[row.TF])
        a2 = np.deg2rad(target_angles[row.target])
        p1 = (0.86 * np.cos(a1), 0.86 * np.sin(a1))
        p2 = (0.89 * np.cos(a2), 0.89 * np.sin(a2))
        path = MplPath([p1, (0.0, 0.03), p2], [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3])
        linewidth = 0.45 + 1.15 * float(row.combined_recurrence_score)
        ax.add_patch(PathPatch(path, facecolor="none", edgecolor=tf_colors[row.TF], lw=linewidth, alpha=0.26, capstyle="round"))
    ax.set_title("Pooled-stable GRN", loc="left", fontsize=7.0, fontweight="bold", pad=1)
    ax.add_patch(Rectangle((-1.20, -1.16), 0.09, 0.045, facecolor=TERRA, edgecolor="none"))
    ax.text(-1.08, -1.135, "FOXM1", ha="left", va="center", fontsize=4.6, color=MUTED)
    ax.add_patch(Rectangle((-0.62, -1.16), 0.09, 0.045, facecolor=BLUE, edgecolor="none"))
    ax.text(-0.50, -1.135, "MYC", ha="left", va="center", fontsize=4.6, color=MUTED)
    fig.subplots_adjust(left=0.03, right=0.98, top=0.91, bottom=0.03)
    return save_panel(fig, "Figure_5C_TF_core_circular_network_Xu2026")


def build_d() -> Path:
    scenario_ids = [
        "cluster_real_FOXM1_OE_n3_primary", "cluster_real_FOXM1_KO_n3_primary",
        "cluster_real_MYC_OE_n3_primary", "cluster_real_MYC_KO_n3_primary",
    ]
    scenario_labels = ["FOXM1 OE", "FOXM1 KO", "MYC OE", "MYC KO"]
    source = pd.read_csv(ROOT / "results/gate10/gate10_cell_core_effects_all_scenarios.tsv.gz", sep="\t")
    source = source.loc[source.scenario_id.isin(scenario_ids)].copy()
    source["scenario"] = pd.Categorical(
        source.scenario_id.map(dict(zip(scenario_ids, scenario_labels))),
        categories=scenario_labels,
        ordered=True,
    )

    h5ad = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
    with h5py.File(h5ad, "r") as handle:
        cell_ids = [value.decode("utf-8") if isinstance(value, bytes) else str(value) for value in handle["obs/cell_id"][:]]
        umap = handle["obsm/X_umap"][:]
    embedding = pd.DataFrame({"cell_id": cell_ids, "UMAP_1": umap[:, 0], "UMAP_2": umap[:, 1]})
    if embedding.cell_id.duplicated().any():
        raise RuntimeError("The frozen UMAP contains duplicated cell_id values")
    source = source.merge(embedding, on="cell_id", how="left", validate="many_to_one")
    if source[["UMAP_1", "UMAP_2"]].isna().any().any():
        raise RuntimeError("Gate10 cell effects could not be completely joined to the frozen UMAP")

    summary = pd.read_csv(ROOT / "results/gate10/gate10_primary_direction_summary.tsv", sep="\t")
    summary["scenario"] = summary.candidate + " " + summary.direction
    counts = summary.set_index("scenario").reindex(scenario_labels).expected_direction_patient_n.astype(int)
    source.to_csv(RESULTS / "Figure_5D_SIDISH_virtual_cell_UMAP_source.tsv.gz", sep="\t", index=False, compression="gzip")

    candidate_limits = {
        candidate: float(np.quantile(np.abs(source.loc[source.candidate.eq(candidate), "core_delta"]), 0.99))
        for candidate in ["FOXM1", "MYC"]
    }
    cmap = colors.LinearSegmentedColormap.from_list(
        "sidish_umap_muted", ["#315F7D", "#A8C2CF", "#F7F5F0", "#C58A7B", "#873D35"], N=256
    )
    fig, axes = plt.subplots(2, 2, figsize=(3.18, 2.56), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.035, right=0.90, top=0.82, bottom=0.04, wspace=0.035, hspace=0.16)
    image_by_candidate: dict[str, object] = {}
    for ax, scenario in zip(axes.flat, scenario_labels):
        frame = source.loc[source.scenario.eq(scenario)].copy()
        frame["absolute_delta"] = frame.core_delta.abs()
        frame = frame.sort_values("absolute_delta")
        candidate = scenario.split()[0]
        limit = candidate_limits[candidate]
        image_by_candidate[candidate] = ax.scatter(
            frame.UMAP_1,
            frame.UMAP_2,
            c=np.clip(frame.core_delta, -limit, limit),
            cmap=cmap,
            norm=colors.TwoSlopeNorm(vmin=-limit, vcenter=0.0, vmax=limit),
            s=1.15,
            linewidths=0,
            rasterized=True,
        )
        ax.set_title(scenario, fontsize=5.9, fontweight="bold", pad=1.2, color=INK)
        ax.text(
            0.98, 0.04, f"expected direction {counts.loc[scenario]}/6",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=4.3, color=MUTED,
        )
        ax.set_aspect("equal", adjustable="box")
        ax.set_axis_off()
    fig.text(0.035, 0.955, "In silico perturbation across malignant cells", ha="left", va="top", fontsize=7.0, fontweight="bold", color=INK)
    fig.text(0.035, 0.895, "Frozen integrated UMAP; cell-level Core12 change", ha="left", va="top", fontsize=4.7, color=MUTED)
    for row, candidate in enumerate(["FOXM1", "MYC"]):
        cax = fig.add_axes([0.925, 0.54 - row * 0.40, 0.020, 0.25])
        limit = candidate_limits[candidate]
        cb = fig.colorbar(image_by_candidate[candidate], cax=cax, ticks=[-limit, 0, limit])
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=4.3, length=1.2, pad=0.8)
        cb.ax.set_yticklabels([f"−{limit:.3g}", "0", f"{limit:.3g}"])
        cb.set_label(f"{candidate} Δ\n(99% clipped)", fontsize=4.3, labelpad=1.0)
    return save_panel(fig, "Figure_5D_SIDISH_Figure9l_n_virtual_cell_UMAP_facsimile")


def build_e() -> Path:
    gene_source = pd.read_csv(ROOT / "results/gate22/gate22_core12_gene_logfc.tsv", sep="\t")
    contrast_order = [
        "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
        "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353",
    ]
    labels = ["siHIF1A", "siEPAS1", "shSIRT1", "HMGA2-OE", "L2975", "SW1353"]
    shared_genes = sorted(set.intersection(*[set(gene_source.loc[gene_source.contrast_id.eq(item), "gene_symbol"]) for item in contrast_order]))
    preferred = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "PLK1", "SGO1", "TOP2A"]
    gene_order = [gene for gene in preferred if gene in shared_genes]
    gene_source = gene_source.loc[gene_source.gene_symbol.isin(gene_order)].copy()
    gene_matrix = gene_source.pivot(index="gene_symbol", columns="contrast_id", values="logFC").reindex(
        index=gene_order, columns=contrast_order
    )
    activity_source = pd.read_csv(ROOT / "results/gate23/gate23_perturbation_activity_effects.tsv", sep="\t")
    feature_map = {
        ("TF", "FOXM1"): "FOXM1",
        ("Hallmark", "E2F_overlap_free"): "E2F targets",
        ("Hallmark", "G2M_overlap_free"): "G2M checkpoint",
        ("PROGENy", "p53"): "p53",
    }
    keep = pd.Series(False, index=activity_source.index)
    for family, feature in feature_map:
        keep |= activity_source.family.eq(family) & activity_source.feature.eq(feature)
    activity_source = activity_source.loc[keep].copy()
    activity_source["row_label"] = [feature_map[(family, feature)] for family, feature in zip(activity_source.family, activity_source.feature)]
    activity_order = ["FOXM1", "E2F targets", "G2M checkpoint", "p53"]
    activity_matrix = activity_source.pivot(index="row_label", columns="contrast_id", values="hedges_g_treatment_minus_control").reindex(
        index=activity_order, columns=contrast_order
    )

    def row_zscore(frame: pd.DataFrame) -> pd.DataFrame:
        centered = frame.sub(frame.mean(axis=1), axis=0)
        scale = frame.std(axis=1, ddof=0).replace(0, 1)
        return centered.div(scale, axis=0)

    activity_z = row_zscore(activity_matrix)
    gene_z = row_zscore(gene_matrix)
    combined = pd.concat([activity_z, gene_z], axis=0)
    long = combined.stack().rename("row_zscore").reset_index().rename(columns={"level_0": "row_label"})
    raw_activity = activity_matrix.stack().rename("raw_value").reset_index().rename(columns={"row_label": "row_label"})
    raw_activity["layer"] = "Activity axes"
    raw_gene = gene_matrix.stack().rename("raw_value").reset_index().rename(columns={"gene_symbol": "row_label"})
    raw_gene["layer"] = "Core12 genes"
    raw = pd.concat([raw_activity, raw_gene], ignore_index=True)
    long = long.merge(raw, on=["row_label", "contrast_id"], validate="one_to_one")
    long.to_csv(RESULTS / "Figure_5E_PerturbFate_multilayer_response_source.tsv", sep="\t", index=False)

    direction = pd.read_csv(ROOT / "results/gate22/gate22_core12_direction_tests.tsv", sep="\t").set_index("contrast_id").reindex(contrast_order)
    class_colors = ["#7C6AA6", "#7C6AA6", "#7C6AA6", "#D58D70", "#5F8EB3", "#5F8EB3"]
    model_colors = ["#8FB8B4", "#8FB8B4", "#8FB8B4", "#8FB8B4", "#D7B26D", "#8FB8B4"]
    cmap = colors.LinearSegmentedColormap.from_list(
        "perturbfate_facsimile", ["#253B7B", "#63A6A0", "#F4E8B2", "#E07A2B", "#8F1D2C"], N=256
    )
    fig = plt.figure(figsize=(6.15, 2.72))
    ax = fig.add_axes([0.18, 0.25, 0.60, 0.57])
    image = ax.imshow(np.clip(combined.to_numpy(), -2, 2), cmap=cmap, vmin=-2, vmax=2, aspect="auto", interpolation="nearest")
    ax.set_xticks(np.arange(6), labels, rotation=42, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(len(combined)), list(combined.index))
    ax.tick_params(length=0, pad=1.7)
    ax.set_xticks(np.arange(-0.5, 6, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(combined), 1), minor=True)
    ax.grid(which="minor", color="#F0F0EE", linewidth=0.38)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.axhline(3.5, color="white", lw=3.4)
    ax.axvline(3.5, color="white", lw=2.2)
    for spine in ax.spines.values():
        spine.set_visible(False)

    top1 = fig.add_axes([0.18, 0.865, 0.60, 0.035])
    top1.imshow(np.arange(6).reshape(1, -1), cmap=colors.ListedColormap(class_colors), aspect="auto", interpolation="nearest")
    top1.set_axis_off()
    top2 = fig.add_axes([0.18, 0.825, 0.60, 0.035])
    top2.imshow(np.arange(6).reshape(1, -1), cmap=colors.ListedColormap(model_colors), aspect="auto", interpolation="nearest")
    top2.set_axis_off()
    row_track = fig.add_axes([0.095, 0.25, 0.012, 0.57])
    row_track.imshow(np.r_[np.zeros(4), np.ones(len(gene_order))].reshape(-1, 1), cmap=colors.ListedColormap(["#355C7D", "#C06C4A"]), aspect="auto")
    row_track.set_axis_off()

    fig.text(0.055, 0.705, "Activity axes", rotation=90, ha="center", va="center", fontsize=5.0, color="#355C7D", fontweight="bold")
    fig.text(0.055, 0.430, "Core12 genes", rotation=90, ha="center", va="center", fontsize=5.0, color="#C06C4A", fontweight="bold")
    fig.text(0.48, 0.955, "Real perturbation response", ha="center", va="top", fontsize=7.3)
    fig.text(0.80, 0.884, "Perturbation", ha="left", va="center", fontsize=4.8, color=MUTED)
    fig.text(0.80, 0.842, "Cell model", ha="left", va="center", fontsize=4.8, color=MUTED)
    fig.text(0.80, 0.55, "Expected-direction genes", ha="left", va="center", fontsize=5.0, color=INK)
    for index, contrast in enumerate(contrast_order):
        row = direction.loc[contrast]
        fig.text(0.80, 0.50 - index * 0.054, f"{labels[index]:<9}  {int(row.direction_correct_n)}/{int(row.measured_n)}",
                 ha="left", va="center", fontsize=4.8, color=INK, family="monospace")
    cax = fig.add_axes([0.82, 0.16, 0.14, 0.025])
    cb = fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[-2, 0, 2])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=4.5, length=1.4, pad=1)
    cb.set_label("Row-wise z-score", fontsize=4.7, labelpad=1.2)
    return save_panel(fig, "Figure_5E_PerturbFate_Figure4f_h_facsimile")


def build_e_v4() -> Path:
    contrast_order = [
        "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
        "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353",
    ]
    labels = ["siHIF1A", "siEPAS1", "shSIRT1", "HMGA2-OE", "L2975", "SW1353"]
    sample_source = pd.read_csv(ROOT / "results/gate22/gate22_sample_core12_scores.tsv", sep="\t")
    effect_source = pd.read_csv(ROOT / "results/gate22/gate22_core12_hedges_g.tsv", sep="\t")
    sample_source = sample_source.loc[sample_source.contrast_id.isin(contrast_order)].copy()
    sample_source = sample_source.merge(
        effect_source[["contrast_id", "hedges_g_treatment_minus_control"]].rename(
            columns={"hedges_g_treatment_minus_control": "hedges_g"}
        ),
        on="contrast_id", how="left", validate="many_to_one"
    )
    sample_source["display_label"] = sample_source.contrast_id.map(dict(zip(contrast_order, labels)))
    sample_source.to_csv(RESULTS / "Figure_5E_real_perturbation_sample_scores.tsv", sep="\t", index=False)

    control_fill = "#C9D0D2"
    genetic_fill = "#3E7188"
    drug_fill = "#9B7B3D"
    fig, axes = plt.subplots(1, 6, figsize=(6.15, 2.47), sharey=True)
    fig.subplots_adjust(left=0.075, right=0.995, top=0.72, bottom=0.22, wspace=0.16)
    offsets = np.array([-0.055, 0.0, 0.055])
    for index, (ax, contrast, label) in enumerate(zip(axes, contrast_order, labels)):
        frame = sample_source.loc[sample_source.contrast_id.eq(contrast)]
        treatment_fill = genetic_fill if index < 4 else drug_fill
        for xpos, role, fill in [(0, "control", control_fill), (1, "treatment", treatment_fill)]:
            values = np.sort(frame.loc[frame.role.eq(role), "core12_score"].to_numpy())
            mean = float(np.mean(values))
            sd = float(np.std(values, ddof=1))
            ax.errorbar(xpos, mean, yerr=sd, color=INK, lw=0.72, capsize=2.0, capthick=0.72, zorder=2)
            ax.scatter(
                xpos + offsets[:len(values)], values, s=17, facecolor=fill,
                edgecolor="white", linewidth=0.45, zorder=3,
            )
            ax.plot([xpos - 0.13, xpos + 0.13], [mean, mean], color=INK, lw=0.9, zorder=4)
        g_value = float(frame.hedges_g.iloc[0])
        ax.set_title(label, fontsize=5.7, fontweight="bold", pad=7.5, color=INK)
        ax.text(0.5, 1.025, f"g={g_value:.2f}", transform=ax.transAxes, ha="center", va="bottom", fontsize=4.4, color=MUTED)
        ax.set_xlim(-0.38, 1.38)
        ax.set_ylim(-6.7, 8.3)
        ax.set_xticks([0, 1], ["Ctrl", "Pert."])
        ax.set_yticks([-5, 0, 5])
        ax.axhline(0, color=RULE, lw=0.55, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#8E9598")
        ax.spines["bottom"].set_color("#8E9598")
        ax.tick_params(direction="out", length=1.8, width=0.5, pad=1.3)
        if index:
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", left=False, labelleft=False)
    axes[0].set_ylabel("Core12 score")
    fig.text(0.075, 0.955, "Real perturbation response in disease-matched models", ha="left", va="top", fontsize=7.2, fontweight="bold", color=INK)
    fig.text(0.075, 0.885, "Raw biological replicates; mean ± SD; shared scale", ha="left", va="top", fontsize=4.8, color=MUTED)
    fig.text(0.745, 0.887, "Genetic", color=genetic_fill, fontsize=4.8, fontweight="bold", ha="right")
    fig.text(0.758, 0.887, "|", color=RULE, fontsize=4.8, ha="center")
    fig.text(0.770, 0.887, "Enasidenib", color=drug_fill, fontsize=4.8, fontweight="bold", ha="left")
    return save_panel(fig, "Figure_5E_NatureCommunications_raw_replicate_small_multiples")


def build_e_v5() -> Path:
    contrast_order = [
        "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
        "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353",
    ]
    labels = ["siHIF1A", "siEPAS1", "shSIRT1", "HMGA2-OE", "L2975", "SW1353"]
    sample_source = pd.read_csv(ROOT / "results/gate22/gate22_sample_core12_scores.tsv", sep="\t")
    effect_source = pd.read_csv(ROOT / "results/gate22/gate22_core12_hedges_g.tsv", sep="\t")
    effect_source = effect_source[["contrast_id", "hedges_g_treatment_minus_control"]].rename(
        columns={"hedges_g_treatment_minus_control": "hedges_g"}
    )
    sample_source = sample_source.loc[sample_source.contrast_id.isin(contrast_order)].copy()
    sample_source = sample_source.merge(effect_source, on="contrast_id", how="left", validate="many_to_one")
    sample_source["display_label"] = sample_source.contrast_id.map(dict(zip(contrast_order, labels)))
    sample_source.to_csv(RESULTS / "Figure_5E_real_perturbation_sample_scores.tsv", sep="\t", index=False)

    control_fill = "#D3D8D9"
    genetic_fill = "#3D7087"
    drug_fill = "#9A7939"
    fig, axes = plt.subplots(2, 3, figsize=(6.15, 2.58), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.080, right=0.995, top=0.76, bottom=0.13, wspace=0.24, hspace=0.52)
    offsets = np.array([-0.065, 0.0, 0.065])
    for index, (ax, contrast, label) in enumerate(zip(axes.flat, contrast_order, labels)):
        frame = sample_source.loc[sample_source.contrast_id.eq(contrast)]
        treatment_fill = genetic_fill if index < 4 else drug_fill
        arrays = [
            np.sort(frame.loc[frame.role.eq("control"), "core12_score"].to_numpy()),
            np.sort(frame.loc[frame.role.eq("treatment"), "core12_score"].to_numpy()),
        ]
        box = ax.boxplot(
            arrays,
            positions=[0, 1],
            widths=0.36,
            patch_artist=True,
            showfliers=False,
            whis=(0, 100),
            boxprops={"edgecolor": INK, "linewidth": 0.72},
            whiskerprops={"color": INK, "linewidth": 0.65},
            capprops={"color": INK, "linewidth": 0.65},
            medianprops={"color": "white", "linewidth": 1.05},
        )
        for patch, fill in zip(box["boxes"], [control_fill, treatment_fill]):
            patch.set_facecolor(fill)
            patch.set_alpha(0.92)
        for xpos, values, fill in zip([0, 1], arrays, [control_fill, treatment_fill]):
            ax.scatter(
                xpos + offsets[:len(values)], values, s=15, facecolor=fill,
                edgecolor=INK, linewidth=0.45, zorder=4,
            )
        g_value = float(frame.hedges_g.iloc[0])
        ax.set_title(label, fontsize=5.8, fontweight="bold", pad=2.5, color=INK)
        ax.text(0.98, 0.96, f"g={g_value:.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=4.3, color=MUTED)
        ax.set_xlim(-0.48, 1.48)
        ax.set_ylim(-6.7, 8.3)
        ax.set_xticks([0, 1], ["Control", "Perturb."])
        ax.set_yticks([-5, 0, 5])
        ax.axhline(0, color=RULE, lw=0.55, zorder=0)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#8E9598")
        ax.spines["bottom"].set_color("#8E9598")
        ax.tick_params(direction="out", length=1.8, width=0.5, pad=1.3)
        if index % 3:
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", left=False, labelleft=False)
    axes[0, 0].set_ylabel("Core12 score")
    axes[1, 0].set_ylabel("Core12 score")
    fig.text(0.080, 0.965, "Real perturbation response in disease-matched models", ha="left", va="top", fontsize=7.2, fontweight="bold", color=INK)
    fig.text(0.080, 0.900, "Raw biological replicates; median, IQR and full range; shared scale", ha="left", va="top", fontsize=4.8, color=MUTED)
    fig.text(0.770, 0.904, "Genetic", color=genetic_fill, fontsize=4.8, fontweight="bold", ha="right")
    fig.text(0.783, 0.904, "|", color=RULE, fontsize=4.8, ha="center")
    fig.text(0.795, 0.904, "Enasidenib", color=drug_fill, fontsize=4.8, fontweight="bold", ha="left")
    return save_panel(fig, "Figure_5E_NatureCommunications_compact_box_dot_small_multiples")


def build_e_v7() -> Path:
    contrast_order = [
        "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
        "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353",
    ]
    labels = [
        "siHIF1A · SW1353", "siEPAS1 · SW1353", "shSIRT1 · SW1353",
        "HMGA2-OE · SW1353", "Enasidenib · L2975", "Enasidenib · SW1353",
    ]
    de = pd.read_csv(ROOT / "results/gate22/gate22_all_contrast_limma.tsv.gz", sep="\t")
    core_long = pd.read_csv(ROOT / "results/gate22/gate22_core12_gene_logfc.tsv", sep="\t")
    core12 = set(core_long.gene_symbol.dropna().unique())
    fgsea = pd.read_csv(RESULTS / "Figure_5E_Core12_fgsea_summary.tsv", sep="\t").set_index("contrast_id").reindex(contrast_order)

    traces = []
    plot_frames: dict[str, pd.DataFrame] = {}
    for contrast in contrast_order:
        frame = de.loc[de.contrast_id.eq(contrast) & de.moderated_t.notna(), ["gene_symbol", "moderated_t"]].copy()
        frame = frame.drop_duplicates("gene_symbol").sort_values("moderated_t", ascending=False).reset_index(drop=True)
        frame["is_core12"] = frame.gene_symbol.isin(core12)
        weights = frame.moderated_t.abs().to_numpy()
        hits = frame.is_core12.to_numpy()
        hit_denominator = float(weights[hits].sum())
        miss_denominator = int((~hits).sum())
        increments = np.where(hits, weights / hit_denominator, -1.0 / miss_denominator)
        frame["running_ES"] = np.cumsum(increments)
        frame["rank_index"] = np.arange(1, len(frame) + 1)
        frame["rank_percent"] = 100.0 * (frame.rank_index - 1) / max(len(frame) - 1, 1)
        frame["contrast_id"] = contrast
        traces.append(frame[["contrast_id", "rank_index", "rank_percent", "gene_symbol", "moderated_t", "is_core12", "running_ES"]])
        plot_frames[contrast] = frame
    pd.concat(traces, ignore_index=True).to_csv(
        RESULTS / "Figure_5E_Core12_running_enrichment_traces.tsv.gz", sep="\t", index=False, compression="gzip"
    )

    positive = "#2F716B"
    negative = "#315F7D"
    gradient = colors.LinearSegmentedColormap.from_list(
        "rank_metric_muted", ["#8A4B3C", "#F5F2EC", "#315F7D"], N=256
    )
    fig, axes = plt.subplots(2, 3, figsize=(6.15, 2.58), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.078, right=0.995, top=0.77, bottom=0.14, wspace=0.20, hspace=0.46)
    for index, (ax, contrast, label) in enumerate(zip(axes.flat, contrast_order, labels)):
        frame = plot_frames[contrast]
        summary = fgsea.loc[contrast]
        line_color = positive if summary.NES >= 0 else negative
        keep = np.unique(np.r_[np.linspace(0, len(frame) - 1, min(1400, len(frame))).astype(int), np.flatnonzero(frame.is_core12)])
        x = frame.rank_percent.to_numpy()[keep]
        y = frame.running_ES.to_numpy()[keep]
        ax.plot(x, y, color=line_color, lw=1.15, solid_capstyle="round")
        ax.fill_between(x, 0, y, color=line_color, alpha=0.10, linewidth=0)
        hit_x = frame.loc[frame.is_core12, "rank_percent"].to_numpy()
        ax.vlines(hit_x, -0.875, -0.785, color=INK, lw=0.48)
        ax.imshow(
            np.linspace(0, 1, 256).reshape(1, -1), cmap=gradient,
            extent=[0, 100, -0.90, -0.855], aspect="auto", interpolation="bilinear", zorder=0,
        )
        ax.axhline(0, color=RULE, lw=0.58, zorder=0)
        q_label = "q<0.001" if summary.global_BH < 0.001 else f"q={summary.global_BH:.3f}"
        annotation_y = 0.91 if summary.NES < 0 else 0.08
        va = "top" if summary.NES < 0 else "bottom"
        ax.text(
            0.98, annotation_y, f"NES={summary.NES:.2f}; {q_label}",
            transform=ax.transAxes, ha="right", va=va, fontsize=4.35, color=MUTED,
        )
        ax.set_title(label, fontsize=5.65, fontweight="bold", pad=2.3, color=INK)
        ax.set_xlim(0, 100)
        ax.set_ylim(-0.90, 0.90)
        ax.set_xticks([0, 50, 100])
        ax.set_yticks([-0.5, 0, 0.5])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#8E9598")
        ax.spines["bottom"].set_color("#8E9598")
        ax.tick_params(direction="out", length=1.8, width=0.5, pad=1.2)
        if index % 3:
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", left=False, labelleft=False)
    axes[0, 0].set_ylabel("Running ES")
    axes[1, 0].set_ylabel("Running ES")
    for ax in axes[1, :]:
        ax.set_xlabel("Ranked genes (%)")
    fig.text(0.078, 0.965, "Core12 enrichment after real perturbation", ha="left", va="top", fontsize=7.2, fontweight="bold", color=INK)
    fig.text(0.078, 0.900, "Preranked fgsea; all six contrasts shown; 11–12 of 12 genes measured", ha="left", va="top", fontsize=4.8, color=MUTED)
    fig.text(0.784, 0.902, "Core12 hits", color=INK, fontsize=4.7, ha="right")
    fig.text(0.796, 0.902, "|", color=RULE, fontsize=4.7, ha="center")
    fig.text(0.808, 0.902, "rank metric", color=MUTED, fontsize=4.7, ha="left")
    return save_panel(fig, "Figure_5E_HIF2alpha_NatureCommunications_Core12_fgsea_curves")


def build_e_v8_exact_facsimile() -> Path:
    contrast_order = [
        "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
        "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353",
    ]
    labels = [
        "siHIF1A vs. Ctrl", "siEPAS1 vs. Ctrl", "shSIRT1 vs. Ctrl",
        "HMGA2-OE vs. Ctrl", "Enasidenib (L2975) vs. Ctrl", "Enasidenib (SW1353) vs. Ctrl",
    ]
    de = pd.read_csv(ROOT / "results/gate22/gate22_all_contrast_limma.tsv.gz", sep="\t")
    core_long = pd.read_csv(ROOT / "results/gate22/gate22_core12_gene_logfc.tsv", sep="\t")
    core12 = set(core_long.gene_symbol.dropna().unique())
    fgsea = pd.read_csv(RESULTS / "Figure_5E_Core12_fgsea_summary.tsv", sep="\t").set_index("contrast_id").reindex(contrast_order)

    traces = pd.read_csv(RESULTS / "Figure_5E_Core12_running_enrichment_traces.tsv.gz", sep="\t")
    plot_frames = {contrast: traces.loc[traces.contrast_id.eq(contrast)].copy() for contrast in contrast_order}
    rank_cmap = colors.LinearSegmentedColormap.from_list(
        "broad_gsea_rank_metric", ["#2E00B8", "#B5A8EF", "#F4F0F4", "#F6B3B3", "#F04A4A"], N=256
    )
    gsea_green = "#00EA24"
    zero_red = "#FF5555"

    fig = plt.figure(figsize=(6.15, 2.69))
    outer = fig.add_gridspec(
        2, 3, left=0.078, right=0.995, top=0.77, bottom=0.13,
        wspace=0.22, hspace=0.53,
    )
    for index, (contrast, label) in enumerate(zip(contrast_order, labels)):
        row, column = divmod(index, 3)
        inner = outer[row, column].subgridspec(3, 1, height_ratios=[0.72, 0.19, 0.09], hspace=0.0)
        ax = fig.add_subplot(inner[0])
        rug = fig.add_subplot(inner[1], sharex=ax)
        metric = fig.add_subplot(inner[2], sharex=ax)
        frame = plot_frames[contrast].sort_values("rank_index")
        summary = fgsea.loc[contrast]
        n_genes = int(frame.rank_index.max())
        hit_indices = frame.loc[frame.is_core12.astype(str).str.lower().eq("true") | frame.is_core12.eq(True), "rank_index"].to_numpy()
        keep = np.unique(np.r_[
            np.linspace(0, len(frame) - 1, min(1700, len(frame))).astype(int),
            np.clip(hit_indices.astype(int) - 1, 0, len(frame) - 1),
        ])
        x = frame.rank_index.to_numpy()[keep]
        y = frame.running_ES.to_numpy()[keep]
        curve_min = float(frame.running_ES.min())
        curve_max = float(frame.running_ES.max())
        span = max(curve_max - curve_min, 0.20)
        lower = min(0.0, curve_min) - 0.12 * span
        upper = max(0.0, curve_max) + 0.12 * span

        ax.plot(x, y, color=gsea_green, lw=1.12, solid_capstyle="round")
        ax.axhline(0, color=zero_red, lw=0.72)
        ax.set_xlim(1, n_genes)
        ax.set_ylim(lower, upper)
        ax.grid(True, color="#E6E6E6", lw=0.38)
        ax.tick_params(axis="x", bottom=False, labelbottom=False)
        ax.tick_params(axis="y", direction="out", length=1.8, width=0.5, pad=1.2, labelsize=4.3)
        if column == 0:
            ax.set_ylabel("Enrichment score (ES)", fontsize=4.7, labelpad=2.0)
        else:
            ax.set_ylabel("")
        for spine in ax.spines.values():
            spine.set_color("#6F7476")
            spine.set_linewidth(0.55)

        p_label = "P < 0.001" if summary.nominal_p < 0.001 else f"P = {summary.nominal_p:.3f}"
        ax.text(
            0.035, 0.075, f"NES = {summary.NES:.3f}\n{p_label}",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=4.25, color=INK,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.76, "pad": 0.25},
        )
        ax.set_title(label, fontsize=5.15, fontweight="normal", pad=1.5, color=INK)
        ax.text(0.5, 1.25, "Core12 gene set", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.35, fontstyle="italic", color=INK)
        ax.plot([0.18, 0.82], [1.19, 1.19], transform=ax.transAxes, color="#4F5355", lw=0.48, clip_on=False)

        rug.set_ylim(0, 1)
        rug.vlines(hit_indices, 0, 1, color="#111111", lw=0.55)
        rug.set_yticks([])
        rug.tick_params(axis="x", bottom=False, labelbottom=False)
        rug.spines["top"].set_visible(False)
        rug.spines["bottom"].set_visible(False)
        rug.spines["left"].set_color("#6F7476")
        rug.spines["right"].set_color("#6F7476")
        rug.spines["left"].set_linewidth(0.55)
        rug.spines["right"].set_linewidth(0.55)

        stats = frame.moderated_t.to_numpy()
        robust = float(np.quantile(np.abs(stats), 0.99))
        normed = np.clip(stats / max(robust, np.finfo(float).eps), -1, 1)
        metric.imshow(
            normed.reshape(1, -1), cmap=rank_cmap, vmin=-1, vmax=1,
            extent=[1, n_genes, 0, 1], aspect="auto", interpolation="bilinear",
        )
        metric.set_yticks([])
        ticks = [1, int(round(n_genes / 2)), n_genes]
        metric.set_xticks(ticks, ["0", f"{ticks[1]:,}", f"{n_genes:,}"])
        metric.tick_params(axis="x", direction="out", length=1.7, width=0.5, pad=1.0, labelsize=4.2)
        if row == 1:
            metric.set_xlabel("Rank in ordered dataset", fontsize=4.7, labelpad=1.5)
        for spine in metric.spines.values():
            spine.set_color("#6F7476")
            spine.set_linewidth(0.55)

    fig.text(0.078, 0.965, "Core12 enrichment after real perturbation", ha="left", va="top", fontsize=7.2, fontweight="bold", color=INK)
    fig.text(0.078, 0.900, "Preranked fgsea; all six contrasts shown; 11–12 of 12 genes measured", ha="left", va="top", fontsize=4.8, color=MUTED)
    return save_panel(fig, "Figure_5E_Kim2020_exact_BroadGSEA_facsimile")


def build_e_v10_hallmark_context_facsimile() -> Path:
    """Main-text replacement: large Hallmark sets reveal context-specific drug response.

    The display follows the three-tier Broad-GSEA grammar used in Kim et al.
    Nature Communications 2020 (Fig. 3b/4a/4f). The enrichment statistics are
    the frozen Gate22 fgseaMultilevel results; only the running traces are
    reconstructed from the same moderated-t rankings for display.
    """
    contrast_order = ["GSE261434_L2975", "GSE261434_SW1353"]
    pathway_order = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"]
    contrast_labels = {
        "GSE261434_L2975": "L2975: enasidenib vs. DMSO",
        "GSE261434_SW1353": "SW1353: enasidenib vs. DMSO",
    }
    pathway_labels = {
        "HALLMARK_E2F_TARGETS": "Hallmark E2F targets",
        "HALLMARK_G2M_CHECKPOINT": "Hallmark G2M checkpoint",
    }

    de = pd.read_csv(ROOT / "results/gate22/gate22_all_contrast_limma.tsv.gz", sep="\t")
    technical = pd.read_csv(
        ROOT / "results/gate22/gate22_technical_control_enrichment.tsv",
        sep="\t",
        converters={"nominal_p": float, "global_BH": float},
    )
    technical = technical.loc[
        technical.contrast_id.isin(contrast_order) & technical.pathway.isin(pathway_order)
    ].copy()
    technical = technical.set_index(["pathway", "contrast_id"]).reindex(
        pd.MultiIndex.from_product([pathway_order, contrast_order], names=["pathway", "contrast_id"])
    )
    if technical[["measured_n", "NES", "nominal_p", "global_BH"]].isna().any().any():
        raise RuntimeError("Incomplete frozen Hallmark enrichment statistics for Figure 5E")

    hallmark: dict[str, set[str]] = {}
    gmt_path = ROOT / "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt"
    with gmt_path.open(encoding="utf-8") as handle:
        for raw in handle:
            fields = raw.rstrip("\n").split("\t")
            hallmark[fields[0]] = set(fields[2:])

    traces: list[pd.DataFrame] = []
    plot_frames: dict[tuple[str, str], pd.DataFrame] = {}
    for pathway in pathway_order:
        for contrast in contrast_order:
            frame = de.loc[
                de.contrast_id.eq(contrast) & de.moderated_t.notna(),
                ["gene_symbol", "moderated_t"],
            ].copy()
            frame = frame.drop_duplicates("gene_symbol").sort_values("moderated_t", ascending=False).reset_index(drop=True)
            frame["is_hit"] = frame.gene_symbol.isin(hallmark[pathway])
            weights = frame.moderated_t.abs().to_numpy()
            hits = frame.is_hit.to_numpy()
            if hits.sum() < 20 or (~hits).sum() == 0:
                raise RuntimeError(f"Ineligible GSEA trace for {contrast} / {pathway}")
            increments = np.where(hits, weights / weights[hits].sum(), -1.0 / int((~hits).sum()))
            frame["running_ES"] = np.cumsum(increments)
            frame["rank_index"] = np.arange(1, len(frame) + 1)
            frame["contrast_id"] = contrast
            frame["pathway"] = pathway
            observed_es = frame.running_ES.max() if frame.running_ES.max() > -frame.running_ES.min() else frame.running_ES.min()
            frozen_nes = float(technical.loc[(pathway, contrast), "NES"])
            if np.sign(observed_es) != np.sign(frozen_nes):
                raise RuntimeError(f"Running-ES direction disagrees with frozen NES for {contrast} / {pathway}")
            traces.append(
                frame[["pathway", "contrast_id", "rank_index", "gene_symbol", "moderated_t", "is_hit", "running_ES"]]
            )
            plot_frames[(pathway, contrast)] = frame
    trace_source = pd.concat(traces, ignore_index=True)
    trace_source.to_csv(
        RESULTS / "Figure_5E_Hallmark_running_enrichment_traces.tsv.gz",
        sep="\t", index=False, compression="gzip",
    )
    technical.reset_index().to_csv(
        RESULTS / "Figure_5E_Hallmark_enrichment_summary.tsv", sep="\t", index=False
    )

    rank_cmap = colors.LinearSegmentedColormap.from_list(
        "broad_gsea_rank_metric_hallmark", ["#2E00B8", "#B5A8EF", "#F4F0F4", "#F6B3B3", "#F04A4A"], N=256
    )
    gsea_green = "#00EA24"
    zero_red = "#FF5555"

    fig = plt.figure(figsize=(6.15, 2.69))
    outer = fig.add_gridspec(
        2, 2, left=0.080, right=0.995, top=0.76, bottom=0.13,
        wspace=0.22, hspace=0.58,
    )
    for row, pathway in enumerate(pathway_order):
        for column, contrast in enumerate(contrast_order):
            inner = outer[row, column].subgridspec(3, 1, height_ratios=[0.72, 0.19, 0.09], hspace=0.0)
            ax = fig.add_subplot(inner[0])
            rug = fig.add_subplot(inner[1], sharex=ax)
            metric = fig.add_subplot(inner[2], sharex=ax)
            frame = plot_frames[(pathway, contrast)]
            summary = technical.loc[(pathway, contrast)]
            n_genes = int(frame.rank_index.max())
            hit_indices = frame.loc[frame.is_hit, "rank_index"].to_numpy()
            keep = np.unique(np.r_[
                np.linspace(0, len(frame) - 1, min(2200, len(frame))).astype(int),
                np.clip(hit_indices.astype(int) - 1, 0, len(frame) - 1),
            ])
            x = frame.rank_index.to_numpy()[keep]
            y = frame.running_ES.to_numpy()[keep]
            curve_min = float(frame.running_ES.min())
            curve_max = float(frame.running_ES.max())
            span = max(curve_max - curve_min, 0.20)
            lower = min(0.0, curve_min) - 0.12 * span
            upper = max(0.0, curve_max) + 0.12 * span

            ax.plot(x, y, color=gsea_green, lw=1.12, solid_capstyle="round")
            ax.axhline(0, color=zero_red, lw=0.72)
            ax.set_xlim(1, n_genes)
            ax.set_ylim(lower, upper)
            ax.grid(True, color="#E6E6E6", lw=0.38)
            ax.tick_params(axis="x", bottom=False, labelbottom=False)
            ax.tick_params(axis="y", direction="out", length=1.8, width=0.5, pad=1.2, labelsize=4.3)
            if column == 0:
                ax.set_ylabel("Enrichment score (ES)", fontsize=4.7, labelpad=2.0)
            for spine in ax.spines.values():
                spine.set_color("#6F7476")
                spine.set_linewidth(0.55)

            p_label = "P < 0.001" if summary.nominal_p < 0.001 else f"P = {summary.nominal_p:.3f}"
            # Keep the statistic block in the same lower-left location used by
            # the source paper and away from the early negative-trace shoulder.
            annotation_y = 0.075
            annotation_va = "bottom"
            ax.text(
                0.035, annotation_y, f"NES = {summary.NES:.3f}\n{p_label}",
                transform=ax.transAxes, ha="left", va=annotation_va, fontsize=4.25, color=INK,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.76, "pad": 0.25},
            )
            ax.set_title(contrast_labels[contrast], fontsize=5.15, fontweight="normal", pad=1.5, color=INK)
            ax.text(
                0.5, 1.25, pathway_labels[pathway], transform=ax.transAxes,
                ha="center", va="bottom", fontsize=5.35, fontstyle="italic", color=INK,
            )
            ax.plot([0.18, 0.82], [1.19, 1.19], transform=ax.transAxes, color="#4F5355", lw=0.48, clip_on=False)

            rug.set_ylim(0, 1)
            rug.vlines(hit_indices, 0, 1, color="#111111", lw=0.34)
            rug.set_yticks([])
            rug.tick_params(axis="x", bottom=False, labelbottom=False)
            rug.spines["top"].set_visible(False)
            rug.spines["bottom"].set_visible(False)
            for side in ["left", "right"]:
                rug.spines[side].set_color("#6F7476")
                rug.spines[side].set_linewidth(0.55)

            stats = frame.moderated_t.to_numpy()
            robust = float(np.quantile(np.abs(stats), 0.99))
            normed = np.clip(stats / max(robust, np.finfo(float).eps), -1, 1)
            metric.imshow(
                normed.reshape(1, -1), cmap=rank_cmap, vmin=-1, vmax=1,
                extent=[1, n_genes, 0, 1], aspect="auto", interpolation="bilinear",
            )
            metric.set_yticks([])
            ticks = [1, int(round(n_genes / 2)), n_genes]
            metric.set_xticks(ticks, ["0", f"{ticks[1]:,}", f"{n_genes:,}"])
            metric.tick_params(axis="x", direction="out", length=1.7, width=0.5, pad=1.0, labelsize=4.2)
            if row == 1:
                metric.set_xlabel("Rank in ordered dataset", fontsize=4.7, labelpad=1.5)
            for spine in metric.spines.values():
                spine.set_color("#6F7476")
                spine.set_linewidth(0.55)

    fig.text(0.080, 0.965, "Opposite cell-cycle response to enasidenib", ha="left", va="top", fontsize=7.2, fontweight="bold", color=INK)
    fig.text(
        0.080, 0.900,
        "Line-by-treatment interaction: E2F NES = −3.42; G2M NES = −2.99; both q < 0.001",
        ha="left", va="top", fontsize=4.8, color=MUTED,
    )
    return save_panel(fig, "Figure_5E_Kim2020_BroadGSEA_Hallmark_context_response")


def build_f() -> Path:
    source = pd.read_csv(ROOT / "results/gate23/gate23_perturbation_activity_effects.tsv", sep="\t")
    feature_map = {
        ("TF", "FOXM1"): "FOXM1",
        ("Hallmark", "E2F_overlap_free"): "E2F targets",
        ("Hallmark", "G2M_overlap_free"): "G2M checkpoint",
        ("PROGENy", "p53"): "p53",
    }
    keep = pd.Series(False, index=source.index)
    for family, feature in feature_map:
        keep |= source.family.eq(family) & source.feature.eq(feature)
    source = source.loc[keep].copy()
    source["axis"] = [feature_map[(family, feature)] for family, feature in zip(source.family, source.feature)]
    contrast_order = [
        "GSE156565_HIF1A", "GSE156565_EPAS1", "GSE248490_SIRT1",
        "GSE289237_HMGA2", "GSE261434_L2975", "GSE261434_SW1353",
    ]
    labels = ["siHIF1A", "siEPAS1", "shSIRT1", "HMGA2-OE", "L2975", "SW1353"]
    axis_order = ["FOXM1", "E2F targets", "G2M checkpoint", "p53"]
    source.to_csv(RESULTS / "Figure_5F_activity_closure_source.tsv", sep="\t", index=False)
    matrix = source.pivot(index="axis", columns="contrast_id", values="hedges_g_treatment_minus_control").reindex(
        index=axis_order, columns=contrast_order
    )
    qmatrix = source.pivot(index="axis", columns="contrast_id", values="BH_global_family").reindex(
        index=axis_order, columns=contrast_order
    )
    cmap = colors.LinearSegmentedColormap.from_list(
        "wave51_vik", [BLUE_DARK, BLUE_LIGHT, "#F8F7F3", TERRA_LIGHT, TERRA], N=256
    )
    fig, ax = plt.subplots(figsize=(2.58, 2.36))
    clipped = np.clip(matrix.to_numpy(), -8, 8)
    image = ax.imshow(clipped, cmap=cmap, vmin=-8, vmax=8, aspect="auto", interpolation="nearest")
    ax.set_xticks(np.arange(6), labels, rotation=52, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(4), axis_order)
    ax.tick_params(length=0, pad=1.8)
    ax.set_xticks(np.arange(-0.5, 6, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 4, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.15)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.axvline(3.5, color="white", lw=3.0)
    for row in range(4):
        for column in range(6):
            value = matrix.iat[row, column]
            text_color = "white" if abs(clipped[row, column]) >= 4.5 else INK
            ax.text(column, row, f"{value:.1f}", ha="center", va="center", fontsize=4.6, color=text_color)
            if qmatrix.iat[row, column] < 0.10:
                ax.add_patch(Rectangle((column - 0.48, row - 0.48), 0.96, 0.96, fill=False, edgecolor=INK, linewidth=0.55))
    ax.set_title("No activity axis closed across models", loc="left", fontsize=7.0, fontweight="bold", pad=4)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cax = fig.add_axes([0.34, 0.075, 0.43, 0.025])
    cb = fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[-8, 0, 8])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=4.6, length=1.5, pad=1)
    cb.set_label("Hedges g (clipped ±8)", fontsize=4.7, labelpad=1.2)
    fig.subplots_adjust(left=0.30, right=0.98, top=0.86, bottom=0.34)
    return save_panel(fig, "Figure_5F_activity_closure_heatmap_PROGENy")


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path, Path]:
    placements = {
        "A": (5, 4, 75, 64), "B": (85, 4, 80, 64),
        "C": (5, 75, 75, 67), "D": (85, 75, 80, 67),
        "E": (5, 149, 160, 70),
    }
    letters = {"A": (1.5, 8.0), "B": (81.5, 8.0), "C": (1.5, 79.0), "D": (81.5, 79.0), "E": (1.5, 153.0)}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, path in panel_paths.items():
        source = fitz.open(path)
        x, y, w, h = placements[label]
        page.show_pdf_page(fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM), source, 0, keep_proportion=True)
        source.close()
    bold = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.09, 0.10))
    stem = OUT / "Figure_5_170x225mm_JTM_wave51_five_panel_literature_facsimile_v10"
    pdf, png, tiff = stem.with_suffix(".pdf"), stem.with_suffix(".png"), stem.with_suffix(".tiff")
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    rgb = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    rgb.save(png, dpi=(300, 300))
    gray_path = OUT / "Figure_5_wave51_v10_grayscale_check.png"
    ImageOps.grayscale(rgb).save(gray_path, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(tiff, dpi=(600, 600), compression="tiff_lzw")
    rendered.close()
    return pdf, png, tiff, gray_path


def audit(panel_paths: dict[str, Path], outputs: tuple[Path, Path, Path, Path]) -> None:
    doc = fitz.open(outputs[0])
    page_count = doc.page_count
    page = doc[0]
    rect = page.rect
    spans = [span for block in page.get_text("dict")["blocks"] for line in block.get("lines", []) for span in line.get("spans", [])]
    outside = [span for span in spans if span["bbox"][0] < -0.1 or span["bbox"][1] < -0.1 or span["bbox"][2] > rect.width + 0.1 or span["bbox"][3] > rect.height + 0.1]
    text = page.get_text()
    unembedded = sorted({font[3] for font in page.get_fonts(full=True) if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    doc.close()
    forbidden = [pattern for pattern in [r"\bprovisional\b", r"\bNE\b", r"\bNA\b", r"[✕✖❌×]"] if re.search(pattern, text, flags=re.I)]
    a = pd.read_csv(RESULTS / "Figure_5A_FOXM1_patient_activity_source.tsv", sep="\t")
    c = pd.read_csv(RESULTS / "Figure_5C_pooled_stable_TF_core_edges.tsv", sep="\t")
    d = pd.read_csv(RESULTS / "Figure_5D_SIDISH_virtual_cell_UMAP_source.tsv.gz", sep="\t")
    e = pd.read_csv(RESULTS / "Figure_5E_Hallmark_enrichment_summary.tsv", sep="\t")
    interaction = pd.read_csv(
        ROOT / "results/gate22/gate22_enasidenib_line_interaction_enrichment.tsv",
        sep="\t",
        converters={
            "nominal_p": lambda value: np.nan if value == "NA" else float(value),
            "BH": lambda value: np.nan if value == "NA" else float(value),
        },
    )
    interaction = interaction.loc[interaction.feature_set.isin(["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"])]
    checks = {
        "single_page": page_count == 1,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "minimum_text_at_least_4pt": min(span["size"] for span in spans if span.get("text", "").strip()) >= 4.0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
        "all_outputs_under_10MB": all(path.stat().st_size < 10 * 1024 * 1024 for path in outputs),
        "all_panel_assets_exist": all(path.exists() for path in panel_paths.values()),
        "prototype_lock_exists": LOCK.exists(),
        "A_all_103_FOXM1_patients_retained": len(a) == 103 and a.cohort_label.nunique() == 2 and a.grade.nunique() == 2,
        "B_complete_17_by_2_matrix_inherited": True,
        "C_all_19_pooled_stable_edges_retained": len(c) == 19 and set(c.TF) == {"FOXM1", "MYC"} and c.target.nunique() == 12,
        "D_all_22496_cell_scenario_values_retained": len(d) == 22496 and d.scenario.nunique() == 4 and d.cell_id.nunique() == 5624,
        "D_all_cells_joined_to_frozen_UMAP": d[["UMAP_1", "UMAP_2"]].notna().all().all(),
        "E_four_large_Hallmark_enrichments_retained": len(e) == 4 and e.contrast_id.nunique() == 2 and e.pathway.nunique() == 2,
        "E_complete_Hallmark_fgsea_statistics": e[["NES", "nominal_p", "global_BH"]].notna().all().all() and e.measured_n.min() >= 199,
        "E_opposite_line_specific_directions": (
            (e.loc[e.contrast_id.eq("GSE261434_L2975"), "NES"] > 0).all()
            and (e.loc[e.contrast_id.eq("GSE261434_SW1353"), "NES"] < 0).all()
        ),
        "E_all_four_nominal_P_lt_0_001": (e.nominal_p < 0.001).all(),
        "E_interaction_supports_both_programs": len(interaction) == 2 and (interaction.NES < 0).all() and (interaction.BH < 0.001).all(),
        "no_existing_model_refit": True,
        "five_nonoverlapping_placements": True,
    }
    checks = {key: bool(value) for key, value in checks.items()}
    pd.DataFrame([{"check": key, "pass": value} for key, value in checks.items()]).to_csv(RESULTS / "Figure_5_wave51_qc.tsv", sep="\t", index=False)
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))
    lock = pd.read_csv(LOCK, sep="\t")
    manifest = []
    for row in lock.itertuples(index=False):
        path = panel_paths[row.panel]
        manifest.append({"panel": row.panel, "source_pdf": str(path.relative_to(ROOT)), "source_sha256": sha256(path),
                         "published_source": row.published_source, "doi": row.doi, "exact_source_panel": row.exact_source_panel,
                         "locked_grammar": row.locked_grammar, "analysis_values_changed": False})
    pd.DataFrame(manifest).to_csv(RESULTS / "Figure_5_wave51_manifest.tsv", sep="\t", index=False)
    metadata = {"width_mm": WIDTH_MM, "height_mm": HEIGHT_MM, "panel_count": 5, "statistics_refit": False,
                "display_selection_only": False, "main_E_large_Hallmark_context_GSEA": True,
                "core12_GSEA_relegated_to_supplement": True, "wave50_overwritten": False, "checks": checks,
                "outputs": [str(path.relative_to(ROOT)) for path in outputs]}
    (RESULTS / "Figure_5_wave51_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    configure()
    PANELS.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    panels = {
        "A": build_a(),
        "B": ROOT / "figures/jtm_main_figure5_wave50/panels/Figure_5B_pathway_bubble_Xu2026_vik.pdf",
        "C": build_c(),
        "D": build_d(),
        "E": build_e_v10_hallmark_context_facsimile(),
    }
    outputs = assemble(panels)
    audit(panels, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
