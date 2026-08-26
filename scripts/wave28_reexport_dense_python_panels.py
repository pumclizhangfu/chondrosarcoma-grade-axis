#!/usr/bin/env python3
"""Re-export dense Gate 4 and Gate 5 supplementary panels at final cell size.

Scientific data, plot grammars, sample/workflow order, and frozen palettes are
unchanged.  Only canvas dimensions, text sizing, whitespace, and display-tick
density are adjusted for the 170-mm JTM destination.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.distance import squareform
from sklearn.metrics import roc_auc_score


OUT = ROOT / "results" / "jtm_supplementary_wave28" / "reexports"
AUDIT = ROOT / "results" / "jtm_supplementary_wave28" / "wave28_python_reexport_audit.tsv"
MM = 1 / 25.4
GRADE_COL = "Characteristics[tumor grading]"
GRADE_ORDER = ["benign", "G1", "G2", "G3", "dedifferentiated", "N/A"]
GRADE_COLORS = {
    "benign": "#66C2A5",
    "G1": "#8DA0CB",
    "G2": "#4C78A8",
    "G3": "#E45756",
    "dedifferentiated": "#7A5195",
    "N/A": "#9E9E9E",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def save_exact(fig: plt.Figure, stem: str) -> Path:
    pdf = OUT / f"{stem}.pdf"
    png = OUT / f"{stem}_300dpi.png"
    fig.savefig(pdf, bbox_inches=None, facecolor="white")
    fig.savefig(png, dpi=300, bbox_inches=None, facecolor="white")
    plt.close(fig)
    return pdf


def sparse_sample_ticks(ax: plt.Axes, sample_ids: list[str], every: int = 10) -> None:
    positions = np.arange(1, len(sample_ids) + 1)
    selected = np.arange(0, len(sample_ids), every)
    if selected[-1] != len(sample_ids) - 1:
        selected = np.append(selected, len(sample_ids) - 1)
    ax.set_xticks(positions[selected])
    ax.set_xticklabels(
        [sample_ids[index] for index in selected],
        rotation=90,
        fontsize=5.2,
    )


def gate4_boxplot(
    matrix: pd.DataFrame,
    metadata: pd.DataFrame,
    ylabel: str,
    title: str,
    stem: str,
) -> Path:
    fig, ax = plt.subplots(figsize=(164 * MM, 55 * MM), constrained_layout=True)
    box = ax.boxplot(
        [matrix[column].dropna().to_numpy() for column in metadata.sample_id],
        patch_artist=True,
        showfliers=False,
        widths=0.65,
        medianprops={"color": "black", "linewidth": 0.55},
        whiskerprops={"linewidth": 0.35},
        capprops={"linewidth": 0.35},
        boxprops={"linewidth": 0.35},
    )
    for patch, grade in zip(box["boxes"], metadata[GRADE_COL]):
        patch.set_facecolor(GRADE_COLORS[str(grade)])
        patch.set_alpha(0.8)
    sparse_sample_ticks(ax, metadata.sample_id.tolist(), every=10)
    ax.set_ylabel(ylabel, fontsize=6.5)
    ax.set_xlabel("Sample (every 10th identifier shown)", fontsize=6.5)
    ax.set_title(title, fontsize=7.2, pad=4)
    ax.tick_params(axis="y", labelsize=5.5)
    ax.grid(axis="y", color="#E5E5E5", linewidth=0.45)
    handles = [Patch(facecolor=GRADE_COLORS[group], label=group) for group in GRADE_ORDER]
    ax.legend(
        handles=handles,
        title="Histology/grade",
        ncol=6,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.01),
        frameon=False,
        fontsize=5.0,
        title_fontsize=5.4,
        handlelength=1.2,
        columnspacing=0.8,
    )
    return save_exact(fig, stem)


def gate4_density(matrix: pd.DataFrame, metadata: pd.DataFrame) -> Path:
    values = matrix.to_numpy(dtype=float)
    lower, upper = np.nanpercentile(values, [0.1, 99.9])
    grid = np.linspace(lower, upper, 300)
    edges = np.linspace(lower, upper, 301)
    fig, ax = plt.subplots(figsize=(164 * MM, 75 * MM), constrained_layout=True)
    for sample_id, grade in zip(metadata.sample_id, metadata[GRADE_COL]):
        hist, _ = np.histogram(matrix[sample_id].to_numpy(), bins=edges, density=True)
        ax.plot(
            grid,
            gaussian_filter1d(hist, sigma=2.0),
            color=GRADE_COLORS[str(grade)],
            alpha=0.28,
            linewidth=0.65,
        )
    ax.set_xlabel("RMA log2 expression", fontsize=7)
    ax.set_ylabel("Density", fontsize=7)
    ax.set_title("Post-RMA expression density across 102 arrays", fontsize=8)
    ax.tick_params(labelsize=6)
    handles = [Patch(facecolor=GRADE_COLORS[group], label=group) for group in GRADE_ORDER]
    ax.legend(
        handles=handles,
        title="Histology/grade",
        ncol=3,
        frameon=False,
        fontsize=5.8,
        title_fontsize=6.2,
    )
    sns.despine(ax=ax)
    return save_exact(fig, "S04_C_post_RMA_density_finalsize")


def gate4_pca(
    scores: pd.DataFrame,
    variable: str,
    colors: dict[str, object],
    title: str,
    stem: str,
    levels: list[str],
    legend_title: str,
    height_mm: float,
) -> Path:
    fig, ax = plt.subplots(figsize=(164 * MM, height_mm * MM), constrained_layout=True)
    observed = set(scores[variable].astype(str).unique())
    for level in [value for value in levels if value in observed]:
        subset = scores.loc[scores[variable].astype(str).eq(level)]
        ax.scatter(
            subset.PC1,
            subset.PC2,
            s=20,
            color=colors[level],
            edgecolor="white",
            linewidth=0.35,
            alpha=0.9,
            label=level,
        )
    ax.axhline(0, color="#D0D0D0", linewidth=0.55)
    ax.axvline(0, color="#D0D0D0", linewidth=0.55)
    ax.set_xlabel(scores.attrs["pc1_label"], fontsize=7)
    ax.set_ylabel(scores.attrs["pc2_label"], fontsize=7)
    ax.set_title(title, fontsize=8)
    ax.tick_params(labelsize=6)
    ax.legend(
        title=legend_title,
        bbox_to_anchor=(1.005, 1),
        loc="upper left",
        frameon=False,
        fontsize=5.6,
        title_fontsize=6,
        borderaxespad=0,
    )
    sns.despine(ax=ax)
    return save_exact(fig, stem)


def gate4_heatmaps(
    gene: pd.DataFrame,
    metadata: pd.DataFrame,
    qc: pd.DataFrame,
    top_genes: list[str],
) -> tuple[Path, Path]:
    correlation = gene.loc[top_genes].corr(method="pearson")
    condensed = squareform((1 - correlation.to_numpy()).clip(min=0), checks=False)
    order = leaves_list(linkage(condensed, method="average"))
    ordered = correlation.index[order]
    ordered_corr = correlation.loc[ordered, ordered]
    label_mask = [index % 5 == 0 for index in range(len(ordered))]
    labels = [sample if show else "" for sample, show in zip(ordered, label_mask)]

    fig, ax = plt.subplots(figsize=(164 * MM, 125 * MM), constrained_layout=True)
    sns.heatmap(
        ordered_corr,
        cmap="vlag",
        vmin=0.3,
        vmax=1.0,
        square=True,
        xticklabels=labels,
        yticklabels=labels,
        ax=ax,
        cbar_kws={"label": "Pearson correlation", "shrink": 0.78},
    )
    ax.set_xticklabels(ax.get_xticklabels(), fontsize=5.0, rotation=90)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=5.0, rotation=0)
    ax.set_title("Hierarchically clustered sample-correlation matrix", fontsize=7.5)
    ax.collections[0].colorbar.ax.tick_params(labelsize=5.2)
    ax.collections[0].colorbar.set_label("Pearson correlation", fontsize=6)
    f_path = save_exact(fig, "S04_F_sample_correlation_heatmap_finalsize")

    metric_matrix = qc.set_index("sample_id")[
        ["raw_median_robust_z", "raw_iqr_robust_z", "correlation_robust_z"]
    ].T
    values = qc.set_index("sample_id").pc10_standardized_squared_distance.astype(float)
    center = np.nanmedian(values)
    mad = np.nanmedian(np.abs(values - center))
    scale = 1.4826 * mad if mad > 0 else np.nanstd(values, ddof=1)
    metric_matrix.loc["pc_distance_robust_z"] = ((values - center) / scale).reindex(
        metric_matrix.columns
    )
    labels = [sample if index % 5 == 0 else "" for index, sample in enumerate(metric_matrix.columns)]
    fig, ax = plt.subplots(figsize=(164 * MM, 55 * MM), constrained_layout=True)
    sns.heatmap(
        metric_matrix,
        cmap="vlag",
        center=0,
        vmin=-4,
        vmax=4,
        xticklabels=labels,
        yticklabels=True,
        ax=ax,
        cbar_kws={"label": "Robust z score", "shrink": 0.78},
    )
    ax.set_xticklabels(ax.get_xticklabels(), fontsize=5.0, rotation=90)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=5.6, rotation=0)
    ax.set_xlabel("Sample (every fifth identifier shown)", fontsize=6)
    ax.set_ylabel("QC metric", fontsize=6)
    ax.set_title("Pre-specified sample-level QC metrics", fontsize=7.2)
    ax.collections[0].colorbar.ax.tick_params(labelsize=5.2)
    ax.collections[0].colorbar.set_label("Robust z score", fontsize=6)
    g_path = save_exact(fig, "S04_G_qc_metric_heatmap_finalsize")
    return f_path, g_path


def make_gate4() -> list[Path]:
    result_dir = ROOT / "results" / "gate4"
    metadata = pd.read_csv(
        result_dir / "emtab7264_four_modal_core_sample_map.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    metadata[GRADE_COL] = pd.Categorical(metadata[GRADE_COL], categories=GRADE_ORDER, ordered=True)
    raw = pd.read_csv(result_dir / "emtab7264_raw_sampled_log2_intensity.tsv.gz", sep="\t").drop(
        columns=["probe_index"]
    )
    gene = pd.read_csv(result_dir / "emtab7264_rma_unambiguous_gene_matrix.tsv.gz", sep="\t").set_index(
        "gene_symbol"
    )
    scores = pd.read_csv(result_dir / "emtab7264_pca_scores.tsv", sep="\t")
    variance = pd.read_csv(result_dir / "emtab7264_pca_explained_variance.tsv", sep="\t")
    scores.attrs["pc1_label"] = f"PC1 ({100 * variance.explained_variance_ratio.iloc[0]:.1f}%)"
    scores.attrs["pc2_label"] = f"PC2 ({100 * variance.explained_variance_ratio.iloc[1]:.1f}%)"
    qc = pd.read_csv(result_dir / "emtab7264_sample_qc.tsv", sep="\t")
    top_genes = pd.read_csv(result_dir / "emtab7264_top2000_variable_genes.tsv", sep="\t").gene_symbol.tolist()
    if gene.shape != (26013, 102) or len(metadata) != 102 or scores.shape[0] != 102:
        raise RuntimeError("Frozen Gate 4 dimensions changed")

    sns.set_theme(style="ticks", context="paper", font_scale=1.0)
    paths = [
        gate4_boxplot(
            raw,
            metadata,
            "Sampled raw log2 intensity",
            "Raw probe-intensity distributions before RMA",
            "S04_A_raw_intensity_boxplot_finalsize",
        ),
        gate4_boxplot(
            gene,
            metadata,
            "RMA log2 expression",
            "Post-RMA gene-expression distributions",
            "S04_B_post_RMA_boxplot_finalsize",
        ),
        gate4_density(gene, metadata),
    ]
    paths.append(
        gate4_pca(
            scores,
            GRADE_COL,
            GRADE_COLORS,
            "PCA of 2,000 label-blind variable genes",
            "S04_D_pca_histology_grade_finalsize",
            GRADE_ORDER,
            "Histology/grade",
            85,
        )
    )
    centers = sorted(scores.center.astype(str).unique())
    center_palette = sns.color_palette("tab10", 10)
    center_colors = {center: center_palette[index % len(center_palette)] for index, center in enumerate(centers)}
    paths.append(
        gate4_pca(
            scores,
            "center",
            center_colors,
            "PCA colored by collection-center prefix",
            "S04_E_pca_center_finalsize",
            centers,
            "Center",
            75,
        )
    )
    f_path, g_path = gate4_heatmaps(gene, metadata, qc, top_genes)
    paths.extend([f_path, g_path])
    development = scores.loc[scores.development_endpoint.astype(str).str.lower().eq("true")].copy()
    development.attrs.update(scores.attrs)
    paths.append(
        gate4_pca(
            development,
            GRADE_COL,
            GRADE_COLORS,
            "Core-cohort PCA coordinates restricted to G2/G3",
            "S04_H_pca_development_G2_G3_finalsize",
            ["G2", "G3"],
            "Grade",
            85,
        )
    )
    return paths


def make_gate5() -> list[Path]:
    result_dir = ROOT / "results" / "gate5_full_benchmark"
    registry = pd.read_csv(ROOT / "config" / "gate5_113_workflow_registry.tsv", sep="\t")
    performance = pd.read_csv(result_dir / "gate5_113_workflow_performance_with_ci.tsv", sep="\t").sort_values(
        "rank"
    )
    predictions = pd.read_csv(result_dir / "gate5_113_outer_predictions.tsv.gz", sep="\t")
    if performance.shape[0] != 113 or registry.shape[0] != 113:
        raise RuntimeError("The frozen 113-workflow registry or performance table changed")
    label_map = registry.set_index("workflow_id").reference_equivalent_label.to_dict()
    predictions["outer_repeat"] = predictions.outer_split_id.str.extract(r"R(\d+)_", expand=False).astype(int)
    repeat_rows = []
    for (workflow_id, repeat), group in predictions.groupby(["workflow_id", "outer_repeat"]):
        value = (
            roc_auc_score(group.outcome_G3, group.calibrated_probability_G3)
            if group.sample_id.nunique() == 56 and len(group) == 56
            else np.nan
        )
        repeat_rows.append({"workflow_id": workflow_id, "outer_repeat": repeat, "repeat_auc": value})
    repeat = pd.DataFrame(repeat_rows).pivot(index="workflow_id", columns="outer_repeat", values="repeat_auc")
    repeat = repeat.reindex(index=performance.workflow_id, columns=range(1, 21))
    display_labels = [label_map[value] for value in repeat.index]

    sns.set_theme(style="white", context="paper")
    fig, ax = plt.subplots(figsize=(164 * MM, 210 * MM), constrained_layout=True)
    cmap = sns.color_palette("RdYlBu_r", as_cmap=True)
    cmap.set_bad("#D9D9D9")
    sns.heatmap(
        repeat,
        ax=ax,
        cmap=cmap,
        vmin=0,
        vmax=1,
        center=0.5,
        yticklabels=display_labels,
        xticklabels=[f"R{value:02d}" for value in range(1, 21)],
        cbar_kws={"label": "Repeated-OOF AUROC", "shrink": 0.72},
    )
    ax.set_xlabel("Outer repeat", fontsize=6.5)
    ax.set_ylabel("Pre-registered workflow (ranked by patient-level AUROC)", fontsize=6.5)
    ax.tick_params(axis="y", labelsize=4.8, length=0)
    ax.tick_params(axis="x", labelsize=5.4, rotation=0)
    ax.collections[0].colorbar.ax.tick_params(labelsize=5.4)
    ax.collections[0].colorbar.set_label("Repeated-OOF AUROC", fontsize=6)
    paths = [save_exact(fig, "S05_A_113_workflow_repeat_AUROC_finalsize")]

    plot_frame = performance.sort_values("rank", ascending=False).copy()
    y = np.arange(len(plot_frame))
    fig, ax = plt.subplots(figsize=(80 * MM, 205 * MM), constrained_layout=True)
    errors = np.vstack([plot_frame.auc - plot_frame.auc_ci_low, plot_frame.auc_ci_high - plot_frame.auc])
    colors = np.where(plot_frame.successful_outer_folds < 100, "#B2182B", "#4D4D4D")
    ax.errorbar(
        plot_frame.auc,
        y,
        xerr=errors,
        fmt="none",
        ecolor="#BDBDBD",
        elinewidth=0.55,
        capsize=1.1,
    )
    ax.scatter(plot_frame.auc, y, c=colors, s=7, zorder=3)
    ax.axvline(0.5, color="#737373", linestyle="--", linewidth=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(plot_frame.reference_equivalent_label, fontsize=4.7)
    ax.set_xlim(0.3, 1.0)
    ax.set_xlabel("Repeated-OOF AUROC (95% CI)", fontsize=5.8)
    ax.set_ylabel("Workflow", fontsize=5.8)
    ax.tick_params(axis="x", labelsize=5.2)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.4)
    paths.append(save_exact(fig, "S05_B_113_workflow_AUROC_dotplot_finalsize"))

    feature_frame = performance.sort_values("rank", ascending=False)
    fig, ax = plt.subplots(figsize=(80 * MM, 205 * MM), constrained_layout=True)
    ax.barh(
        np.arange(len(feature_frame)),
        feature_frame.mean_final_feature_count,
        color="#6BAED6",
        edgecolor="none",
    )
    ax.set_yticks(np.arange(len(feature_frame)))
    ax.set_yticklabels(feature_frame.reference_equivalent_label, fontsize=4.7)
    ax.set_xlabel("Mean selected-gene count", fontsize=5.8)
    ax.set_ylabel("Workflow (same AUROC order)", fontsize=5.8)
    ax.tick_params(axis="x", labelsize=5.2)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.4)
    paths.append(save_exact(fig, "S05_C_113_workflow_feature_count_finalsize"))
    return paths


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    matplotlib.rcParams.update(
        {
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.family": "Arial",
            "axes.linewidth": 0.6,
        }
    )
    paths = make_gate4() + make_gate5()
    audit = pd.DataFrame(
        [
            {
                "file": str(path.relative_to(ROOT)),
                "sha256": sha256(path),
                "file_size_bytes": path.stat().st_size,
            }
            for path in paths
        ]
    )
    audit.to_csv(AUDIT, sep="\t", index=False)
    summary = {
        "panels_reexported": len(paths),
        "gate4_panels": 8,
        "gate5_panels": 3,
        "all_outputs_written": bool(all(path.exists() and path.stat().st_size > 0 for path in paths)),
        "engineering_audit_deferred_to_wave28_lock_builder": True,
    }
    (AUDIT.parent / "wave28_python_reexport_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    if not summary["all_outputs_written"]:
        raise RuntimeError(summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
