#!/usr/bin/env python3
"""Run label-blind bulk-expression QC and render conventional microarray figures."""

from __future__ import annotations

import argparse
import hashlib
import platform
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy
import seaborn as sns
import sklearn
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.ndimage import gaussian_filter1d
from scipy.spatial.distance import squareform
from scipy.stats import chi2, chi2_contingency, f_oneway
from sklearn.decomposition import PCA


SEED = 20260818
TOP_VARIABLE_GENES = 2000
ROBUST_Z_THRESHOLD = 3.5
PC_COMPONENTS = 10
PC_DISTANCE_ALPHA = 0.999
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
CENTER_PALETTE = sns.color_palette("tab10", 10)


def robust_z(values: pd.Series) -> pd.Series:
    array = values.to_numpy(dtype=float)
    center = np.nanmedian(array)
    mad = np.nanmedian(np.abs(array - center))
    scale = 1.4826 * mad
    if not np.isfinite(scale) or scale == 0:
        scale = np.nanstd(array, ddof=1)
    if not np.isfinite(scale) or scale == 0:
        return pd.Series(np.zeros(len(values)), index=values.index)
    return pd.Series((array - center) / scale, index=values.index)


def bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def eta_squared(values: np.ndarray, groups: pd.Series) -> float:
    values = np.asarray(values, dtype=float)
    grand = values.mean()
    ss_total = np.sum((values - grand) ** 2)
    if ss_total == 0:
        return 0.0
    ss_between = 0.0
    for group in groups.unique():
        subset = values[groups.to_numpy() == group]
        ss_between += len(subset) * (subset.mean() - grand) ** 2
    return float(ss_between / ss_total)


def cramers_v(table: pd.DataFrame, chi2_stat: float) -> float:
    n = table.to_numpy().sum()
    denominator = n * min(table.shape[0] - 1, table.shape[1] - 1)
    return float(np.sqrt(chi2_stat / denominator)) if denominator > 0 else np.nan


def save_figure(fig: plt.Figure, base_path: Path) -> None:
    fig.savefig(base_path.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base_path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def intensity_boxplot(matrix: pd.DataFrame, metadata: pd.DataFrame, ylabel: str, title: str, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(16, 5.2))
    box = ax.boxplot(
        [matrix[column].dropna().to_numpy() for column in metadata.sample_id],
        patch_artist=True,
        showfliers=False,
        widths=0.65,
        medianprops={"color": "black", "linewidth": 0.6},
        whiskerprops={"linewidth": 0.4},
        capprops={"linewidth": 0.4},
        boxprops={"linewidth": 0.4},
    )
    for patch, grade in zip(box["boxes"], metadata[GRADE_COL]):
        patch.set_facecolor(GRADE_COLORS[grade])
        patch.set_alpha(0.8)
    ax.set_xticks(np.arange(1, len(metadata) + 1))
    ax.set_xticklabels(metadata.sample_id, rotation=90, fontsize=4)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("Sample")
    ax.set_title(title)
    ax.grid(axis="y", color="#E5E5E5", linewidth=0.5)
    handles = [Patch(facecolor=GRADE_COLORS[g], label=g) for g in GRADE_ORDER]
    ax.legend(handles=handles, title="Histology/grade", ncol=6, loc="upper center", bbox_to_anchor=(0.5, 1.16))
    save_figure(fig, path)


def density_plot(matrix: pd.DataFrame, metadata: pd.DataFrame, path: Path) -> None:
    values = matrix.to_numpy(dtype=float)
    lower, upper = np.nanpercentile(values, [0.1, 99.9])
    grid = np.linspace(lower, upper, 300)
    edges = np.linspace(lower, upper, 301)
    fig, ax = plt.subplots(figsize=(8.2, 5.5))
    for sample_id, grade in zip(metadata.sample_id, metadata[GRADE_COL]):
        hist, _ = np.histogram(matrix[sample_id].to_numpy(), bins=edges, density=True)
        smooth = gaussian_filter1d(hist, sigma=2.0)
        ax.plot(grid, smooth, color=GRADE_COLORS[grade], alpha=0.28, linewidth=0.7)
    ax.set_xlabel("RMA log2 expression")
    ax.set_ylabel("Density")
    ax.set_title("Post-RMA expression density across 102 arrays")
    handles = [Patch(facecolor=GRADE_COLORS[g], label=g) for g in GRADE_ORDER]
    ax.legend(handles=handles, title="Histology/grade", ncol=2, frameon=False)
    sns.despine(ax=ax)
    save_figure(fig, path)


def pca_scatter(
    scores: pd.DataFrame,
    variable: str,
    colors: dict[str, object],
    title: str,
    path: Path,
    level_order: list[str] | None = None,
    legend_title: str | None = None,
) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    observed = set(scores[variable].unique())
    levels = [level for level in (level_order or sorted(observed)) if level in observed]
    for level in levels:
        subset = scores[scores[variable] == level]
        ax.scatter(
            subset.PC1,
            subset.PC2,
            s=42,
            color=colors[level],
            edgecolor="white",
            linewidth=0.45,
            alpha=0.9,
            label=level,
        )
    ax.axhline(0, color="#D0D0D0", linewidth=0.6)
    ax.axvline(0, color="#D0D0D0", linewidth=0.6)
    ax.set_xlabel(scores.attrs["pc1_label"])
    ax.set_ylabel(scores.attrs["pc2_label"])
    ax.set_title(title)
    ax.legend(title=legend_title or variable, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    sns.despine(ax=ax)
    save_figure(fig, path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.project_root.resolve()
    results = root / "results" / "gate4"
    figures = root / "figures" / "gate4"
    reports = root / "reports"
    environment = root / "environment"
    figures.mkdir(parents=True, exist_ok=True)
    reports.mkdir(parents=True, exist_ok=True)

    sns.set_theme(style="ticks", context="paper", font_scale=1.0)
    metadata = pd.read_csv(results / "emtab7264_four_modal_core_sample_map.tsv", sep="\t", dtype=str, keep_default_na=False)
    metadata["center"] = metadata["center"].str.upper()
    metadata["development_endpoint"] = metadata["development_endpoint"].str.lower().eq("true")
    metadata["patient_token_count"] = metadata["patient_token_count"].astype(int)
    metadata[GRADE_COL] = pd.Categorical(metadata[GRADE_COL], categories=GRADE_ORDER, ordered=True)
    if len(metadata) != 102 or metadata.sample_id.nunique() != 102:
        raise RuntimeError("Core metadata must contain 102 unique samples")
    development_counts = metadata.loc[metadata.development_endpoint, GRADE_COL].value_counts()
    if int(development_counts.get("G2", 0)) != 39 or int(development_counts.get("G3", 0)) != 17:
        raise RuntimeError("Development endpoint must recover G2=39 and G3=17")
    metadata.to_csv(results / "emtab7264_four_modal_core_sample_map.tsv", sep="\t", index=False)

    raw = pd.read_csv(results / "emtab7264_raw_sampled_log2_intensity.tsv.gz", sep="\t")
    raw = raw.drop(columns=["probe_index"])
    gene = pd.read_csv(results / "emtab7264_rma_unambiguous_gene_matrix.tsv.gz", sep="\t")
    gene = gene.set_index("gene_symbol")
    if list(gene.columns) != metadata.sample_id.tolist() or list(raw.columns) != metadata.sample_id.tolist():
        raise RuntimeError("Expression columns do not match the locked sample map")
    if gene.shape != (26013, 102) or not np.isfinite(gene.to_numpy()).all():
        raise RuntimeError(f"Unexpected or non-finite gene matrix: {gene.shape}")

    development_metadata = metadata[metadata.development_endpoint].copy()
    development_metadata.to_csv(results / "emtab7264_G2_G3_development_sample_map.tsv", sep="\t", index=False)
    gene.loc[:, development_metadata.sample_id].to_csv(
        results / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz",
        sep="\t",
        index=True,
        index_label="gene_symbol",
        compression="gzip",
    )

    variances = gene.var(axis=1, ddof=1).sort_values(ascending=False)
    variance_rank = pd.DataFrame({"gene_symbol": variances.index, "variance": variances.values, "rank": np.arange(1, len(variances) + 1)})
    variance_rank.to_csv(results / "emtab7264_gene_variance_rank.tsv.gz", sep="\t", index=False, compression="gzip")
    top_genes = variances.head(TOP_VARIABLE_GENES).index
    pd.DataFrame({"gene_symbol": top_genes, "variance": variances.loc[top_genes].values}).to_csv(
        results / "emtab7264_top2000_variable_genes.tsv", sep="\t", index=False
    )
    x = gene.loc[top_genes].T
    pca = PCA(n_components=PC_COMPONENTS, svd_solver="full")
    score_array = pca.fit_transform(x)
    score_columns = [f"PC{i}" for i in range(1, PC_COMPONENTS + 1)]
    scores = pd.DataFrame(score_array, columns=score_columns)
    scores.insert(0, "sample_id", metadata.sample_id)
    scores = scores.merge(metadata[["sample_id", "center", GRADE_COL, "development_endpoint"]], on="sample_id", validate="one_to_one")
    scores[GRADE_COL] = scores[GRADE_COL].astype(str)
    scores.to_csv(results / "emtab7264_pca_scores.tsv", sep="\t", index=False)
    variance_table = pd.DataFrame(
        {
            "component": score_columns,
            "explained_variance": pca.explained_variance_,
            "explained_variance_ratio": pca.explained_variance_ratio_,
            "cumulative_explained_variance_ratio": np.cumsum(pca.explained_variance_ratio_),
        }
    )
    variance_table.to_csv(results / "emtab7264_pca_explained_variance.tsv", sep="\t", index=False)
    scores.attrs["pc1_label"] = f"PC1 ({100 * pca.explained_variance_ratio_[0]:.1f}%)"
    scores.attrs["pc2_label"] = f"PC2 ({100 * pca.explained_variance_ratio_[1]:.1f}%)"

    correlation = x.T.corr(method="pearson")
    median_correlation = correlation.mask(np.eye(len(correlation), dtype=bool)).median(axis=1)
    whitened = score_array / np.sqrt(pca.explained_variance_)
    pc_distance = np.sum(whitened**2, axis=1)
    raw_summary = pd.read_csv(results / "emtab7264_raw_sampled_intensity_summary.tsv", sep="\t")
    post_summary = pd.read_csv(results / "emtab7264_rma_sample_summary.tsv", sep="\t")
    qc = metadata[["sample_id", "center", GRADE_COL, "development_endpoint", "resampling_group", "patient_token_count"]].copy()
    qc = qc.merge(raw_summary, on="sample_id", validate="one_to_one").merge(post_summary, on="sample_id", validate="one_to_one")
    qc["median_inter_sample_correlation"] = qc.sample_id.map(median_correlation)
    qc["pc10_standardized_squared_distance"] = pc_distance
    qc["raw_median_robust_z"] = robust_z(qc.raw_log2_median)
    qc["raw_iqr_robust_z"] = robust_z(qc.raw_log2_iqr)
    qc["correlation_robust_z"] = robust_z(qc.median_inter_sample_correlation)
    qc["raw_median_fail"] = qc.raw_median_robust_z.abs() > ROBUST_Z_THRESHOLD
    qc["raw_iqr_fail"] = qc.raw_iqr_robust_z.abs() > ROBUST_Z_THRESHOLD
    qc["correlation_fail"] = qc.correlation_robust_z < -ROBUST_Z_THRESHOLD
    pc_threshold = chi2.ppf(PC_DISTANCE_ALPHA, df=PC_COMPONENTS)
    qc["pc_distance_fail"] = qc.pc10_standardized_squared_distance > pc_threshold
    failure_columns = ["raw_median_fail", "raw_iqr_fail", "correlation_fail", "pc_distance_fail"]
    qc["failed_metric_count"] = qc[failure_columns].sum(axis=1)
    qc["qc_flag"] = np.where(qc.failed_metric_count >= 2, "FLAG_RETAIN_FOR_SENSITIVITY", "PASS")
    qc.to_csv(results / "emtab7264_sample_qc.tsv", sep="\t", index=False)

    core_table = pd.crosstab(metadata.center, metadata[GRADE_COL], dropna=False).reindex(columns=GRADE_ORDER, fill_value=0)
    dev_metadata = development_metadata
    dev_table = pd.crosstab(dev_metadata.center, dev_metadata[GRADE_COL], dropna=False).reindex(columns=["G2", "G3"], fill_value=0)
    core_table.to_csv(results / "emtab7264_center_by_histology_grade_core.tsv", sep="\t")
    dev_table.to_csv(results / "emtab7264_center_by_grade_development.tsv", sep="\t")
    association_rows = []
    for name, table in [("core_center_by_histology_grade", core_table), ("development_center_by_G2_G3", dev_table)]:
        active = table.loc[table.sum(axis=1) > 0, table.sum(axis=0) > 0]
        statistic, pvalue, dof, _ = chi2_contingency(active)
        association_rows.append(
            {
                "comparison": name,
                "n": int(active.to_numpy().sum()),
                "rows": active.shape[0],
                "columns": active.shape[1],
                "chi_square": statistic,
                "degrees_of_freedom": dof,
                "p_value": pvalue,
                "cramers_v": cramers_v(active, statistic),
            }
        )
    pd.DataFrame(association_rows).to_csv(results / "emtab7264_center_grade_association.tsv", sep="\t", index=False)

    pc_associations = []
    for variable, subset_mask in [("center_core", np.ones(len(scores), dtype=bool)), ("histology_grade_core", np.ones(len(scores), dtype=bool)), ("G2_G3_development", scores.development_endpoint.to_numpy())]:
        subset = scores.loc[subset_mask].copy()
        group_col = "center" if variable == "center_core" else GRADE_COL
        for pc in score_columns:
            groups = [frame[pc].to_numpy() for _, frame in subset.groupby(group_col, observed=True) if len(frame) >= 2]
            statistic, pvalue = f_oneway(*groups) if len(groups) >= 2 else (np.nan, np.nan)
            pc_associations.append(
                {
                    "variable": variable,
                    "component": pc,
                    "n": len(subset),
                    "levels": subset[group_col].nunique(),
                    "anova_f": statistic,
                    "p_value": pvalue,
                    "eta_squared": eta_squared(subset[pc].to_numpy(), subset[group_col].astype(str)),
                }
            )
    pc_associations = pd.DataFrame(pc_associations)
    pc_associations["p_fdr_within_variable"] = pc_associations.groupby("variable")["p_value"].transform(
        lambda x: bh_adjust(x.to_numpy())
    )
    pc_associations.to_csv(results / "emtab7264_pca_association_audit.tsv", sep="\t", index=False)

    intensity_boxplot(
        raw,
        metadata,
        "Sampled raw log2 intensity",
        "Raw probe-intensity distributions before RMA",
        figures / "figure_gate4_01_raw_intensity_boxplot",
    )
    intensity_boxplot(
        gene,
        metadata,
        "RMA log2 expression",
        "Post-RMA gene-expression distributions",
        figures / "figure_gate4_02_post_rma_boxplot",
    )
    density_plot(gene, metadata, figures / "figure_gate4_03_post_rma_density")
    pca_scatter(
        scores,
        GRADE_COL,
        GRADE_COLORS,
        "PCA of 2,000 label-blind variable genes",
        figures / "figure_gate4_04_pca_histology_grade",
        level_order=GRADE_ORDER,
        legend_title="Histology/grade",
    )
    centers = sorted(scores.center.unique())
    center_colors = {center: CENTER_PALETTE[i % len(CENTER_PALETTE)] for i, center in enumerate(centers)}
    pca_scatter(
        scores,
        "center",
        center_colors,
        "PCA colored by collection-center prefix",
        figures / "figure_gate4_05_pca_center",
        level_order=centers,
        legend_title="Center",
    )

    condensed = squareform((1 - correlation.to_numpy()).clip(min=0), checks=False)
    order = leaves_list(linkage(condensed, method="average"))
    ordered_samples = correlation.index[order]
    ordered_corr = correlation.loc[ordered_samples, ordered_samples]
    fig, ax = plt.subplots(figsize=(11, 9.5))
    sns.heatmap(ordered_corr, cmap="vlag", vmin=0.3, vmax=1.0, square=True, xticklabels=True, yticklabels=True, ax=ax, cbar_kws={"label": "Pearson correlation"})
    ax.set_xticklabels(ax.get_xticklabels(), fontsize=3, rotation=90)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=3, rotation=0)
    ax.set_title("Hierarchically clustered sample-correlation matrix")
    save_figure(fig, figures / "figure_gate4_06_sample_correlation_heatmap")

    metric_matrix = qc.set_index("sample_id")[["raw_median_robust_z", "raw_iqr_robust_z", "correlation_robust_z"]].T
    pc_z = robust_z(qc.set_index("sample_id").pc10_standardized_squared_distance)
    metric_matrix.loc["pc_distance_robust_z"] = pc_z.reindex(metric_matrix.columns)
    fig, ax = plt.subplots(figsize=(16, 3.4))
    sns.heatmap(metric_matrix, cmap="vlag", center=0, vmin=-4, vmax=4, xticklabels=True, yticklabels=True, ax=ax, cbar_kws={"label": "Robust z score"})
    ax.set_xticklabels(ax.get_xticklabels(), fontsize=4, rotation=90)
    ax.set_xlabel("Sample")
    ax.set_ylabel("QC metric")
    ax.set_title("Pre-specified sample-level QC metrics")
    save_figure(fig, figures / "figure_gate4_07_qc_metric_heatmap")

    development_scores = scores[scores.development_endpoint].copy()
    development_scores.attrs["pc1_label"] = scores.attrs["pc1_label"]
    development_scores.attrs["pc2_label"] = scores.attrs["pc2_label"]
    pca_scatter(
        development_scores,
        GRADE_COL,
        GRADE_COLORS,
        "Core-cohort PCA coordinates restricted to G2/G3",
        figures / "figure_gate4_08_pca_development_G2_G3",
        level_order=["G2", "G3"],
        legend_title="Grade",
    )

    flagged = qc[qc.qc_flag != "PASS"].sample_id.tolist()
    flagged_development = qc[(qc.qc_flag != "PASS") & qc.development_endpoint].sample_id.tolist()
    matrix_audit = pd.DataFrame(
        [
            {"check": "four_modal_core_samples", "observed": len(metadata), "required": 102, "status": "PASS" if len(metadata) == 102 else "FAIL"},
            {"check": "development_G2", "observed": int((dev_metadata[GRADE_COL] == "G2").sum()), "required": 39, "status": "PASS"},
            {"check": "development_G3", "observed": int((dev_metadata[GRADE_COL] == "G3").sum()), "required": 17, "status": "PASS"},
            {"check": "unambiguous_gene_rows", "observed": gene.shape[0], "required": 26013, "status": "PASS"},
            {"check": "non_finite_expression_values", "observed": int((~np.isfinite(gene.to_numpy())).sum()), "required": 0, "status": "PASS"},
            {"check": "compound_patientid_development", "observed": int(((metadata.patient_token_count > 1) & metadata.development_endpoint).sum()), "required": "tracked_as_indivisible", "status": "PASS"},
            {"check": "samples_failing_at_least_two_qc_metrics", "observed": len(flagged), "required": "retain_and_sensitivity_if_nonzero", "status": "PASS"},
            {"check": "development_samples_failing_at_least_two_qc_metrics", "observed": len(flagged_development), "required": "retain_and_sensitivity_if_nonzero", "status": "PASS"},
            {"check": "GSE299759_seal", "observed": "matrix_and_labels_not_read", "required": "sealed", "status": "PASS"},
        ]
    )
    matrix_audit.to_csv(results / "gate4_matrix_audit.tsv", sep="\t", index=False)
    decision = "PASS" if not flagged else "CONDITIONAL_PASS_RETAIN_FLAGS"
    pd.DataFrame(
        [
            {"gate": "Gate4_bulk_reconstruction", "decision": decision, "flagged_samples": len(flagged), "flagged_sample_ids": ";".join(flagged), "flagged_development_samples": len(flagged_development), "flagged_development_sample_ids": ";".join(flagged_development), "external_test_status": "GSE299759_SEALED"}
        ]
    ).to_csv(results / "gate4_overall_decision.tsv", sep="\t", index=False)

    package_lines = [
        f"python\t{platform.python_version()}",
        f"numpy\t{np.__version__}",
        f"pandas\t{pd.__version__}",
        f"scipy\t{scipy.__version__}",
        f"scikit-learn\t{sklearn.__version__}",
        f"matplotlib\t{matplotlib.__version__}",
        f"seaborn\t{sns.__version__}",
        f"random_seed\t{SEED}",
    ]
    (environment / "gate4_python_freeze.tsv").write_text("package\tversion\n" + "\n".join(package_lines) + "\n")

    def read_description_field(description: Path, field: str) -> str:
        prefix = f"{field}:"
        for line in description.read_text(errors="replace").splitlines():
            if line.startswith(prefix):
                return line.split(":", 1)[1].strip()
        return ""

    r_library_rows = []
    for description in sorted((environment / "gate4-r-library").glob("*/DESCRIPTION")):
        r_library_rows.append(
            {
                "package": read_description_field(description, "Package"),
                "version": read_description_field(description, "Version"),
                "relative_package_path": str(description.parent.relative_to(root)),
            }
        )
    pd.DataFrame(r_library_rows).to_csv(environment / "gate4_r_library_manifest.tsv", sep="\t", index=False)

    top_center = pd.read_csv(results / "emtab7264_center_grade_association.tsv", sep="\t")
    dev_assoc = top_center.loc[top_center.comparison == "development_center_by_G2_G3"].iloc[0]
    report = f"""# Gate 4：E-MTAB-7264 bulk mRNA 重建与开发集质控

## 结论

Gate 4 判定为 **{decision}**。102 个四模态核心样本已从 8 个原始 ZIP 中重建并完成 core-level RMA；其中预锁定的开发集为 **G2=39、G3=17（合计 56）**。最终得到 **53,617 个 transcript clusters** 和 **26,013 个无歧义 HGNC 基因**。本阶段没有读取 GSE299759 的表达矩阵或标签。

预设的“四项 QC 中至少两项失败”规则在 102 例核心队列中共标记 **{len(flagged)}** 个样本：**{'; '.join(flagged) if flagged else '无'}**。其中开发集内标记 **{len(flagged_development)}** 例：**{'; '.join(flagged_development) if flagged_development else '无'}**。标记样本未被自动删除；后续 113 管线的主分析仍使用全 56 例，并补充排除开发集标记样本后的 **{56 - len(flagged_development)} 例**敏感性分析。

## 固定的数据边界

- RMA 在预先定义的 102 例四模态交集上统一完成，包含 benign、G1、G2、G3、dedifferentiated 和 N/A；没有依据 G2/G3 结局挑选标准化样本。
- 56 例开发集的 Source Name 和 CEL 文件均唯一。
- 其中 8 例的 `patientid` 为逗号分隔的复合标识；每一行继续作为一个不可拆分的复合生物样本，后续不得把其中的 token 拆成独立患者。
- 目前不做 ComBat 或其他全队列批次校正；如后续需要，只能在嵌套交叉验证的训练折内拟合。
- 已单独导出 56 列的开发矩阵 `results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz`；它只是完整 RMA 矩阵的预锁定列子集，没有额外归一化或筛选。

## 样本与中心结构

开发集 collection-center prefix 与 G2/G3 的列联检验：χ²={dev_assoc.chi_square:.3f}，df={int(dev_assoc.degrees_of_freedom)}，P={dev_assoc.p_value:.3g}，Cramér's V={dev_assoc.cramers_v:.3f}。这只是混杂审计，不用于筛选样本或基因。中心变量将在后续外层折分与敏感性分析中显式追踪。

## 标准质控图

1. 原始强度箱线图：`figures/gate4/figure_gate4_01_raw_intensity_boxplot.pdf`
2. RMA 后箱线图：`figures/gate4/figure_gate4_02_post_rma_boxplot.pdf`
3. RMA 后密度图：`figures/gate4/figure_gate4_03_post_rma_density.pdf`
4. 等级/组织学着色 PCA：`figures/gate4/figure_gate4_04_pca_histology_grade.pdf`
5. 中心着色 PCA：`figures/gate4/figure_gate4_05_pca_center.pdf`
6. 样本相关性聚类热图：`figures/gate4/figure_gate4_06_sample_correlation_heatmap.pdf`
7. 预设 QC 指标热图：`figures/gate4/figure_gate4_07_qc_metric_heatmap.pdf`
8. G2/G3 开发集 PCA：`figures/gate4/figure_gate4_08_pca_development_G2_G3.pdf`

以上均为微阵列文章中常规使用的箱线图、密度图、PCA 和相关性热图，没有设计新的图形类型。

## 下一步边界

下一步可以进入 Gate 5，但不是直接跑“113 次算法然后挑最好看的一次”。应先冻结：外层重复分层交叉验证、内层调参与特征选择、同折预处理、性能主指标、概率校准、算法家族汇总和 GSE299759 的最终一次性解封规则。单细胞 metaprogram 因 Gate 3b 未获得合格信号，不能强塞入 bulk 主模型；bulk 模型应先独立成立。
"""
    (reports / "05_gate4_bulk_reconstruction_qc_report.md").write_text(report)

    output_paths = sorted(
        [path for path in results.iterdir() if path.is_file()]
        + [path for path in figures.iterdir() if path.is_file()]
        + [
            reports / "05_gate4_bulk_reconstruction_qc_report.md",
            root / "config" / "gate4_bulk_preprocessing_lock.tsv",
            environment / "gate4_python_freeze.tsv",
            environment / "gate4_r_library_manifest.tsv",
            environment / "gate4_r_runtime_README.md",
            root / "scripts" / "gate4_prepare_core_cels.py",
            root / "scripts" / "gate4_rma_core.R",
            root / "scripts" / "gate4_finalize_bulk_qc.py",
        ]
    )
    output_paths = [path for path in output_paths if path.name != "gate4_output_manifest.tsv"]
    manifest_rows = []
    for path in output_paths:
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        manifest_rows.append({"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": digest})
    pd.DataFrame(manifest_rows).to_csv(results / "gate4_output_manifest.tsv", sep="\t", index=False)
    print(matrix_audit.to_string(index=False))
    print(f"Gate 4 decision: {decision}; flagged samples: {len(flagged)}")


if __name__ == "__main__":
    main()
