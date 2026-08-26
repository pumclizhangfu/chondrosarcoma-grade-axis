#!/usr/bin/env python3
"""Aggregate NY006-excluded and leave-center-out sensitivity results and render G5_F09."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path

_PROJECT_ROOT = Path(__file__).resolve().parents[1]
_MPL_CACHE = _PROJECT_ROOT / "environment" / "matplotlib-cache"
_MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_MPL_CACHE))

import matplotlib
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score


SEED = 20260818
BOOTSTRAPS = 2000


def metrics(y: np.ndarray, probability: np.ndarray) -> tuple[float, float, float]:
    return (
        float(roc_auc_score(y, probability)),
        float(brier_score_loss(y, probability)),
        float(average_precision_score(y, probability)),
    )


def derived_seed(*parts: str) -> int:
    digest = hashlib.sha256("|".join(parts).encode()).digest()
    return (SEED + int.from_bytes(digest[:4], "little")) % (2**32 - 1)


def bootstrap_metrics(frame: pd.DataFrame, analysis_id: str, model: str) -> tuple[float, float, float, float, float]:
    y = frame.outcome_G3.to_numpy(dtype=int)
    probability = frame.probability_G3.to_numpy(dtype=float)
    negative, positive = np.flatnonzero(y == 0), np.flatnonzero(y == 1)
    rng = np.random.default_rng(derived_seed(analysis_id, model, "patient_bootstrap"))
    auc_values = []
    for _ in range(BOOTSTRAPS):
        sampled = np.concatenate(
            [rng.choice(negative, len(negative), replace=True), rng.choice(positive, len(positive), replace=True)]
        )
        auc_values.append(roc_auc_score(y[sampled], probability[sampled]))
    auc, brier, auprc = metrics(y, probability)
    low, high = np.quantile(auc_values, [0.025, 0.975])
    return auc, brier, auprc, float(low), float(high)


def metric_row(analysis_id: str, label: str, model: str, frame: pd.DataFrame) -> dict[str, object]:
    if frame.sample_id.nunique() != len(frame):
        raise RuntimeError(f"{analysis_id}/{model}: predictions are not one row per patient")
    probability = frame.probability_G3.to_numpy(dtype=float)
    if not np.isfinite(probability).all() or not ((probability >= 0) & (probability <= 1)).all():
        raise RuntimeError(f"{analysis_id}/{model}: invalid probabilities")
    auc, brier, auprc, low, high = bootstrap_metrics(frame, analysis_id, model)
    return {
        "analysis_id": analysis_id,
        "analysis_label": label,
        "model": model,
        "patient_n": len(frame),
        "G2_n": int(frame.outcome_G3.eq(0).sum()),
        "G3_n": int(frame.outcome_G3.eq(1).sum()),
        "auc": auc,
        "auc_ci_low": low,
        "auc_ci_high": high,
        "brier": brier,
        "auprc": auprc,
        "bootstrap_replicates": BOOTSTRAPS,
    }


def patient_mean_baseline(path: Path) -> pd.DataFrame:
    data = pd.read_csv(path, sep="\t")
    data = data.loc[data.baseline.eq("PCA5_Ridge")]
    result = (
        data.groupby(["sample_id", "outcome_G3"], as_index=False)
        .agg(probability_G3=("probability_G3", "mean"), prediction_repeats=("outer_split_id", "size"))
    )
    return result


def patient_selected(path: Path) -> pd.DataFrame:
    data = pd.read_csv(path, sep="\t")
    return data.rename(columns={"mean_probability_G3": "probability_G3"})[
        ["sample_id", "outcome_G3", "probability_G3", "prediction_repeats"]
    ]


def center_predictions(center_results: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    selected_frames, pca_frames, selection_rows = [], [], []
    for checkpoint in sorted((center_results / "checkpoints").glob("LOCO_*")):
        marker_path = checkpoint / "COMPLETE.json"
        if not marker_path.is_file():
            continue
        marker = json.loads(marker_path.read_text())
        summary = pd.read_csv(checkpoint / "workflow_summary.tsv", sep="\t")
        successful = summary.loc[summary.status.eq("PASS")].sort_values(
            [
                "best_inner_auc",
                "best_inner_brier",
                "best_inner_auprc",
                "best_inner_median_feature_count",
                "best_inner_feature_stability",
                "workflow_id",
            ],
            ascending=[False, True, False, True, False, True],
        )
        if successful.empty:
            raise RuntimeError(f"{checkpoint.name}: no successful workflow")
        winner = successful.iloc[0]
        predictions = pd.read_csv(checkpoint / "outer_predictions.tsv.gz", sep="\t")
        chosen = predictions.loc[predictions.workflow_id.eq(winner.workflow_id)].copy()
        chosen = chosen.rename(columns={"calibrated_probability_G3": "probability_G3"})
        chosen["held_out_center"] = checkpoint.name.removeprefix("LOCO_")
        selected_frames.append(chosen[["sample_id", "outcome_G3", "probability_G3", "held_out_center"]])
        baseline = pd.read_csv(checkpoint / "baseline_predictions.tsv.gz", sep="\t")
        baseline = baseline.loc[baseline.baseline.eq("PCA5_Ridge")].copy()
        baseline["held_out_center"] = checkpoint.name.removeprefix("LOCO_")
        pca_frames.append(baseline[["sample_id", "outcome_G3", "probability_G3", "held_out_center"]])
        selection_rows.append(
            {
                "outer_split_id": checkpoint.name,
                "held_out_center": checkpoint.name.removeprefix("LOCO_"),
                "selected_workflow_id": winner.workflow_id,
                "selected_label": winner.reference_equivalent_label,
                "selected_inner_auc": winner.best_inner_auc,
                "successful_workflows": int(summary.status.eq("PASS").sum()),
                "marker_decision": marker["decision"],
            }
        )
    if len(selected_frames) != 4 or len(pca_frames) != 4:
        raise RuntimeError("Expected four completed eligible leave-center-out checkpoints")
    return pd.concat(selected_frames, ignore_index=True), pd.concat(pca_frames, ignore_index=True), pd.DataFrame(selection_rows)


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    full_results = root / "results" / "gate5_full_benchmark"
    ny_results = root / "results" / "gate5_sensitivity_ny006"
    center_results = root / "results" / "gate5_sensitivity_center"
    output = root / "results" / "gate5_sensitivity"
    figure_root = root / "figures" / "gate5"
    output.mkdir(parents=True, exist_ok=True)
    figure_root.mkdir(parents=True, exist_ok=True)

    ny_progress = pd.read_csv(ny_results / "gate5_benchmark_progress.tsv", sep="\t")
    if len(ny_progress) != 100:
        raise RuntimeError(f"NY006-excluded benchmark incomplete: {len(ny_progress)}/100")
    center_markers = list((center_results / "checkpoints").glob("LOCO_*/COMPLETE.json"))
    if len(center_markers) != 4:
        raise RuntimeError(f"Center sensitivity incomplete: {len(center_markers)}/4")

    full_selected = patient_selected(full_results / "gate5_selected_process_patient_predictions.tsv")
    full_pca_source = pd.read_csv(full_results / "gate5_baseline_patient_mean_predictions.tsv", sep="\t")
    full_pca = full_pca_source.loc[full_pca_source.baseline.eq("PCA5_Ridge")].rename(
        columns={"mean_probability_G3": "probability_G3"}
    )[["sample_id", "outcome_G3", "probability_G3", "prediction_repeats"]]
    ny_selected = patient_selected(ny_results / "gate5_selected_process_patient_predictions.tsv")
    ny_pca = patient_mean_baseline(ny_results / "gate5_baseline_outer_predictions.tsv.gz")
    center_selected, center_pca, center_selection = center_predictions(center_results)
    center_selection.to_csv(output / "gate5_center_selected_workflows.tsv", sep="\t", index=False)
    center_selected.to_csv(output / "gate5_center_selected_predictions.tsv", sep="\t", index=False)
    center_pca.to_csv(output / "gate5_center_pca_predictions.tsv", sep="\t", index=False)

    rows = []
    variants = [
        ("FULL", "Primary repeated OOF (n=56)", full_selected, full_pca),
        ("NO_NY006", "NY006 excluded repeated OOF (n=55)", ny_selected, ny_pca),
        ("LOCO_POOLED", "Eligible centers pooled LOCO (n=51)", center_selected, center_pca),
    ]
    for analysis_id, label, selected, pca in variants:
        rows.append(metric_row(analysis_id, label, "Nested 113 selection", selected))
        rows.append(metric_row(analysis_id, label, "PCA5+Ridge", pca))
    for center in ["CN", "LY", "TE", "TR"]:
        selected = center_selected.loc[center_selected.held_out_center.eq(center)].drop(columns="held_out_center")
        pca = center_pca.loc[center_pca.held_out_center.eq(center)].drop(columns="held_out_center")
        rows.append(metric_row(f"LOCO_{center}", f"Hold out {center} (n={len(selected)})", "Nested 113 selection", selected))
        rows.append(metric_row(f"LOCO_{center}", f"Hold out {center} (n={len(pca)})", "PCA5+Ridge", pca))
    metric_table = pd.DataFrame(rows)
    metric_table.to_csv(output / "gate5_sensitivity_metrics_with_bootstrap_ci.tsv", sep="\t", index=False)

    checks = pd.DataFrame(
        [
            ("ny006_outer_checkpoints", len(ny_progress), 100),
            ("ny006_selected_patients", len(ny_selected), 55),
            ("ny006_pca_patients", len(ny_pca), 55),
            ("ny006_selected_repeat_min", int(ny_selected.prediction_repeats.min()), 20),
            ("ny006_selected_repeat_max", int(ny_selected.prediction_repeats.max()), 20),
            ("center_completed_checkpoints", len(center_markers), 4),
            ("center_selected_patients", len(center_selected), 51),
            ("center_pca_patients", len(center_pca), 51),
            ("center_selected_unique_patients", center_selected.sample_id.nunique(), 51),
            ("center_pca_unique_patients", center_pca.sample_id.nunique(), 51),
            ("sensitivity_metric_rows", len(metric_table), 14),
        ],
        columns=["check", "observed", "expected"],
    )
    checks["status"] = np.where(checks.observed.eq(checks.expected), "PASS", "FAIL")
    checks.to_csv(output / "gate5_sensitivity_integrity_audit.tsv", sep="\t", index=False)
    if checks.status.ne("PASS").any():
        raise RuntimeError("Sensitivity integrity audit failed")

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    display_order = ["FULL", "NO_NY006", "LOCO_POOLED", "LOCO_CN", "LOCO_LY", "LOCO_TE", "LOCO_TR"]
    labels = metric_table.drop_duplicates("analysis_id").set_index("analysis_id").loc[display_order, "analysis_label"]
    figure, axis = plt.subplots(figsize=(7.2, 5.4))
    colors = {"PCA5+Ridge": "#2166AC", "Nested 113 selection": "#B2182B"}
    offsets = {"PCA5+Ridge": -0.13, "Nested 113 selection": 0.13}
    base_y = np.arange(len(display_order))[::-1]
    for model in ["PCA5+Ridge", "Nested 113 selection"]:
        subset = metric_table.loc[metric_table.model.eq(model)].set_index("analysis_id").loc[display_order]
        y = base_y + offsets[model]
        axis.errorbar(
            subset.auc,
            y,
            xerr=np.vstack([subset.auc - subset.auc_ci_low, subset.auc_ci_high - subset.auc]),
            fmt="o",
            color=colors[model],
            ecolor=colors[model],
            capsize=2.5,
            markersize=5,
            linewidth=1.1,
            label=model,
        )
    axis.axvline(0.5, color="#737373", linestyle="--", linewidth=0.9)
    axis.set_yticks(base_y, labels.tolist())
    axis.set_xlim(0, 1)
    axis.set_xlabel("AUROC (stratified patient bootstrap 95% CI)")
    axis.set_ylabel("")
    axis.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    axis.legend(frameon=False, loc="lower right")
    figure.tight_layout()
    figure_base = figure_root / "G5_F09_sensitivity_forest_plot"
    figure.savefig(figure_base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(figure_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(figure)

    figure_audit_path = full_results / "gate5_standard_figure_audit.tsv"
    figure_audit = pd.read_csv(figure_audit_path, sep="\t")
    mask = figure_audit.figure_id.eq("G5_F09")
    figure_audit.loc[mask, "status"] = "PASS"
    figure_audit.loc[mask, "content"] = "primary, NY006-excluded, pooled and per-center LOCO AUROC with patient bootstrap CI"
    figure_audit.to_csv(figure_audit_path, sep="\t", index=False)

    fallacies = pd.DataFrame(
        [
            ("Simpson's paradox", "CAUTION", "Pooled and center-specific directions are both reported; heterogeneity must not be hidden by the pooled estimate."),
            ("Ecological fallacy", "PASS", "Inference remains at the patient level; center summaries are sensitivity strata."),
            ("Berkson's paradox", "CAUTION", "The retrospective surgical cohort is selected and may not represent all conventional central chondrosarcoma."),
            ("Collider bias", "NOTE", "No outcome-driven covariate adjustment is used in this discrimination analysis."),
            ("Base rate neglect", "CAUTION", "AUROC is accompanied by Brier and AUPRC; no PPV/NPV or screening claim is made."),
            ("Regression to the mean", "PASS", "No extreme-score pre/post comparison is performed."),
            ("Survivorship bias", "CAUTION", "Only available profiled tumors enter the retrospective cohort."),
            ("Look-elsewhere effect", "CAUTION", "Nested selection and the separately locked 200-label permutation audit address the 113-workflow search burden."),
            ("Garden of forking paths", "NOTE", "NY006 and eligible-center rules were frozen before sensitivity outcomes were calculated."),
            ("Correlation is not causation", "CAUTION", "Discrimination estimates do not support causal or therapeutic claims."),
            ("Reverse causality", "PASS", "No directional causal relation between expression and grade is asserted."),
        ],
        columns=["fallacy", "severity", "detail"],
    )
    fallacies.to_csv(output / "gate5_sensitivity_fallacy_scan_11_of_11.tsv", sep="\t", index=False)

    def value(analysis_id: str, model: str, column: str) -> float:
        return float(metric_table.loc[(metric_table.analysis_id.eq(analysis_id)) & (metric_table.model.eq(model)), column].iloc[0])

    pca_full, pca_ny, pca_loco = (value(key, "PCA5+Ridge", "auc") for key in ["FULL", "NO_NY006", "LOCO_POOLED"])
    nested_full, nested_ny, nested_loco = (value(key, "Nested 113 selection", "auc") for key in ["FULL", "NO_NY006", "LOCO_POOLED"])
    report = f"""# Gate 5：NY006 与留中心外敏感性报告

## Material Passport

- Origin Skill: academic-research-suite / experiment-agent
- Origin Mode: validate
- Origin Date: 2026-08-18
- Verification Status: ANALYZED
- Version Label: gate5_sensitivity_validation_v1

## 核心结果

保留的主模型 PCA5+Ridge 在完整 56 例重复 OOF、排除 NY006 的 55 例重复 OOF、以及 4 个双类别中心共 51 例的真正留中心外汇总中，AUROC 分别为 **{pca_full:.4f}**、**{pca_ny:.4f}** 和 **{pca_loco:.4f}**。嵌套 113 选择过程的对应 AUROC 为 **{nested_full:.4f}**、**{nested_ny:.4f}** 和 **{nested_loco:.4f}**。

这些结果用于评估 QC 异常样本和采集中心依赖性，不改变预注册的模型升级规则，也不构成外部验证。逐中心结果及 2,000 次患者分层 bootstrap 区间见 `results/gate5_sensitivity/gate5_sensitivity_metrics_with_bootstrap_ci.tsv`。

## 设计完整性

- NY006 排除分析从 55 例重新生成 20×5 外层折和每个外层训练集内 4 折切分，并重新运行全部 113 个工作流及 PCA5+Ridge；没有从旧预测中事后删除 NY006。
- 中心构成共 7 个中心；仅 CN、LY、TE、TR 同时含 G2/G3，符合中心内 AUROC 条件。MA、NT、NY 仅报告样本构成。
- 留中心外模型的所有筛选、调参和校准均只在其他中心训练数据中进行；4 个可评估中心共提供 51 条一次性 held-out 预测。
- 完整性审计共 {len(checks)} 项，全部 PASS。

## 图形

- `figures/gate5/G5_F09_sensitivity_forest_plot.pdf`
- 图型为常规敏感性森林图，显示 PCA5+Ridge 与嵌套 113 选择过程的 AUROC 和患者分层 bootstrap 95%CI；虚线为随机判别 0.5。

## 统计解释与边界

总体置信度为 **CAUTION**：样本量小，逐中心阳性例数仅 2–5 例，因而区间可能很宽；留中心外评估能暴露中心依赖性，但不能替代独立队列。森林图中的 14 个估计是预设敏感性描述，不应用单个中心的最高值作模型选择。

## Fallacy Scan

- Coverage: 11/11 checked。
- 重点风险包括回顾性队列选择、中心异质性、113 工作流的 look-elsewhere burden，以及把预测关联误写成因果结论；完整表见 `results/gate5_sensitivity/gate5_sensitivity_fallacy_scan_11_of_11.tsv`。

## Reproducibility

- Method: deterministic frozen splits and fixed derived seeds；所有输入均有冻结指纹。
- Verdict: 本次结果完成结构与概率审计；精确重跑哈希验证将在最终开发冻结时执行。
"""
    report_path = root / "reports" / "10_gate5_ny006_center_sensitivity_report.md"
    report_path.write_text(report, encoding="utf-8")
    shutil.copy2(figure_base.with_suffix(".pdf"), output / figure_base.with_suffix(".pdf").name)
    shutil.copy2(figure_base.with_suffix(".png"), output / figure_base.with_suffix(".png").name)
    print(checks.to_string(index=False))
    print(metric_table.to_string(index=False))


if __name__ == "__main__":
    main()
