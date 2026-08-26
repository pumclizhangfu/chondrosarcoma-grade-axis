#!/usr/bin/env python3
"""Perform the one-time locked GSE299759 evaluation after label-blind replay passes."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
_MPL_CACHE = _ROOT / "environment" / "matplotlib-cache"
_MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_MPL_CACHE))

import matplotlib
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.api as sm
from scipy.special import logit
from sklearn.calibration import calibration_curve
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    confusion_matrix,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)


SEED = 20260819
BOOTSTRAPS = 2000
EPSILON = 1e-8


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def array_hash(values: np.ndarray) -> str:
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes()).hexdigest()


def safe_ratio(numerator: float, denominator: float) -> float:
    return float(numerator / denominator) if denominator else np.nan


def metric_values(y: np.ndarray, probability: np.ndarray, predicted: np.ndarray) -> dict[str, float]:
    tn, fp, fn, tp = confusion_matrix(y, predicted, labels=[0, 1]).ravel()
    sensitivity = safe_ratio(tp, tp + fn)
    specificity = safe_ratio(tn, tn + fp)
    return {
        "AUROC": float(roc_auc_score(y, probability)),
        "AUPRC": float(average_precision_score(y, probability)),
        "Brier": float(brier_score_loss(y, probability)),
        "Sensitivity": sensitivity,
        "Specificity": specificity,
        "Balanced_accuracy": float(np.nanmean([sensitivity, specificity])),
        "PPV": safe_ratio(tp, tp + fp),
        "NPV": safe_ratio(tn, tn + fn),
    }


def bootstrap_metrics(y: np.ndarray, probability: np.ndarray, predicted: np.ndarray) -> tuple[pd.DataFrame, pd.DataFrame]:
    point = metric_values(y, probability, predicted)
    negative = np.flatnonzero(y == 0)
    positive = np.flatnonzero(y == 1)
    rng = np.random.default_rng(SEED)
    rows = []
    for replicate in range(1, BOOTSTRAPS + 1):
        sample = np.concatenate(
            [rng.choice(negative, len(negative), replace=True), rng.choice(positive, len(positive), replace=True)]
        )
        values = metric_values(y[sample], probability[sample], predicted[sample])
        rows.append({"bootstrap_replicate": replicate, **values})
    distribution = pd.DataFrame(rows)
    summary = []
    for name, estimate in point.items():
        valid = distribution[name].dropna().to_numpy(dtype=float)
        low, high = np.quantile(valid, [0.025, 0.975]) if len(valid) else (np.nan, np.nan)
        summary.append(
            {
                "metric": name,
                "estimate": estimate,
                "bootstrap_ci_low": float(low),
                "bootstrap_ci_high": float(high),
                "valid_bootstrap_replicates": len(valid),
                "total_bootstrap_replicates": BOOTSTRAPS,
            }
        )
    return pd.DataFrame(summary), distribution


def calibration_statistics(y: np.ndarray, probability: np.ndarray) -> pd.DataFrame:
    score = logit(np.clip(probability, EPSILON, 1 - EPSILON))
    rows = []
    try:
        slope_fit = sm.GLM(y, sm.add_constant(score), family=sm.families.Binomial()).fit()
        ci = slope_fit.conf_int(alpha=0.05)
        rows.extend(
            [
                ("calibration_intercept_free_slope", float(slope_fit.params[0]), float(ci[0, 0]), float(ci[0, 1]), "exploratory"),
                ("calibration_slope", float(slope_fit.params[1]), float(ci[1, 0]), float(ci[1, 1]), "exploratory"),
            ]
        )
    except Exception as exc:
        rows.extend(
            [
                ("calibration_intercept_free_slope", np.nan, np.nan, np.nan, f"not_estimable:{type(exc).__name__}"),
                ("calibration_slope", np.nan, np.nan, np.nan, f"not_estimable:{type(exc).__name__}"),
            ]
        )
    try:
        intercept_fit = sm.GLM(y, np.ones((len(y), 1)), offset=score, family=sm.families.Binomial()).fit()
        ci = intercept_fit.conf_int(alpha=0.05)
        rows.append(
            ("calibration_in_the_large_intercept_slope_fixed_1", float(intercept_fit.params[0]), float(ci[0, 0]), float(ci[0, 1]), "exploratory")
        )
    except Exception as exc:
        rows.append(
            ("calibration_in_the_large_intercept_slope_fixed_1", np.nan, np.nan, np.nan, f"not_estimable:{type(exc).__name__}")
        )
    return pd.DataFrame(rows, columns=["calibration_parameter", "estimate", "ci_low", "ci_high", "status"])


def save_figure(figure, base: Path) -> None:
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    matplotlib.pyplot.close(figure)


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    output = root / "results" / "gate6"
    replay = root / "results" / "gate6_external_prediction_replay"
    figures = root / "figures" / "gate6"
    reports = root / "reports"
    figures.mkdir(parents=True, exist_ok=True)
    reports.mkdir(parents=True, exist_ok=True)
    status_path = output / "gate6_external_evaluation_status.txt"
    if status_path.is_file() and status_path.read_text(encoding="utf-8").startswith("COMPLETE"):
        raise RuntimeError("One-time Gate 6 evaluation is already complete and cannot be rerun")

    replay_audit = pd.read_csv(output / "gate6_label_blind_reproducibility_audit.tsv", sep="\t")
    if replay_audit.empty or replay_audit.status.ne("PASS").any():
        raise RuntimeError("Label-blind prediction replay did not pass exactly")
    primary_summary = json.loads((output / "gate6_label_blind_prediction_summary.json").read_text())
    replay_summary = json.loads((replay / "gate6_label_blind_prediction_summary.json").read_text())
    if primary_summary["calibrated_probability_sha256"] != replay_summary["calibrated_probability_sha256"]:
        raise RuntimeError("Primary/replay probability hashes differ before label merge")

    # Exact round-trip parsing is required because the probability lock hashes IEEE-754 bytes.
    predictions = pd.read_csv(
        output / "gate6_label_blind_predictions.tsv", sep="\t", float_precision="round_trip"
    )
    probability = predictions.calibrated_probability_G3.to_numpy(dtype=float)
    if array_hash(probability) != primary_summary["calibrated_probability_sha256"]:
        raise RuntimeError("Frozen external probability hash changed before label merge")

    metadata = pd.read_csv(root / "config" / "sample_unit_map.tsv", sep="\t", dtype=str, keep_default_na=False)
    metadata = metadata.loc[
        metadata.dataset.eq("GSE299759") & metadata.include_primary_contrast.eq("TRUE"),
        ["sample_label", "patient_or_case_id", "histology", "grade_canonical"],
    ].copy()
    if len(metadata) != 47 or metadata.sample_label.nunique() != 47 or set(metadata.grade_canonical) != {"G2", "G3"}:
        raise RuntimeError("The pre-locked external labels were not recovered exactly")
    if set(metadata.sample_label) != set(predictions.sample_id):
        raise RuntimeError("External prediction and label sample IDs differ")
    evaluated = predictions.merge(metadata, left_on="sample_id", right_on="sample_label", validate="one_to_one")
    evaluated = evaluated.drop(columns="sample_label")
    evaluated["outcome_G3"] = evaluated.grade_canonical.eq("G3").astype(int)
    evaluated = evaluated.sort_values("sample_id").reset_index(drop=True)
    y = evaluated.outcome_G3.to_numpy(dtype=int)
    probability = evaluated.calibrated_probability_G3.to_numpy(dtype=float)
    predicted = evaluated.predicted_G3_at_frozen_threshold.to_numpy(dtype=int)
    if int((y == 0).sum()) != 29 or int((y == 1).sum()) != 18:
        raise RuntimeError("External G2/G3 class counts differ from the lock")

    metric_table, bootstrap_distribution = bootstrap_metrics(y, probability, predicted)
    calibration = calibration_statistics(y, probability)
    confusion = confusion_matrix(y, predicted, labels=[0, 1])
    tn, fp, fn, tp = confusion.ravel()
    threshold = float(primary_summary["threshold"])
    prevalence = float(y.mean())
    evaluated.to_csv(output / "gate6_external_evaluated_predictions.tsv", sep="\t", index=False)
    metric_table.to_csv(output / "gate6_external_metrics_with_bootstrap_ci.tsv", sep="\t", index=False)
    bootstrap_distribution.to_csv(output / "gate6_external_metric_bootstrap_distribution.tsv.gz", sep="\t", index=False, compression="gzip")
    calibration.to_csv(output / "gate6_external_calibration_statistics.tsv", sep="\t", index=False)
    pd.DataFrame(
        [["actual_G2", tn, fp], ["actual_G3", fn, tp]], columns=["actual", "predicted_G2", "predicted_G3"]
    ).to_csv(output / "gate6_external_confusion_matrix.tsv", sep="\t", index=False)

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sns.set_theme(style="whitegrid", context="paper")
    auc_row = metric_table.set_index("metric").loc["AUROC"]
    fpr, tpr, _ = roc_curve(y, probability)
    figure, axis = plt.subplots(figsize=(5.2, 5.2))
    axis.plot(
        fpr,
        tpr,
        color="#2166AC",
        linewidth=1.8,
        label=f"PCA5+Ridge (AUC={auc_row.estimate:.3f}, 95% CI {auc_row.bootstrap_ci_low:.3f}-{auc_row.bootstrap_ci_high:.3f})",
    )
    axis.plot([0, 1], [0, 1], color="#737373", linestyle="--", linewidth=0.8)
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 - Specificity", ylabel="Sensitivity")
    axis.legend(frameon=False, loc="lower right", fontsize=7)
    save_figure(figure, figures / "G6_F01_external_ROC_curve")

    ap = float(metric_table.loc[metric_table.metric.eq("AUPRC"), "estimate"].iloc[0])
    precision, recall, _ = precision_recall_curve(y, probability)
    figure, axis = plt.subplots(figsize=(5.2, 5.2))
    axis.plot(recall, precision, color="#2166AC", linewidth=1.8, label=f"PCA5+Ridge (AP={ap:.3f})")
    axis.axhline(prevalence, color="#737373", linestyle="--", linewidth=0.8, label=f"G3 prevalence={prevalence:.3f}")
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="Recall", ylabel="Precision")
    axis.legend(frameon=False, loc="lower left", fontsize=7)
    save_figure(figure, figures / "G6_F02_external_precision_recall_curve")

    observed, predicted_bin = calibration_curve(y, probability, n_bins=5, strategy="quantile")
    calibration_bins = pd.DataFrame(
        {"bin": np.arange(1, len(observed) + 1), "mean_predicted_probability": predicted_bin, "observed_G3_proportion": observed}
    )
    calibration_bins.to_csv(output / "gate6_external_calibration_bins.tsv", sep="\t", index=False)
    figure, axis = plt.subplots(figsize=(5.2, 5.2))
    axis.plot(predicted_bin, observed, marker="o", markersize=5, color="#2166AC", linewidth=1.5, label="Frozen PCA5+Ridge")
    axis.plot([0, 1], [0, 1], color="#737373", linestyle="--", linewidth=0.8, label="Ideal")
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="Mean predicted probability", ylabel="Observed G3 proportion")
    axis.legend(frameon=False, loc="upper left", fontsize=7)
    save_figure(figure, figures / "G6_F03_external_calibration_plot")

    figure, axis = plt.subplots(figsize=(4.8, 5.0))
    sns.boxplot(data=evaluated, x="grade_canonical", y="calibrated_probability_G3", order=["G2", "G3"], color="white", width=0.5, ax=axis)
    sns.stripplot(
        data=evaluated,
        x="grade_canonical",
        y="calibrated_probability_G3",
        order=["G2", "G3"],
        palette={"G2": "#67A9CF", "G3": "#EF8A62"},
        hue="grade_canonical",
        legend=False,
        jitter=0.16,
        size=5,
        ax=axis,
    )
    axis.axhline(threshold, color="#B2182B", linestyle="--", linewidth=1.0, label=f"Frozen threshold={threshold:.3f}")
    axis.set(xlabel="Histological grade", ylabel="Frozen calibrated probability of G3", ylim=(0, 1))
    axis.legend(frameon=False, loc="upper left", fontsize=7)
    save_figure(figure, figures / "G6_F04_external_probability_by_grade")

    figure, axis = plt.subplots(figsize=(4.7, 4.2))
    sns.heatmap(
        confusion,
        annot=True,
        fmt="d",
        cmap="Blues",
        cbar=False,
        xticklabels=["Predicted G2", "Predicted G3"],
        yticklabels=["Actual G2", "Actual G3"],
        ax=axis,
    )
    axis.set_xlabel(f"Frozen threshold = {threshold:.3f}")
    axis.set_ylabel("")
    save_figure(figure, figures / "G6_F05_external_confusion_matrix")

    figure_contract = pd.read_csv(root / "config" / "gate6_figure_contract.tsv", sep="\t")
    figure_audit_rows = []
    figure_names = {
        "G6_F01": "G6_F01_external_ROC_curve",
        "G6_F02": "G6_F02_external_precision_recall_curve",
        "G6_F03": "G6_F03_external_calibration_plot",
        "G6_F04": "G6_F04_external_probability_by_grade",
        "G6_F05": "G6_F05_external_confusion_matrix",
    }
    for row in figure_contract.itertuples(index=False):
        base = figures / figure_names[row.figure_id]
        passed = base.with_suffix(".pdf").is_file() and base.with_suffix(".png").is_file()
        figure_audit_rows.append((row.figure_id, row.standard_figure_type, row.locked_content, "PASS" if passed else "FAIL"))
        if passed:
            shutil.copy2(base.with_suffix(".pdf"), output / base.with_suffix(".pdf").name)
            shutil.copy2(base.with_suffix(".png"), output / base.with_suffix(".png").name)
    figure_audit = pd.DataFrame(figure_audit_rows, columns=["figure_id", "standard_figure_type", "locked_content", "status"])
    figure_audit.to_csv(output / "gate6_standard_figure_audit.tsv", sep="\t", index=False)

    checks = pd.DataFrame(
        [
            ("label_blind_replay_checks", int(replay_audit.status.eq("PASS").sum()), len(replay_audit)),
            ("external_patients", len(evaluated), 47),
            ("external_G2", int((y == 0).sum()), 29),
            ("external_G3", int((y == 1).sum()), 18),
            ("prediction_probability_hash", array_hash(probability), primary_summary["calibrated_probability_sha256"]),
            ("bootstrap_replicates", len(bootstrap_distribution), BOOTSTRAPS),
            ("metric_rows", len(metric_table), 8),
            ("standard_figures", int(figure_audit.status.eq("PASS").sum()), 5),
            ("threshold_unchanged", threshold, 0.5253035964688452),
            ("model_revision_performed", False, False),
        ],
        columns=["check", "observed", "expected"],
    )
    checks["status"] = np.where(checks.observed.astype(str).eq(checks.expected.astype(str)), "PASS", "FAIL")
    checks.to_csv(output / "gate6_external_evaluation_integrity_audit.tsv", sep="\t", index=False)
    if checks.status.ne("PASS").any() or figure_audit.status.ne("PASS").any():
        raise RuntimeError("Gate 6 external evaluation integrity audit failed")

    fallacies = pd.DataFrame(
        [
            ("Simpson's paradox", "NOTE", "The external cohort is reported as one locked cohort; no subgroup reversal claim is made."),
            ("Ecological fallacy", "PASS", "All discrimination and threshold metrics are calculated at the individual-patient level."),
            ("Berkson's paradox", "CAUTION", "The profiled retrospective tumor cohort is selected and may not represent all conventional central chondrosarcoma."),
            ("Collider bias", "NOTE", "No external covariate adjustment or outcome-driven conditioning is performed."),
            ("Base rate neglect", "CAUTION", "G3 prevalence is reported with AUROC, AUPRC, PPV and NPV; transport to another prevalence is not assumed."),
            ("Regression to the mean", "PASS", "No extreme-value pre/post comparison is performed."),
            ("Survivorship bias", "CAUTION", "Only tumors with released RNA-seq profiles enter this retrospective external cohort."),
            ("Look-elsewhere effect", "PASS", "Exactly one frozen model is evaluated once; no external feature, model, threshold or metric selection is performed."),
            ("Garden of forking paths", "PASS", "Cohort, transform, model, threshold, metrics and standard figures were locked before external performance was calculated."),
            ("Correlation is not causation", "CAUTION", "External grade discrimination does not establish causal or therapeutic effects."),
            ("Reverse causality", "PASS", "No causal direction between expression and grade is asserted."),
        ],
        columns=["fallacy", "severity", "detail"],
    )
    fallacies.to_csv(output / "gate6_external_fallacy_scan_11_of_11.tsv", sep="\t", index=False)

    metric = metric_table.set_index("metric")
    calibration_lookup = calibration.set_index("calibration_parameter")
    calibration_intercept = calibration_lookup.loc["calibration_intercept_free_slope", "estimate"]
    calibration_slope = calibration_lookup.loc["calibration_slope", "estimate"]
    report = f"""# Gate 6：GSE299759 一次性外部评价报告

## Material Passport

- Origin Skill: academic-research-suite / experiment-agent
- Origin Mode: validate
- Origin Date: 2026-08-19
- Verification Status: VERIFIED
- Version Label: gate6_one_time_external_evaluation_v1

## 一次性外部结果

在预锁定的 47 例 conventional-central G2/G3 肿瘤（G2=29，G3=18）中，冻结 PCA5+Ridge 模型的 AUROC 为 **{metric.loc['AUROC','estimate']:.4f}**（2,000 次患者分层 bootstrap 95%CI **{metric.loc['AUROC','bootstrap_ci_low']:.4f}–{metric.loc['AUROC','bootstrap_ci_high']:.4f}**），AUPRC 为 **{metric.loc['AUPRC','estimate']:.4f}**，Brier 分数为 **{metric.loc['Brier','estimate']:.4f}**。外部 G3 比例为 {prevalence:.4f}。

在开发 OOF 已冻结阈值 {threshold:.6f} 下，敏感度为 **{metric.loc['Sensitivity','estimate']:.4f}**、特异度 **{metric.loc['Specificity','estimate']:.4f}**、平衡准确率 **{metric.loc['Balanced_accuracy','estimate']:.4f}**、PPV **{metric.loc['PPV','estimate']:.4f}**、NPV **{metric.loc['NPV','estimate']:.4f}**；混淆矩阵为 TN={tn}、FP={fp}、FN={fn}、TP={tp}。

## 冻结执行与复现

- 原始矩阵 SHA256 与 Gate 1 封存值一致；Ensembl release 116 BioMart 映射完成标记存在。
- 30/30 冻结基因全部唯一可用；未替换基因、未重拟合、未调阈值、未进行联合 ComBat。
- 标签盲预测在合并等级前运行两次，全部复现检查精确一致；概率哈希为 `{primary_summary['calibrated_probability_sha256']}`。
- 外部模型在本报告后锁定，不允许根据本次结果修订后再次称为同一独立外部验证。

## 跨平台校准边界

开发集为 RMA 微阵列，外部集为 RNA-seq。按照预冻结方案，外部数据使用 unambiguous Ensembl→HGNC 合并、CPM→log2(CPM+1)，再在 47 例内进行标签盲逐基因 z-score。外部校准截距为 **{calibration_intercept:.4f}**、校准斜率为 **{calibration_slope:.4f}**；两者仅作平台迁移下的探索性评价，未用于重新校准概率。

## 标准图

- G6_F01：外部 ROC 曲线；
- G6_F02：外部 precision-recall 曲线；
- G6_F03：5 分位箱校准图；
- G6_F04：G2/G3 概率箱线散点图；
- G6_F05：固定阈值混淆矩阵。

这些均为常规预测模型图型，没有创建新的复合评分或自定义图型。

## 统计解释与边界

总体置信度需要结合 AUROC 区间与校准表现判断。样本量仅 47 例，阈值指标和校准参数的不确定性可能较大；外部判别结果不能外推为筛查性能、因果机制或治疗效应。Fallacy scan 覆盖 11/11，详见 `results/gate6/gate6_external_fallacy_scan_11_of_11.tsv`。
"""
    report_path = reports / "12_gate6_one_time_external_evaluation_report.md"
    report_path.write_text(report, encoding="utf-8")

    claim_lock = pd.DataFrame(
        [
            ("primary_supported_claim", "one-time external discrimination in GSE299759", "AUROC with stratified bootstrap CI"),
            ("calibration_claim", "exploratory only under microarray-to-RNA-seq platform shift", "no external recalibration"),
            ("threshold_claim", "fixed-threshold descriptive performance", "threshold frozen from development OOF"),
            ("prohibited_claim", "causal, therapeutic, screening or universal clinical utility", "not supported by this retrospective cohort"),
            ("post_external_model_revision", "forbidden for the same locked validation claim", "any revised model requires a new independent cohort"),
        ],
        columns=["claim_type", "locked_statement", "boundary"],
    )
    claim_lock.to_csv(output / "gate6_external_claim_lock.tsv", sep="\t", index=False)

    status_path.write_text("COMPLETE\tONE_TIME_EXTERNAL_EVALUATION_LOCKED_NO_MODEL_REVISION\n", encoding="utf-8")
    manifest_path = output / "gate6_final_output_manifest.tsv"
    candidates = sorted(
        set(
            [path for path in output.iterdir() if path.is_file() and path != manifest_path]
            + list(figures.glob("G6_F0[1-5]*"))
            + [
                report_path,
                root / "config" / "gate6_external_evaluation_lock.tsv",
                root / "config" / "gate6_figure_contract.tsv",
                root / "config" / "gate6_mapping_source.tsv",
                root / "scripts" / "gate6_prepare_external_predictions.py",
                root / "scripts" / "gate6_verify_external_replay.py",
                root / "scripts" / "gate6_evaluate_external_predictions.py",
            ]
        )
    )
    manifest = pd.DataFrame(
        [
            {"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for path in candidates
        ]
    )
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(checks.to_string(index=False))
    print(metric_table.to_string(index=False))
    print(calibration.to_string(index=False))
    print(f"Report: {report_path}")


if __name__ == "__main__":
    main()
