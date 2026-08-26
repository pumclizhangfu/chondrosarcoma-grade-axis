#!/usr/bin/env python3
"""Validate the locked Gate 5 label permutations and finalize figure/report artifacts."""

from __future__ import annotations

import argparse
import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


OBSERVED_NESTED_AUC = 0.7782805429864253


def check(name: str, observed: object, expected: object, passed: bool) -> dict[str, object]:
    return {
        "check": name,
        "observed": observed,
        "expected": expected,
        "status": "PASS" if passed else "FAIL",
    }


def fmt(value: float) -> str:
    return f"{value:.4f}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--results-name", default="gate5_permutations")
    args = parser.parse_args()

    root = args.project_root.resolve()
    results = root / "results" / args.results_name
    figure_root = root / "figures" / "gate5"
    report_path = root / "reports" / "09_gate5_200_label_permutation_report.md"
    figure_root.mkdir(parents=True, exist_ok=True)
    report_path.parent.mkdir(parents=True, exist_ok=True)

    required = {
        "progress": results / "gate5_permutation_progress.tsv",
        "summary": results / "gate5_permutation_null_summary.tsv",
        "selections": results / "gate5_permutation_selected_workflows.tsv.gz",
        "predictions": results / "gate5_permutation_selected_predictions.tsv.gz",
        "inner": results / "gate5_permutation_workflow_inner_summary.tsv.gz",
        "figure_pdf": results / "G5_F08_permutation_null_histogram.pdf",
        "figure_png": results / "G5_F08_permutation_null_histogram.png",
    }
    missing = [str(path) for path in required.values() if not path.is_file()]
    if missing:
        raise RuntimeError("Permutation aggregation is incomplete; missing: " + ", ".join(missing))

    progress = pd.read_csv(required["progress"], sep="\t")
    summary = pd.read_csv(required["summary"], sep="\t")
    selections = pd.read_csv(required["selections"], sep="\t")
    predictions = pd.read_csv(required["predictions"], sep="\t")
    inner = pd.read_csv(required["inner"], sep="\t")
    expected_ids = {f"P{value:03d}" for value in range(1, 201)}

    probabilities = predictions["calibrated_probability_G3"].to_numpy(dtype=float)
    per_perm_predictions = predictions.groupby("permutation_id").size()
    per_perm_unique = predictions.groupby("permutation_id")["sample_id"].nunique()
    per_perm_g3 = predictions.groupby("permutation_id")["permuted_outcome_G3"].sum()
    per_perm_selections = selections.groupby("permutation_id").size()
    per_outer_inner = inner.groupby(["permutation_id", "outer_split_id"]).size()
    recomputed_ge = int((progress["selected_process_auc"] >= OBSERVED_NESTED_AUC).sum())
    recomputed_p = (1 + recomputed_ge) / 201
    reported_p = float(summary.iloc[0]["empirical_p_one_sided"])

    checks = [
        check("permutation_count", len(progress), 200, len(progress) == 200),
        check("permutation_identity", len(set(progress.permutation_id) & expected_ids), 200, set(progress.permutation_id) == expected_ids),
        check("permutation_decision", int(progress.decision.eq("PASS").sum()), 200, progress.decision.eq("PASS").all()),
        check("outer_folds_per_permutation", sorted(progress.outer_folds_completed.unique().tolist()), [5], progress.outer_folds_completed.eq(5).all()),
        check("selection_rows", len(selections), 1000, len(selections) == 1000),
        check("selections_per_permutation", sorted(per_perm_selections.unique().tolist()), [5], per_perm_selections.eq(5).all()),
        check("prediction_rows", len(predictions), 11200, len(predictions) == 11200),
        check("predictions_per_permutation", sorted(per_perm_predictions.unique().tolist()), [56], per_perm_predictions.eq(56).all()),
        check("unique_samples_per_permutation", sorted(per_perm_unique.unique().tolist()), [56], per_perm_unique.eq(56).all()),
        check("G3_labels_per_permutation", sorted(per_perm_g3.unique().tolist()), [17], per_perm_g3.eq(17).all()),
        check("finite_probabilities", int(np.isfinite(probabilities).sum()), len(probabilities), np.isfinite(probabilities).all()),
        check("unit_interval_probabilities", int(((probabilities >= 0) & (probabilities <= 1)).sum()), len(probabilities), ((probabilities >= 0) & (probabilities <= 1)).all()),
        check("inner_workflow_rows", len(inner), 113000, len(inner) == 113000),
        check("workflows_per_outer_fold", sorted(per_outer_inner.unique().tolist()), [113], per_outer_inner.eq(113).all()),
        check("empirical_p_recalculation", fmt(recomputed_p), fmt(reported_p), math.isclose(recomputed_p, reported_p, abs_tol=1e-12)),
    ]
    audit = pd.DataFrame(checks)
    audit.to_csv(results / "gate5_permutation_integrity_audit.tsv", sep="\t", index=False)
    if audit.status.ne("PASS").any():
        failed = audit.loc[audit.status.ne("PASS"), "check"].tolist()
        raise RuntimeError(f"Permutation integrity audit failed: {failed}")

    for key in ["figure_pdf", "figure_png"]:
        shutil.copy2(required[key], figure_root / required[key].name)

    figure_audit_path = root / "results" / "gate5_full_benchmark" / "gate5_standard_figure_audit.tsv"
    figure_audit = pd.read_csv(figure_audit_path, sep="\t")
    mask = figure_audit.figure_id.eq("G5_F08")
    if mask.sum() != 1:
        raise RuntimeError("Expected exactly one G5_F08 row in the standard-figure audit")
    figure_audit.loc[mask, "status"] = "PASS"
    figure_audit.loc[mask, "content"] = "locked 200-label nested 113-selection null distribution"
    figure_audit.to_csv(figure_audit_path, sep="\t", index=False)

    workflow_frequency = (
        selections.groupby(["selected_workflow_id", "selected_label"], as_index=False)
        .size()
        .sort_values(["size", "selected_workflow_id"], ascending=[False, True])
    )
    top_workflows = "\n".join(
        f"| {row.selected_workflow_id} | {row.selected_label} | {int(row['size'])} | {row['size'] / 1000:.1%} |"
        for _, row in workflow_frequency.head(10).iterrows()
    )
    failed_inner = int(inner.status.ne("PASS").sum())
    null_mean = float(progress.selected_process_auc.mean())
    null_sd = float(progress.selected_process_auc.std(ddof=1))
    null_q95 = float(progress.selected_process_auc.quantile(0.95))
    null_q975 = float(progress.selected_process_auc.quantile(0.975))
    null_max = float(progress.selected_process_auc.max())
    runtime_hours = float(progress.runtime_seconds.sum() / 3600)
    inference = (
        "观察到的嵌套选择 AUROC 高于置换零分布，经验单侧检验达到预设的 0.05 水平。"
        if recomputed_p < 0.05
        else "观察到的嵌套选择 AUROC 未能在 200 次置换下排除选择流程偶然获得同等或更高 AUROC 的可能；结果应按探索性证据解释。"
    )
    report = f"""# Gate 5：200 次标签置换审计报告

## Material Passport

- Origin Skill: academic-research-suite / experiment-agent
- Origin Mode: validate
- Origin Date: 2026-08-18
- Verification Status: ANALYZED
- Version Label: gate5_permutation_validation_v1

## 结论

在每次置换内重新冻结分层外层/内层折，并在每个外层训练集内重新比较全部 113 个工作流后，观察到的嵌套选择 AUROC 为 **{OBSERVED_NESTED_AUC:.4f}**。200 次零分布的均值为 **{null_mean:.4f}**、标准差为 **{null_sd:.4f}**、95% 分位数为 **{null_q95:.4f}**，共有 **{recomputed_ge}/200** 次置换达到或超过观察值；加一校正的经验单侧 P 值为 **{recomputed_p:.4f}**。

{inference}

## 设计与数据完整性

- 每次置换保持 39 个 G2 与 17 个 G3 标签，并为该置换重新生成 5 折外层、4 折内层分层切分。
- 每个外层训练集内完成 113 个“特征选择器 × 分类器”候选工作流的调参与排序；只有内层排名第一且可成功拟合的流程产生外层测试预测。
- 汇总包含 200 个置换、1,000 个外层选择事件、11,200 条严格样本外预测及 113,000 条内层工作流审计记录。
- 内层工作流失败记录为 {failed_inner:,} 条；这些失败保留在审计表中，没有被静默删除。
- 所有 15 项完整性检查均为 PASS；累计单进程计算量约 {runtime_hours:.2f} 小时。

## 零分布摘要

| 指标 | 数值 |
|---|---:|
| 观察到的嵌套选择 AUROC | {OBSERVED_NESTED_AUC:.4f} |
| 置换 AUROC 均值（SD） | {null_mean:.4f}（{null_sd:.4f}） |
| 置换 AUROC 第 95 百分位 | {null_q95:.4f} |
| 置换 AUROC 第 97.5 百分位 | {null_q975:.4f} |
| 置换 AUROC 最大值 | {null_max:.4f} |
| 达到/超过观察值的置换数 | {recomputed_ge}/200 |
| 经验单侧 P 值（加一校正） | {recomputed_p:.4f} |

## 零分布中最常被选中的工作流

| 工作流 | 参考标签 | 外层选择次数 | 比例 |
|---|---|---:|---:|
{top_workflows}

该频率表描述标签随机化后选择器的行为，不用于宣称任何工作流具有真实生物学优势。

## 标准图与可复核文件

- G5_F08：`figures/gate5/G5_F08_permutation_null_histogram.pdf`（常规直方图；红线为观察 AUROC，虚线为零分布第 95 百分位）。
- 完整性审计：`results/{args.results_name}/gate5_permutation_integrity_audit.tsv`。
- 零分布摘要：`results/{args.results_name}/gate5_permutation_null_summary.tsv`。
- 外层选择、样本外预测和全部内层比较均保留在 `results/{args.results_name}/`。

## 解释边界

标签置换检验回答的是：在相同样本量、相同交叉验证结构及相同 113 工作流选择压力下，当前整体建模流程是否容易仅凭随机标签产生同等或更高的 AUROC。它不等同于外部验证，也不能替代 NY006、中心留一法或独立平台敏感性分析。固定工作流与“先选择再评估”的完整流程必须继续分开报告。
"""
    report_path.write_text(report, encoding="utf-8")
    print(audit.to_string(index=False))
    print(f"Report: {report_path}")


if __name__ == "__main__":
    main()
