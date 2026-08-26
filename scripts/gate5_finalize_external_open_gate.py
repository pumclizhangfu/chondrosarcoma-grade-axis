#!/usr/bin/env python3
"""Finalize the development freeze gate without opening the external expression matrix."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    permutation_status_path = root / "results" / "gate5_permutations" / "gate5_permutation_postprocess_status.txt"
    sensitivity_status_path = root / "results" / "gate5_sensitivity" / "gate5_sensitivity_scheduler_status.txt"
    figure_audit_path = root / "results" / "gate5_full_benchmark" / "gate5_standard_figure_audit.tsv"
    model_root = root / "results" / "gate5_final_model_freeze"
    model_summary_path = model_root / "gate5_frozen_model_summary.json"
    model_checks_path = model_root / "gate5_final_model_freeze_checks.tsv"
    reproducibility_path = model_root / "gate5_final_model_reproducibility_audit.tsv"
    external_lock_path = root / "results" / "gate1" / "gse299759_external_lock.json"
    required = [
        permutation_status_path,
        sensitivity_status_path,
        figure_audit_path,
        model_summary_path,
        model_checks_path,
        reproducibility_path,
        external_lock_path,
        root / "reports" / "09_gate5_200_label_permutation_report.md",
        root / "reports" / "10_gate5_ny006_center_sensitivity_report.md",
    ]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise RuntimeError("External-open gate prerequisites missing: " + ", ".join(missing))
    permutation_status = permutation_status_path.read_text().strip()
    sensitivity_status = sensitivity_status_path.read_text().strip()
    figures = pd.read_csv(figure_audit_path, sep="\t")
    model_summary = json.loads(model_summary_path.read_text())
    model_checks = pd.read_csv(model_checks_path, sep="\t")
    reproducibility = pd.read_csv(reproducibility_path, sep="\t")
    external_lock = json.loads(external_lock_path.read_text())
    checks = pd.DataFrame(
        [
            ("permutation_gate", permutation_status, "COMPLETE\t200/200"),
            ("sensitivity_gate", sensitivity_status, "COMPLETE\tNY006_100/100\tCENTER_4/4"),
            ("standard_figures_G5_F01_to_F09", int(figures.status.eq("PASS").sum()), 9),
            ("final_model_freeze_checks", int(model_checks.status.eq("PASS").sum()), len(model_checks)),
            ("final_model_reproducibility_checks", int(reproducibility.status.eq("PASS").sum()), len(reproducibility)),
            ("final_model_status", model_summary["status"], "FROZEN_READY_FOR_EXTERNAL_OPEN_AWAITING_EXPLICIT_AUTHORIZATION"),
            ("external_matrix_opened_by_freeze", model_summary["external_matrix_opened"], False),
            ("external_primary_samples_prelocked", external_lock["primary_evaluation_sample_count"], 47),
        ],
        columns=["check", "observed", "expected"],
    )
    checks["status"] = np.where(checks.observed.astype(str).eq(checks.expected.astype(str)), "PASS", "FAIL")
    checks.to_csv(root / "results" / "gate5_external_open_gate.tsv", sep="\t", index=False)
    if checks.status.ne("PASS").any():
        raise RuntimeError("External-open gate failed")

    gate6_lock = pd.DataFrame(
        [
            ("external_cohort", "GSE299759", "one-time locked evaluation"),
            ("eligible_samples", "47 conventional-central G2/G3: G2=29; G3=18", "all other histologies excluded by frozen metadata"),
            ("model", "frozen PCA5+Ridge; C=0.01; 30 genes; PCA5", "no refitting or substitution"),
            ("count_normalization", "CPM using all deterministically mapped genes, then log2(CPM+1)", "label blind"),
            ("cross_platform_scaling", "within locked 47-sample cohort gene-wise z-score; ddof=0", "no joint ComBat and no grade-stratified scaling"),
            ("missing_gene", "hard stop", "no replacement after labels are visible"),
            ("zero_variance_gene", "z-score set to 0 and flag", "gene retained; no refit"),
            ("primary_metric", "AUROC with 2000 stratified patient bootstrap CI", "no model selection"),
            ("secondary_metrics", "AUPRC, Brier, sensitivity, specificity, balanced accuracy, PPV, NPV", "threshold fixed from development"),
            ("calibration", "calibration plot/intercept/slope reported as evaluation only", "no external recalibration"),
            ("threshold", str(model_summary["youden_threshold"]), "frozen development OOF Youden threshold"),
            ("primary_claim", "external discrimination", "calibration is exploratory under platform shift"),
            ("prohibited", "feature/algorithm/hyperparameter/threshold selection; model revision; joint batch correction", "one-time evaluation"),
        ],
        columns=["parameter", "locked_value", "rationale"],
    )
    gate6_lock_path = root / "config" / "gate6_external_evaluation_lock.tsv"
    gate6_lock.to_csv(gate6_lock_path, sep="\t", index=False)
    report = f"""# Gate 5 最终开发冻结与外部解封门槛

## Material Passport

- Origin Skill: academic-research-suite / experiment-agent
- Origin Mode: validate
- Origin Date: 2026-08-18
- Verification Status: VERIFIED
- Version Label: gate5_final_development_freeze_v1

## 判定

所有 Gate 5 开发、标签置换和敏感性门槛均已通过；最终 PCA5+Ridge 包及独立重放完全一致。当前状态为 **READY_FOR_EXPLICIT_EXTERNAL_OPEN_AUTHORIZATION**，并不代表已经读取或评价 GSE299759。

## 冻结模型

- 开发集：56 例（G2=39，G3=17）；
- 模型：PCA5+Ridge；C={model_summary['selected_C']}；
- 最终基因：30 个；
- Platt 截距/斜率：{model_summary['calibration_intercept']:.8f} / {model_summary['calibration_slope']:.8f}；
- 冻结 Youden 阈值：{model_summary['youden_threshold']:.8f}；
- OOF 概率哈希：`{model_summary['selected_C_oof_probability_sha256']}`。

## 跨平台边界

开发数据为 RMA 微阵列，外部数据为 bulk RNA-seq counts。外部计数将按预冻结的 CPM→log2(CPM+1)→47 例标签盲逐基因 z-score 转换。该方案允许预设的 AUROC 外部评价，但概率校准只能探索性解释；禁止联合 ComBat、外部重调参和缺失基因替换。

## Reproducibility

- 两次独立运行的参数数组、基因参数表、PCA 载荷、Ridge 系数、C 选择表和 OOF 校准概率均精确一致；
- 判定：**REPRODUCIBLE**；
- 外部矩阵在本阶段未打开。

## 下一门槛

只有获得明确的“打开外部集”指令后，才可按 `config/gate6_external_evaluation_lock.tsv` 执行一次性 GSE299759 评价。若缺失任一冻结基因，任务必须停止，不能看过标签后修订模型。
"""
    report_path = root / "reports" / "11_gate5_final_development_freeze_and_external_open_gate.md"
    report_path.write_text(report, encoding="utf-8")
    tracked = [model_summary_path, model_checks_path, reproducibility_path, gate6_lock_path, report_path]
    fingerprints = pd.DataFrame(
        [{"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)} for path in tracked]
    )
    fingerprints.to_csv(model_root / "gate5_external_open_gate_fingerprints.tsv", sep="\t", index=False)
    print(checks.to_string(index=False))


if __name__ == "__main__":
    main()
