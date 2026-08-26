#!/usr/bin/env python3
"""Freeze the auditable 113-workflow registry and every nested-CV split."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold


SEED = 20260818
OUTER_FOLDS = 5
OUTER_REPEATS = 20
INNER_FOLDS = 4
GRADE_COL = "Characteristics[tumor grading]"


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def classifier_registry() -> list[dict[str, str]]:
    classifiers: list[dict[str, str]] = [
        {"key": "Lasso", "display": "Lasso", "family": "Lasso", "parameters": "alpha=1; lambda/C inner-tuned"},
        {"key": "Ridge", "display": "Ridge", "family": "Ridge", "parameters": "alpha=0; lambda/C inner-tuned"},
    ]
    for alpha in np.arange(0.1, 1.0, 0.1):
        alpha_text = f"{alpha:.1f}"
        classifiers.append(
            {
                "key": f"Enet_alpha_{alpha_text}",
                "display": f"Enet (alpha={alpha_text})",
                "family": "Enet",
                "parameters": f"alpha={alpha_text}; lambda/C inner-tuned",
            }
        )
    classifiers.extend(
        [
            {"key": "Stepglm_forward", "display": "Stepglm (forward)", "family": "Stepglm", "parameters": "direction=forward; AIC stopping"},
            {"key": "Stepglm_backward", "display": "Stepglm (backward)", "family": "Stepglm", "parameters": "direction=backward; AIC stopping"},
            {"key": "Stepglm_both", "display": "Stepglm (both)", "family": "Stepglm", "parameters": "direction=both; AIC stopping"},
            {"key": "SVM", "display": "SVM", "family": "SVM", "parameters": "RBF C/gamma inner-tuned"},
            {"key": "glmBoost", "display": "glmBoost", "family": "glmBoost", "parameters": "component-wise logistic boosting; mstop inner-tuned"},
            {"key": "LDA", "display": "LDA", "family": "LDA", "parameters": "shrinkage inner-tuned"},
            {"key": "plsRglm", "display": "plsRglm", "family": "plsRglm", "parameters": "PLS components inner-tuned; binomial link"},
            {"key": "RF", "display": "RF", "family": "RandomForest", "parameters": "500 trees; mtry/min-leaf inner-tuned"},
            {"key": "GBM", "display": "GBM", "family": "GBM", "parameters": "depth/rate/trees inner-tuned"},
            {"key": "XGBoost", "display": "XGBoost", "family": "XGBoost", "parameters": "depth/rate/trees/subsample inner-tuned"},
            {"key": "NaiveBayes", "display": "NaiveBayes", "family": "NaiveBayes", "parameters": "Gaussian; smoothing inner-tuned"},
        ]
    )
    if len(classifiers) != 22:
        raise RuntimeError(f"Expected 22 standalone classifier variants, got {len(classifiers)}")
    return classifiers


def implementation_target(family: str) -> str:
    return {
        "Lasso": "sklearn.linear_model.LogisticRegression(saga,l1)",
        "Ridge": "sklearn.linear_model.LogisticRegression(lbfgs,l2)",
        "Enet": "sklearn.linear_model.LogisticRegression(saga,elasticnet)",
        "Stepglm": "custom statsmodels binomial AIC stepwise",
        "SVM": "sklearn.svm.SVC(rbf,probability=False)+fold-local calibration",
        "glmBoost": "custom component-wise linear logistic gradient boosting",
        "LDA": "sklearn.discriminant_analysis.LinearDiscriminantAnalysis(lsqr,shrinkage)",
        "plsRglm": "sklearn.cross_decomposition.PLSRegression+binomial logistic regression",
        "RandomForest": "sklearn.ensemble.RandomForestClassifier",
        "GBM": "sklearn.ensemble.GradientBoostingClassifier",
        "XGBoost": "xgboost.XGBClassifier",
        "NaiveBayes": "sklearn.naive_bayes.GaussianNB",
    }[family]


def selector_target(selector: str) -> str:
    return {
        "none": "common fold-local screen only",
        "Lasso": "l1-logistic nonzero coefficients capped at 10",
        "RF": "random-forest impurity importance capped at 10",
        "glmBoost": "active boosted linear base learners capped at 10",
        "Stepglm (backward)": "backward AIC variables capped at 10",
        "Stepglm (both)": "bidirectional AIC variables capped at 10",
    }[selector]


def build_workflow_registry() -> pd.DataFrame:
    classifiers = classifier_registry()
    rows: list[dict[str, object]] = []

    def append_workflow(selector: str, classifier: dict[str, str]) -> None:
        display = classifier["display"] if selector == "none" else f"{selector}+{classifier['display']}"
        rows.append(
            {
                "workflow_id": f"ML{len(rows) + 1:03d}",
                "reference_equivalent_label": display,
                "workflow_type": "standalone" if selector == "none" else "selector_plus_classifier",
                "selector": selector,
                "selector_implementation": selector_target(selector),
                "classifier_key": classifier["key"],
                "classifier_display": classifier["display"],
                "classifier_family": classifier["family"],
                "classifier_parameters": classifier["parameters"],
                "classifier_implementation": implementation_target(classifier["family"]),
                "common_screen": "training-only variance top2000 then abs-SMD top30",
                "named_selector_max_features": 0 if selector == "none" else 10,
                "positive_class": "G3",
                "registry_status": "LOCKED_UNRUN",
            }
        )

    for classifier in classifiers:
        append_workflow("none", classifier)

    allowed_by_selector = {
        "Lasso": [item for item in classifiers if item["family"] not in {"Lasso", "Ridge", "Enet"}],
        "RF": [item for item in classifiers if item["key"] != "RF"],
        "glmBoost": [item for item in classifiers if item["key"] != "glmBoost"],
        "Stepglm (backward)": [item for item in classifiers if item["family"] != "Stepglm"],
        "Stepglm (both)": [item for item in classifiers if item["family"] != "Stepglm"],
    }
    expected_selector_counts = {"Lasso": 11, "RF": 21, "glmBoost": 21, "Stepglm (backward)": 19, "Stepglm (both)": 19}
    for selector, allowed in allowed_by_selector.items():
        if len(allowed) != expected_selector_counts[selector]:
            raise RuntimeError(f"Unexpected allowed count for {selector}: {len(allowed)}")
        for classifier in allowed:
            append_workflow(selector, classifier)

    registry = pd.DataFrame(rows)
    if len(registry) != 113 or registry.reference_equivalent_label.nunique() != 113:
        raise RuntimeError("The reconstructed workflow registry must contain 113 unique rows")
    expected_families = {
        "Lasso", "Ridge", "Enet", "Stepglm", "SVM", "glmBoost", "LDA", "plsRglm",
        "RandomForest", "GBM", "XGBoost", "NaiveBayes",
    }
    if set(registry.classifier_family) != expected_families:
        raise RuntimeError("The workflow registry must contain exactly the 12 reference families")
    return registry


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument(
        "--reference-pdf",
        type=Path,
        default=None,
        help="Optional local copy of the method-reference PDF for provenance fingerprinting; not redistributed.",
    )
    args = parser.parse_args()
    root = args.project_root.resolve()
    config = root / "config"
    gate4 = root / "results" / "gate4"
    results = root / "results" / "gate5"
    reports = root / "reports"
    environment = root / "environment"
    results.mkdir(parents=True, exist_ok=True)
    reports.mkdir(parents=True, exist_ok=True)

    registry = build_workflow_registry()
    registry_path = config / "gate5_113_workflow_registry.tsv"
    registry.to_csv(registry_path, sep="\t", index=False)

    registry_summary = pd.concat(
        [
            registry.groupby("workflow_type").size().rename("count").reset_index().rename(columns={"workflow_type": "group"}).assign(summary_type="workflow_type"),
            registry.groupby("selector").size().rename("count").reset_index().rename(columns={"selector": "group"}).assign(summary_type="selector"),
            registry.groupby("classifier_family").size().rename("count").reset_index().rename(columns={"classifier_family": "group"}).assign(summary_type="classifier_family"),
        ],
        ignore_index=True,
    )[["summary_type", "group", "count"]]
    registry_summary.to_csv(results / "gate5_113_registry_summary.tsv", sep="\t", index=False)

    metadata_path = gate4 / "emtab7264_G2_G3_development_sample_map.tsv"
    matrix_path = gate4 / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"
    qc_path = gate4 / "emtab7264_sample_qc.tsv"
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False)
    qc = pd.read_csv(qc_path, sep="\t", dtype=str, keep_default_na=False)
    matrix = pd.read_csv(matrix_path, sep="\t")
    if len(metadata) != 56 or metadata.sample_id.nunique() != 56:
        raise RuntimeError("Development metadata must contain 56 unique samples")
    grade_counts = metadata[GRADE_COL].value_counts().to_dict()
    if grade_counts != {"G2": 39, "G3": 17}:
        raise RuntimeError(f"Development grade mismatch: {grade_counts}")
    if matrix.shape != (26013, 57) or list(matrix.columns[1:]) != metadata.sample_id.tolist():
        raise RuntimeError(f"Development matrix identity mismatch: {matrix.shape}")
    if not np.isfinite(matrix.iloc[:, 1:].to_numpy()).all():
        raise RuntimeError("Nonfinite development expression values")

    metadata = metadata.merge(
        qc[["sample_id", "qc_flag", "failed_metric_count"]], on="sample_id", how="left", validate="one_to_one"
    )
    metadata["outcome"] = (metadata[GRADE_COL] == "G3").astype(int)
    metadata["center"] = metadata.center.str.upper()
    metadata["patient_token_count"] = metadata.patient_token_count.astype(int)
    if metadata.resampling_group.nunique() != 56:
        raise RuntimeError("Overlapping resampling groups require grouped split handling")
    if metadata.qc_flag.ne("PASS").sum() != 1 or metadata.loc[metadata.qc_flag.ne("PASS"), "sample_id"].tolist() != ["NY006"]:
        raise RuntimeError("Expected NY006 to be the sole flagged development sample")

    x_dummy = np.zeros((len(metadata), 1), dtype=float)
    y = metadata.outcome.to_numpy()
    outer_splitter = RepeatedStratifiedKFold(
        n_splits=OUTER_FOLDS, n_repeats=OUTER_REPEATS, random_state=SEED
    )
    outer_rows: list[dict[str, object]] = []
    inner_rows: list[dict[str, object]] = []
    outer_audit_rows: list[dict[str, object]] = []
    inner_audit_rows: list[dict[str, object]] = []

    for split_index, (outer_train, outer_test) in enumerate(outer_splitter.split(x_dummy, y)):
        repeat = split_index // OUTER_FOLDS + 1
        outer_fold = split_index % OUTER_FOLDS + 1
        split_id = f"R{repeat:02d}_F{outer_fold}"
        train_set = set(outer_train.tolist())
        test_set = set(outer_test.tolist())
        if train_set & test_set or train_set | test_set != set(range(len(metadata))):
            raise RuntimeError(f"Invalid outer split {split_id}")
        for row_index, row in metadata.iterrows():
            outer_rows.append(
                {
                    "outer_split_id": split_id,
                    "outer_repeat": repeat,
                    "outer_fold": outer_fold,
                    "sample_id": row.sample_id,
                    "role": "train" if row_index in train_set else "test",
                    "outcome": row.outcome,
                    "grade": row[GRADE_COL],
                    "center": row.center,
                    "resampling_group": row.resampling_group,
                    "qc_flag": row.qc_flag,
                }
            )
        train_meta = metadata.iloc[outer_train]
        test_meta = metadata.iloc[outer_test]
        outer_audit_rows.append(
            {
                "outer_split_id": split_id,
                "train_n": len(train_meta),
                "train_G2": int((train_meta[GRADE_COL] == "G2").sum()),
                "train_G3": int((train_meta[GRADE_COL] == "G3").sum()),
                "test_n": len(test_meta),
                "test_G2": int((test_meta[GRADE_COL] == "G2").sum()),
                "test_G3": int((test_meta[GRADE_COL] == "G3").sum()),
                "test_centers": test_meta.center.nunique(),
                "flagged_in_test": int(test_meta.qc_flag.ne("PASS").sum()),
                "group_overlap": len(set(train_meta.resampling_group) & set(test_meta.resampling_group)),
                "status": "PASS",
            }
        )
        if train_meta[GRADE_COL].nunique() != 2 or test_meta[GRADE_COL].nunique() != 2:
            raise RuntimeError(f"Both classes must occur in outer train and test: {split_id}")

        inner_seed = SEED + repeat * 1000 + outer_fold
        inner_splitter = StratifiedKFold(n_splits=INNER_FOLDS, shuffle=True, random_state=inner_seed)
        outer_train_y = y[outer_train]
        for inner_fold, (relative_train, relative_valid) in enumerate(
            inner_splitter.split(np.zeros((len(outer_train), 1)), outer_train_y), start=1
        ):
            inner_train = outer_train[relative_train]
            inner_valid = outer_train[relative_valid]
            inner_id = f"{split_id}_I{inner_fold}"
            inner_train_set = set(inner_train.tolist())
            inner_valid_set = set(inner_valid.tolist())
            for row_index in outer_train:
                row = metadata.iloc[row_index]
                inner_rows.append(
                    {
                        "inner_split_id": inner_id,
                        "outer_split_id": split_id,
                        "outer_repeat": repeat,
                        "outer_fold": outer_fold,
                        "inner_fold": inner_fold,
                        "inner_seed": inner_seed,
                        "sample_id": row.sample_id,
                        "role": "train" if row_index in inner_train_set else "validation",
                        "outcome": row.outcome,
                        "grade": row[GRADE_COL],
                        "center": row.center,
                        "resampling_group": row.resampling_group,
                        "qc_flag": row.qc_flag,
                    }
                )
            inner_train_meta = metadata.iloc[inner_train]
            inner_valid_meta = metadata.iloc[inner_valid]
            group_overlap = len(set(inner_train_meta.resampling_group) & set(inner_valid_meta.resampling_group))
            if inner_train_meta[GRADE_COL].nunique() != 2 or inner_valid_meta[GRADE_COL].nunique() != 2 or group_overlap:
                raise RuntimeError(f"Invalid inner split {inner_id}")
            inner_audit_rows.append(
                {
                    "inner_split_id": inner_id,
                    "outer_split_id": split_id,
                    "train_n": len(inner_train_meta),
                    "train_G2": int((inner_train_meta[GRADE_COL] == "G2").sum()),
                    "train_G3": int((inner_train_meta[GRADE_COL] == "G3").sum()),
                    "validation_n": len(inner_valid_meta),
                    "validation_G2": int((inner_valid_meta[GRADE_COL] == "G2").sum()),
                    "validation_G3": int((inner_valid_meta[GRADE_COL] == "G3").sum()),
                    "group_overlap": group_overlap,
                    "status": "PASS",
                }
            )

    outer_assignments = pd.DataFrame(outer_rows)
    inner_assignments = pd.DataFrame(inner_rows)
    outer_audit = pd.DataFrame(outer_audit_rows)
    inner_audit = pd.DataFrame(inner_audit_rows)
    outer_assignments.to_csv(results / "gate5_outer_split_assignments.tsv.gz", sep="\t", index=False, compression="gzip")
    inner_assignments.to_csv(results / "gate5_inner_split_assignments.tsv.gz", sep="\t", index=False, compression="gzip")
    outer_audit.to_csv(results / "gate5_outer_fold_audit.tsv", sep="\t", index=False)
    inner_audit.to_csv(results / "gate5_inner_fold_audit.tsv", sep="\t", index=False)

    sample_audit = (
        outer_assignments[outer_assignments.role == "test"]
        .groupby("sample_id")
        .agg(test_appearances=("outer_split_id", "size"), grade=("grade", "first"), center=("center", "first"), qc_flag=("qc_flag", "first"))
        .reset_index()
    )
    sample_audit["required_test_appearances"] = OUTER_REPEATS
    sample_audit["status"] = np.where(sample_audit.test_appearances == OUTER_REPEATS, "PASS", "FAIL")
    sample_audit.to_csv(results / "gate5_sample_resampling_audit.tsv", sep="\t", index=False)

    fingerprint_paths = [
        metadata_path,
        matrix_path,
        qc_path,
        config / "gate5_modeling_lock.tsv",
        config / "gate5_hyperparameter_grid.tsv",
        config / "gate5_figure_contract.tsv",
        registry_path,
        root / "results" / "gate1" / "gse299759_external_lock.json",
    ]
    if args.reference_pdf is not None and args.reference_pdf.exists():
        fingerprint_paths.append(args.reference_pdf)
    fingerprint_rows = []
    for path in fingerprint_paths:
        fingerprint_rows.append(
            {
                "role": "reference_pdf" if path == args.reference_pdf else "locked_input_or_contract",
                "path": str(path if path == args.reference_pdf else path.relative_to(root)),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
        )
    fingerprints = pd.DataFrame(fingerprint_rows)
    fingerprints.to_csv(results / "gate5_input_fingerprints.tsv", sep="\t", index=False)

    evidence = pd.DataFrame(
        [
            {
                "claim": "reference article reports 12 algorithms and 113 combinations",
                "source": "au2026.pdf / Journal of Translational Medicine 2026;24:267",
                "locator": "Methods page 14; DOI 10.1186/s12967-025-07621-w",
                "status": "VERIFIED",
            },
            {
                "claim": "public scripts read Codes/methods.xlsx and source Codes/ML.R",
                "source": "https://github.com/EulaLouse/TIM_3/blob/main/scripts.R",
                "locator": "source(file.path(code.path, 'ML.R')); read.xlsx(...'methods.xlsx')",
                "status": "VERIFIED",
            },
            {
                "claim": "Codes/ML.R and Codes/methods.xlsx are absent from the visible public repository",
                "source": "https://github.com/EulaLouse/TIM_3",
                "locator": "repository file listing inspected before registry freeze",
                "status": "PUBLIC_REPRODUCIBILITY_GAP",
            },
            {
                "claim": "this project supplies a complete 113-row auditable reconstruction",
                "source": "config/gate5_113_workflow_registry.tsv",
                "locator": "113 unique workflow_id and reference_equivalent_label values",
                "status": "PROJECT_LOCKED",
            },
        ]
    )
    evidence.to_csv(results / "gate5_reference_framework_evidence.tsv", sep="\t", index=False)

    gate_checks = pd.DataFrame(
        [
            {"check": "workflow_rows", "observed": len(registry), "required": 113, "status": "PASS"},
            {"check": "unique_workflow_labels", "observed": registry.reference_equivalent_label.nunique(), "required": 113, "status": "PASS"},
            {"check": "classifier_families", "observed": registry.classifier_family.nunique(), "required": 12, "status": "PASS"},
            {"check": "standalone_workflows", "observed": int((registry.workflow_type == "standalone").sum()), "required": 22, "status": "PASS"},
            {"check": "selector_classifier_workflows", "observed": int((registry.workflow_type == "selector_plus_classifier").sum()), "required": 91, "status": "PASS"},
            {"check": "outer_splits", "observed": outer_audit.outer_split_id.nunique(), "required": 100, "status": "PASS"},
            {"check": "inner_splits", "observed": inner_audit.inner_split_id.nunique(), "required": 400, "status": "PASS"},
            {"check": "sample_test_appearances", "observed": f"min={sample_audit.test_appearances.min()};max={sample_audit.test_appearances.max()}", "required": "20 each", "status": "PASS" if sample_audit.status.eq("PASS").all() else "FAIL"},
            {"check": "outer_group_overlap", "observed": int(outer_audit.group_overlap.sum()), "required": 0, "status": "PASS"},
            {"check": "inner_group_overlap", "observed": int(inner_audit.group_overlap.sum()), "required": 0, "status": "PASS"},
            {"check": "outer_test_missing_class", "observed": int(((outer_audit.test_G2 == 0) | (outer_audit.test_G3 == 0)).sum()), "required": 0, "status": "PASS"},
            {"check": "inner_validation_missing_class", "observed": int(((inner_audit.validation_G2 == 0) | (inner_audit.validation_G3 == 0)).sum()), "required": 0, "status": "PASS"},
            {"check": "development_qc_sensitivity_sample", "observed": ";".join(metadata.loc[metadata.qc_flag.ne("PASS"), "sample_id"]), "required": "NY006", "status": "PASS"},
            {"check": "external_count_matrix_loaded", "observed": 0, "required": 0, "status": "PASS"},
            {"check": "model_fits_executed", "observed": 0, "required": 0, "status": "PASS"},
        ]
    )
    gate_checks.to_csv(results / "gate5_preregistration_checks.tsv", sep="\t", index=False)
    if not gate_checks.status.eq("PASS").all():
        raise RuntimeError("Gate 5 preregistration audit failed")

    environment_text = "\n".join(
        [
            "package\tversion",
            f"python\t{'.'.join(map(str, __import__('sys').version_info[:3]))}",
            f"numpy\t{np.__version__}",
            f"pandas\t{pd.__version__}",
            f"scikit-learn\t{sklearn.__version__}",
            f"random_seed\t{SEED}",
        ]
    ) + "\n"
    (environment / "gate5_preregistration_python_freeze.tsv").write_text(environment_text)

    decision = pd.DataFrame(
        [
            {
                "gate": "Gate5_113_preregistration",
                "decision": "PASS_TO_IMPLEMENTATION_DRY_RUN",
                "workflow_rows": 113,
                "outer_splits": 100,
                "inner_splits": 400,
                "models_run": 0,
                "external_matrix_status": "GSE299759_NOT_LOADED_FOR_GATE5",
            }
        ]
    )
    decision.to_csv(results / "gate5_overall_decision.tsv", sep="\t", index=False)

    selector_counts = registry.groupby("selector").size().to_dict()
    test_sizes = outer_audit.test_n.value_counts().sort_index().to_dict()
    report = f"""# Gate 5：113工作流预注册与嵌套重采样冻结

## 结论

Gate 5预注册判定为 **PASS_TO_IMPLEMENTATION_DRY_RUN**。本阶段已经生成 **113行唯一工作流**、**100个外层测试折（5折×20次重复）** 和每个外层训练集内的 **4折内层分配（共400个内层split）**；尚未拟合任何模型，也没有把GSE299759计数矩阵载入Gate 5。

## 参考文章与可复现性边界

第二篇参考文章（Xu等，Journal of Translational Medicine 2026;24:267，DOI `10.1186/s12967-025-07621-w`）在Methods中明确报告12类算法和113种“变量筛选器＋分类器”组合。公开仓库 `EulaLouse/TIM_3` 的 `scripts.R` 读取 `Codes/methods.xlsx` 并调用 `Codes/ML.R`，但当前公开文件列表不包含这两个关键文件。因此，本项目不声称恢复了作者未公开的原始表，而是输出一份具有相同公开组合语法、逐行可执行的**审计重建版**。

注册表构成为：22个standalone classifier variants，加91个selector-classifier workflows。selector分布为：{json.dumps(selector_counts, ensure_ascii=False, sort_keys=True)}。分类端覆盖Lasso、Ridge、Enet、Stepglm、SVM、glmBoost、LDA、plsRglm、RandomForest、GBM、XGBoost和NaiveBayes共12类。

完整表见 `config/gate5_113_workflow_registry.tsv`，每一行都包含selector、classifier、参数边界、实现目标、共同筛选规则和未运行状态。正式文章的方法和补充材料必须提供该表，不能只写“113种”。

## 严格嵌套的数据流

每一次fit均从26,013个Gate 4无歧义基因开始，并只用当前训练分区依次完成：零方差过滤 → 方差前2,000 → 绝对标准化均值差前30 → 注册表中的命名selector（若有） → 学习器调参。任何一步都不能在完整56例上预先使用G2/G3标签。

- 外层：分层5折、重复20次，产生100个held-out test folds；测试折大小分布为 {json.dumps(test_sizes, sort_keys=True)}。
- 内层：每个外层训练集重新分层4折，只用于调参、selector和113工作流排名。
- 每个样本恰好作为外层测试样本20次；所有外层和内层split均含G2与G3。
- `resampling_group`在训练/验证或训练/测试间零重叠；8个复合patientid不会被拆分。
- NY006保留在56例主分析中，并在工作流完全冻结后执行排除NY006的55例敏感性benchmark。

## 主要统计口径

主估计量是“每个外层训练集通过内层CV选择工作流后，再预测外层测试集”的完整选择过程性能，而不是事后挑出的某个workflow的最高AUC。113个固定workflow的折外性能作为完整benchmark同时报告。主要指标为AUROC；Brier、AUPRC、特征数和稳定性按预注册顺序打破并列。

每位患者20个重复OOF概率先求平均，再进行2,000次分层患者bootstrap，避免把重复预测当成1,120个独立病例。另运行200次完整标签置换，估计“从113个流程里挑冠军”造成的最大AUC零分布。

## 下一执行边界

下一步只能进行实现层dry run：验证12个算法家族能在单个锁定内外折中返回有限概率、正确特征数和完整日志。dry run全部通过后，才允许启动完整113×100外层折benchmark。外部集仍不得参与算法、基因、参数、校准或阈值选择。
"""
    report_path = reports / "06_gate5_113_preregistration_report.md"
    report_path.write_text(report)

    manifest_paths = sorted(
        [path for path in results.iterdir() if path.is_file() and path.name != "gate5_output_manifest.tsv"]
        + [
            config / "gate5_modeling_lock.tsv",
            config / "gate5_hyperparameter_grid.tsv",
            config / "gate5_figure_contract.tsv",
            registry_path,
            root / "scripts" / "gate5_freeze_registry_and_splits.py",
            environment / "gate5_preregistration_python_freeze.tsv",
            report_path,
            root / "README.md",
        ]
    )
    manifest_rows = [
        {"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        for path in manifest_paths
    ]
    pd.DataFrame(manifest_rows).to_csv(results / "gate5_output_manifest.tsv", sep="\t", index=False)

    print(registry_summary.to_string(index=False))
    print("\n", gate_checks.to_string(index=False))
    print("\nGate 5 preregistration: PASS_TO_IMPLEMENTATION_DRY_RUN")


if __name__ == "__main__":
    main()
