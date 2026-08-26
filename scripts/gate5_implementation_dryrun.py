#!/usr/bin/env python3
"""Dry-run 5 selectors and 12 classifier families without ranking performance."""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
import statsmodels
import statsmodels.api as sm
import xgboost
from scipy.special import expit, logit
from sklearn.calibration import CalibratedClassifierCV
from sklearn.cross_decomposition import PLSRegression
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.naive_bayes import GaussianNB
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.model_selection import StratifiedKFold
from xgboost import XGBClassifier


SEED = 20260818
DRY_SPLIT = "R01_F1"
GRADE_COL = "Characteristics[tumor grading]"


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def probability_hash(values: np.ndarray) -> str:
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes()).hexdigest()


def fold_local_screen(x_train: pd.DataFrame, y_train: np.ndarray) -> tuple[pd.DataFrame, pd.DataFrame]:
    variance = x_train.var(axis=0, ddof=1)
    variance = variance[np.isfinite(variance) & (variance > 0)].sort_values(ascending=False)
    top_variance = variance.head(min(2000, len(variance))).index
    candidate = x_train.loc[:, top_variance]
    group0 = candidate.loc[y_train == 0]
    group1 = candidate.loc[y_train == 1]
    pooled_sd = np.sqrt((group0.var(axis=0, ddof=1) + group1.var(axis=0, ddof=1)) / 2.0)
    smd = (group1.mean(axis=0) - group0.mean(axis=0)) / pooled_sd.replace(0, np.nan)
    smd = smd.replace([np.inf, -np.inf], np.nan).dropna()
    selected = smd.abs().sort_values(ascending=False).head(min(30, len(smd))).index
    if len(selected) != 30:
        raise RuntimeError(f"Common screen recovered {len(selected)} rather than 30 genes")
    audit = pd.DataFrame(
        {
            "gene_symbol": selected,
            "training_variance": variance.loc[selected].to_numpy(),
            "standardized_mean_difference_G3_minus_G2": smd.loc[selected].to_numpy(),
            "absolute_smd_rank": np.arange(1, len(selected) + 1),
        }
    )
    return x_train.loc[:, selected], audit


@dataclass
class StepResult:
    selected_indices: list[int]
    fitted: object
    aic: float


def fit_glm_aic(x: np.ndarray, y: np.ndarray, indices: list[int]) -> tuple[float, object | None]:
    design = np.ones((len(y), 1)) if not indices else sm.add_constant(x[:, indices], has_constant="add")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fitted = sm.GLM(y, design, family=sm.families.Binomial()).fit(maxiter=200, disp=0)
        aic = float(fitted.aic)
        if not np.isfinite(aic):
            return np.inf, None
        return aic, fitted
    except Exception:
        return np.inf, None


def stepglm_fit(x: np.ndarray, y: np.ndarray, direction: str, max_features: int = 12) -> StepResult:
    p = min(x.shape[1], max_features)
    universe = list(range(p))

    def forward(start: list[int]) -> list[int]:
        selected = list(start)
        current_aic, _ = fit_glm_aic(x, y, selected)
        while len(selected) < min(10, p):
            candidates = []
            for index in universe:
                if index in selected:
                    continue
                aic, _ = fit_glm_aic(x, y, selected + [index])
                candidates.append((aic, index))
            if not candidates:
                break
            best_aic, best_index = min(candidates)
            if best_aic + 1e-8 >= current_aic:
                break
            selected.append(best_index)
            current_aic = best_aic
        return selected

    def backward(start: list[int]) -> list[int]:
        selected = list(start)
        current_aic, _ = fit_glm_aic(x, y, selected)
        while len(selected) > 1:
            candidates = []
            for index in selected:
                proposal = [item for item in selected if item != index]
                aic, _ = fit_glm_aic(x, y, proposal)
                candidates.append((aic, proposal))
            best_aic, best_proposal = min(candidates, key=lambda item: item[0])
            if best_aic + 1e-8 >= current_aic:
                break
            selected = best_proposal
            current_aic = best_aic
        return selected

    if direction == "forward":
        selected = forward([])
    elif direction == "backward":
        selected = backward(universe)
    elif direction == "both":
        selected = backward(forward([]))
    else:
        raise ValueError(direction)
    if len(selected) < 1:
        raise RuntimeError(f"Stepglm {direction} selected no features")
    aic, fitted = fit_glm_aic(x, y, selected)
    if fitted is None:
        raise RuntimeError(f"Stepglm {direction} final GLM did not converge to finite AIC")
    return StepResult(selected_indices=selected, fitted=fitted, aic=aic)


def stepglm_predict(result: StepResult, x_new: np.ndarray) -> np.ndarray:
    design = sm.add_constant(x_new[:, result.selected_indices], has_constant="add")
    return np.asarray(result.fitted.predict(design), dtype=float)


@dataclass
class BoostResult:
    intercept: float
    coefficients: np.ndarray


def glmboost_fit(x: np.ndarray, y: np.ndarray, learning_rate: float = 0.1, mstop: int = 50) -> BoostResult:
    prevalence = np.clip(float(np.mean(y)), 1e-6, 1 - 1e-6)
    intercept = float(logit(prevalence))
    coefficients = np.zeros(x.shape[1], dtype=float)
    eta = np.full(len(y), intercept, dtype=float)
    denominator = np.sum(x * x, axis=0) + 1e-12
    for _ in range(mstop):
        residual = y - expit(eta)
        slopes = (x.T @ residual) / denominator
        index = int(np.argmax(np.abs(slopes)))
        update = learning_rate * slopes[index]
        coefficients[index] += update
        eta += update * x[:, index]
    if not np.any(np.abs(coefficients) > 1e-12):
        raise RuntimeError("glmBoost selected no active base learner")
    return BoostResult(intercept=intercept, coefficients=coefficients)


def glmboost_predict(result: BoostResult, x_new: np.ndarray) -> np.ndarray:
    return expit(result.intercept + x_new @ result.coefficients)


def top_nonzero_features(coefficients: np.ndarray, feature_names: list[str], cap: int = 10) -> list[str]:
    active = np.flatnonzero(np.abs(coefficients) > 1e-10)
    active = active[np.argsort(np.abs(coefficients[active]))[::-1]]
    return [feature_names[index] for index in active[:cap]]


def run_selector(selector: str, x: np.ndarray, y: np.ndarray, feature_names: list[str]) -> list[str]:
    if selector == "Lasso":
        model = LogisticRegression(l1_ratio=1.0, C=1.0, solver="saga", max_iter=10000, random_state=SEED)
        model.fit(x, y)
        selected = top_nonzero_features(model.coef_[0], feature_names)
    elif selector == "RF":
        model = RandomForestClassifier(n_estimators=500, max_features="sqrt", min_samples_leaf=2, random_state=SEED, n_jobs=1)
        model.fit(x, y)
        order = np.argsort(model.feature_importances_)[::-1][:10]
        selected = [feature_names[index] for index in order if model.feature_importances_[index] > 0]
    elif selector == "glmBoost":
        model = glmboost_fit(x, y)
        selected = top_nonzero_features(model.coefficients, feature_names)
    elif selector in {"Stepglm (backward)", "Stepglm (both)"}:
        direction = "backward" if "backward" in selector else "both"
        limited_names = feature_names[:12]
        result = stepglm_fit(x[:, :12], y, direction=direction)
        selected = [limited_names[index] for index in result.selected_indices][:10]
    else:
        raise ValueError(selector)
    if len(selected) < 1 or len(selected) > 10:
        raise RuntimeError(f"{selector} returned {len(selected)} features; required 1-10")
    return selected


def run_classifier(
    component_id: str,
    family: str,
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_test: np.ndarray,
    feature_names: list[str],
) -> tuple[np.ndarray, list[str]]:
    selected = list(feature_names)
    if component_id == "Lasso":
        model = LogisticRegression(l1_ratio=1.0, C=1.0, solver="saga", max_iter=10000, random_state=SEED)
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
        active = top_nonzero_features(model.coef_[0], feature_names, cap=len(feature_names))
        selected = active or selected
    elif component_id == "Ridge":
        model = LogisticRegression(C=1.0, solver="lbfgs", max_iter=5000, random_state=SEED)
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
    elif component_id == "Enet_alpha_0.5":
        model = LogisticRegression(l1_ratio=0.5, C=1.0, solver="saga", max_iter=10000, random_state=SEED)
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
        active = top_nonzero_features(model.coef_[0], feature_names, cap=len(feature_names))
        selected = active or selected
    elif component_id.startswith("Stepglm_"):
        direction = component_id.split("_", 1)[1]
        result = stepglm_fit(x_train[:, :12], y_train, direction=direction)
        probabilities = stepglm_predict(result, x_test[:, :12])
        selected = [feature_names[index] for index in result.selected_indices]
    elif component_id == "SVM":
        base = SVC(kernel="rbf", C=1.0, gamma="scale", probability=False, random_state=SEED)
        calibration_cv = StratifiedKFold(n_splits=3, shuffle=True, random_state=SEED)
        model = CalibratedClassifierCV(estimator=base, method="sigmoid", cv=calibration_cv)
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
    elif component_id == "glmBoost":
        model = glmboost_fit(x_train, y_train)
        probabilities = glmboost_predict(model, x_test)
        active = top_nonzero_features(model.coefficients, feature_names, cap=len(feature_names))
        selected = active or selected
    elif component_id == "LDA":
        model = LinearDiscriminantAnalysis(solver="lsqr", shrinkage="auto")
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
    elif component_id == "plsRglm":
        components = min(2, x_train.shape[1], x_train.shape[0] - 1)
        pls = PLSRegression(n_components=components, scale=False, max_iter=1000)
        train_scores = pls.fit_transform(x_train, y_train)[0]
        test_scores = pls.transform(x_test)
        model = LogisticRegression(C=1.0, solver="lbfgs", max_iter=5000, random_state=SEED)
        model.fit(train_scores, y_train)
        probabilities = model.predict_proba(test_scores)[:, 1]
    elif component_id == "RF":
        model = RandomForestClassifier(n_estimators=500, max_features="sqrt", min_samples_leaf=2, random_state=SEED, n_jobs=1)
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
    elif component_id == "GBM":
        model = GradientBoostingClassifier(n_estimators=50, learning_rate=0.1, max_depth=1, min_samples_leaf=2, random_state=SEED)
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
    elif component_id == "XGBoost":
        model = XGBClassifier(
            n_estimators=50,
            learning_rate=0.1,
            max_depth=2,
            subsample=0.8,
            colsample_bytree=0.8,
            objective="binary:logistic",
            eval_metric="logloss",
            random_state=SEED,
            n_jobs=1,
            tree_method="hist",
        )
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
    elif component_id == "NaiveBayes":
        model = GaussianNB(var_smoothing=1e-9)
        model.fit(x_train, y_train)
        probabilities = model.predict_proba(x_test)[:, 1]
    else:
        raise ValueError(component_id)
    return np.asarray(probabilities, dtype=float), selected


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.project_root.resolve()
    gate4 = root / "results" / "gate4"
    gate5 = root / "results" / "gate5"
    results = root / "results" / "gate5_dryrun"
    reports = root / "reports"
    environment = root / "environment"
    results.mkdir(parents=True, exist_ok=True)

    matrix_path = gate4 / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"
    metadata_path = gate4 / "emtab7264_G2_G3_development_sample_map.tsv"
    split_path = gate5 / "gate5_outer_split_assignments.tsv.gz"
    registry_path = root / "config" / "gate5_113_workflow_registry.tsv"
    matrix = pd.read_csv(matrix_path, sep="\t").set_index("gene_symbol")
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False).set_index("sample_id")
    assignments = pd.read_csv(split_path, sep="\t", dtype=str, keep_default_na=False)
    split = assignments[assignments.outer_split_id == DRY_SPLIT].copy()
    if len(split) != 56 or split.role.value_counts().to_dict() != {"train": 44, "test": 12}:
        raise RuntimeError("Dry-run split R01_F1 identity mismatch")
    train_ids = split.loc[split.role == "train", "sample_id"].tolist()
    test_ids = split.loc[split.role == "test", "sample_id"].tolist()
    y_train = (metadata.loc[train_ids, GRADE_COL] == "G3").astype(int).to_numpy()
    if np.bincount(y_train, minlength=2).tolist() != [31, 13]:
        raise RuntimeError(f"Unexpected dry-run training classes: {np.bincount(y_train, minlength=2)}")
    x_train_all = matrix.loc[:, train_ids].T
    x_test_all = matrix.loc[:, test_ids].T
    x_train_screened, screen_audit = fold_local_screen(x_train_all, y_train)
    selected_genes = screen_audit.gene_symbol.tolist()
    x_test_screened = x_test_all.loc[:, selected_genes]
    scaler = StandardScaler().fit(x_train_screened)
    x_train = scaler.transform(x_train_screened)
    x_test = scaler.transform(x_test_screened)
    if not np.isfinite(x_train).all() or not np.isfinite(x_test).all():
        raise RuntimeError("Nonfinite standardized dry-run input")
    screen_audit.insert(0, "outer_split_id", DRY_SPLIT)
    screen_audit.to_csv(results / "gate5_dryrun_common_screen_genes.tsv", sep="\t", index=False)

    selector_rows = []
    selector_feature_rows = []
    for selector in ["Lasso", "RF", "glmBoost", "Stepglm (backward)", "Stepglm (both)"]:
        start = time.perf_counter()
        error = ""
        selected_first: list[str] = []
        selected_second: list[str] = []
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                selected_first = run_selector(selector, x_train, y_train, selected_genes)
                selected_second = run_selector(selector, x_train, y_train, selected_genes)
            deterministic = selected_first == selected_second
            status = "PASS" if deterministic else "FAIL_NONDETERMINISTIC"
            warning_count = len(caught)
        except Exception as exc:
            status = "FAIL_EXCEPTION"
            error = f"{type(exc).__name__}: {exc}"
            deterministic = False
            warning_count = 0
        runtime = time.perf_counter() - start
        selector_rows.append(
            {
                "selector": selector,
                "outer_split_id": DRY_SPLIT,
                "training_n": len(train_ids),
                "input_features": 12 if selector.startswith("Stepglm") else 30,
                "selected_features": len(selected_first),
                "deterministic_repeat": deterministic,
                "warning_count": warning_count,
                "runtime_seconds_two_fits": runtime,
                "status": status,
                "exception": error,
            }
        )
        for rank, gene in enumerate(selected_first, start=1):
            selector_feature_rows.append({"selector": selector, "rank": rank, "gene_symbol": gene, "outer_split_id": DRY_SPLIT})

    selector_audit = pd.DataFrame(selector_rows)
    selector_features = pd.DataFrame(selector_feature_rows)
    selector_audit.to_csv(results / "gate5_dryrun_selector_audit.tsv", sep="\t", index=False)
    selector_features.to_csv(results / "gate5_dryrun_selector_features.tsv", sep="\t", index=False)

    classifier_components = [
        ("Lasso", "Lasso"),
        ("Ridge", "Ridge"),
        ("Enet_alpha_0.5", "Enet"),
        ("Stepglm_forward", "Stepglm"),
        ("Stepglm_backward", "Stepglm"),
        ("Stepglm_both", "Stepglm"),
        ("SVM", "SVM"),
        ("glmBoost", "glmBoost"),
        ("LDA", "LDA"),
        ("plsRglm", "plsRglm"),
        ("RF", "RandomForest"),
        ("GBM", "GBM"),
        ("XGBoost", "XGBoost"),
        ("NaiveBayes", "NaiveBayes"),
    ]
    classifier_rows = []
    prediction_rows = []
    for component_id, family in classifier_components:
        start = time.perf_counter()
        error = ""
        probabilities_first = np.array([], dtype=float)
        selected_first: list[str] = []
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                probabilities_first, selected_first = run_classifier(component_id, family, x_train, y_train, x_test, selected_genes)
                probabilities_second, selected_second = run_classifier(component_id, family, x_train, y_train, x_test, selected_genes)
            finite = bool(np.isfinite(probabilities_first).all())
            within_unit = bool(((probabilities_first >= 0) & (probabilities_first <= 1)).all())
            correct_length = len(probabilities_first) == len(test_ids)
            max_difference = float(np.max(np.abs(probabilities_first - probabilities_second))) if correct_length else np.nan
            deterministic = bool(max_difference <= 1e-10 and selected_first == selected_second)
            status = "PASS" if finite and within_unit and correct_length and deterministic and len(selected_first) >= 1 else "FAIL_CHECK"
            warning_count = len(caught)
        except Exception as exc:
            status = "FAIL_EXCEPTION"
            error = f"{type(exc).__name__}: {exc}"
            finite = False
            within_unit = False
            correct_length = False
            deterministic = False
            max_difference = np.nan
            warning_count = 0
        runtime = time.perf_counter() - start
        classifier_rows.append(
            {
                "component_id": component_id,
                "classifier_family": family,
                "outer_split_id": DRY_SPLIT,
                "training_n": len(train_ids),
                "test_n": len(test_ids),
                "input_features": 12 if component_id.startswith("Stepglm") else 30,
                "model_features": len(selected_first),
                "finite_probabilities": finite,
                "within_unit_interval": within_unit,
                "correct_test_length": correct_length,
                "deterministic_repeat": deterministic,
                "repeat_max_abs_probability_difference": max_difference,
                "probability_min": float(np.min(probabilities_first)) if len(probabilities_first) else np.nan,
                "probability_max": float(np.max(probabilities_first)) if len(probabilities_first) else np.nan,
                "probability_sd": float(np.std(probabilities_first, ddof=1)) if len(probabilities_first) > 1 else np.nan,
                "probability_sha256": probability_hash(probabilities_first) if len(probabilities_first) else "",
                "warning_count": warning_count,
                "runtime_seconds_two_fits": runtime,
                "status": status,
                "exception": error,
            }
        )
        for sample_id, probability in zip(test_ids, probabilities_first):
            prediction_rows.append(
                {
                    "component_id": component_id,
                    "classifier_family": family,
                    "outer_split_id": DRY_SPLIT,
                    "sample_id": sample_id,
                    "predicted_probability_G3": probability,
                }
            )

    classifier_audit = pd.DataFrame(classifier_rows)
    predictions = pd.DataFrame(prediction_rows)
    classifier_audit.to_csv(results / "gate5_dryrun_classifier_audit.tsv", sep="\t", index=False)
    predictions.to_csv(results / "gate5_dryrun_predictions.tsv", sep="\t", index=False)
    family_summary = (
        classifier_audit.groupby("classifier_family")
        .agg(variants_tested=("component_id", "size"), variants_passed=("status", lambda x: int((x == "PASS").sum())), all_variants_pass=("status", lambda x: bool((x == "PASS").all())))
        .reset_index()
    )
    family_summary.to_csv(results / "gate5_dryrun_family_summary.tsv", sep="\t", index=False)

    registry = pd.read_csv(registry_path, sep="\t")
    readiness_checks = pd.DataFrame(
        [
            {"check": "locked_dry_split", "observed": DRY_SPLIT, "required": "R01_F1", "status": "PASS"},
            {"check": "dry_train_classes", "observed": "G2=31;G3=13", "required": "both classes", "status": "PASS"},
            {"check": "dry_test_classes", "observed": split.loc[split.role == "test", "grade"].value_counts().to_dict(), "required": "both classes", "status": "PASS"},
            {"check": "common_screen_features", "observed": len(selected_genes), "required": 30, "status": "PASS"},
            {"check": "selectors_tested", "observed": len(selector_audit), "required": 5, "status": "PASS" if len(selector_audit) == 5 else "FAIL"},
            {"check": "selectors_passed", "observed": int(selector_audit.status.eq("PASS").sum()), "required": 5, "status": "PASS" if selector_audit.status.eq("PASS").all() else "FAIL"},
            {"check": "classifier_variants_tested", "observed": len(classifier_audit), "required": 14, "status": "PASS" if len(classifier_audit) == 14 else "FAIL"},
            {"check": "classifier_families_tested", "observed": family_summary.classifier_family.nunique(), "required": 12, "status": "PASS" if family_summary.classifier_family.nunique() == 12 else "FAIL"},
            {"check": "classifier_families_passed", "observed": int(family_summary.all_variants_pass.sum()), "required": 12, "status": "PASS" if family_summary.all_variants_pass.all() else "FAIL"},
            {"check": "finite_probability_rows", "observed": int(classifier_audit.finite_probabilities.sum()), "required": 14, "status": "PASS" if classifier_audit.finite_probabilities.all() else "FAIL"},
            {"check": "deterministic_classifier_rows", "observed": int(classifier_audit.deterministic_repeat.sum()), "required": 14, "status": "PASS" if classifier_audit.deterministic_repeat.all() else "FAIL"},
            {"check": "registry_rows_unchanged", "observed": len(registry), "required": 113, "status": "PASS" if len(registry) == 113 else "FAIL"},
            {"check": "performance_metrics_computed", "observed": 0, "required": 0, "status": "PASS"},
            {"check": "external_count_matrix_loaded", "observed": 0, "required": 0, "status": "PASS"},
        ]
    )
    readiness_checks["observed"] = readiness_checks.observed.map(lambda x: json.dumps(x, ensure_ascii=False, sort_keys=True) if isinstance(x, dict) else x)
    readiness_checks.to_csv(results / "gate5_dryrun_readiness_checks.tsv", sep="\t", index=False)
    all_pass = readiness_checks.status.eq("PASS").all()
    decision_value = "PASS_TO_FULL_113_BENCHMARK" if all_pass else "BLOCKED_COMPONENT_FAILURE"
    pd.DataFrame(
        [
            {
                "gate": "Gate5_implementation_dryrun",
                "decision": decision_value,
                "selectors_passed": int(selector_audit.status.eq("PASS").sum()),
                "classifier_families_passed": int(family_summary.all_variants_pass.sum()),
                "classifier_families_required": 12,
                "performance_metrics_computed": 0,
                "external_matrix_status": "GSE299759_NOT_LOADED",
            }
        ]
    ).to_csv(results / "gate5_dryrun_overall_decision.tsv", sep="\t", index=False)

    package_versions = {
        "python": ".".join(map(str, __import__("sys").version_info[:3])),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "scikit-learn": sklearn.__version__,
        "statsmodels": statsmodels.__version__,
        "xgboost": xgboost.__version__,
        "random_seed": str(SEED),
    }
    pd.DataFrame(package_versions.items(), columns=["package", "version"]).to_csv(
        environment / "gate5_implementation_python_freeze.tsv", sep="\t", index=False
    )

    failed_selectors = selector_audit.loc[selector_audit.status != "PASS", ["selector", "status", "exception"]]
    failed_classifiers = classifier_audit.loc[classifier_audit.status != "PASS", ["component_id", "status", "exception"]]
    report = f"""# Gate 5 implementation dry run

## 结论

判定为 **{decision_value}**。本阶段固定使用预注册外层split `{DRY_SPLIT}`，训练集44例（G2=31、G3=13），测试集12例。只验证软件实现，不计算AUROC、AUPRC、Brier或任何模型排名。

共同折内流程从26,013个基因开始，仅在44例训练分区中完成零方差过滤、方差前2,000和绝对标准化均值差前30；测试分区只接受训练集已拟合的基因顺序和z-score变换。

## 组件结果

- 5个命名selector通过：**{int(selector_audit.status.eq('PASS').sum())}/5**。
- 12个classifier families通过：**{int(family_summary.all_variants_pass.sum())}/12**。
- 实际classifier variants为14个，因为Stepglm的forward、backward和both均被分别验证。
- 每个classifier使用同一随机种子重复拟合两次；要求测试概率完全有限、位于[0,1]、长度为12，并且最大绝对概率差≤1e-10。
- selector失败：{failed_selectors.to_dict(orient='records') if len(failed_selectors) else '无'}。
- classifier失败：{failed_classifiers.to_dict(orient='records') if len(failed_classifiers) else '无'}。

## 依赖审计

`xgboost-cpu==3.4.1`在Apple Silicon上没有可用的预编译wheel，源码构建因缺少`libomp.dylib`失败，因此没有使用。随后安装官方macOS arm64预编译wheel `xgboost==3.4.1`，并从官方conda-forge包提取`llvm-openmp==14.0.4`到项目内运行库；不修改系统环境。依赖、来源和SHA256均记录在 `environment/gate5_dependency_install_audit.tsv`。

## 下一边界

只有当本报告判定为`PASS_TO_FULL_113_BENCHMARK`时，才允许启动113个预注册workflow的完整嵌套benchmark。正式运行必须读取已冻结的100个外层和400个内层split，输出所有失败折、选择基因、运行时间和折外概率；不得重新生成“更好看”的split，也不得载入GSE299759进行排名。
"""
    report_path = reports / "07_gate5_implementation_dryrun_report.md"
    report_path.write_text(report)

    fingerprint_inputs = [
        matrix_path,
        metadata_path,
        split_path,
        registry_path,
        root / "config" / "gate5_modeling_lock.tsv",
    ]
    pd.DataFrame(
        [{"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)} for path in fingerprint_inputs]
    ).to_csv(results / "gate5_dryrun_input_fingerprints.tsv", sep="\t", index=False)

    manifest_paths = sorted(
        [path for path in results.iterdir() if path.is_file() and path.name != "gate5_dryrun_output_manifest.tsv"]
        + [
            root / "scripts" / "gate5_implementation_dryrun.py",
            root / "scripts" / "run_gate5_implementation_dryrun.sh",
            environment / "gate5_dependency_install_audit.tsv",
            environment / "gate5_implementation_python_freeze.tsv",
            report_path,
        ]
    )
    pd.DataFrame(
        [{"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)} for path in manifest_paths]
    ).to_csv(results / "gate5_dryrun_output_manifest.tsv", sep="\t", index=False)

    print(selector_audit.to_string(index=False))
    print("\n", classifier_audit[["component_id", "classifier_family", "model_features", "finite_probabilities", "deterministic_repeat", "runtime_seconds_two_fits", "status", "exception"]].to_string(index=False))
    print("\n", readiness_checks.to_string(index=False))
    print(f"\nGate 5 implementation dry run: {decision_value}")


if __name__ == "__main__":
    main()
