#!/usr/bin/env python3
"""Execute the locked 113-workflow Gate 5 nested benchmark.

The script never reads the external GSE299759 matrix.  It supports resumable
outer-fold checkpoints and a one-fold pilot before the full 100-fold run.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy
import sklearn
import statsmodels
from scipy.special import expit, logit
from sklearn.calibration import CalibratedClassifierCV
from sklearn.cross_decomposition import PLSRegression
from sklearn.decomposition import PCA
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score, roc_curve
from sklearn.naive_bayes import GaussianNB
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.model_selection import StratifiedKFold
from xgboost import XGBClassifier

from gate5_implementation_dryrun import (
    SEED,
    fold_local_screen,
    glmboost_fit,
    glmboost_predict,
    probability_hash,
    run_selector,
    sha256_file,
    stepglm_fit,
    stepglm_predict,
    top_nonzero_features,
)


GRADE_COL = "Characteristics[tumor grading]"
EPSILON = 1e-6


@dataclass
class PreparedFold:
    context_id: str
    train_ids: list[str]
    eval_ids: list[str]
    y_train: np.ndarray
    y_eval: np.ndarray
    feature_names: list[str]
    x_train: np.ndarray
    x_eval: np.ndarray
    selector_features: dict[str, list[str]]
    selector_errors: dict[str, str]
    selector_warnings: dict[str, list[str]]


def stable_json(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def derive_seed(*parts: str) -> int:
    payload = "|".join(parts).encode()
    offset = int(hashlib.sha256(payload).hexdigest()[:8], 16)
    return int((SEED + offset) % (2**31 - 1))


def metric_triplet(y: np.ndarray, probability: np.ndarray) -> tuple[float, float, float]:
    probability = np.asarray(probability, dtype=float)
    if len(np.unique(y)) != 2 or len(probability) != len(y) or not np.isfinite(probability).all():
        raise ValueError("Metrics require finite probabilities and both outcome classes")
    return (
        float(roc_auc_score(y, probability)),
        float(brier_score_loss(y, probability)),
        float(average_precision_score(y, probability)),
    )


def jaccard_stability(feature_sets: list[list[str]]) -> float:
    sets = [set(values) for values in feature_sets]
    if len(sets) < 2:
        return 1.0
    scores = []
    for left, right in combinations(sets, 2):
        union = left | right
        scores.append(1.0 if not union else len(left & right) / len(union))
    return float(np.mean(scores))


def choose_youden_threshold(y: np.ndarray, probability: np.ndarray) -> float:
    false_positive, true_positive, thresholds = roc_curve(y, probability)
    finite = np.isfinite(thresholds)
    if not finite.any():
        return 0.5
    youden = true_positive[finite] - false_positive[finite]
    candidate_thresholds = thresholds[finite]
    best = np.flatnonzero(np.isclose(youden, np.max(youden), atol=1e-12, rtol=0))
    return float(np.max(candidate_thresholds[best]))


def fit_platt(y: np.ndarray, raw_probability: np.ndarray) -> tuple[LogisticRegression, np.ndarray, float, float]:
    predictor = logit(np.clip(np.asarray(raw_probability, dtype=float), EPSILON, 1 - EPSILON)).reshape(-1, 1)
    calibrator = LogisticRegression(C=np.inf, solver="lbfgs", max_iter=5000, random_state=SEED)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        calibrator.fit(predictor, y)
    calibrated = calibrator.predict_proba(predictor)[:, 1]
    return calibrator, calibrated, float(calibrator.intercept_[0]), float(calibrator.coef_[0, 0])


def apply_platt(calibrator: LogisticRegression, raw_probability: np.ndarray) -> np.ndarray:
    predictor = logit(np.clip(np.asarray(raw_probability, dtype=float), EPSILON, 1 - EPSILON)).reshape(-1, 1)
    return np.asarray(calibrator.predict_proba(predictor)[:, 1], dtype=float)


def prepare_fold(
    context_id: str,
    matrix: pd.DataFrame,
    metadata: pd.DataFrame,
    train_ids: list[str],
    eval_ids: list[str],
) -> PreparedFold:
    y_train = (metadata.loc[train_ids, GRADE_COL] == "G3").astype(int).to_numpy()
    y_eval = (metadata.loc[eval_ids, GRADE_COL] == "G3").astype(int).to_numpy()
    if len(np.unique(y_train)) != 2 or len(np.unique(y_eval)) != 2:
        raise RuntimeError(f"{context_id}: training and evaluation partitions must each contain G2 and G3")
    train_frame = matrix.loc[:, train_ids].T.apply(pd.to_numeric, errors="coerce")
    eval_frame = matrix.loc[:, eval_ids].T.apply(pd.to_numeric, errors="coerce")
    medians = train_frame.median(axis=0)
    train_frame = train_frame.fillna(medians)
    eval_frame = eval_frame.fillna(medians)
    if not np.isfinite(train_frame.to_numpy()).all() or not np.isfinite(eval_frame.to_numpy()).all():
        raise RuntimeError(f"{context_id}: median imputation left nonfinite values")
    screened_train, screen_audit = fold_local_screen(train_frame, y_train)
    feature_names = screen_audit.gene_symbol.tolist()
    screened_eval = eval_frame.loc[:, feature_names]
    scaler = StandardScaler().fit(screened_train)
    x_train = scaler.transform(screened_train)
    x_eval = scaler.transform(screened_eval)
    selector_features: dict[str, list[str]] = {"none": feature_names}
    selector_errors: dict[str, str] = {}
    selector_warnings: dict[str, list[str]] = {"none": []}
    for selector in ["Lasso", "RF", "glmBoost", "Stepglm (backward)", "Stepglm (both)"]:
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                selector_features[selector] = run_selector(selector, x_train, y_train, feature_names)
            selector_warnings[selector] = sorted({f"{item.category.__name__}: {item.message}" for item in caught})
        except Exception as exc:
            selector_errors[selector] = f"{type(exc).__name__}: {exc}"
            selector_warnings[selector] = []
    return PreparedFold(
        context_id=context_id,
        train_ids=train_ids,
        eval_ids=eval_ids,
        y_train=y_train,
        y_eval=y_eval,
        feature_names=feature_names,
        x_train=x_train,
        x_eval=x_eval,
        selector_features=selector_features,
        selector_errors=selector_errors,
        selector_warnings=selector_warnings,
    )


def subset_for_selector(prepared: PreparedFold, selector: str) -> tuple[np.ndarray, np.ndarray, list[str]]:
    if selector in prepared.selector_errors:
        raise RuntimeError(f"selector {selector} failed in {prepared.context_id}: {prepared.selector_errors[selector]}")
    selected = prepared.selector_features[selector]
    positions = [prepared.feature_names.index(gene) for gene in selected]
    return prepared.x_train[:, positions], prepared.x_eval[:, positions], selected


def hyperparameter_grid(classifier_key: str) -> list[dict[str, Any]]:
    if classifier_key == "Lasso" or classifier_key == "Ridge" or classifier_key.startswith("Enet_alpha_"):
        return [{"C": float(value)} for value in np.logspace(-3, 3, 7)]
    if classifier_key.startswith("Stepglm_"):
        return [{}]
    if classifier_key == "SVM":
        return [{"C": c, "gamma": gamma} for c, gamma in product([0.1, 1.0, 10.0], ["scale", 0.01, 0.1])]
    if classifier_key == "glmBoost":
        return [{"learning_rate": rate, "mstop": steps} for rate, steps in product([0.05, 0.1], [25, 50, 100, 200])]
    if classifier_key == "LDA":
        return [{"shrinkage": shrinkage} for shrinkage in ["auto", 0.1, 0.5, 0.9]]
    if classifier_key == "plsRglm":
        return [{"n_components": components} for components in [1, 2, 3, 5]]
    if classifier_key == "RF":
        return [
            {"max_features": max_features, "min_samples_leaf": leaf}
            for max_features, leaf in product(["sqrt", 0.3, 0.6], [1, 2, 4])
        ]
    if classifier_key == "GBM":
        return [
            {"n_estimators": trees, "learning_rate": rate, "max_depth": depth, "min_samples_leaf": leaf}
            for trees, rate, depth, leaf in product([50, 100], [0.03, 0.1], [1, 2], [2, 4])
        ]
    if classifier_key == "XGBoost":
        return [
            {"n_estimators": trees, "learning_rate": rate, "max_depth": depth, "subsample": subsample}
            for trees, rate, depth, subsample in product([50, 100], [0.03, 0.1], [1, 2], [0.8, 1.0])
        ]
    if classifier_key == "NaiveBayes":
        return [{"var_smoothing": float(value)} for value in np.logspace(-11, -7, 5)]
    raise ValueError(f"No locked grid for {classifier_key}")


def fit_predict_classifier(
    classifier_key: str,
    parameters: dict[str, Any],
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_eval: np.ndarray,
    feature_names: list[str],
    fit_seed: int,
) -> tuple[np.ndarray, list[str]]:
    model_features = list(feature_names)
    if classifier_key == "Lasso":
        model = LogisticRegression(
            l1_ratio=1.0, C=parameters["C"], solver="saga", max_iter=10000, random_state=fit_seed
        )
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
        active = top_nonzero_features(model.coef_[0], feature_names, cap=len(feature_names))
        model_features = active or model_features
    elif classifier_key == "Ridge":
        model = LogisticRegression(
            C=parameters["C"], solver="lbfgs", max_iter=5000, random_state=fit_seed
        )
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
    elif classifier_key.startswith("Enet_alpha_"):
        alpha = float(classifier_key.rsplit("_", 1)[1])
        model = LogisticRegression(
            l1_ratio=alpha,
            C=parameters["C"],
            solver="saga",
            max_iter=10000,
            random_state=fit_seed,
        )
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
        active = top_nonzero_features(model.coef_[0], feature_names, cap=len(feature_names))
        model_features = active or model_features
    elif classifier_key.startswith("Stepglm_"):
        direction = classifier_key.split("_", 1)[1]
        limit = min(12, x_train.shape[1])
        result = stepglm_fit(x_train[:, :limit], y_train, direction=direction, max_features=limit)
        probability = stepglm_predict(result, x_eval[:, :limit])
        model_features = [feature_names[index] for index in result.selected_indices]
    elif classifier_key == "SVM":
        base = SVC(
            kernel="rbf",
            C=parameters["C"],
            gamma=parameters["gamma"],
            probability=False,
            random_state=fit_seed,
        )
        calibration_cv = StratifiedKFold(n_splits=3, shuffle=True, random_state=fit_seed)
        model = CalibratedClassifierCV(estimator=base, method="sigmoid", cv=calibration_cv)
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
    elif classifier_key == "glmBoost":
        result = glmboost_fit(
            x_train,
            y_train,
            learning_rate=parameters["learning_rate"],
            mstop=parameters["mstop"],
        )
        probability = glmboost_predict(result, x_eval)
        active = top_nonzero_features(result.coefficients, feature_names, cap=len(feature_names))
        model_features = active or model_features
    elif classifier_key == "LDA":
        model = LinearDiscriminantAnalysis(solver="lsqr", shrinkage=parameters["shrinkage"])
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
    elif classifier_key == "plsRglm":
        components = int(parameters["n_components"])
        if components > min(x_train.shape[1], x_train.shape[0] - 1):
            raise ValueError(f"PLS n_components={components} exceeds data rank")
        pls = PLSRegression(n_components=components, scale=False, max_iter=1000)
        train_scores = pls.fit_transform(x_train, y_train)[0]
        eval_scores = pls.transform(x_eval)
        model = LogisticRegression(C=1.0, solver="lbfgs", max_iter=5000, random_state=fit_seed)
        model.fit(train_scores, y_train)
        probability = model.predict_proba(eval_scores)[:, 1]
    elif classifier_key == "RF":
        model = RandomForestClassifier(
            n_estimators=500,
            max_features=parameters["max_features"],
            min_samples_leaf=parameters["min_samples_leaf"],
            random_state=fit_seed,
            n_jobs=1,
        )
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
    elif classifier_key == "GBM":
        model = GradientBoostingClassifier(
            n_estimators=parameters["n_estimators"],
            learning_rate=parameters["learning_rate"],
            max_depth=parameters["max_depth"],
            min_samples_leaf=parameters["min_samples_leaf"],
            random_state=fit_seed,
        )
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
    elif classifier_key == "XGBoost":
        model = XGBClassifier(
            n_estimators=parameters["n_estimators"],
            learning_rate=parameters["learning_rate"],
            max_depth=parameters["max_depth"],
            subsample=parameters["subsample"],
            colsample_bytree=0.8,
            objective="binary:logistic",
            eval_metric="logloss",
            random_state=fit_seed,
            n_jobs=1,
            tree_method="hist",
        )
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
    elif classifier_key == "NaiveBayes":
        model = GaussianNB(var_smoothing=parameters["var_smoothing"])
        model.fit(x_train, y_train)
        probability = model.predict_proba(x_eval)[:, 1]
    else:
        raise ValueError(classifier_key)
    probability = np.asarray(probability, dtype=float)
    if len(probability) != len(x_eval) or not np.isfinite(probability).all():
        raise RuntimeError("Classifier returned invalid evaluation probabilities")
    if not ((probability >= 0) & (probability <= 1)).all():
        raise RuntimeError("Classifier probabilities escaped [0,1]")
    return probability, model_features


def evaluate_workflow(
    workflow: pd.Series,
    inner_folds: list[PreparedFold],
    outer_fold: PreparedFold,
) -> tuple[dict[str, Any], list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    workflow_id = str(workflow.workflow_id)
    selector = str(workflow.selector)
    classifier_key = str(workflow.classifier_key)
    start = time.perf_counter()
    tuning_rows: list[dict[str, Any]] = []
    candidate_payload: list[dict[str, Any]] = []
    for parameter_index, parameters in enumerate(hyperparameter_grid(classifier_key), start=1):
        fold_predictions = []
        fold_outcomes = []
        fold_sample_ids: list[str] = []
        fold_feature_sets: list[list[str]] = []
        errors = []
        warning_messages: list[str] = []
        for prepared in inner_folds:
            try:
                x_train, x_eval, feature_names = subset_for_selector(prepared, selector)
                fit_seed = derive_seed(outer_fold.context_id, workflow_id, str(parameter_index), prepared.context_id)
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    probability, model_features = fit_predict_classifier(
                        classifier_key, parameters, x_train, prepared.y_train, x_eval, feature_names, fit_seed
                    )
                warning_messages.extend(f"{item.category.__name__}: {item.message}" for item in caught)
                fold_predictions.extend(probability.tolist())
                fold_outcomes.extend(prepared.y_eval.tolist())
                fold_sample_ids.extend(prepared.eval_ids)
                fold_feature_sets.append(model_features)
            except Exception as exc:
                errors.append(f"{prepared.context_id}:{type(exc).__name__}:{exc}")
        success = len(errors) == 0 and len(fold_predictions) == len(outer_fold.train_ids)
        if success:
            y_oof = np.asarray(fold_outcomes, dtype=int)
            p_oof = np.asarray(fold_predictions, dtype=float)
            auc, brier, auprc = metric_triplet(y_oof, p_oof)
            feature_count = float(np.median([len(values) for values in fold_feature_sets]))
            stability = jaccard_stability(fold_feature_sets)
            status = "PASS"
        else:
            auc = brier = auprc = stability = np.nan
            feature_count = np.nan
            status = "FAIL"
        tuning_rows.append(
            {
                "outer_split_id": outer_fold.context_id,
                "workflow_id": workflow_id,
                "parameter_index": parameter_index,
                "parameter_json": stable_json(parameters),
                "inner_auc": auc,
                "inner_brier": brier,
                "inner_auprc": auprc,
                "median_feature_count": feature_count,
                "feature_stability": stability,
                "successful_inner_folds": len(inner_folds) - len(errors),
                "warning_count": len(warning_messages),
                "warning_messages": " | ".join(sorted(set(warning_messages))),
                "status": status,
                "exception": " | ".join(errors),
                "selected_for_outer_fit": False,
            }
        )
        if success:
            candidate_payload.append(
                {
                    "parameter_index": parameter_index,
                    "parameters": parameters,
                    "auc": auc,
                    "brier": brier,
                    "auprc": auprc,
                    "feature_count": feature_count,
                    "stability": stability,
                    "sample_ids": fold_sample_ids,
                    "y": y_oof,
                    "probability": p_oof,
                    "feature_sets": fold_feature_sets,
                }
            )
    if not candidate_payload:
        summary = {
            "outer_split_id": outer_fold.context_id,
            "workflow_id": workflow_id,
            "reference_equivalent_label": workflow.reference_equivalent_label,
            "selector": selector,
            "classifier_key": classifier_key,
            "classifier_family": workflow.classifier_family,
            "status": "FAIL_ALL_HYPERPARAMETERS",
            "exception": "No hyperparameter completed all four inner folds",
            "runtime_seconds": time.perf_counter() - start,
        }
        return summary, tuning_rows, [], []
    best = sorted(
        candidate_payload,
        key=lambda item: (
            -item["auc"],
            item["brier"],
            -item["auprc"],
            item["feature_count"],
            -item["stability"],
            stable_json(item["parameters"]),
        ),
    )[0]
    tuning_rows[best["parameter_index"] - 1]["selected_for_outer_fit"] = True
    try:
        calibrator, calibrated_inner, intercept, slope = fit_platt(best["y"], best["probability"])
        threshold = choose_youden_threshold(best["y"], calibrated_inner)
        x_train, x_test, feature_names = subset_for_selector(outer_fold, selector)
        fit_seed = derive_seed(outer_fold.context_id, workflow_id, "outer_final")
        with warnings.catch_warnings(record=True) as caught_final:
            warnings.simplefilter("always")
            raw_test, final_features = fit_predict_classifier(
                classifier_key, best["parameters"], x_train, outer_fold.y_train, x_test, feature_names, fit_seed
            )
        final_warning_messages = sorted({f"{item.category.__name__}: {item.message}" for item in caught_final})
        calibrated_test = apply_platt(calibrator, raw_test)
        outer_auc, outer_brier, outer_auprc = metric_triplet(outer_fold.y_eval, calibrated_test)
        status = "PASS"
        error = ""
    except Exception as exc:
        summary = {
            "outer_split_id": outer_fold.context_id,
            "workflow_id": workflow_id,
            "reference_equivalent_label": workflow.reference_equivalent_label,
            "selector": selector,
            "classifier_key": classifier_key,
            "classifier_family": workflow.classifier_family,
            "best_parameter_json": stable_json(best["parameters"]),
            "best_inner_auc": best["auc"],
            "best_inner_brier": best["brier"],
            "best_inner_auprc": best["auprc"],
            "best_inner_median_feature_count": best["feature_count"],
            "best_inner_feature_stability": best["stability"],
            "status": "FAIL_OUTER_FIT",
            "exception": f"{type(exc).__name__}: {exc}",
            "runtime_seconds": time.perf_counter() - start,
        }
        return summary, tuning_rows, [], []
    prediction_rows = [
        {
            "outer_split_id": outer_fold.context_id,
            "workflow_id": workflow_id,
            "sample_id": sample_id,
            "outcome_G3": int(outcome),
            "raw_probability_G3": float(raw),
            "calibrated_probability_G3": float(calibrated),
            "youden_threshold": threshold,
            "predicted_class_G3": int(calibrated >= threshold),
        }
        for sample_id, outcome, raw, calibrated in zip(
            outer_fold.eval_ids, outer_fold.y_eval, raw_test, calibrated_test
        )
    ]
    feature_rows = [
        {
            "outer_split_id": outer_fold.context_id,
            "workflow_id": workflow_id,
            "gene_symbol": gene,
            "feature_rank": rank,
        }
        for rank, gene in enumerate(final_features, start=1)
    ]
    summary = {
        "outer_split_id": outer_fold.context_id,
        "workflow_id": workflow_id,
        "reference_equivalent_label": workflow.reference_equivalent_label,
        "selector": selector,
        "classifier_key": classifier_key,
        "classifier_family": workflow.classifier_family,
        "best_parameter_json": stable_json(best["parameters"]),
        "best_inner_auc": best["auc"],
        "best_inner_brier": best["brier"],
        "best_inner_auprc": best["auprc"],
        "best_inner_median_feature_count": best["feature_count"],
        "best_inner_feature_stability": best["stability"],
        "calibration_intercept": intercept,
        "calibration_slope": slope,
        "youden_threshold": threshold,
        "outer_auc": outer_auc,
        "outer_brier": outer_brier,
        "outer_auprc": outer_auprc,
        "outer_final_feature_count": len(final_features),
        "outer_probability_sha256": probability_hash(calibrated_test),
        "outer_fit_warning_count": len(final_warning_messages),
        "outer_fit_warning_messages": " | ".join(final_warning_messages),
        "status": status,
        "exception": error,
        "runtime_seconds": time.perf_counter() - start,
    }
    return summary, tuning_rows, prediction_rows, feature_rows


def evaluate_pca_baseline(
    inner_folds: list[PreparedFold], outer_fold: PreparedFold
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    candidates = []
    for c_value in np.logspace(-3, 3, 7):
        outcomes = []
        probabilities = []
        sample_ids = []
        for fold in inner_folds:
            components = min(5, fold.x_train.shape[1], fold.x_train.shape[0] - 1)
            pca = PCA(n_components=components, svd_solver="full")
            train_scores = pca.fit_transform(fold.x_train)
            eval_scores = pca.transform(fold.x_eval)
            model = LogisticRegression(C=float(c_value), solver="lbfgs", max_iter=5000, random_state=SEED)
            model.fit(train_scores, fold.y_train)
            probabilities.extend(model.predict_proba(eval_scores)[:, 1].tolist())
            outcomes.extend(fold.y_eval.tolist())
            sample_ids.extend(fold.eval_ids)
        y_oof = np.asarray(outcomes, dtype=int)
        p_oof = np.asarray(probabilities, dtype=float)
        auc, brier, auprc = metric_triplet(y_oof, p_oof)
        candidates.append({"C": float(c_value), "auc": auc, "brier": brier, "auprc": auprc, "y": y_oof, "p": p_oof})
    best = sorted(candidates, key=lambda item: (-item["auc"], item["brier"], -item["auprc"], item["C"]))[0]
    calibrator, _, intercept, slope = fit_platt(best["y"], best["p"])
    components = min(5, outer_fold.x_train.shape[1], outer_fold.x_train.shape[0] - 1)
    pca = PCA(n_components=components, svd_solver="full")
    train_scores = pca.fit_transform(outer_fold.x_train)
    test_scores = pca.transform(outer_fold.x_eval)
    model = LogisticRegression(C=best["C"], solver="lbfgs", max_iter=5000, random_state=SEED)
    model.fit(train_scores, outer_fold.y_train)
    raw_test = model.predict_proba(test_scores)[:, 1]
    calibrated_test = apply_platt(calibrator, raw_test)
    threshold = choose_youden_threshold(best["y"], apply_platt(calibrator, best["p"]))
    auc, brier, auprc = metric_triplet(outer_fold.y_eval, calibrated_test)
    summary = {
        "outer_split_id": outer_fold.context_id,
        "baseline": "PCA5_Ridge",
        "best_C": best["C"],
        "best_inner_auc": best["auc"],
        "best_inner_brier": best["brier"],
        "best_inner_auprc": best["auprc"],
        "calibration_intercept": intercept,
        "calibration_slope": slope,
        "youden_threshold": threshold,
        "outer_auc": auc,
        "outer_brier": brier,
        "outer_auprc": auprc,
        "status": "PASS",
    }
    rows = [
        {
            "outer_split_id": outer_fold.context_id,
            "baseline": "PCA5_Ridge",
            "sample_id": sample_id,
            "outcome_G3": int(outcome),
            "probability_G3": float(probability),
        }
        for sample_id, outcome, probability in zip(outer_fold.eval_ids, outer_fold.y_eval, calibrated_test)
    ]
    prevalence = float(np.mean(outer_fold.y_train))
    null_probability = np.full(len(outer_fold.y_eval), prevalence)
    null_auc, null_brier, null_auprc = metric_triplet(outer_fold.y_eval, null_probability)
    summary_rows = [summary, {
        "outer_split_id": outer_fold.context_id,
        "baseline": "Training_prevalence",
        "best_C": np.nan,
        "best_inner_auc": np.nan,
        "best_inner_brier": np.nan,
        "best_inner_auprc": np.nan,
        "calibration_intercept": np.nan,
        "calibration_slope": np.nan,
        "youden_threshold": 0.5,
        "outer_auc": null_auc,
        "outer_brier": null_brier,
        "outer_auprc": null_auprc,
        "status": "PASS",
    }]
    rows.extend(
        {
            "outer_split_id": outer_fold.context_id,
            "baseline": "Training_prevalence",
            "sample_id": sample_id,
            "outcome_G3": int(outcome),
            "probability_G3": prevalence,
        }
        for sample_id, outcome in zip(outer_fold.eval_ids, outer_fold.y_eval)
    )
    return {"summaries": summary_rows}, rows


def atomic_tsv(frame: pd.DataFrame, path: Path, compression: str | None = None) -> None:
    temporary = path.with_name(path.name + ".tmp")
    frame.to_csv(temporary, sep="\t", index=False, compression=compression)
    os.replace(temporary, path)


def process_outer_split(
    outer_split_id: str,
    matrix: pd.DataFrame,
    metadata: pd.DataFrame,
    outer_assignments: pd.DataFrame,
    inner_assignments: pd.DataFrame,
    registry: pd.DataFrame,
    checkpoint_root: Path,
    resume: bool,
) -> dict[str, Any]:
    checkpoint = checkpoint_root / outer_split_id
    complete_marker = checkpoint / "COMPLETE.json"
    if resume and complete_marker.exists():
        return json.loads(complete_marker.read_text())
    checkpoint.mkdir(parents=True, exist_ok=True)
    outer_rows = outer_assignments.loc[outer_assignments.outer_split_id == outer_split_id]
    train_ids = outer_rows.loc[outer_rows.role == "train", "sample_id"].tolist()
    test_ids = outer_rows.loc[outer_rows.role == "test", "sample_id"].tolist()
    outer_fold = prepare_fold(outer_split_id, matrix, metadata, train_ids, test_ids)
    inner_folds = []
    split_ids = sorted(inner_assignments.loc[inner_assignments.outer_split_id == outer_split_id, "inner_split_id"].unique())
    if len(split_ids) != 4:
        raise RuntimeError(f"{outer_split_id}: expected four locked inner splits")
    for inner_split_id in split_ids:
        rows = inner_assignments.loc[inner_assignments.inner_split_id == inner_split_id]
        inner_train_ids = rows.loc[rows.role == "train", "sample_id"].tolist()
        validation_ids = rows.loc[rows.role == "validation", "sample_id"].tolist()
        inner_folds.append(prepare_fold(inner_split_id, matrix, metadata, inner_train_ids, validation_ids))
    selector_audit_rows = []
    for prepared in [outer_fold] + inner_folds:
        for selector in ["none", "Lasso", "RF", "glmBoost", "Stepglm (backward)", "Stepglm (both)"]:
            values = prepared.selector_features.get(selector, [])
            selector_audit_rows.append(
                {
                    "outer_split_id": outer_split_id,
                    "context_id": prepared.context_id,
                    "selector": selector,
                    "selected_feature_count": len(values),
                    "selected_features": ";".join(values),
                    "warning_count": len(prepared.selector_warnings.get(selector, [])),
                    "warning_messages": " | ".join(prepared.selector_warnings.get(selector, [])),
                    "status": "FAIL" if selector in prepared.selector_errors else "PASS",
                    "exception": prepared.selector_errors.get(selector, ""),
                }
            )
    summaries = []
    tuning_rows = []
    prediction_rows = []
    feature_rows = []
    start = time.perf_counter()
    for _, workflow in registry.iterrows():
        summary, tuning, predictions, features = evaluate_workflow(workflow, inner_folds, outer_fold)
        summaries.append(summary)
        tuning_rows.extend(tuning)
        prediction_rows.extend(predictions)
        feature_rows.extend(features)
    baseline_payload, baseline_rows = evaluate_pca_baseline(inner_folds, outer_fold)
    summary_frame = pd.DataFrame(summaries)
    tuning_frame = pd.DataFrame(tuning_rows)
    prediction_frame = pd.DataFrame(prediction_rows)
    feature_frame = pd.DataFrame(feature_rows)
    baseline_summary = pd.DataFrame(baseline_payload["summaries"])
    baseline_predictions = pd.DataFrame(baseline_rows)
    atomic_tsv(summary_frame, checkpoint / "workflow_summary.tsv")
    atomic_tsv(tuning_frame, checkpoint / "tuning_audit.tsv.gz", compression="gzip")
    atomic_tsv(prediction_frame, checkpoint / "outer_predictions.tsv.gz", compression="gzip")
    atomic_tsv(feature_frame, checkpoint / "outer_features.tsv.gz", compression="gzip")
    atomic_tsv(pd.DataFrame(selector_audit_rows), checkpoint / "selector_audit.tsv")
    atomic_tsv(baseline_summary, checkpoint / "baseline_summary.tsv")
    atomic_tsv(baseline_predictions, checkpoint / "baseline_predictions.tsv.gz", compression="gzip")
    passed = int(summary_frame.status.eq("PASS").sum())
    marker = {
        "outer_split_id": outer_split_id,
        "workflow_rows": len(summary_frame),
        "workflow_passed": passed,
        "prediction_rows": len(prediction_frame),
        "test_n": len(test_ids),
        "runtime_seconds": time.perf_counter() - start,
        "decision": "PASS" if passed == 113 and len(prediction_frame) == 113 * len(test_ids) else "COMPONENT_FAILURE",
    }
    complete_marker.write_text(json.dumps(marker, ensure_ascii=False, sort_keys=True, indent=2) + "\n")
    return marker


def aggregate_progress(
    checkpoint_root: Path,
    expected_outer_ids: list[str],
    results_root: Path,
    registry: pd.DataFrame,
) -> pd.DataFrame:
    markers = []
    for outer_id in expected_outer_ids:
        marker = checkpoint_root / outer_id / "COMPLETE.json"
        if marker.exists():
            markers.append(json.loads(marker.read_text()))
    progress = pd.DataFrame(markers)
    if len(progress):
        progress = progress.sort_values("outer_split_id")
    atomic_tsv(progress, results_root / "gate5_benchmark_progress.tsv")
    if len(markers) != 100:
        return progress
    summaries = pd.concat(
        [pd.read_csv(checkpoint_root / outer_id / "workflow_summary.tsv", sep="\t") for outer_id in expected_outer_ids],
        ignore_index=True,
    )
    predictions = pd.concat(
        [pd.read_csv(checkpoint_root / outer_id / "outer_predictions.tsv.gz", sep="\t") for outer_id in expected_outer_ids],
        ignore_index=True,
    )
    features = pd.concat(
        [pd.read_csv(checkpoint_root / outer_id / "outer_features.tsv.gz", sep="\t") for outer_id in expected_outer_ids],
        ignore_index=True,
    )
    baselines = pd.concat(
        [pd.read_csv(checkpoint_root / outer_id / "baseline_predictions.tsv.gz", sep="\t") for outer_id in expected_outer_ids],
        ignore_index=True,
    )
    atomic_tsv(summaries, results_root / "gate5_113_outer_fold_summary.tsv.gz", compression="gzip")
    atomic_tsv(predictions, results_root / "gate5_113_outer_predictions.tsv.gz", compression="gzip")
    atomic_tsv(features, results_root / "gate5_113_outer_features.tsv.gz", compression="gzip")
    atomic_tsv(baselines, results_root / "gate5_baseline_outer_predictions.tsv.gz", compression="gzip")
    patient_predictions = (
        predictions.groupby(["workflow_id", "sample_id", "outcome_G3"], as_index=False)
        .agg(
            mean_probability_G3=("calibrated_probability_G3", "mean"),
            prediction_repeats=("outer_split_id", "size"),
        )
    )
    workflow_rows = []
    for workflow_id, group in patient_predictions.groupby("workflow_id"):
        auc, brier, auprc = metric_triplet(group.outcome_G3.to_numpy(), group.mean_probability_G3.to_numpy())
        fold_rows = summaries.loc[summaries.workflow_id == workflow_id]
        workflow_rows.append(
            {
                "workflow_id": workflow_id,
                "reference_equivalent_label": registry.set_index("workflow_id").loc[workflow_id, "reference_equivalent_label"],
                "successful_outer_folds": int(fold_rows.status.eq("PASS").sum()),
                "eligible_90_of_100": bool(fold_rows.status.eq("PASS").sum() >= 90),
                "patient_mean_auc": auc,
                "patient_mean_brier": brier,
                "patient_mean_auprc": auprc,
                "mean_final_feature_count": float(fold_rows.loc[fold_rows.status == "PASS", "outer_final_feature_count"].mean()),
                "mean_inner_feature_stability": float(fold_rows.loc[fold_rows.status == "PASS", "best_inner_feature_stability"].mean()),
            }
        )
    workflow_summary = pd.DataFrame(workflow_rows).sort_values(
        ["eligible_90_of_100", "patient_mean_auc", "patient_mean_brier", "patient_mean_auprc", "mean_final_feature_count"],
        ascending=[False, False, True, False, True],
    )
    workflow_summary.insert(0, "rank", np.arange(1, len(workflow_summary) + 1))
    atomic_tsv(patient_predictions, results_root / "gate5_113_patient_mean_predictions.tsv.gz", compression="gzip")
    atomic_tsv(workflow_summary, results_root / "gate5_113_workflow_performance.tsv")
    selected_rows = []
    selection_audit = []
    for outer_id, outer_summary in summaries.groupby("outer_split_id"):
        successful = outer_summary.loc[outer_summary.status == "PASS"].sort_values(
            ["best_inner_auc", "best_inner_brier", "best_inner_auprc", "best_inner_median_feature_count", "best_inner_feature_stability", "workflow_id"],
            ascending=[False, True, False, True, False, True],
        )
        winner = successful.iloc[0]
        winner_predictions = predictions.loc[
            (predictions.outer_split_id == outer_id) & (predictions.workflow_id == winner.workflow_id)
        ].copy()
        selected_rows.append(winner_predictions)
        selection_audit.append(
            {
                "outer_split_id": outer_id,
                "selected_workflow_id": winner.workflow_id,
                "selected_label": winner.reference_equivalent_label,
                "inner_auc": winner.best_inner_auc,
                "inner_brier": winner.best_inner_brier,
                "inner_auprc": winner.best_inner_auprc,
                "inner_median_feature_count": winner.best_inner_median_feature_count,
                "inner_feature_stability": winner.best_inner_feature_stability,
            }
        )
    selected_predictions = pd.concat(selected_rows, ignore_index=True)
    selected_patient = (
        selected_predictions.groupby(["sample_id", "outcome_G3"], as_index=False)
        .agg(mean_probability_G3=("calibrated_probability_G3", "mean"), prediction_repeats=("outer_split_id", "size"))
    )
    selected_auc, selected_brier, selected_auprc = metric_triplet(
        selected_patient.outcome_G3.to_numpy(), selected_patient.mean_probability_G3.to_numpy()
    )
    selected_metrics = pd.DataFrame([{
        "estimand": "nested_113_workflow_selection_process",
        "patient_n": len(selected_patient),
        "auc": selected_auc,
        "brier": selected_brier,
        "auprc": selected_auprc,
        "each_patient_prediction_repeats_min": int(selected_patient.prediction_repeats.min()),
        "each_patient_prediction_repeats_max": int(selected_patient.prediction_repeats.max()),
    }])
    atomic_tsv(pd.DataFrame(selection_audit), results_root / "gate5_selected_process_outer_workflows.tsv")
    atomic_tsv(selected_predictions, results_root / "gate5_selected_process_outer_predictions.tsv.gz", compression="gzip")
    atomic_tsv(selected_patient, results_root / "gate5_selected_process_patient_predictions.tsv")
    atomic_tsv(selected_metrics, results_root / "gate5_selected_process_metrics.tsv")
    feature_frequency = (
        features.groupby(["workflow_id", "gene_symbol"], as_index=False)
        .agg(selected_outer_folds=("outer_split_id", "nunique"))
        .sort_values(["workflow_id", "selected_outer_folds", "gene_symbol"], ascending=[True, False, True])
    )
    atomic_tsv(feature_frequency, results_root / "gate5_113_feature_frequency.tsv.gz", compression="gzip")
    return progress


_WORKER_STATE: dict[str, Any] = {}


def initialize_worker(
    matrix_path: str,
    metadata_path: str,
    outer_path: str,
    inner_path: str,
    registry_path: str,
    checkpoint_root: str,
    resume: bool,
) -> None:
    _WORKER_STATE["matrix"] = pd.read_csv(matrix_path, sep="\t").set_index("gene_symbol")
    _WORKER_STATE["metadata"] = pd.read_csv(
        metadata_path, sep="\t", dtype=str, keep_default_na=False
    ).set_index("sample_id")
    _WORKER_STATE["outer"] = pd.read_csv(outer_path, sep="\t", dtype=str, keep_default_na=False)
    _WORKER_STATE["inner"] = pd.read_csv(inner_path, sep="\t", dtype=str, keep_default_na=False)
    _WORKER_STATE["registry"] = pd.read_csv(registry_path, sep="\t", dtype=str, keep_default_na=False)
    _WORKER_STATE["checkpoint_root"] = Path(checkpoint_root)
    _WORKER_STATE["resume"] = resume


def worker_process_outer(outer_id: str) -> dict[str, Any]:
    return process_outer_split(
        outer_id,
        _WORKER_STATE["matrix"],
        _WORKER_STATE["metadata"],
        _WORKER_STATE["outer"],
        _WORKER_STATE["inner"],
        _WORKER_STATE["registry"],
        _WORKER_STATE["checkpoint_root"],
        _WORKER_STATE["resume"],
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--results-name", default="gate5_full_benchmark")
    parser.add_argument("--outer-id", action="append", default=[])
    parser.add_argument("--outer-limit", type=int, default=0)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--matrix-path", type=Path)
    parser.add_argument("--metadata-path", type=Path)
    parser.add_argument("--outer-path", type=Path)
    parser.add_argument("--inner-path", type=Path)
    parser.add_argument("--expected-samples", type=int, default=56)
    parser.add_argument("--expected-outers", type=int, default=100)
    args = parser.parse_args()
    root = args.project_root.resolve()
    gate4 = root / "results" / "gate4"
    gate5 = root / "results" / "gate5"
    results_root = root / "results" / args.results_name
    checkpoint_root = results_root / "checkpoints"
    results_root.mkdir(parents=True, exist_ok=True)
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    matrix_path = (args.matrix_path or gate4 / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz").resolve()
    metadata_path = (args.metadata_path or gate4 / "emtab7264_G2_G3_development_sample_map.tsv").resolve()
    outer_path = (args.outer_path or gate5 / "gate5_outer_split_assignments.tsv.gz").resolve()
    inner_path = (args.inner_path or gate5 / "gate5_inner_split_assignments.tsv.gz").resolve()
    registry_path = root / "config" / "gate5_113_workflow_registry.tsv"
    matrix = pd.read_csv(matrix_path, sep="\t").set_index("gene_symbol")
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False).set_index("sample_id")
    outer_assignments = pd.read_csv(outer_path, sep="\t", dtype=str, keep_default_na=False)
    inner_assignments = pd.read_csv(inner_path, sep="\t", dtype=str, keep_default_na=False)
    registry = pd.read_csv(registry_path, sep="\t", dtype=str, keep_default_na=False)
    if matrix.shape != (26013, args.expected_samples) or len(metadata) != args.expected_samples or len(registry) != 113:
        raise RuntimeError("Locked Gate 5 input dimensions were not recovered")
    if registry.registry_status.unique().tolist() != ["LOCKED_UNRUN"]:
        raise RuntimeError("Registry status changed before execution")
    expected_outer_ids = sorted(outer_assignments.outer_split_id.unique())
    if len(expected_outer_ids) != args.expected_outers:
        raise RuntimeError(f"Expected {args.expected_outers} frozen outer splits")
    run_ids = list(args.outer_id) if args.outer_id else expected_outer_ids
    unknown = sorted(set(run_ids) - set(expected_outer_ids))
    if unknown:
        raise ValueError(f"Unknown outer ids: {unknown}")
    if args.outer_limit:
        run_ids = run_ids[: args.outer_limit]
    input_fingerprints = pd.DataFrame([
        {"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
        for path in [matrix_path, metadata_path, outer_path, inner_path, registry_path, root / "config" / "gate5_hyperparameter_grid.tsv"]
    ])
    atomic_tsv(input_fingerprints, results_root / "gate5_benchmark_input_fingerprints.tsv")
    run_markers = []
    if args.workers > 1 and len(run_ids) > 1:
        initializer_args = (
            str(matrix_path), str(metadata_path), str(outer_path), str(inner_path), str(registry_path),
            str(checkpoint_root), args.resume,
        )
        with ProcessPoolExecutor(max_workers=args.workers, initializer=initialize_worker, initargs=initializer_args) as pool:
            futures = {pool.submit(worker_process_outer, outer_id): outer_id for outer_id in run_ids}
            for position, future in enumerate(as_completed(futures), start=1):
                outer_id = futures[future]
                marker = future.result()
                run_markers.append(marker)
                print(
                    f"[{position}/{len(run_ids)}] {outer_id}: {marker['decision']} "
                    f"workflows={marker['workflow_passed']}/113 runtime={marker['runtime_seconds']:.1f}s",
                    flush=True,
                )
    else:
        for position, outer_id in enumerate(run_ids, start=1):
            marker = process_outer_split(
                outer_id,
                matrix,
                metadata,
                outer_assignments,
                inner_assignments,
                registry,
                checkpoint_root,
                args.resume,
            )
            run_markers.append(marker)
            print(
                f"[{position}/{len(run_ids)}] {outer_id}: {marker['decision']} "
                f"workflows={marker['workflow_passed']}/113 runtime={marker['runtime_seconds']:.1f}s",
                flush=True,
            )
    progress = aggregate_progress(checkpoint_root, expected_outer_ids, results_root, registry)
    package_versions = pd.DataFrame(
        [
            ("python", ".".join(map(str, __import__("sys").version_info[:3]))),
            ("numpy", np.__version__),
            ("pandas", pd.__version__),
            ("scipy", scipy.__version__),
            ("scikit-learn", sklearn.__version__),
            ("statsmodels", statsmodels.__version__),
            ("xgboost", __import__("xgboost").__version__),
            ("random_seed", str(SEED)),
        ],
        columns=["package", "version"],
    )
    atomic_tsv(package_versions, results_root / "gate5_benchmark_environment.tsv")
    print(f"Completed checkpoints: {len(progress)}/100", flush=True)


if __name__ == "__main__":
    main()
