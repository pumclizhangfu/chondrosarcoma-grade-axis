#!/usr/bin/env python3
"""Freeze a replayable PCA5+Ridge development model without reading GSE299759."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, logit
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.preprocessing import StandardScaler

from gate5_full_benchmark import EPSILON, SEED, choose_youden_threshold, fit_platt
from gate5_implementation_dryrun import fold_local_screen


C_GRID = np.logspace(-3, 3, 7)
GRADE_COL = "grade_binary"


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def probability_hash(values: np.ndarray) -> str:
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes()).hexdigest()


def metrics(y: np.ndarray, probability: np.ndarray) -> tuple[float, float, float]:
    return (
        float(roc_auc_score(y, probability)),
        float(brier_score_loss(y, probability)),
        float(average_precision_score(y, probability)),
    )


def prepare_baseline(
    matrix: pd.DataFrame, metadata: pd.DataFrame, train_ids: list[str], eval_ids: list[str]
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str], StandardScaler]:
    y_train = metadata.loc[train_ids, GRADE_COL].eq("G3").astype(int).to_numpy()
    train = matrix.loc[:, train_ids].T.copy()
    evaluate = matrix.loc[:, eval_ids].T.copy()
    if train.isna().to_numpy().any() or evaluate.isna().to_numpy().any():
        train_values = train.to_numpy(dtype=float)
        evaluate_values = evaluate.to_numpy(dtype=float)
        medians = np.nanmedian(train_values, axis=0)
        train_missing = np.where(~np.isfinite(train_values))
        evaluate_missing = np.where(~np.isfinite(evaluate_values))
        train_values[train_missing] = medians[train_missing[1]]
        evaluate_values[evaluate_missing] = medians[evaluate_missing[1]]
        train = pd.DataFrame(train_values, index=train.index, columns=train.columns)
        evaluate = pd.DataFrame(evaluate_values, index=evaluate.index, columns=evaluate.columns)
    screened, audit = fold_local_screen(train, y_train)
    genes = audit.gene_symbol.tolist()
    scaler = StandardScaler().fit(screened)
    return scaler.transform(screened), scaler.transform(evaluate.loc[:, genes]), y_train, genes, scaler


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output-name", default="gate5_final_model_freeze")
    parser.add_argument("--status-label", default="PILOT_NOT_AUTHORIZED_FOR_EXTERNAL")
    args = parser.parse_args()
    root = args.project_root.resolve()
    output = root / "results" / args.output_name
    output.mkdir(parents=True, exist_ok=True)
    matrix_path = root / "results" / "gate4" / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"
    metadata_path = root / "results" / "gate4" / "emtab7264_G2_G3_development_sample_map.tsv"
    outer_path = root / "results" / "gate5" / "gate5_outer_split_assignments.tsv.gz"
    matrix = pd.read_csv(matrix_path, sep="\t").set_index("gene_symbol")
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False).set_index("sample_id")
    outer = pd.read_csv(outer_path, sep="\t", dtype=str, keep_default_na=False)
    if matrix.shape != (26013, 56) or len(metadata) != 56 or outer.outer_split_id.nunique() != 100:
        raise RuntimeError("Locked development inputs were not recovered")

    oof_rows = []
    screen_rows = []
    outer_ids = sorted(outer.outer_split_id.unique())
    for outer_index, outer_id in enumerate(outer_ids, start=1):
        rows = outer.loc[outer.outer_split_id.eq(outer_id)]
        train_ids = rows.loc[rows.role.eq("train"), "sample_id"].tolist()
        test_ids = rows.loc[rows.role.eq("test"), "sample_id"].tolist()
        x_train, x_test, y_train, genes, _ = prepare_baseline(matrix, metadata, train_ids, test_ids)
        y_test = metadata.loc[test_ids, GRADE_COL].eq("G3").astype(int).to_numpy()
        pca = PCA(n_components=5, svd_solver="full").fit(x_train)
        train_scores, test_scores = pca.transform(x_train), pca.transform(x_test)
        screen_rows.extend(
            {"outer_split_id": outer_id, "rank": rank, "gene_symbol": gene}
            for rank, gene in enumerate(genes, start=1)
        )
        for c_value in C_GRID:
            model = LogisticRegression(C=float(c_value), solver="lbfgs", max_iter=5000, random_state=SEED)
            model.fit(train_scores, y_train)
            probability = model.predict_proba(test_scores)[:, 1]
            oof_rows.extend(
                {
                    "outer_split_id": outer_id,
                    "sample_id": sample_id,
                    "outcome_G3": int(outcome),
                    "C": float(c_value),
                    "raw_probability_G3": float(value),
                }
                for sample_id, outcome, value in zip(test_ids, y_test, probability)
            )
        if outer_index % 10 == 0 or outer_index == len(outer_ids):
            print(f"Frozen-model OOF progress: {outer_index}/{len(outer_ids)}", flush=True)
    oof = pd.DataFrame(oof_rows)
    screen_frequency = (
        pd.DataFrame(screen_rows).groupby("gene_symbol", as_index=False).agg(selected_outer_folds=("outer_split_id", "nunique"))
        .sort_values(["selected_outer_folds", "gene_symbol"], ascending=[False, True])
    )
    patient_oof = (
        oof.groupby(["C", "sample_id", "outcome_G3"], as_index=False)
        .agg(raw_probability_G3=("raw_probability_G3", "mean"), prediction_repeats=("outer_split_id", "size"))
    )
    candidate_rows = []
    for c_value, group in patient_oof.groupby("C"):
        auc, brier, auprc = metrics(group.outcome_G3.to_numpy(), group.raw_probability_G3.to_numpy())
        candidate_rows.append({"C": c_value, "patient_mean_oof_auc": auc, "patient_mean_oof_brier": brier, "patient_mean_oof_auprc": auprc})
    candidates = pd.DataFrame(candidate_rows).sort_values(
        ["patient_mean_oof_auc", "patient_mean_oof_brier", "patient_mean_oof_auprc", "C"],
        ascending=[False, True, False, True],
    )
    candidates.insert(0, "rank", np.arange(1, len(candidates) + 1))
    selected_c = float(candidates.iloc[0].C)
    calibration_oof = patient_oof.loc[patient_oof.C.eq(selected_c)].sort_values("sample_id").reset_index(drop=True)
    y_oof = calibration_oof.outcome_G3.to_numpy(dtype=int)
    raw_oof = calibration_oof.raw_probability_G3.to_numpy(dtype=float)
    calibrator, calibrated_oof, calibration_intercept, calibration_slope = fit_platt(y_oof, raw_oof)
    threshold = choose_youden_threshold(y_oof, calibrated_oof)
    calibration_oof["calibrated_probability_G3"] = calibrated_oof
    calibration_oof["predicted_G3"] = (calibration_oof.calibrated_probability_G3 >= threshold).astype(int)

    sample_ids = metadata.index.tolist()
    y = metadata[GRADE_COL].eq("G3").astype(int).to_numpy()
    full = matrix.loc[:, sample_ids].T.copy()
    medians = full.median(axis=0)
    if full.isna().to_numpy().any():
        full_values = full.to_numpy(dtype=float)
        missing = np.where(~np.isfinite(full_values))
        full_values[missing] = medians.to_numpy(dtype=float)[missing[1]]
        full = pd.DataFrame(full_values, index=full.index, columns=full.columns)
    screened, screen_audit = fold_local_screen(full, y)
    genes = screen_audit.gene_symbol.tolist()
    scaler = StandardScaler().fit(screened)
    standardized = scaler.transform(screened)
    pca = PCA(n_components=5, svd_solver="full").fit(standardized)
    scores = pca.transform(standardized)
    model = LogisticRegression(C=selected_c, solver="lbfgs", max_iter=5000, random_state=SEED).fit(scores, y)
    raw_apparent = model.predict_proba(scores)[:, 1]
    calibrated_apparent = expit(calibration_intercept + calibration_slope * logit(np.clip(raw_apparent, EPSILON, 1 - EPSILON)))

    pc_coefficient = model.coef_[0]
    standardized_gene_coefficient = pca.components_.T @ pc_coefficient
    calibrated_standardized_gene_coefficient = calibration_slope * standardized_gene_coefficient
    calibrated_standardized_intercept = calibration_intercept + calibration_slope * (
        float(model.intercept_[0]) - float(pca.mean_ @ standardized_gene_coefficient)
    )
    raw_gene_coefficient = calibrated_standardized_gene_coefficient / scaler.scale_
    raw_gene_intercept = calibrated_standardized_intercept - float((scaler.mean_ * raw_gene_coefficient).sum())

    parameter_arrays = {
        "training_gene_median": medians.loc[genes].to_numpy(dtype=float),
        "training_gene_mean": scaler.mean_.astype(float),
        "training_gene_scale": scaler.scale_.astype(float),
        "pca_mean": pca.mean_.astype(float),
        "pca_components": pca.components_.astype(float),
        "ridge_intercept": model.intercept_.astype(float),
        "ridge_coefficients": model.coef_.astype(float),
        "calibration_intercept": np.asarray([calibration_intercept], dtype=float),
        "calibration_slope": np.asarray([calibration_slope], dtype=float),
        "youden_threshold": np.asarray([threshold], dtype=float),
    }
    np.savez(output / "gate5_frozen_pca5_ridge_parameters.npz", **parameter_arrays)
    gene_parameters = screen_audit.copy()
    gene_parameters["training_median"] = medians.loc[genes].to_numpy(dtype=float)
    gene_parameters["training_mean"] = scaler.mean_
    gene_parameters["training_scale"] = scaler.scale_
    gene_parameters["standardized_logit_coefficient"] = standardized_gene_coefficient
    gene_parameters["calibrated_standardized_logit_coefficient"] = calibrated_standardized_gene_coefficient
    gene_parameters["calibrated_raw_rma_logit_coefficient"] = raw_gene_coefficient
    gene_parameters.to_csv(output / "gate5_frozen_pca5_ridge_gene_parameters.tsv", sep="\t", index=False)
    pd.DataFrame(pca.components_, columns=genes, index=[f"PC{value}" for value in range(1, 6)]).reset_index(names="component").to_csv(
        output / "gate5_frozen_pca_loadings.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        {"component": [f"PC{value}" for value in range(1, 6)], "ridge_coefficient": pc_coefficient}
    ).to_csv(output / "gate5_frozen_ridge_pc_coefficients.tsv", sep="\t", index=False)
    oof.to_csv(output / "gate5_final_c_all_repeated_oof_predictions.tsv.gz", sep="\t", index=False, compression="gzip")
    patient_oof.to_csv(output / "gate5_final_c_patient_mean_oof_predictions.tsv", sep="\t", index=False)
    candidates.to_csv(output / "gate5_final_c_selection.tsv", sep="\t", index=False)
    calibration_oof.to_csv(output / "gate5_final_calibration_oof_predictions.tsv", sep="\t", index=False)
    screen_frequency.to_csv(output / "gate5_pca_screen_gene_frequency.tsv", sep="\t", index=False)
    apparent = pd.DataFrame(
        {"sample_id": sample_ids, "outcome_G3": y, "raw_apparent_probability_G3": raw_apparent, "calibrated_apparent_probability_G3": calibrated_apparent}
    )
    apparent.to_csv(output / "gate5_final_model_apparent_predictions_replay_only.tsv", sep="\t", index=False)

    replay_standardized = (screened.to_numpy(dtype=float) - scaler.mean_) / scaler.scale_
    replay_scores = (replay_standardized - pca.mean_) @ pca.components_.T
    replay_raw = expit(replay_scores @ model.coef_[0] + model.intercept_[0])
    replay_calibrated = expit(calibration_intercept + calibration_slope * logit(np.clip(replay_raw, EPSILON, 1 - EPSILON)))
    direct_gene_calibrated = expit(replay_standardized @ calibrated_standardized_gene_coefficient + calibrated_standardized_intercept)
    replay_difference = float(np.max(np.abs(replay_calibrated - calibrated_apparent)))
    gene_replay_difference = float(np.max(np.abs(direct_gene_calibrated - calibrated_apparent)))
    if replay_difference > 1e-12 or gene_replay_difference > 1e-12:
        raise RuntimeError("Manual exported-parameter replay differs from the fitted pipeline")

    transform_lock = {
        "primary_external_dataset": "GSE299759",
        "primary_external_samples": "47 pre-locked conventional-central G2/G3 tumors",
        "external_matrix_status_during_this_script": "NOT_OPENED",
        "external_gene_mapping": "exact HGNC symbol after deterministic duplicate-symbol sum; any missing frozen gene is a hard stop",
        "external_count_transform": "library-size CPM across all mapped genes, then log2(CPM+1)",
        "cross_platform_transform": "within the frozen 47-sample external cohort, gene-wise mean/SD z-score with ddof=0, performed once without grade labels",
        "joint_batch_correction": "forbidden",
        "external_feature_selection_tuning_calibration_threshold_revision": "forbidden",
        "primary_external_metric": "AUROC",
        "external_calibration_status": "exploratory because microarray-to-RNA-seq cohort standardization is transductive and platform-shifted",
        "zero_external_variance_rule": "set standardized value to 0 for that gene and flag; do not replace the gene",
        "missing_gene_rule": "abort evaluation; do not replace or refit after labels are visible",
    }
    (output / "gate5_external_cross_platform_transform_lock.json").write_text(json.dumps(transform_lock, indent=2) + "\n")
    summary = {
        "status": args.status_label,
        "model": "PCA5_Ridge",
        "development_samples": 56,
        "development_G2": 39,
        "development_G3": 17,
        "selected_C": selected_c,
        "final_gene_count": len(genes),
        "final_genes_in_order": genes,
        "calibration_intercept": calibration_intercept,
        "calibration_slope": calibration_slope,
        "youden_threshold": threshold,
        "calibrated_standardized_intercept": calibrated_standardized_intercept,
        "calibrated_raw_rma_intercept": raw_gene_intercept,
        "selected_C_oof_probability_sha256": probability_hash(calibrated_oof),
        "final_apparent_probability_sha256_replay_only": probability_hash(calibrated_apparent),
        "manual_replay_max_abs_difference": replay_difference,
        "direct_gene_replay_max_abs_difference": gene_replay_difference,
        "external_matrix_opened": False,
        "external_authorization": "BLOCKED_UNTIL_PERMUTATION_AND_SENSITIVITY_GATES_COMPLETE",
    }
    (output / "gate5_frozen_model_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    checks = pd.DataFrame(
        [
            ("development_samples", len(metadata), 56),
            ("outer_splits", outer.outer_split_id.nunique(), 100),
            ("C_candidates", len(candidates), 7),
            ("OOF_rows", len(oof), 7840),
            ("patient_C_rows", len(patient_oof), 392),
            ("selected_C_patient_rows", len(calibration_oof), 56),
            ("OOF_repeats_min", int(calibration_oof.prediction_repeats.min()), 20),
            ("OOF_repeats_max", int(calibration_oof.prediction_repeats.max()), 20),
            ("final_genes", len(genes), 30),
            ("PCA_components", pca.components_.shape[0], 5),
            ("manual_replay_within_1e-12", replay_difference <= 1e-12, True),
            ("gene_replay_within_1e-12", gene_replay_difference <= 1e-12, True),
            ("external_matrix_opened", False, False),
        ],
        columns=["check", "observed", "expected"],
    )
    checks["status"] = np.where(checks.observed.astype(str).eq(checks.expected.astype(str)), "PASS", "FAIL")
    checks.to_csv(output / "gate5_final_model_freeze_checks.tsv", sep="\t", index=False)
    if checks.status.ne("PASS").any():
        raise RuntimeError("Final-model freeze checks failed")
    manifest_path = output / "gate5_final_model_manifest.tsv"
    runtime_files = {
        "gate5_final_freeze_scheduler.log",
        "gate5_final_freeze_scheduler_status.txt",
        "gate5_final_model_reproducibility_audit.tsv",
        "gate5_external_open_gate_fingerprints.tsv",
    }
    candidates_for_manifest = sorted(
        path for path in output.iterdir() if path.is_file() and path != manifest_path and path.name not in runtime_files
    )
    manifest = pd.DataFrame(
        [{"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)} for path in candidates_for_manifest]
    )
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(checks.to_string(index=False))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
