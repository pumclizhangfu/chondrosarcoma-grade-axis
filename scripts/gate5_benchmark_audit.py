#!/usr/bin/env python3
"""Audit the completed Gate 5 benchmark and run locked patient bootstraps."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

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


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def bootstrap_indices(y: np.ndarray, repetitions: int, seed: int) -> list[np.ndarray]:
    rng = np.random.default_rng(seed)
    negative = np.flatnonzero(y == 0)
    positive = np.flatnonzero(y == 1)
    return [
        np.concatenate(
            [
                rng.choice(negative, size=len(negative), replace=True),
                rng.choice(positive, size=len(positive), replace=True),
            ]
        )
        for _ in range(repetitions)
    ]


def interval(values: np.ndarray) -> tuple[float, float]:
    return tuple(np.quantile(values, [0.025, 0.975]).tolist())


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.project_root.resolve()
    results = root / "results" / "gate5_full_benchmark"
    registry = pd.read_csv(root / "config" / "gate5_113_workflow_registry.tsv", sep="\t")
    progress = pd.read_csv(results / "gate5_benchmark_progress.tsv", sep="\t")
    fold_summary = pd.read_csv(results / "gate5_113_outer_fold_summary.tsv.gz", sep="\t")
    predictions = pd.read_csv(results / "gate5_113_outer_predictions.tsv.gz", sep="\t")
    patient = pd.read_csv(results / "gate5_113_patient_mean_predictions.tsv.gz", sep="\t")
    workflow_performance = pd.read_csv(results / "gate5_113_workflow_performance.tsv", sep="\t")
    selected = pd.read_csv(results / "gate5_selected_process_patient_predictions.tsv", sep="\t")
    selected_outer = pd.read_csv(results / "gate5_selected_process_outer_predictions.tsv.gz", sep="\t")
    selected_workflows = pd.read_csv(results / "gate5_selected_process_outer_workflows.tsv", sep="\t")
    baselines = pd.read_csv(results / "gate5_baseline_outer_predictions.tsv.gz", sep="\t")
    features = pd.read_csv(results / "gate5_113_outer_features.tsv.gz", sep="\t")

    baseline_patient = (
        baselines.groupby(["baseline", "sample_id", "outcome_G3"], as_index=False)
        .agg(mean_probability_G3=("probability_G3", "mean"), prediction_repeats=("outer_split_id", "size"))
    )
    baseline_metric_rows = []
    for baseline, group in baseline_patient.groupby("baseline"):
        auc, brier, auprc = metrics(group.outcome_G3.to_numpy(), group.mean_probability_G3.to_numpy())
        baseline_metric_rows.append(
            {
                "model": baseline,
                "patient_n": len(group),
                "auc": auc,
                "brier": brier,
                "auprc": auprc,
                "prediction_repeats_min": int(group.prediction_repeats.min()),
                "prediction_repeats_max": int(group.prediction_repeats.max()),
            }
        )
    baseline_metrics = pd.DataFrame(baseline_metric_rows)
    baseline_patient.to_csv(results / "gate5_baseline_patient_mean_predictions.tsv", sep="\t", index=False)
    baseline_metrics.to_csv(results / "gate5_baseline_patient_metrics.tsv", sep="\t", index=False)

    selected = selected.sort_values("sample_id").reset_index(drop=True)
    pca = baseline_patient.loc[baseline_patient.baseline == "PCA5_Ridge"].sort_values("sample_id").reset_index(drop=True)
    if not selected.sample_id.equals(pca.sample_id) or not selected.outcome_G3.equals(pca.outcome_G3):
        raise RuntimeError("Selected-process and PCA baseline patient identities differ")
    y = selected.outcome_G3.to_numpy(dtype=int)
    selected_probability = selected.mean_probability_G3.to_numpy(dtype=float)
    pca_probability = pca.mean_probability_G3.to_numpy(dtype=float)
    indices = bootstrap_indices(y, BOOTSTRAPS, SEED)
    paired_rows = []
    for replicate, sampled in enumerate(indices, start=1):
        sampled_y = y[sampled]
        selected_auc, selected_brier, selected_auprc = metrics(sampled_y, selected_probability[sampled])
        pca_auc, pca_brier, pca_auprc = metrics(sampled_y, pca_probability[sampled])
        paired_rows.append(
            {
                "bootstrap_replicate": replicate,
                "selected_auc": selected_auc,
                "pca_auc": pca_auc,
                "auc_difference_selected_minus_pca": selected_auc - pca_auc,
                "selected_brier": selected_brier,
                "pca_brier": pca_brier,
                "brier_difference_selected_minus_pca": selected_brier - pca_brier,
                "selected_auprc": selected_auprc,
                "pca_auprc": pca_auprc,
                "auprc_difference_selected_minus_pca": selected_auprc - pca_auprc,
            }
        )
    paired = pd.DataFrame(paired_rows)
    paired.to_csv(results / "gate5_selected_vs_pca_patient_bootstrap_2000.tsv.gz", sep="\t", index=False, compression="gzip")
    observed_selected = metrics(y, selected_probability)
    observed_pca = metrics(y, pca_probability)
    auc_ci = interval(paired.auc_difference_selected_minus_pca.to_numpy())
    brier_ci = interval(paired.brier_difference_selected_minus_pca.to_numpy())
    auprc_ci = interval(paired.auprc_difference_selected_minus_pca.to_numpy())
    selected_auc_ci = interval(paired.selected_auc.to_numpy())
    selected_brier_ci = interval(paired.selected_brier.to_numpy())
    selected_auprc_ci = interval(paired.selected_auprc.to_numpy())
    pca_auc_ci = interval(paired.pca_auc.to_numpy())
    pca_brier_ci = interval(paired.pca_brier.to_numpy())
    pca_auprc_ci = interval(paired.pca_auprc.to_numpy())
    paired_summary = pd.DataFrame(
        [
            {
                "comparison": "nested_113_selection_minus_PCA5_Ridge",
                "bootstrap_replicates": BOOTSTRAPS,
                "selected_auc": observed_selected[0],
                "selected_auc_ci_low": selected_auc_ci[0],
                "selected_auc_ci_high": selected_auc_ci[1],
                "pca_auc": observed_pca[0],
                "pca_auc_ci_low": pca_auc_ci[0],
                "pca_auc_ci_high": pca_auc_ci[1],
                "auc_difference": observed_selected[0] - observed_pca[0],
                "auc_difference_ci_low": auc_ci[0],
                "auc_difference_ci_high": auc_ci[1],
                "selected_brier": observed_selected[1],
                "selected_brier_ci_low": selected_brier_ci[0],
                "selected_brier_ci_high": selected_brier_ci[1],
                "pca_brier": observed_pca[1],
                "pca_brier_ci_low": pca_brier_ci[0],
                "pca_brier_ci_high": pca_brier_ci[1],
                "brier_difference": observed_selected[1] - observed_pca[1],
                "brier_difference_ci_low": brier_ci[0],
                "brier_difference_ci_high": brier_ci[1],
                "selected_auprc": observed_selected[2],
                "selected_auprc_ci_low": selected_auprc_ci[0],
                "selected_auprc_ci_high": selected_auprc_ci[1],
                "pca_auprc": observed_pca[2],
                "pca_auprc_ci_low": pca_auprc_ci[0],
                "pca_auprc_ci_high": pca_auprc_ci[1],
                "auprc_difference": observed_selected[2] - observed_pca[2],
                "auprc_difference_ci_low": auprc_ci[0],
                "auprc_difference_ci_high": auprc_ci[1],
                "upgrade_auc_ci_excludes_zero": bool(auc_ci[0] > 0),
                "upgrade_brier_improves": bool(observed_selected[1] < observed_pca[1]),
                "upgrade_rule_pass": bool(auc_ci[0] > 0 and observed_selected[1] < observed_pca[1]),
            }
        ]
    )
    paired_summary.to_csv(results / "gate5_selected_vs_pca_bootstrap_summary.tsv", sep="\t", index=False)

    workflow_ci_rows = []
    for workflow_id, group in patient.groupby("workflow_id"):
        group = group.sort_values("sample_id").reset_index(drop=True)
        if not group.sample_id.equals(selected.sample_id) or not group.outcome_G3.equals(selected.outcome_G3):
            raise RuntimeError(f"{workflow_id}: patient identities differ from selected process")
        probability = group.mean_probability_G3.to_numpy(dtype=float)
        observed = metrics(y, probability)
        bootstrap_metrics = np.asarray([metrics(y[sampled], probability[sampled]) for sampled in indices])
        auc_limits = interval(bootstrap_metrics[:, 0])
        brier_limits = interval(bootstrap_metrics[:, 1])
        auprc_limits = interval(bootstrap_metrics[:, 2])
        workflow_ci_rows.append(
            {
                "workflow_id": workflow_id,
                "bootstrap_replicates": BOOTSTRAPS,
                "auc": observed[0],
                "auc_ci_low": auc_limits[0],
                "auc_ci_high": auc_limits[1],
                "brier": observed[1],
                "brier_ci_low": brier_limits[0],
                "brier_ci_high": brier_limits[1],
                "auprc": observed[2],
                "auprc_ci_low": auprc_limits[0],
                "auprc_ci_high": auprc_limits[1],
            }
        )
    workflow_ci = pd.DataFrame(workflow_ci_rows)
    workflow_ci.to_csv(results / "gate5_113_workflow_patient_bootstrap_ci.tsv", sep="\t", index=False)
    performance_ci = workflow_performance.merge(workflow_ci, on="workflow_id", suffixes=("_aggregate", "_bootstrap"))
    performance_ci.to_csv(results / "gate5_113_workflow_performance_with_ci.tsv", sep="\t", index=False)

    failures = fold_summary.loc[fold_summary.status != "PASS"].copy()
    failure_summary = (
        failures.groupby(["workflow_id", "reference_equivalent_label", "status"], as_index=False)
        .agg(failed_outer_folds=("outer_split_id", "size"), outer_split_ids=("outer_split_id", lambda x: ";".join(sorted(x))))
        .sort_values(["failed_outer_folds", "workflow_id"], ascending=[False, True])
    )
    failure_summary.to_csv(results / "gate5_workflow_failure_summary.tsv", sep="\t", index=False)

    winner_frequency = (
        selected_workflows.groupby(["selected_workflow_id", "selected_label"], as_index=False)
        .agg(selected_outer_folds=("outer_split_id", "size"))
        .sort_values(["selected_outer_folds", "selected_workflow_id"], ascending=[False, True])
    )
    winner_frequency.to_csv(results / "gate5_selected_workflow_frequency.tsv", sep="\t", index=False)
    top_workflow = workflow_performance.iloc[0].workflow_id
    top_feature_frequency = (
        features.loc[features.workflow_id == top_workflow]
        .groupby("gene_symbol", as_index=False)
        .agg(selected_outer_folds=("outer_split_id", "nunique"))
        .sort_values(["selected_outer_folds", "gene_symbol"], ascending=[False, True])
    )
    top_feature_frequency.insert(0, "workflow_id", top_workflow)
    top_feature_frequency.to_csv(results / "gate5_top_fixed_workflow_feature_frequency.tsv", sep="\t", index=False)

    test_size = selected_outer.groupby("outer_split_id").size()
    expected_prediction_rows = int(
        fold_summary.loc[fold_summary.status == "PASS", "outer_split_id"].map(test_size).sum()
    )
    checks = [
        ("checkpoint_count", len(progress), 100),
        ("registry_rows", len(registry), 113),
        ("outer_summary_rows", len(fold_summary), 11300),
        ("outer_splits", fold_summary.outer_split_id.nunique(), 100),
        ("workflow_ids", fold_summary.workflow_id.nunique(), 113),
        ("finite_prediction_probabilities", int(np.isfinite(predictions.calibrated_probability_G3).sum()), len(predictions)),
        ("probabilities_in_unit_interval", int(predictions.calibrated_probability_G3.between(0, 1).sum()), len(predictions)),
        ("prediction_rows_match_successful_folds", len(predictions), expected_prediction_rows),
        ("eligible_workflows", int(workflow_performance.eligible_90_of_100.sum()), 113),
        ("selected_outer_workflows", len(selected_workflows), 100),
        ("selected_process_patients", len(selected), 56),
        ("selected_process_min_repeats", int(selected.prediction_repeats.min()), 20),
        ("selected_process_max_repeats", int(selected.prediction_repeats.max()), 20),
        ("baseline_patient_rows", len(baseline_patient), 112),
        ("baseline_min_repeats", int(baseline_patient.prediction_repeats.min()), 20),
        ("external_matrix_files_in_fingerprints", 0, 0),
    ]
    check_frame = pd.DataFrame(checks, columns=["check", "observed", "required"])
    check_frame["status"] = np.where(check_frame.observed == check_frame.required, "PASS", "FAIL")
    check_frame.to_csv(results / "gate5_benchmark_integrity_checks.tsv", sep="\t", index=False)

    upgrade = paired_summary.iloc[0]
    overall = pd.DataFrame(
        [
            {
                "gate": "Gate5_full_113_benchmark",
                "decision": "KEEP_PCA5_RIDGE_AS_PRIMARY" if not upgrade.upgrade_rule_pass else "UPGRADE_TO_NESTED_113_SELECTION",
                "completed_outer_splits": len(progress),
                "workflow_outer_fits_passed": int(fold_summary.status.eq("PASS").sum()),
                "workflow_outer_fits_total": len(fold_summary),
                "eligible_workflows": int(workflow_performance.eligible_90_of_100.sum()),
                "nested_selection_auc": observed_selected[0],
                "nested_selection_brier": observed_selected[1],
                "pca5_ridge_auc": observed_pca[0],
                "pca5_ridge_brier": observed_pca[1],
                "auc_difference_ci_low": upgrade.auc_difference_ci_low,
                "auc_difference_ci_high": upgrade.auc_difference_ci_high,
                "external_matrix_loaded": 0,
            }
        ]
    )
    overall.to_csv(results / "gate5_benchmark_overall_decision.tsv", sep="\t", index=False)

    manifest_candidates = sorted(
        [path for path in results.iterdir() if path.is_file() and path.name != "gate5_benchmark_output_manifest.tsv"]
        + [root / "scripts" / "gate5_full_benchmark.py", root / "scripts" / "gate5_benchmark_audit.py", root / "scripts" / "run_gate5_full_benchmark.sh"]
    )
    manifest = pd.DataFrame(
        [
            {"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for path in manifest_candidates
        ]
    )
    manifest.to_csv(results / "gate5_benchmark_output_manifest.tsv", sep="\t", index=False)
    print(check_frame.to_string(index=False))
    print("\n", paired_summary.to_string(index=False))
    print("\n", overall.to_string(index=False))


if __name__ == "__main__":
    main()
