#!/usr/bin/env python3
"""Run the frozen 200-label null audit for the 113-workflow selection process."""

from __future__ import annotations

import argparse
import json
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

_PROJECT_ROOT = Path(__file__).resolve().parents[1]
_MPL_CACHE = _PROJECT_ROOT / "environment" / "matplotlib-cache"
_MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_MPL_CACHE))

import matplotlib
import numpy as np
import pandas as pd

from gate5_full_benchmark import (
    GRADE_COL,
    apply_platt,
    atomic_tsv,
    derive_seed,
    fit_platt,
    fit_predict_classifier,
    hyperparameter_grid,
    jaccard_stability,
    metric_triplet,
    prepare_fold,
    stable_json,
    subset_for_selector,
)


SEED = 20260818
OBSERVED_NESTED_AUC = 0.7782805429864253


def tune_workflow(
    workflow: pd.Series,
    inner_folds: list,
    outer_id: str,
) -> dict[str, Any] | None:
    workflow_id = str(workflow.workflow_id)
    selector = str(workflow.selector)
    classifier_key = str(workflow.classifier_key)
    candidates = []
    warning_count = 0
    failure_count = 0
    for parameter_index, parameters in enumerate(hyperparameter_grid(classifier_key), start=1):
        outcomes = []
        probabilities = []
        feature_sets = []
        errors = []
        for prepared in inner_folds:
            try:
                x_train, x_validation, feature_names = subset_for_selector(prepared, selector)
                fit_seed = derive_seed(outer_id, workflow_id, str(parameter_index), prepared.context_id)
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    probability, model_features = fit_predict_classifier(
                        classifier_key,
                        parameters,
                        x_train,
                        prepared.y_train,
                        x_validation,
                        feature_names,
                        fit_seed,
                    )
                warning_count += len(caught)
                outcomes.extend(prepared.y_eval.tolist())
                probabilities.extend(probability.tolist())
                feature_sets.append(model_features)
            except Exception as exc:
                errors.append(f"{prepared.context_id}:{type(exc).__name__}:{exc}")
        if errors or len(probabilities) != sum(len(fold.eval_ids) for fold in inner_folds):
            failure_count += 1
            continue
        y_oof = np.asarray(outcomes, dtype=int)
        p_oof = np.asarray(probabilities, dtype=float)
        auc_value, brier, auprc = metric_triplet(y_oof, p_oof)
        candidates.append(
            {
                "parameter_index": parameter_index,
                "parameters": parameters,
                "auc": auc_value,
                "brier": brier,
                "auprc": auprc,
                "feature_count": float(np.median([len(values) for values in feature_sets])),
                "stability": jaccard_stability(feature_sets),
                "y": y_oof,
                "probability": p_oof,
            }
        )
    if not candidates:
        return None
    best = sorted(
        candidates,
        key=lambda item: (
            -item["auc"],
            item["brier"],
            -item["auprc"],
            item["feature_count"],
            -item["stability"],
            stable_json(item["parameters"]),
        ),
    )[0]
    return {
        "workflow_id": workflow_id,
        "reference_equivalent_label": workflow.reference_equivalent_label,
        "selector": selector,
        "classifier_key": classifier_key,
        "classifier_family": workflow.classifier_family,
        "best_parameter_json": stable_json(best["parameters"]),
        "best_parameters": best["parameters"],
        "inner_auc": best["auc"],
        "inner_brier": best["brier"],
        "inner_auprc": best["auprc"],
        "inner_median_feature_count": best["feature_count"],
        "inner_feature_stability": best["stability"],
        "inner_y": best["y"],
        "inner_probability": best["probability"],
        "warning_count": warning_count,
        "failed_parameter_candidates": failure_count,
    }


def process_permutation(
    permutation_id: str,
    matrix: pd.DataFrame,
    original_metadata: pd.DataFrame,
    labels: pd.DataFrame,
    outer_assignments: pd.DataFrame,
    inner_assignments: pd.DataFrame,
    registry: pd.DataFrame,
    checkpoint_root: Path,
    resume: bool,
    outer_limit: int,
) -> dict[str, Any]:
    checkpoint = checkpoint_root / permutation_id
    marker_name = "PILOT_COMPLETE.json" if outer_limit else "COMPLETE.json"
    marker_path = checkpoint / marker_name
    if resume and marker_path.exists():
        return json.loads(marker_path.read_text())
    checkpoint.mkdir(parents=True, exist_ok=True)
    metadata = original_metadata.copy()
    permutation_labels = labels.loc[labels.permutation_id == permutation_id].set_index("sample_id")
    if len(permutation_labels) != len(metadata):
        raise RuntimeError(f"{permutation_id}: missing frozen labels")
    metadata[GRADE_COL] = permutation_labels.loc[metadata.index, "permuted_grade"].to_numpy()
    permutation_outer = outer_assignments.loc[outer_assignments.permutation_id == permutation_id]
    permutation_inner = inner_assignments.loc[inner_assignments.permutation_id == permutation_id]
    outer_ids = sorted(permutation_outer.outer_split_id.unique())
    if len(outer_ids) != 5:
        raise RuntimeError(f"{permutation_id}: expected five frozen outer folds")
    if outer_limit:
        outer_ids = outer_ids[:outer_limit]
    selection_rows = []
    prediction_rows = []
    inner_summary_rows = []
    start = time.perf_counter()
    for outer_id in outer_ids:
        rows = permutation_outer.loc[permutation_outer.outer_split_id == outer_id]
        train_ids = rows.loc[rows.role == "train", "sample_id"].tolist()
        test_ids = rows.loc[rows.role == "test", "sample_id"].tolist()
        outer_fold = prepare_fold(outer_id, matrix, metadata, train_ids, test_ids)
        inner_folds = []
        inner_ids = sorted(permutation_inner.loc[permutation_inner.outer_split_id == outer_id, "inner_split_id"].unique())
        if len(inner_ids) != 4:
            raise RuntimeError(f"{outer_id}: expected four frozen inner folds")
        for inner_id in inner_ids:
            inner_rows = permutation_inner.loc[permutation_inner.inner_split_id == inner_id]
            inner_train_ids = inner_rows.loc[inner_rows.role == "train", "sample_id"].tolist()
            validation_ids = inner_rows.loc[inner_rows.role == "validation", "sample_id"].tolist()
            inner_folds.append(prepare_fold(inner_id, matrix, metadata, inner_train_ids, validation_ids))
        tuned = []
        for _, workflow in registry.iterrows():
            payload = tune_workflow(workflow, inner_folds, outer_id)
            if payload is None:
                inner_summary_rows.append(
                    {
                        "permutation_id": permutation_id,
                        "outer_split_id": outer_id,
                        "workflow_id": workflow.workflow_id,
                        "reference_equivalent_label": workflow.reference_equivalent_label,
                        "status": "FAIL_ALL_HYPERPARAMETERS",
                    }
                )
                continue
            tuned.append(payload)
            inner_summary_rows.append(
                {
                    "permutation_id": permutation_id,
                    "outer_split_id": outer_id,
                    "workflow_id": payload["workflow_id"],
                    "reference_equivalent_label": payload["reference_equivalent_label"],
                    "inner_auc": payload["inner_auc"],
                    "inner_brier": payload["inner_brier"],
                    "inner_auprc": payload["inner_auprc"],
                    "inner_median_feature_count": payload["inner_median_feature_count"],
                    "inner_feature_stability": payload["inner_feature_stability"],
                    "warning_count": payload["warning_count"],
                    "failed_parameter_candidates": payload["failed_parameter_candidates"],
                    "status": "PASS",
                }
            )
        ranked = sorted(
            tuned,
            key=lambda item: (
                -item["inner_auc"],
                item["inner_brier"],
                -item["inner_auprc"],
                item["inner_median_feature_count"],
                -item["inner_feature_stability"],
                item["workflow_id"],
            ),
        )
        selected_payload = None
        selected_raw = None
        selected_calibrated = None
        selected_features = None
        skipped_outer_failures = []
        for candidate in ranked:
            try:
                calibrator, _, intercept, slope = fit_platt(candidate["inner_y"], candidate["inner_probability"])
                x_train, x_test, feature_names = subset_for_selector(outer_fold, candidate["selector"])
                fit_seed = derive_seed(outer_id, candidate["workflow_id"], "permutation_outer_final")
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    raw_probability, model_features = fit_predict_classifier(
                        candidate["classifier_key"],
                        candidate["best_parameters"],
                        x_train,
                        outer_fold.y_train,
                        x_test,
                        feature_names,
                        fit_seed,
                    )
                calibrated_probability = apply_platt(calibrator, raw_probability)
                selected_payload = candidate
                selected_raw = raw_probability
                selected_calibrated = calibrated_probability
                selected_features = model_features
                final_warning_count = len(caught)
                break
            except Exception as exc:
                skipped_outer_failures.append(f"{candidate['workflow_id']}:{type(exc).__name__}:{exc}")
        if selected_payload is None:
            raise RuntimeError(f"{outer_id}: every inner-ranked workflow failed the outer fit")
        selection_rows.append(
            {
                "permutation_id": permutation_id,
                "outer_split_id": outer_id,
                "selected_workflow_id": selected_payload["workflow_id"],
                "selected_label": selected_payload["reference_equivalent_label"],
                "selected_inner_auc": selected_payload["inner_auc"],
                "selected_inner_brier": selected_payload["inner_brier"],
                "selected_inner_auprc": selected_payload["inner_auprc"],
                "selected_inner_feature_count": selected_payload["inner_median_feature_count"],
                "selected_inner_feature_stability": selected_payload["inner_feature_stability"],
                "best_parameter_json": selected_payload["best_parameter_json"],
                "outer_final_feature_count": len(selected_features),
                "calibration_intercept": intercept,
                "calibration_slope": slope,
                "outer_fit_warning_count": final_warning_count,
                "higher_ranked_outer_failures": len(skipped_outer_failures),
                "higher_ranked_outer_failure_messages": " | ".join(skipped_outer_failures),
            }
        )
        for sample_id, outcome, raw, calibrated in zip(
            outer_fold.eval_ids,
            outer_fold.y_eval,
            selected_raw,
            selected_calibrated,
        ):
            prediction_rows.append(
                {
                    "permutation_id": permutation_id,
                    "outer_split_id": outer_id,
                    "sample_id": sample_id,
                    "permuted_outcome_G3": int(outcome),
                    "raw_probability_G3": float(raw),
                    "calibrated_probability_G3": float(calibrated),
                    "selected_workflow_id": selected_payload["workflow_id"],
                }
            )
    selections = pd.DataFrame(selection_rows)
    predictions = pd.DataFrame(prediction_rows)
    inner_summary = pd.DataFrame(inner_summary_rows)
    atomic_tsv(selections, checkpoint / "selected_outer_workflows.tsv")
    atomic_tsv(predictions, checkpoint / "selected_outer_predictions.tsv.gz", compression="gzip")
    atomic_tsv(inner_summary, checkpoint / "workflow_inner_summary.tsv.gz", compression="gzip")
    complete = not outer_limit
    if complete:
        if len(predictions) != 56 or predictions.sample_id.nunique() != 56:
            raise RuntimeError(f"{permutation_id}: complete OOF prediction identity failure")
        auc_value, brier, auprc = metric_triplet(
            predictions.permuted_outcome_G3.to_numpy(), predictions.calibrated_probability_G3.to_numpy()
        )
    else:
        auc_value, brier, auprc = metric_triplet(
            predictions.permuted_outcome_G3.to_numpy(), predictions.calibrated_probability_G3.to_numpy()
        )
    marker = {
        "permutation_id": permutation_id,
        "outer_folds_completed": len(outer_ids),
        "selected_prediction_rows": len(predictions),
        "selected_process_auc": auc_value,
        "selected_process_brier": brier,
        "selected_process_auprc": auprc,
        "workflow_inner_failures": int(inner_summary.status.ne("PASS").sum()),
        "runtime_seconds": time.perf_counter() - start,
        "decision": "PASS" if complete else "PILOT_PARTIAL_PASS",
    }
    marker_path.write_text(json.dumps(marker, ensure_ascii=False, sort_keys=True, indent=2) + "\n")
    return marker


def aggregate_results(checkpoint_root: Path, results_root: Path, expected_ids: list[str]) -> pd.DataFrame:
    markers = []
    for permutation_id in expected_ids:
        path = checkpoint_root / permutation_id / "COMPLETE.json"
        if path.exists():
            markers.append(json.loads(path.read_text()))
    progress = pd.DataFrame(markers)
    if len(progress):
        progress = progress.sort_values("permutation_id")
    atomic_tsv(progress, results_root / "gate5_permutation_progress.tsv")
    if len(progress) != 200:
        return progress
    selections = pd.concat(
        [pd.read_csv(checkpoint_root / permutation_id / "selected_outer_workflows.tsv", sep="\t") for permutation_id in expected_ids],
        ignore_index=True,
    )
    predictions = pd.concat(
        [pd.read_csv(checkpoint_root / permutation_id / "selected_outer_predictions.tsv.gz", sep="\t") for permutation_id in expected_ids],
        ignore_index=True,
    )
    inner_summary = pd.concat(
        [pd.read_csv(checkpoint_root / permutation_id / "workflow_inner_summary.tsv.gz", sep="\t") for permutation_id in expected_ids],
        ignore_index=True,
    )
    atomic_tsv(selections, results_root / "gate5_permutation_selected_workflows.tsv.gz", compression="gzip")
    atomic_tsv(predictions, results_root / "gate5_permutation_selected_predictions.tsv.gz", compression="gzip")
    atomic_tsv(inner_summary, results_root / "gate5_permutation_workflow_inner_summary.tsv.gz", compression="gzip")
    empirical_p = (1 + int((progress.selected_process_auc >= OBSERVED_NESTED_AUC).sum())) / (1 + len(progress))
    summary = pd.DataFrame(
        [
            {
                "permutations": len(progress),
                "observed_nested_selection_auc": OBSERVED_NESTED_AUC,
                "null_auc_mean": progress.selected_process_auc.mean(),
                "null_auc_sd": progress.selected_process_auc.std(ddof=1),
                "null_auc_q95": progress.selected_process_auc.quantile(0.95),
                "null_auc_q975": progress.selected_process_auc.quantile(0.975),
                "null_auc_max": progress.selected_process_auc.max(),
                "null_auc_ge_observed": int((progress.selected_process_auc >= OBSERVED_NESTED_AUC).sum()),
                "empirical_p_one_sided": empirical_p,
            }
        ]
    )
    atomic_tsv(summary, results_root / "gate5_permutation_null_summary.tsv")
    mpl_cache = results_root / "matplotlib-cache"
    mpl_cache.mkdir(exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns

    sns.set_theme(style="whitegrid", context="paper")
    figure, axis = plt.subplots(figsize=(5.5, 4.2))
    axis.hist(progress.selected_process_auc, bins=20, color="#6BAED6", edgecolor="white")
    axis.axvline(OBSERVED_NESTED_AUC, color="#B2182B", linewidth=2, label=f"Observed AUC={OBSERVED_NESTED_AUC:.3f}")
    axis.axvline(progress.selected_process_auc.quantile(0.95), color="#4D4D4D", linestyle="--", linewidth=1.2, label="Null 95th percentile")
    axis.set_xlabel("Nested 113-selection AUROC under permuted labels")
    axis.set_ylabel("Permutation count")
    axis.legend(frameon=False, fontsize=8)
    figure.savefig(results_root / "G5_F08_permutation_null_histogram.pdf", bbox_inches="tight")
    figure.savefig(results_root / "G5_F08_permutation_null_histogram.png", dpi=300, bbox_inches="tight")
    plt.close(figure)
    return progress


_WORKER_STATE: dict[str, Any] = {}


def initialize_worker(
    matrix_path: str,
    metadata_path: str,
    labels_path: str,
    outer_path: str,
    inner_path: str,
    registry_path: str,
    checkpoint_root: str,
    resume: bool,
    outer_limit: int,
) -> None:
    _WORKER_STATE["matrix"] = pd.read_csv(matrix_path, sep="\t").set_index("gene_symbol")
    _WORKER_STATE["metadata"] = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False).set_index("sample_id")
    _WORKER_STATE["labels"] = pd.read_csv(labels_path, sep="\t", dtype=str, keep_default_na=False)
    _WORKER_STATE["outer"] = pd.read_csv(outer_path, sep="\t", dtype=str, keep_default_na=False)
    _WORKER_STATE["inner"] = pd.read_csv(inner_path, sep="\t", dtype=str, keep_default_na=False)
    _WORKER_STATE["registry"] = pd.read_csv(registry_path, sep="\t", dtype=str, keep_default_na=False)
    _WORKER_STATE["checkpoint_root"] = Path(checkpoint_root)
    _WORKER_STATE["resume"] = resume
    _WORKER_STATE["outer_limit"] = outer_limit


def worker_process(permutation_id: str) -> dict[str, Any]:
    return process_permutation(
        permutation_id,
        _WORKER_STATE["matrix"],
        _WORKER_STATE["metadata"],
        _WORKER_STATE["labels"],
        _WORKER_STATE["outer"],
        _WORKER_STATE["inner"],
        _WORKER_STATE["registry"],
        _WORKER_STATE["checkpoint_root"],
        _WORKER_STATE["resume"],
        _WORKER_STATE["outer_limit"],
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--results-name", default="gate5_permutations")
    parser.add_argument("--permutation-id", action="append", default=[])
    parser.add_argument("--permutation-limit", type=int, default=0)
    parser.add_argument("--outer-limit", type=int, default=0)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    root = args.project_root.resolve()
    freeze = root / "results" / "gate5_permutation_freeze"
    results_root = root / "results" / args.results_name
    checkpoint_root = results_root / "checkpoints"
    results_root.mkdir(parents=True, exist_ok=True)
    checkpoint_root.mkdir(parents=True, exist_ok=True)
    matrix_path = root / "results" / "gate4" / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"
    metadata_path = root / "results" / "gate4" / "emtab7264_G2_G3_development_sample_map.tsv"
    labels_path = freeze / "gate5_permutation_labels.tsv.gz"
    outer_path = freeze / "gate5_permutation_outer_splits.tsv.gz"
    inner_path = freeze / "gate5_permutation_inner_splits.tsv.gz"
    registry_path = root / "config" / "gate5_113_workflow_registry.tsv"
    labels = pd.read_csv(labels_path, sep="\t", dtype=str, keep_default_na=False)
    expected_ids = [f"P{value:03d}" for value in range(1, 201)]
    if sorted(labels.permutation_id.unique()) != expected_ids:
        raise RuntimeError("Frozen permutation identities differ from P001-P200")
    run_ids = list(args.permutation_id) if args.permutation_id else expected_ids
    unknown = sorted(set(run_ids) - set(expected_ids))
    if unknown:
        raise ValueError(f"Unknown permutation ids: {unknown}")
    if args.permutation_limit:
        run_ids = run_ids[: args.permutation_limit]
    initargs = (
        str(matrix_path), str(metadata_path), str(labels_path), str(outer_path), str(inner_path), str(registry_path),
        str(checkpoint_root), args.resume, args.outer_limit,
    )
    if args.workers > 1 and len(run_ids) > 1:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=initialize_worker, initargs=initargs) as pool:
            futures = {pool.submit(worker_process, permutation_id): permutation_id for permutation_id in run_ids}
            for position, future in enumerate(as_completed(futures), start=1):
                marker = future.result()
                print(
                    f"[{position}/{len(run_ids)}] {marker['permutation_id']} {marker['decision']} "
                    f"outer={marker['outer_folds_completed']} auc={marker['selected_process_auc']:.3f} "
                    f"runtime={marker['runtime_seconds']:.1f}s",
                    flush=True,
                )
    else:
        initialize_worker(*initargs)
        for position, permutation_id in enumerate(run_ids, start=1):
            marker = worker_process(permutation_id)
            print(
                f"[{position}/{len(run_ids)}] {marker['permutation_id']} {marker['decision']} "
                f"outer={marker['outer_folds_completed']} auc={marker['selected_process_auc']:.3f} "
                f"runtime={marker['runtime_seconds']:.1f}s",
                flush=True,
            )
    progress = aggregate_results(checkpoint_root, results_root, expected_ids)
    print(f"Completed full permutations: {len(progress)}/200", flush=True)


if __name__ == "__main__":
    main()
