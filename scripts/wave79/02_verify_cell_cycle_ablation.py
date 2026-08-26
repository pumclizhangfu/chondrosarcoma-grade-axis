#!/usr/bin/env python3
"""Verify Wave79 structure, frozen replay, finite metrics, and hashes."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results" / "wave79_cell_cycle_ablation"
REQUIRED = [
    "wave79_input_fingerprints.tsv",
    "wave79_all_repeated_oof_predictions.tsv.gz",
    "wave79_outer_fold_features.tsv.gz",
    "wave79_patient_mean_oof_all_C.tsv",
    "wave79_C_selection.tsv",
    "wave79_selected_patient_mean_oof_predictions.tsv",
    "wave79_final_selected_genes.tsv",
    "wave79_final_model_details.json",
    "wave79_external_predictions.tsv",
    "wave79_external_model_bootstrap_5000.tsv.gz",
    "wave79_external_model_metrics.tsv",
    "wave79_external_paired_bootstrap_5000.tsv.gz",
    "wave79_external_paired_differences.tsv",
    "wave79_development_OOF_metrics.tsv",
    "wave79_decision_gate.json",
    "wave79_fallacy_scan_11_of_11.tsv",
    "wave79_environment.json",
    "wave79_status.txt",
    "wave79_progress.tsv",
    "wave79_output_manifest.tsv",
]


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    if not RESULTS.is_dir() or not all((RESULTS / name).is_file() for name in REQUIRED):
        raise RuntimeError("Wave79 required outputs are incomplete")
    repeated = pd.read_csv(RESULTS / "wave79_all_repeated_oof_predictions.tsv.gz", sep="\t")
    features = pd.read_csv(RESULTS / "wave79_outer_fold_features.tsv.gz", sep="\t")
    patient = pd.read_csv(RESULTS / "wave79_patient_mean_oof_all_C.tsv", sep="\t")
    candidates = pd.read_csv(RESULTS / "wave79_C_selection.tsv", sep="\t")
    selected = pd.read_csv(RESULTS / "wave79_selected_patient_mean_oof_predictions.tsv", sep="\t")
    external = pd.read_csv(RESULTS / "wave79_external_predictions.tsv", sep="\t")
    boot = pd.read_csv(RESULTS / "wave79_external_model_bootstrap_5000.tsv.gz", sep="\t")
    paired_boot = pd.read_csv(RESULTS / "wave79_external_paired_bootstrap_5000.tsv.gz", sep="\t")
    paired = pd.read_csv(RESULTS / "wave79_external_paired_differences.tsv", sep="\t")
    metrics = pd.read_csv(RESULTS / "wave79_external_model_metrics.tsv", sep="\t")
    fallacies = pd.read_csv(RESULTS / "wave79_fallacy_scan_11_of_11.tsv", sep="\t")
    decision = json.loads((RESULTS / "wave79_decision_gate.json").read_text(encoding="utf-8"))
    manifest = pd.read_csv(RESULTS / "wave79_output_manifest.tsv", sep="\t")

    checks: list[dict[str, object]] = []
    def add(name: str, observed: object, expected: object, passed: bool) -> None:
        checks.append({"check": name, "observed": observed, "expected": expected, "pass": bool(passed)})

    expected_models = {"Original_Model30", "E2F_G2M_2score_Ridge", "CycleOnly_PCA5_Ridge", "NonCycle_PCA5_Ridge"}
    add("repeated_oof_rows", len(repeated), 31360, len(repeated) == 31360)
    add("outer_splits", repeated.outer_split_id.nunique(), 100, repeated.outer_split_id.nunique() == 100)
    add("models", ";".join(sorted(repeated.model.unique())), ";".join(sorted(expected_models)), set(repeated.model) == expected_models)
    add("features_rows", len(features), 9200, len(features) == 9200)
    add("patient_C_rows", len(patient), 1568, len(patient) == 1568)
    add("prediction_repeats", f"{patient.prediction_repeats.min()}-{patient.prediction_repeats.max()}", "20-20",
        patient.prediction_repeats.min() == 20 and patient.prediction_repeats.max() == 20)
    add("candidate_rows", len(candidates), 28, len(candidates) == 28)
    add("selected_oof_rows", len(selected), 224, len(selected) == 224)
    add("external_prediction_rows", len(external), 188, len(external) == 188)
    add("external_models", external.model.nunique(), 4, external.model.nunique() == 4)
    add("bootstrap_rows", len(boot), 20000, len(boot) == 20000)
    add("bootstrap_iterations", boot.iteration.nunique(), 5000, boot.iteration.nunique() == 5000)
    add("paired_bootstrap_rows", len(paired_boot), 15000, len(paired_boot) == 15000)
    add("paired_rows", len(paired), 3, len(paired) == 3)
    add("metric_rows", len(metrics), 4, len(metrics) == 4)
    add("fallacy_scan", len(fallacies), 11, len(fallacies) == 11)
    finite_columns = ["AUROC", "AUPRC", "Brier", "AUROC_ci_low", "AUROC_ci_high", "AUPRC_ci_low", "AUPRC_ci_high", "Brier_ci_low", "Brier_ci_high"]
    add("finite_metrics", bool(np.isfinite(metrics[finite_columns]).all().all()), True,
        bool(np.isfinite(metrics[finite_columns]).all().all()))
    add("probabilities_unit_interval", bool(external.calibrated_probability_G3.between(0, 1).all()), True,
        bool(external.calibrated_probability_G3.between(0, 1).all()))
    add("original_oof_replay", decision["original_OOF_replay_max_abs_difference"], "<=1e-12",
        decision["original_OOF_replay_max_abs_difference"] <= 1e-12)
    add("original_external_raw_replay", decision["original_external_raw_replay_max_abs_difference"], "<=1e-12",
        decision["original_external_raw_replay_max_abs_difference"] <= 1e-12)
    add("original_external_calibrated_replay", decision["original_external_calibrated_replay_max_abs_difference"], "<=1e-12",
        decision["original_external_calibrated_replay_max_abs_difference"] <= 1e-12)
    allowed = {"NONCYCLE_INCREMENT_DEMONSTRATED", "DISCRIMINATION_INCREMENT_ONLY", "CYCLE_BASELINE_SUPERIOR", "NO_DEMONSTRATED_INCREMENT", "MIXED"}
    add("decision_allowed", decision["decision"], "allowed frozen decision", decision["decision"] in allowed)
    status_text = (RESULTS / "wave79_status.txt").read_text(encoding="utf-8")
    add("no_provisional_marker", "provisional" not in status_text.lower(), True, "provisional" not in status_text.lower())
    hash_ok = []
    for row in manifest.itertuples(index=False):
        path = RESULTS / row.file
        hash_ok.append(path.is_file() and sha256_file(path) == row.sha256)
    add("manifest_hashes", sum(hash_ok), len(hash_ok), all(hash_ok))

    frame = pd.DataFrame(checks)
    frame.to_csv(RESULTS / "wave79_verification.tsv", sep="\t", index=False)
    if not frame["pass"].all():
        raise RuntimeError(frame.loc[~frame["pass"]].to_string(index=False))
    print("WAVE79_VERIFIED")


if __name__ == "__main__":
    main()

