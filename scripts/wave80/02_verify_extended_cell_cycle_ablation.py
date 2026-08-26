#!/usr/bin/env python3
"""Verify Wave80 structure, partitions, upstream fixed predictions, and hashes."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results" / "wave80_extended_cell_cycle_ablation"
REQUIRED = [
    "wave80_input_fingerprints.tsv",
    "wave80_gene_universe_audit.tsv",
    "wave80_new_models_repeated_oof_predictions.tsv.gz",
    "wave80_new_models_outer_fold_features.tsv.gz",
    "wave80_new_models_patient_mean_oof_all_C.tsv",
    "wave80_new_models_C_selection.tsv",
    "wave80_new_models_selected_patient_mean_oof_predictions.tsv",
    "wave80_all_models_selected_patient_mean_oof_predictions.tsv",
    "wave80_final_selected_genes.tsv",
    "wave80_final_model_details.json",
    "wave80_development_OOF_metrics.tsv",
    "wave80_external_predictions.tsv",
    "wave80_external_model_bootstrap_5000.tsv.gz",
    "wave80_external_model_metrics.tsv",
    "wave80_external_paired_bootstrap_5000.tsv.gz",
    "wave80_external_paired_differences.tsv",
    "wave80_decision_gate.json",
    "wave80_fallacy_scan_11_of_11.tsv",
    "wave80_environment.json",
    "wave80_status.txt",
    "wave80_progress.tsv",
    "wave80_output_manifest.tsv",
]


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    if not RESULTS.is_dir() or not all((RESULTS / name).is_file() for name in REQUIRED):
        raise RuntimeError("Wave80 required outputs are incomplete")

    repeated = pd.read_csv(RESULTS / "wave80_new_models_repeated_oof_predictions.tsv.gz", sep="\t")
    features = pd.read_csv(RESULTS / "wave80_new_models_outer_fold_features.tsv.gz", sep="\t")
    patient = pd.read_csv(RESULTS / "wave80_new_models_patient_mean_oof_all_C.tsv", sep="\t")
    candidates = pd.read_csv(RESULTS / "wave80_new_models_C_selection.tsv", sep="\t")
    new_selected = pd.read_csv(
        RESULTS / "wave80_new_models_selected_patient_mean_oof_predictions.tsv", sep="\t"
    )
    selected = pd.read_csv(
        RESULTS / "wave80_all_models_selected_patient_mean_oof_predictions.tsv", sep="\t"
    )
    final_genes = pd.read_csv(RESULTS / "wave80_final_selected_genes.tsv", sep="\t")
    external = pd.read_csv(RESULTS / "wave80_external_predictions.tsv", sep="\t")
    boot = pd.read_csv(RESULTS / "wave80_external_model_bootstrap_5000.tsv.gz", sep="\t")
    metrics = pd.read_csv(RESULTS / "wave80_external_model_metrics.tsv", sep="\t")
    paired_boot = pd.read_csv(
        RESULTS / "wave80_external_paired_bootstrap_5000.tsv.gz", sep="\t"
    )
    paired = pd.read_csv(RESULTS / "wave80_external_paired_differences.tsv", sep="\t")
    fallacies = pd.read_csv(RESULTS / "wave80_fallacy_scan_11_of_11.tsv", sep="\t")
    audit = pd.read_csv(RESULTS / "wave80_gene_universe_audit.tsv", sep="\t").set_index("item")
    decision = json.loads((RESULTS / "wave80_decision_gate.json").read_text(encoding="utf-8"))
    manifest = pd.read_csv(RESULTS / "wave80_output_manifest.tsv", sep="\t")

    checks: list[dict[str, object]] = []

    def add(name: str, observed: object, expected: object, passed: bool) -> None:
        checks.append(
            {"check": name, "observed": observed, "expected": expected, "pass": bool(passed)}
        )

    new_models = {
        "ExtendedCycleOnly_PCA5_Ridge",
        "ExtendedCycleExcluded_PCA5_Ridge",
    }
    all_models = {
        "Original_Model30",
        "HallmarkExcluded_Wave79",
        *new_models,
    }
    add("repeated_oof_rows", len(repeated), 15680, len(repeated) == 15680)
    add("outer_splits", repeated.outer_split_id.nunique(), 100, repeated.outer_split_id.nunique() == 100)
    add("new_models", ";".join(sorted(repeated.model.unique())), ";".join(sorted(new_models)), set(repeated.model) == new_models)
    add("outer_feature_rows", len(features), 6000, len(features) == 6000)
    add("patient_C_rows", len(patient), 784, len(patient) == 784)
    add(
        "prediction_repeats",
        f"{patient.prediction_repeats.min()}-{patient.prediction_repeats.max()}",
        "20-20",
        patient.prediction_repeats.min() == 20 and patient.prediction_repeats.max() == 20,
    )
    add("candidate_rows", len(candidates), 14, len(candidates) == 14)
    add("new_selected_rows", len(new_selected), 112, len(new_selected) == 112)
    add("all_selected_rows", len(selected), 224, len(selected) == 224)
    add("all_selected_models", selected.model.nunique(), 4, set(selected.model) == all_models)
    add("final_gene_rows", len(final_genes), 60, len(final_genes) == 60)
    cycle_flags = final_genes.loc[
        final_genes.model.eq("ExtendedCycleOnly_PCA5_Ridge"), "inside_extended_union"
    ]
    excluded_flags = final_genes.loc[
        final_genes.model.eq("ExtendedCycleExcluded_PCA5_Ridge"), "inside_extended_union"
    ]
    add("cycle_model_partition", int(cycle_flags.sum()), 30, len(cycle_flags) == 30 and cycle_flags.all())
    add("excluded_model_partition", int(excluded_flags.sum()), 0, len(excluded_flags) == 30 and not excluded_flags.any())
    add("external_prediction_rows", len(external), 188, len(external) == 188)
    add("external_models", external.model.nunique(), 4, set(external.model) == all_models)
    add("bootstrap_rows", len(boot), 20000, len(boot) == 20000)
    add("bootstrap_iterations", boot.iteration.nunique(), 5000, boot.iteration.nunique() == 5000)
    add("metric_rows", len(metrics), 4, len(metrics) == 4)
    add("paired_bootstrap_rows", len(paired_boot), 15000, len(paired_boot) == 15000)
    add("paired_rows", len(paired), 3, len(paired) == 3)
    add("fallacy_scan", len(fallacies), 11, len(fallacies) == 11)

    finite_columns = [
        "AUROC", "AUPRC", "Brier", "AUROC_ci_low", "AUROC_ci_high",
        "AUPRC_ci_low", "AUPRC_ci_high", "Brier_ci_low", "Brier_ci_high",
    ]
    finite = bool(np.isfinite(metrics[finite_columns]).all().all())
    add("finite_metrics", finite, True, finite)
    probability_ok = bool(external.calibrated_probability_G3.between(0, 1).all())
    add("probabilities_unit_interval", probability_ok, True, probability_ok)

    expected_audit = {
        "extended_union_unique_genes": 2196,
        "shared_external_evaluable_genes": 23584,
        "extended_cycle_measurable_genes": 2070,
        "extended_cycle_excluded_genes": 21514,
        "original_Model30_inside_extended_union": 23,
        "original_Model30_outside_extended_union": 7,
        "Wave79_HallmarkExcluded_inside_extended_union": 15,
        "Wave79_HallmarkExcluded_outside_extended_union": 15,
    }
    for name, expected in expected_audit.items():
        observed = int(audit.loc[name, "value"])
        add(name, observed, expected, observed == expected)

    gate6 = pd.read_csv(ROOT / "results" / "gate6" / "gate6_external_evaluated_predictions.tsv", sep="\t").set_index("sample_id")
    wave79 = pd.read_csv(ROOT / "results" / "wave79_cell_cycle_ablation" / "wave79_external_predictions.tsv", sep="\t")
    wave79 = wave79.loc[wave79.model.eq("NonCycle_PCA5_Ridge")].set_index("sample_id")
    original = external.loc[external.model.eq("Original_Model30")].set_index("sample_id").loc[gate6.index]
    hallmark = external.loc[external.model.eq("HallmarkExcluded_Wave79")].set_index("sample_id").loc[wave79.index]
    original_diff = float(
        np.max(np.abs(original.calibrated_probability_G3 - gate6.calibrated_probability_G3))
    )
    hallmark_diff = float(
        np.max(np.abs(hallmark.calibrated_probability_G3 - wave79.calibrated_probability_G3))
    )
    add("original_external_fixed_replay", original_diff, "0", original_diff == 0)
    add("wave79_external_fixed_replay", hallmark_diff, "0", hallmark_diff == 0)

    allowed = {
        "BOTH_BROAD_AXES_TRANSPORT",
        "BROAD_EXCLUDED_SIGNAL_TRANSPORT",
        "BROAD_CYCLE_DOMINANT",
        "NO_STABLE_EXTENDED_SIGNAL",
        "MIXED",
    }
    add("decision_allowed", decision["decision"], "frozen allowed decision", decision["decision"] in allowed)
    add("main_figure_not_auto_promoted", decision["main_figure_eligible"], False, decision["main_figure_eligible"] is False)
    status_text = (RESULTS / "wave80_status.txt").read_text(encoding="utf-8")
    add("no_provisional_marker", "provisional" not in status_text.lower(), True, "provisional" not in status_text.lower())

    hash_ok = []
    for row in manifest.itertuples(index=False):
        path = RESULTS / row.file
        hash_ok.append(path.is_file() and sha256_file(path) == row.sha256)
    add("manifest_hashes", sum(hash_ok), len(hash_ok), all(hash_ok))

    frame = pd.DataFrame(checks)
    frame.to_csv(RESULTS / "wave80_verification.tsv", sep="\t", index=False)
    if not frame["pass"].all():
        raise RuntimeError(frame.loc[~frame["pass"]].to_string(index=False))
    print("WAVE80_VERIFIED")


if __name__ == "__main__":
    main()
