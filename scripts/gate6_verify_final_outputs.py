#!/usr/bin/env python3
"""Independently recalculate and lock final Gate 6 outputs without model revision."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


BOOTSTRAPS = 2000
TOLERANCE = 1e-15


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def safe_ratio(numerator: float, denominator: float) -> float:
    return float(numerator / denominator) if denominator else np.nan


def manual_metrics(y: np.ndarray, probability: np.ndarray, predicted: np.ndarray) -> dict[str, float]:
    positive_scores = probability[y == 1]
    negative_scores = probability[y == 0]
    pairwise = positive_scores[:, None] - negative_scores[None, :]
    auc = float((np.sum(pairwise > 0) + 0.5 * np.sum(pairwise == 0)) / pairwise.size)
    order = np.argsort(-probability, kind="mergesort")
    sorted_y = y[order]
    precision_at_rank = np.cumsum(sorted_y) / np.arange(1, len(y) + 1)
    ap = float(precision_at_rank[sorted_y == 1].sum() / sorted_y.sum())
    tn = int(np.sum((y == 0) & (predicted == 0)))
    fp = int(np.sum((y == 0) & (predicted == 1)))
    fn = int(np.sum((y == 1) & (predicted == 0)))
    tp = int(np.sum((y == 1) & (predicted == 1)))
    sensitivity = safe_ratio(tp, tp + fn)
    specificity = safe_ratio(tn, tn + fp)
    return {
        "AUROC": auc,
        "AUPRC": ap,
        "Brier": float(np.mean((probability - y) ** 2)),
        "Sensitivity": sensitivity,
        "Specificity": specificity,
        "Balanced_accuracy": float(np.nanmean([sensitivity, specificity])),
        "PPV": safe_ratio(tp, tp + fp),
        "NPV": safe_ratio(tn, tn + fn),
    }


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    output = root / "results" / "gate6"
    manifest_path = output / "gate6_final_output_manifest.tsv"
    existing_manifest = pd.read_csv(manifest_path, sep="\t")
    manifest_valid = True
    for row in existing_manifest.itertuples(index=False):
        path = root / row.relative_path
        manifest_valid &= path.is_file() and path.stat().st_size == int(row.bytes) and sha256_file(path) == row.sha256

    predictions = pd.read_csv(
        output / "gate6_external_evaluated_predictions.tsv", sep="\t", float_precision="round_trip"
    ).sort_values("sample_id")
    y = predictions.outcome_G3.to_numpy(dtype=int)
    probability = predictions.calibrated_probability_G3.to_numpy(dtype=float)
    predicted = predictions.predicted_G3_at_frozen_threshold.to_numpy(dtype=int)
    recalculated = manual_metrics(y, probability, predicted)
    saved = pd.read_csv(output / "gate6_external_metrics_with_bootstrap_ci.tsv", sep="\t").set_index("metric")
    bootstrap = pd.read_csv(output / "gate6_external_metric_bootstrap_distribution.tsv.gz", sep="\t")

    rows: list[tuple[str, object, object, bool]] = []
    rows.append(("preverification_manifest_hashes", manifest_valid, True, bool(manifest_valid)))
    for name, value in recalculated.items():
        observed = float(saved.loc[name, "estimate"])
        difference = abs(observed - value)
        rows.append((f"manual_metric::{name}", difference, f"<={TOLERANCE}", bool(difference <= TOLERANCE)))
        valid = bootstrap[name].dropna().to_numpy(dtype=float)
        low, high = np.quantile(valid, [0.025, 0.975])
        low_difference = abs(float(saved.loc[name, "bootstrap_ci_low"]) - float(low))
        high_difference = abs(float(saved.loc[name, "bootstrap_ci_high"]) - float(high))
        rows.append((f"bootstrap_ci_low::{name}", low_difference, f"<={TOLERANCE}", bool(low_difference <= TOLERANCE)))
        rows.append((f"bootstrap_ci_high::{name}", high_difference, f"<={TOLERANCE}", bool(high_difference <= TOLERANCE)))

    integrity = pd.read_csv(output / "gate6_external_evaluation_integrity_audit.tsv", sep="\t")
    replay = pd.read_csv(output / "gate6_label_blind_reproducibility_audit.tsv", sep="\t")
    figures = pd.read_csv(output / "gate6_standard_figure_audit.tsv", sep="\t")
    fallacies = pd.read_csv(output / "gate6_external_fallacy_scan_11_of_11.tsv", sep="\t")
    status = (output / "gate6_external_evaluation_status.txt").read_text(encoding="utf-8").strip()
    rows.extend(
        [
            ("bootstrap_rows", len(bootstrap), BOOTSTRAPS, len(bootstrap) == BOOTSTRAPS),
            ("integrity_checks_all_pass", bool(integrity.status.eq("PASS").all()), True, bool(integrity.status.eq("PASS").all())),
            ("label_blind_replay_all_pass", bool(replay.status.eq("PASS").all()), True, bool(replay.status.eq("PASS").all())),
            ("standard_figures_all_pass", int(figures.status.eq("PASS").sum()), 5, int(figures.status.eq("PASS").sum()) == 5),
            ("fallacy_scan_coverage", fallacies.fallacy.nunique(), 11, fallacies.fallacy.nunique() == 11),
            (
                "terminal_status",
                status,
                "COMPLETE\tONE_TIME_EXTERNAL_EVALUATION_LOCKED_NO_MODEL_REVISION",
                status == "COMPLETE\tONE_TIME_EXTERNAL_EVALUATION_LOCKED_NO_MODEL_REVISION",
            ),
            ("gate6_model_parameter_files", len(list(output.glob("*.npz"))), 0, len(list(output.glob("*.npz"))) == 0),
        ]
    )
    audit = pd.DataFrame(rows, columns=["check", "observed", "expected", "passed"])
    audit["status"] = np.where(audit.passed, "PASS", "FAIL")
    audit = audit.drop(columns="passed")
    audit_path = output / "gate6_final_recalculation_audit.tsv"
    audit.to_csv(audit_path, sep="\t", index=False)
    if audit.status.ne("PASS").any():
        raise RuntimeError("Final Gate 6 independent recalculation audit failed")

    replay_dir = root / "results" / "gate6_external_prediction_replay"
    candidates = sorted(
        set(
            [path for path in output.iterdir() if path.is_file() and path != manifest_path]
            + [path for path in replay_dir.iterdir() if path.is_file()]
            + list((root / "figures" / "gate6").glob("G6_F0[1-5]*"))
            + [
                root / "reports" / "12_gate6_one_time_external_evaluation_report.md",
                root / "config" / "gate6_external_evaluation_lock.tsv",
                root / "config" / "gate6_figure_contract.tsv",
                root / "config" / "gate6_mapping_source.tsv",
                root / "config" / "gate6_ensembl_biomart_query.xml",
                root / "data" / "reference" / "ensembl_release116_hsapiens_gene_hgnc.tsv",
                root / "scripts" / "gate6_prepare_external_predictions.py",
                root / "scripts" / "gate6_verify_external_replay.py",
                root / "scripts" / "gate6_evaluate_external_predictions.py",
                root / "scripts" / "gate6_verify_final_outputs.py",
            ]
        )
    )
    manifest = pd.DataFrame(
        [
            {"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for path in candidates
        ]
    )
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(audit.to_string(index=False))
    print(f"Final manifest rows: {len(manifest)}")


if __name__ == "__main__":
    main()
