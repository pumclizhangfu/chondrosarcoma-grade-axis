#!/usr/bin/env python3
"""Replay the frozen PCA5+Ridge external probabilities without refitting."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_parameters.npz"
GENES = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
MATRIX = ROOT / "results/gate6/gate6_external_30gene_zscore.tsv.gz"
EXPECTED = ROOT / "results/gate6/gate6_label_blind_predictions.tsv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def expit(value: np.ndarray) -> np.ndarray:
    positive = value >= 0
    result = np.empty_like(value, dtype=float)
    result[positive] = 1.0 / (1.0 + np.exp(-value[positive]))
    exp_value = np.exp(value[~positive])
    result[~positive] = exp_value / (1.0 + exp_value)
    return result


def main() -> None:
    parameters = np.load(MODEL, allow_pickle=False)
    genes = pd.read_csv(GENES, sep="\t")["gene_symbol"].tolist()
    expression = pd.read_csv(MATRIX, sep="\t")
    expected = pd.read_csv(EXPECTED, sep="\t")
    if expression["sample_id"].tolist() != expected["sample_id"].tolist():
        raise RuntimeError("Sample order differs between the replay matrix and frozen predictions")
    if len(genes) != 30 or any(gene not in expression.columns for gene in genes):
        raise RuntimeError("The frozen 30-gene input contract is incomplete")

    x = expression[genes].to_numpy(dtype=float)
    pc_scores = (x - parameters["pca_mean"]) @ parameters["pca_components"].T
    raw_logit = parameters["ridge_intercept"][0] + pc_scores @ parameters["ridge_coefficients"][0]
    raw_probability = expit(raw_logit)
    calibrated_probability = expit(
        parameters["calibration_intercept"][0]
        + parameters["calibration_slope"][0] * raw_logit
    )
    predicted = (calibrated_probability >= parameters["youden_threshold"][0]).astype(int)

    raw_error = float(np.max(np.abs(raw_probability - expected["raw_probability_G3"].to_numpy())))
    calibrated_error = float(np.max(np.abs(
        calibrated_probability - expected["calibrated_probability_G3"].to_numpy()
    )))
    classification_match = bool(np.array_equal(
        predicted, expected["predicted_G3_at_frozen_threshold"].to_numpy(dtype=int)
    ))
    status = "PASS" if raw_error < 1e-12 and calibrated_error < 1e-12 and classification_match else "FAIL"
    report = {
        "status": status,
        "samples": len(expression),
        "genes": len(genes),
        "maximum_raw_probability_absolute_error": raw_error,
        "maximum_calibrated_probability_absolute_error": calibrated_error,
        "classification_vector_exact_match": classification_match,
        "threshold": float(parameters["youden_threshold"][0]),
        "input_hashes": {
            "model_npz": sha256(MODEL),
            "gene_parameters": sha256(GENES),
            "external_zscore_matrix": sha256(MATRIX),
            "expected_predictions": sha256(EXPECTED),
        },
    }
    print(json.dumps(report, indent=2))
    if status != "PASS":
        raise SystemExit("Frozen external model replay failed")


if __name__ == "__main__":
    main()
