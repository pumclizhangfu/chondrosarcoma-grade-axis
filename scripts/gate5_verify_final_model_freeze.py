#!/usr/bin/env python3
"""Verify exact reproducibility between two frozen PCA5+Ridge model packages."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    reference, replay = args.reference.resolve(), args.replay.resolve()
    first = np.load(reference / "gate5_frozen_pca5_ridge_parameters.npz")
    second = np.load(replay / "gate5_frozen_pca5_ridge_parameters.npz")
    rows = []
    rows.append(("parameter_array_keys", ";".join(first.files), ";".join(second.files), first.files == second.files))
    for key in first.files:
        equal = bool(np.array_equal(first[key], second[key]))
        max_difference = float(np.max(np.abs(first[key] - second[key])))
        rows.append((f"parameter_array::{key}", max_difference, 0.0, equal))
    first_summary = json.loads((reference / "gate5_frozen_model_summary.json").read_text())
    second_summary = json.loads((replay / "gate5_frozen_model_summary.json").read_text())
    first_summary.pop("status", None)
    second_summary.pop("status", None)
    rows.append(("summary_exact_except_status", first_summary == second_summary, True, first_summary == second_summary))
    tables = [
        "gate5_frozen_pca5_ridge_gene_parameters.tsv",
        "gate5_frozen_pca_loadings.tsv",
        "gate5_frozen_ridge_pc_coefficients.tsv",
        "gate5_final_c_selection.tsv",
        "gate5_final_calibration_oof_predictions.tsv",
    ]
    for name in tables:
        equal = pd.read_csv(reference / name, sep="\t").equals(pd.read_csv(replay / name, sep="\t"))
        rows.append((f"table_exact::{name}", equal, True, equal))
    audit = pd.DataFrame(rows, columns=["check", "observed", "expected", "passed"])
    audit["status"] = np.where(audit.passed, "PASS", "FAIL")
    audit = audit.drop(columns="passed")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    audit.to_csv(args.output, sep="\t", index=False)
    if audit.status.ne("PASS").any():
        raise RuntimeError("Frozen model reproducibility mismatch")
    print(audit.to_string(index=False))


if __name__ == "__main__":
    main()
