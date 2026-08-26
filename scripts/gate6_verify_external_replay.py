#!/usr/bin/env python3
"""Verify exact deterministic replay of label-blind Gate 6 predictions."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def numeric_max_difference(first: pd.DataFrame, second: pd.DataFrame) -> float:
    numeric = first.select_dtypes(include=[np.number]).columns.tolist()
    if not numeric:
        return 0.0
    return float(np.max(np.abs(first[numeric].to_numpy(dtype=float) - second[numeric].to_numpy(dtype=float))))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--reference-name", default="gate6")
    parser.add_argument("--replay-name", default="gate6_external_prediction_replay")
    args = parser.parse_args()
    root = args.project_root.resolve()
    reference = root / "results" / args.reference_name
    replay = root / "results" / args.replay_name
    rows: list[tuple[str, object, object, bool]] = []

    first_summary = json.loads((reference / "gate6_label_blind_prediction_summary.json").read_text())
    second_summary = json.loads((replay / "gate6_label_blind_prediction_summary.json").read_text())
    first_summary.pop("output_name", None)
    second_summary.pop("output_name", None)
    rows.append(("summary_exact_except_output_name", first_summary == second_summary, True, first_summary == second_summary))

    tables = [
        "gate6_label_blind_predictions.tsv",
        "gate6_external_30gene_log2cpm.tsv.gz",
        "gate6_external_30gene_zscore.tsv.gz",
        "gate6_external_pc_scores.tsv",
        "gate6_external_gene_transform.tsv",
        "gate6_external_mapping_audit.tsv",
        "gate6_label_blind_integrity_audit.tsv",
        "gate6_external_input_fingerprints.tsv",
    ]
    for name in tables:
        first = pd.read_csv(reference / name, sep="\t", float_precision="round_trip")
        second = pd.read_csv(replay / name, sep="\t", float_precision="round_trip")
        same_shape_columns = first.shape == second.shape and first.columns.tolist() == second.columns.tolist()
        same_text = same_shape_columns and first.astype(str).equals(second.astype(str))
        max_difference = numeric_max_difference(first, second) if same_shape_columns else np.inf
        exact = bool(same_text and max_difference == 0.0)
        rows.append((f"table_exact::{name}", max_difference, 0.0, exact))

    audit = pd.DataFrame(rows, columns=["check", "observed", "expected", "passed"])
    audit["status"] = np.where(audit.passed, "PASS", "FAIL")
    audit = audit.drop(columns="passed")
    output = reference / "gate6_label_blind_reproducibility_audit.tsv"
    audit.to_csv(output, sep="\t", index=False)
    if audit.status.ne("PASS").any():
        raise RuntimeError("Gate 6 label-blind prediction replay mismatch")
    print(audit.to_string(index=False))


if __name__ == "__main__":
    main()
