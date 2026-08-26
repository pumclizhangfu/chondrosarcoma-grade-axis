#!/usr/bin/env python3
"""Freeze NY006-excluded and leave-center-out Gate 5 sensitivity inputs."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold


SEED = 20260818
GRADE_COL = "grade_binary"


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def write_repeated_splits(metadata: pd.DataFrame, output: Path) -> None:
    y = metadata.outcome.to_numpy(dtype=int)
    splitter = RepeatedStratifiedKFold(n_splits=5, n_repeats=20, random_state=SEED)
    outer_rows, inner_rows, outer_audit, inner_audit = [], [], [], []
    for split_index, (train, test) in enumerate(splitter.split(np.zeros((len(y), 1)), y)):
        repeat = split_index // 5 + 1
        fold = split_index % 5 + 1
        outer_id = f"R{repeat:02d}_F{fold}"
        train_set, test_set = set(train), set(test)
        train_meta, test_meta = metadata.iloc[train], metadata.iloc[test]
        for row_index, row in metadata.iterrows():
            outer_rows.append(
                {
                    "outer_split_id": outer_id,
                    "outer_repeat": repeat,
                    "outer_fold": fold,
                    "sample_id": row.sample_id,
                    "role": "train" if row_index in train_set else "test",
                    "outcome": row.outcome,
                    "grade": row[GRADE_COL],
                    "center": row.center,
                    "resampling_group": row.resampling_group,
                    "qc_flag": row.qc_flag,
                }
            )
        outer_audit.append(
            {
                "outer_split_id": outer_id,
                "train_n": len(train),
                "train_G2": int((train_meta[GRADE_COL] == "G2").sum()),
                "train_G3": int((train_meta[GRADE_COL] == "G3").sum()),
                "test_n": len(test),
                "test_G2": int((test_meta[GRADE_COL] == "G2").sum()),
                "test_G3": int((test_meta[GRADE_COL] == "G3").sum()),
                "group_overlap": len(set(train_meta.resampling_group) & set(test_meta.resampling_group)),
                "status": "PASS",
            }
        )
        inner_seed = SEED + repeat * 1000 + fold
        inner = StratifiedKFold(n_splits=4, shuffle=True, random_state=inner_seed)
        for inner_fold, (relative_train, relative_valid) in enumerate(
            inner.split(np.zeros((len(train), 1)), y[train]), start=1
        ):
            inner_train, valid = train[relative_train], train[relative_valid]
            inner_train_set = set(inner_train)
            inner_id = f"{outer_id}_I{inner_fold}"
            train_inner_meta, valid_meta = metadata.iloc[inner_train], metadata.iloc[valid]
            for row_index in train:
                row = metadata.iloc[row_index]
                inner_rows.append(
                    {
                        "inner_split_id": inner_id,
                        "outer_split_id": outer_id,
                        "outer_repeat": repeat,
                        "outer_fold": fold,
                        "inner_fold": inner_fold,
                        "inner_seed": inner_seed,
                        "sample_id": row.sample_id,
                        "role": "train" if row_index in inner_train_set else "validation",
                        "outcome": row.outcome,
                        "grade": row[GRADE_COL],
                        "center": row.center,
                        "resampling_group": row.resampling_group,
                        "qc_flag": row.qc_flag,
                    }
                )
            inner_audit.append(
                {
                    "inner_split_id": inner_id,
                    "outer_split_id": outer_id,
                    "train_n": len(inner_train),
                    "train_G2": int((train_inner_meta[GRADE_COL] == "G2").sum()),
                    "train_G3": int((train_inner_meta[GRADE_COL] == "G3").sum()),
                    "validation_n": len(valid),
                    "validation_G2": int((valid_meta[GRADE_COL] == "G2").sum()),
                    "validation_G3": int((valid_meta[GRADE_COL] == "G3").sum()),
                    "group_overlap": len(set(train_inner_meta.resampling_group) & set(valid_meta.resampling_group)),
                    "status": "PASS",
                }
            )
    pd.DataFrame(outer_rows).to_csv(output / "ny006_excluded_outer_splits.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(inner_rows).to_csv(output / "ny006_excluded_inner_splits.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(outer_audit).to_csv(output / "ny006_excluded_outer_audit.tsv", sep="\t", index=False)
    pd.DataFrame(inner_audit).to_csv(output / "ny006_excluded_inner_audit.tsv", sep="\t", index=False)


def write_center_splits(metadata: pd.DataFrame, output: Path) -> pd.DataFrame:
    composition = pd.crosstab(metadata.center, metadata[GRADE_COL]).reindex(columns=["G2", "G3"], fill_value=0).reset_index()
    composition["total"] = composition.G2 + composition.G3
    composition["auc_eligible"] = (composition.G2 > 0) & (composition.G3 > 0)
    composition["reason"] = np.where(composition.auc_eligible, "both classes present", "held-out center has one class")
    composition.to_csv(output / "center_composition_and_eligibility.tsv", sep="\t", index=False)
    eligible = composition.loc[composition.auc_eligible, "center"].tolist()
    outer_rows, inner_rows, audit_rows = [], [], []
    for center in eligible:
        outer_id = f"LOCO_{center}"
        test = np.flatnonzero(metadata.center.eq(center).to_numpy())
        train = np.flatnonzero(metadata.center.ne(center).to_numpy())
        train_set = set(train)
        train_meta, test_meta = metadata.iloc[train], metadata.iloc[test]
        for row_index, row in metadata.iterrows():
            outer_rows.append(
                {
                    "outer_split_id": outer_id,
                    "outer_repeat": 1,
                    "outer_fold": center,
                    "sample_id": row.sample_id,
                    "role": "train" if row_index in train_set else "test",
                    "outcome": row.outcome,
                    "grade": row[GRADE_COL],
                    "center": row.center,
                    "resampling_group": row.resampling_group,
                    "qc_flag": row.qc_flag,
                }
            )
        inner_seed = SEED + sum((index + 1) * ord(char) for index, char in enumerate(center))
        inner = StratifiedKFold(n_splits=4, shuffle=True, random_state=inner_seed)
        for inner_fold, (relative_train, relative_valid) in enumerate(
            inner.split(np.zeros((len(train), 1)), train_meta.outcome.to_numpy()), start=1
        ):
            inner_train, valid = train[relative_train], train[relative_valid]
            inner_train_set = set(inner_train)
            inner_id = f"{outer_id}_I{inner_fold}"
            for row_index in train:
                row = metadata.iloc[row_index]
                inner_rows.append(
                    {
                        "inner_split_id": inner_id,
                        "outer_split_id": outer_id,
                        "outer_repeat": 1,
                        "outer_fold": center,
                        "inner_fold": inner_fold,
                        "inner_seed": inner_seed,
                        "sample_id": row.sample_id,
                        "role": "train" if row_index in inner_train_set else "validation",
                        "outcome": row.outcome,
                        "grade": row[GRADE_COL],
                        "center": row.center,
                        "resampling_group": row.resampling_group,
                        "qc_flag": row.qc_flag,
                    }
                )
        audit_rows.append(
            {
                "outer_split_id": outer_id,
                "held_out_center": center,
                "train_n": len(train),
                "train_G2": int((train_meta[GRADE_COL] == "G2").sum()),
                "train_G3": int((train_meta[GRADE_COL] == "G3").sum()),
                "test_n": len(test),
                "test_G2": int((test_meta[GRADE_COL] == "G2").sum()),
                "test_G3": int((test_meta[GRADE_COL] == "G3").sum()),
                "inner_splits": 4,
                "status": "PASS",
            }
        )
    pd.DataFrame(outer_rows).to_csv(output / "center_outer_splits.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(inner_rows).to_csv(output / "center_inner_splits.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(audit_rows).to_csv(output / "center_outer_audit.tsv", sep="\t", index=False)
    return composition


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    output = root / "results" / "gate5_sensitivity_freeze"
    output.mkdir(parents=True, exist_ok=True)
    matrix_path = root / "results" / "gate4" / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"
    metadata_path = root / "results" / "gate4" / "emtab7264_G2_G3_development_sample_map.tsv"
    qc_path = root / "results" / "gate4" / "emtab7264_sample_qc.tsv"
    matrix = pd.read_csv(matrix_path, sep="\t")
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False)
    qc = pd.read_csv(qc_path, sep="\t", dtype=str, keep_default_na=False)
    metadata = metadata.merge(qc[["sample_id", "qc_flag"]], on="sample_id", how="left", validate="one_to_one")
    metadata["outcome"] = metadata[GRADE_COL].eq("G3").astype(int)
    metadata["center"] = metadata.center.str.upper()
    if matrix.shape != (26013, 57) or len(metadata) != 56:
        raise RuntimeError("Primary Gate 5 inputs were not recovered")
    if metadata.loc[metadata.qc_flag.ne("PASS"), "sample_id"].tolist() != ["NY006"]:
        raise RuntimeError("NY006 is not the sole development QC sensitivity sample")

    ny_metadata = metadata.loc[metadata.sample_id.ne("NY006")].reset_index(drop=True)
    ny_matrix = matrix[["gene_symbol"] + ny_metadata.sample_id.tolist()]
    if ny_metadata[GRADE_COL].value_counts().to_dict() != {"G2": 38, "G3": 17}:
        raise RuntimeError("NY006-excluded class counts changed")
    ny_metadata.to_csv(output / "ny006_excluded_metadata.tsv", sep="\t", index=False)
    ny_matrix.to_csv(output / "ny006_excluded_matrix.tsv.gz", sep="\t", index=False, compression="gzip")
    write_repeated_splits(ny_metadata, output)
    composition = write_center_splits(metadata.reset_index(drop=True), output)

    outer = pd.read_csv(output / "ny006_excluded_outer_splits.tsv.gz", sep="\t")
    inner = pd.read_csv(output / "ny006_excluded_inner_splits.tsv.gz", sep="\t")
    center_outer = pd.read_csv(output / "center_outer_splits.tsv.gz", sep="\t")
    center_inner = pd.read_csv(output / "center_inner_splits.tsv.gz", sep="\t")
    test_repeats = outer.loc[outer.role.eq("test")].groupby("sample_id").size()
    outer_class_counts = outer.loc[outer.role.eq("test")].groupby(["outer_split_id", "grade"]).size().unstack(fill_value=0)
    inner_class_counts = inner.groupby(["inner_split_id", "role", "grade"]).size().unstack(fill_value=0)
    eligible_names = ";".join(composition.loc[composition.auc_eligible, "center"].tolist())
    checks = pd.DataFrame(
        [
            ("ny006_absent", int(ny_metadata.sample_id.eq("NY006").sum()), 0),
            ("ny006_sample_count", len(ny_metadata), 55),
            ("ny006_outer_count", outer.outer_split_id.nunique(), 100),
            ("ny006_inner_count", inner.inner_split_id.nunique(), 400),
            ("ny006_test_repeats_min", int(test_repeats.min()), 20),
            ("ny006_test_repeats_max", int(test_repeats.max()), 20),
            ("ny006_outer_tests_missing_class", int((outer_class_counts.reindex(columns=["G2", "G3"], fill_value=0) == 0).any(axis=1).sum()), 0),
            ("ny006_inner_partitions_missing_class", int((inner_class_counts.reindex(columns=["G2", "G3"], fill_value=0) == 0).any(axis=1).sum()), 0),
            ("eligible_center_count", int(composition.auc_eligible.sum()), 4),
            ("eligible_center_identity", eligible_names, "CN;LY;TE;TR"),
            ("center_outer_count", center_outer.outer_split_id.nunique(), 4),
            ("center_inner_count", center_inner.inner_split_id.nunique(), 16),
            ("center_test_samples_total", int(center_outer.role.eq("test").sum()), 51),
        ],
        columns=["check", "observed", "expected"],
    )
    checks["status"] = np.where(checks.observed == checks.expected, "PASS", "FAIL")
    checks.to_csv(output / "sensitivity_freeze_checks.tsv", sep="\t", index=False)
    if checks.status.ne("PASS").any():
        raise RuntimeError("Sensitivity freeze checks failed")
    fingerprint_path = output / "sensitivity_freeze_fingerprints.tsv"
    candidates = sorted(path for path in output.iterdir() if path.is_file() and path != fingerprint_path)
    fingerprints = pd.DataFrame(
        [{"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)} for path in candidates]
    )
    fingerprints.to_csv(fingerprint_path, sep="\t", index=False)
    print(checks.to_string(index=False))


if __name__ == "__main__":
    main()
