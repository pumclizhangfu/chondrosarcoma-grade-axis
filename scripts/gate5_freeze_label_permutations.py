#!/usr/bin/env python3
"""Freeze 200 class-preserving label permutations and nested split identities."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold


SEED = 20260818
PERMUTATIONS = 200
OUTER_FOLDS = 5
INNER_FOLDS = 4
GRADE_COL = "Characteristics[tumor grading]"


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.project_root.resolve()
    metadata_path = root / "results" / "gate4" / "emtab7264_G2_G3_development_sample_map.tsv"
    output = root / "results" / "gate5_permutation_freeze"
    output.mkdir(parents=True, exist_ok=True)
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str, keep_default_na=False)
    if len(metadata) != 56 or metadata.sample_id.nunique() != 56 or metadata.resampling_group.nunique() != 56:
        raise RuntimeError("Permutation freeze requires 56 unique sample and resampling units")
    original_y = (metadata[GRADE_COL] == "G3").astype(int).to_numpy()
    if np.bincount(original_y, minlength=2).tolist() != [39, 17]:
        raise RuntimeError("Original grade counts differ from the Gate 5 lock")

    label_rows = []
    outer_rows = []
    inner_rows = []
    audit_rows = []
    for permutation_id in range(1, PERMUTATIONS + 1):
        permutation_seed = SEED + permutation_id * 100000
        split_seed = SEED + permutation_id * 1000
        rng = np.random.default_rng(permutation_seed)
        permuted_y = rng.permutation(original_y)
        permutation_label = f"P{permutation_id:03d}"
        for index, row in metadata.iterrows():
            label_rows.append(
                {
                    "permutation_id": permutation_label,
                    "permutation_number": permutation_id,
                    "permutation_seed": permutation_seed,
                    "sample_id": row.sample_id,
                    "resampling_group": row.resampling_group,
                    "original_outcome_G3": int(original_y[index]),
                    "permuted_outcome_G3": int(permuted_y[index]),
                    "permuted_grade": "G3" if permuted_y[index] else "G2",
                }
            )
        outer_splitter = StratifiedKFold(n_splits=OUTER_FOLDS, shuffle=True, random_state=split_seed)
        for outer_fold, (outer_train, outer_test) in enumerate(
            outer_splitter.split(np.zeros((len(metadata), 1)), permuted_y), start=1
        ):
            outer_id = f"{permutation_label}_F{outer_fold}"
            train_set = set(outer_train.tolist())
            test_set = set(outer_test.tolist())
            for index, row in metadata.iterrows():
                outer_rows.append(
                    {
                        "permutation_id": permutation_label,
                        "outer_split_id": outer_id,
                        "outer_fold": outer_fold,
                        "split_seed": split_seed,
                        "sample_id": row.sample_id,
                        "role": "train" if index in train_set else "test",
                        "permuted_outcome_G3": int(permuted_y[index]),
                        "permuted_grade": "G3" if permuted_y[index] else "G2",
                        "resampling_group": row.resampling_group,
                    }
                )
            inner_seed = split_seed + outer_fold
            inner_splitter = StratifiedKFold(n_splits=INNER_FOLDS, shuffle=True, random_state=inner_seed)
            outer_train_y = permuted_y[outer_train]
            inner_validation_sizes = []
            for inner_fold, (relative_train, relative_validation) in enumerate(
                inner_splitter.split(np.zeros((len(outer_train), 1)), outer_train_y), start=1
            ):
                inner_train = outer_train[relative_train]
                inner_validation = outer_train[relative_validation]
                inner_train_set = set(inner_train.tolist())
                inner_validation_set = set(inner_validation.tolist())
                inner_id = f"{outer_id}_I{inner_fold}"
                inner_validation_sizes.append(len(inner_validation))
                for index in outer_train:
                    row = metadata.iloc[index]
                    inner_rows.append(
                        {
                            "permutation_id": permutation_label,
                            "outer_split_id": outer_id,
                            "inner_split_id": inner_id,
                            "outer_fold": outer_fold,
                            "inner_fold": inner_fold,
                            "inner_seed": inner_seed,
                            "sample_id": row.sample_id,
                            "role": "train" if index in inner_train_set else "validation",
                            "permuted_outcome_G3": int(permuted_y[index]),
                            "permuted_grade": "G3" if permuted_y[index] else "G2",
                            "resampling_group": row.resampling_group,
                        }
                    )
                if len(np.unique(permuted_y[inner_train])) != 2 or len(np.unique(permuted_y[inner_validation])) != 2:
                    raise RuntimeError(f"{inner_id}: missing class")
            if len(np.unique(permuted_y[outer_train])) != 2 or len(np.unique(permuted_y[outer_test])) != 2:
                raise RuntimeError(f"{outer_id}: missing class")
            audit_rows.append(
                {
                    "permutation_id": permutation_label,
                    "outer_split_id": outer_id,
                    "train_n": len(outer_train),
                    "train_G2": int((permuted_y[outer_train] == 0).sum()),
                    "train_G3": int((permuted_y[outer_train] == 1).sum()),
                    "test_n": len(outer_test),
                    "test_G2": int((permuted_y[outer_test] == 0).sum()),
                    "test_G3": int((permuted_y[outer_test] == 1).sum()),
                    "inner_validation_n_min": min(inner_validation_sizes),
                    "inner_validation_n_max": max(inner_validation_sizes),
                    "status": "PASS",
                }
            )

    labels = pd.DataFrame(label_rows)
    outer = pd.DataFrame(outer_rows)
    inner = pd.DataFrame(inner_rows)
    audit = pd.DataFrame(audit_rows)
    labels_path = output / "gate5_permutation_labels.tsv.gz"
    outer_path = output / "gate5_permutation_outer_splits.tsv.gz"
    inner_path = output / "gate5_permutation_inner_splits.tsv.gz"
    labels.to_csv(labels_path, sep="\t", index=False, compression="gzip")
    outer.to_csv(outer_path, sep="\t", index=False, compression="gzip")
    inner.to_csv(inner_path, sep="\t", index=False, compression="gzip")
    audit.to_csv(output / "gate5_permutation_split_audit.tsv", sep="\t", index=False)

    test_appearances = outer.loc[outer.role == "test"].groupby(["permutation_id", "sample_id"]).size()
    checks = pd.DataFrame(
        [
            ("permutation_count", labels.permutation_id.nunique(), 200),
            ("label_rows", len(labels), 200 * 56),
            ("permutation_G2_count_min", int(labels.groupby("permutation_id").permuted_outcome_G3.apply(lambda x: (x == 0).sum()).min()), 39),
            ("permutation_G2_count_max", int(labels.groupby("permutation_id").permuted_outcome_G3.apply(lambda x: (x == 0).sum()).max()), 39),
            ("permutation_G3_count_min", int(labels.groupby("permutation_id").permuted_outcome_G3.sum().min()), 17),
            ("permutation_G3_count_max", int(labels.groupby("permutation_id").permuted_outcome_G3.sum().max()), 17),
            ("outer_split_count", outer.outer_split_id.nunique(), 200 * 5),
            ("inner_split_count", inner.inner_split_id.nunique(), 200 * 5 * 4),
            ("test_appearance_min", int(test_appearances.min()), 1),
            ("test_appearance_max", int(test_appearances.max()), 1),
            ("outer_missing_class", int(((audit.test_G2 == 0) | (audit.test_G3 == 0)).sum()), 0),
        ],
        columns=["check", "observed", "required"],
    )
    checks["status"] = np.where(checks.observed == checks.required, "PASS", "FAIL")
    checks.to_csv(output / "gate5_permutation_freeze_checks.tsv", sep="\t", index=False)
    if not checks.status.eq("PASS").all():
        raise RuntimeError("Permutation freeze checks failed")
    fingerprints = pd.DataFrame(
        [
            {"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for path in [metadata_path, labels_path, outer_path, inner_path, root / "config" / "gate5_modeling_lock.tsv"]
        ]
    )
    fingerprints.to_csv(output / "gate5_permutation_freeze_fingerprints.tsv", sep="\t", index=False)
    print(checks.to_string(index=False))


if __name__ == "__main__":
    main()
