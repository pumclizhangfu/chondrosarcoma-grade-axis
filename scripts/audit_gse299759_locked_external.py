#!/usr/bin/env python3
"""Audit the locked GSE299759 count matrix without model fitting or selection."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MATRIX = ROOT / "data" / "raw" / "GSE299759" / "GSE299759_raw_counts.tsv.gz"
SAMPLE_MAP = ROOT / "config" / "sample_unit_map.tsv"
RESULTS = ROOT / "results" / "gate1"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    with SAMPLE_MAP.open(encoding="utf-8", newline="") as handle:
        metadata = [
            row
            for row in csv.DictReader(handle, delimiter="\t")
            if row["dataset"] == "GSE299759"
        ]
    expected_labels = {row["sample_label"] for row in metadata}
    primary_labels = {
        row["sample_label"] for row in metadata if row["include_primary_contrast"] == "TRUE"
    }

    feature_count = 0
    duplicate_features = 0
    seen_features: set[str] = set()
    negative_count = 0
    noninteger_count = 0
    with gzip.open(MATRIX, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        sample_labels = next(reader)
        for line_number, row in enumerate(reader, start=2):
            if len(row) != len(sample_labels) + 1:
                raise ValueError(
                    f"Line {line_number}: {len(row)} columns; expected {len(sample_labels)+1}"
                )
            feature = row[0]
            if feature in seen_features:
                duplicate_features += 1
            seen_features.add(feature)
            feature_count += 1
            for raw in row[1:]:
                try:
                    value = int(raw)
                except ValueError:
                    noninteger_count += 1
                    continue
                negative_count += int(value < 0)

    checks = [
        ("compressed file byte size", MATRIX.stat().st_size, 2825200),
        ("matrix sample columns", len(sample_labels), 54),
        ("metadata sample rows", len(metadata), 54),
        ("matrix labels match frozen metadata", set(sample_labels) == expected_labels, True),
        ("locked primary G2/G3 samples", len(primary_labels), 47),
        ("duplicate feature identifiers", duplicate_features, 0),
        ("negative count values", negative_count, 0),
        ("non-integer count values", noninteger_count, 0),
    ]
    RESULTS.mkdir(parents=True, exist_ok=True)
    check_path = RESULTS / "gse299759_locked_external_audit.tsv"
    with check_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["check", "observed", "expected", "status"])
        for name, observed, expected in checks:
            status = "PASS" if str(observed) == str(expected) else "FAIL"
            writer.writerow([name, observed, expected, status])

    lock = {
        "dataset": "GSE299759",
        "role": "locked external evaluation",
        "matrix_sha256": sha256(MATRIX),
        "matrix_bytes": MATRIX.stat().st_size,
        "feature_count": feature_count,
        "released_sample_count": len(sample_labels),
        "primary_evaluation_sample_count": len(primary_labels),
        "primary_sample_ids_sorted": sorted(primary_labels),
        "forbidden_before_model_freeze": [
            "feature selection",
            "algorithm selection",
            "hyperparameter tuning",
            "threshold selection",
            "joint batch correction with development data",
        ],
        "allowed_gate1_actions": [
            "file integrity checks",
            "sample identifier reconciliation",
            "gene identifier inventory",
        ],
    }
    (RESULTS / "gse299759_external_lock.json").write_text(
        json.dumps(lock, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    failed = [item for item in checks if str(item[1]) != str(item[2])]
    if failed:
        raise RuntimeError(f"External audit failed: {failed}")
    print(
        f"PASS: {feature_count} features x {len(sample_labels)} samples; "
        f"47 samples frozen for G2/G3 evaluation"
    )


if __name__ == "__main__":
    main()
