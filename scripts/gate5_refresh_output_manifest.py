#!/usr/bin/env python3
"""Refresh hashes for the finalized Gate 5 benchmark deliverables."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    results = root / "results" / "gate5_full_benchmark"
    manifest_path = results / "gate5_benchmark_output_manifest.tsv"
    candidates = sorted(
        [path for path in results.iterdir() if path.is_file() and path != manifest_path]
        + list((root / "figures" / "gate5").glob("G5_F0[1-9]*"))
        + list((root / "results" / "gate5_permutations").glob("gate5_permutation_*"))
        + list((root / "results" / "gate5_sensitivity_freeze").glob("*"))
        + list((root / "results" / "gate5_sensitivity_ny006").glob("gate5_*"))
        + list((root / "results" / "gate5_sensitivity_center").glob("gate5_*"))
        + list((root / "results" / "gate5_sensitivity").glob("gate5_*"))
        + list((root / "results" / "gate5_final_model_freeze").glob("gate5_*"))
        + [
            root / "reports" / "08_gate5_full_113_benchmark_report.md",
            root / "reports" / "09_gate5_200_label_permutation_report.md",
            root / "reports" / "10_gate5_ny006_center_sensitivity_report.md",
            root / "reports" / "11_gate5_final_development_freeze_and_external_open_gate.md",
            root / "scripts" / "gate5_implementation_dryrun.py",
            root / "scripts" / "gate5_full_benchmark.py",
            root / "scripts" / "gate5_benchmark_audit.py",
            root / "scripts" / "gate5_standard_figures.py",
            root / "scripts" / "gate5_freeze_label_permutations.py",
            root / "scripts" / "gate5_label_permutation_benchmark.py",
            root / "scripts" / "gate5_finalize_permutation_audit.py",
            root / "scripts" / "watch_gate5_permutations_and_finalize.py",
            root / "scripts" / "gate5_freeze_sensitivity_inputs.py",
            root / "scripts" / "gate5_finalize_sensitivity.py",
            root / "scripts" / "watch_gate5_sensitivity_after_permutations.py",
            root / "scripts" / "gate5_freeze_final_pca_model.py",
            root / "scripts" / "run_gate5_freeze_final_pca_model.sh",
            root / "scripts" / "gate5_verify_final_model_freeze.py",
            root / "scripts" / "gate5_finalize_external_open_gate.py",
            root / "scripts" / "watch_gate5_final_freeze_after_sensitivity.py",
            root / "scripts" / "gate5_refresh_output_manifest.py",
            root / "scripts" / "run_gate5_implementation_dryrun.sh",
            root / "scripts" / "run_gate5_full_benchmark.sh",
            root / "scripts" / "run_gate5_label_permutations.sh",
        ]
    )
    candidates = sorted(set(path.resolve() for path in candidates if path.is_file()))
    manifest = pd.DataFrame(
        [
            {
                "relative_path": str(path.relative_to(root)),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
            for path in candidates
        ]
    )
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(f"Manifest rows: {len(manifest)}")


if __name__ == "__main__":
    main()
