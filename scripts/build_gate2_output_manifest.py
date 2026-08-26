#!/usr/bin/env python3
"""Create a compact, reproducible manifest for final Gate-2 deliverables."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results" / "gate2" / "gate2_output_manifest.tsv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(8 * 1024 * 1024):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    candidates = [
        ROOT / "data" / "interim" / "GSE184118" / "GSE184118_qc_singlets_counts.h5ad",
        ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_atlas.h5ad",
        ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_annotated.h5ad",
        ROOT
        / "data"
        / "processed"
        / "GSE184118"
        / "GSE184118_gate2_malignancy_annotated.h5ad",
        ROOT / "results" / "gate2" / "gse184118_scevan_calls.tsv.gz",
        ROOT / "results" / "gate2" / "gse184118_scevan_summary.tsv",
        ROOT / "results" / "gate2" / "gse184118_malignancy_consensus_summary.tsv",
        ROOT
        / "results"
        / "gate2"
        / "gse184118_malignant_state_patient_recurrence.tsv",
    ]
    missing = [path for path in candidates if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing Gate-2 deliverables: " + ", ".join(map(str, missing)))

    rows = []
    for path in candidates:
        rows.append(
            {
                "relative_path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(OUTPUT, sep="\t", index=False)
    print(f"PASS: wrote SHA-256 manifest for {len(rows)} Gate-2 deliverables")


if __name__ == "__main__":
    main()
