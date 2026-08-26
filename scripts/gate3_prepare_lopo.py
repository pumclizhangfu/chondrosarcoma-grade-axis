#!/usr/bin/env python3
"""Create six frozen leave-one-patient-out cNMF inputs for Gate 3."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate3_cnmf_discovery_counts.h5ad"
OUTPUT_DIR = ROOT / "data" / "interim" / "GSE184118" / "gate3_lopo"
RESULTS = ROOT / "results" / "gate3"
MANIFEST = RESULTS / "gse184118_cnmf_lopo_manifest.tsv"
GATE = RESULTS / "gate3_cnmf_lopo_preparation_gate.tsv"
HVG_FILE = ROOT / "results" / "gate3" / "cnmf" / "GSE184118_balanced" / "GSE184118_balanced.overdispersed_genes.txt"

K = 7
N_ITER = 50
BASE_SEED = 20260824


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(INPUT)
    patients = sorted(adata.obs["patient_id"].astype(str).unique())
    rows = []
    for fold_index, held_out in enumerate(patients):
        keep = adata.obs["patient_id"].astype(str) != held_out
        fold = adata[keep].copy()
        if not sparse.issparse(fold.X):
            fold.X = sparse.csr_matrix(fold.X)
        fold.obs["lopo_held_out_patient"] = held_out
        fold.uns["gate3_lopo"] = {
            "held_out_patient": held_out,
            "training_patients": sorted(fold.obs["patient_id"].astype(str).unique().tolist()),
            "selected_k": K,
            "nmf_replicates": N_ITER,
            "random_seed": BASE_SEED + fold_index,
            "hvg_policy": "frozen 3000-gene primary cNMF list",
            "grade_labels_used": False,
        }
        name = f"GSE184118_LOPO_without_{held_out}"
        path = OUTPUT_DIR / f"{name}_counts.h5ad"
        fold.write_h5ad(path, compression="gzip")
        rows.append(
            {
                "fold_index": fold_index,
                "held_out_patient": held_out,
                "analysis_name": name,
                "training_cells": fold.n_obs,
                "training_patients": fold.obs["patient_id"].nunique(),
                "input_path": str(path.relative_to(ROOT)),
                "hvg_file": str(HVG_FILE.relative_to(ROOT)),
                "selected_k": K,
                "nmf_replicates": N_ITER,
                "random_seed": BASE_SEED + fold_index,
                "grade_labels_used": False,
            }
        )
    manifest = pd.DataFrame(rows)
    manifest.to_csv(MANIFEST, sep="\t", index=False)
    checks = [
        ("LOPO folds", manifest.shape[0], 6),
        ("unique held-out patients", manifest["held_out_patient"].nunique(), 6),
        ("training patients per fold", sorted(manifest["training_patients"].unique().tolist()), [5]),
        ("all fold files exist", all((ROOT / path).exists() for path in manifest["input_path"]), True),
        ("frozen HVGs", len(HVG_FILE.read_text().splitlines()), 3000),
        ("grade labels used", bool(manifest["grade_labels_used"].any()), False),
    ]
    gate = pd.DataFrame(
        [
            {
                "check": name,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if str(observed) == str(expected) else "FAIL",
            }
            for name, observed, expected in checks
        ]
    )
    gate.to_csv(GATE, sep="\t", index=False)
    if bool((gate["status"] != "PASS").any()):
        raise RuntimeError(f"Gate-3 LOPO preparation checks failed: {gate.to_dict('records')}")
    print(f"PASS: wrote {len(manifest)} LOPO inputs with five training patients each")


if __name__ == "__main__":
    main()
