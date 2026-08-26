#!/usr/bin/env python3
"""Prepare five prespecified alternate patient-balanced Gate-3 discovery draws."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from gate3_prepare_cnmf import choose_balanced_cells


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_malignancy_annotated.h5ad"
DISCOVERY = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate3_cnmf_discovery_counts.h5ad"
RECURRENCE = ROOT / "results" / "gate2" / "gse184118_malignant_state_patient_recurrence.tsv"
OUTPUT_DIR = ROOT / "data" / "interim" / "GSE184118" / "gate3_alternate_draws"
RESULTS = ROOT / "results" / "gate3"
MANIFEST = RESULTS / "gse184118_cnmf_alternate_draw_manifest.tsv"
BALANCE = RESULTS / "gse184118_cnmf_alternate_draw_balance.tsv"
GATE = RESULTS / "gate3_cnmf_alternate_draw_preparation_gate.tsv"
HVG_FILE = ROOT / "results" / "gate3" / "cnmf" / "GSE184118_balanced" / "GSE184118_balanced.overdispersed_genes.txt"

SEEDS = list(range(20260819, 20260824))
EXPECTED_CELLS = 5445
K = 7
N_ITER = 50


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    source = ad.read_h5ad(SOURCE, backed="r")
    source_obs = source.obs.copy()
    source_var = source.var.copy()
    discovery = ad.read_h5ad(DISCOVERY, backed="r")
    target_genes = discovery.var_names.copy()
    target_var = discovery.var.copy()
    discovery.file.close()

    recurrence = pd.read_csv(RECURRENCE, sep="\t")
    recurrent_states = set(
        recurrence.loc[
            recurrence["passes_recurrence_3_patients"].astype(bool), "cell_state_preliminary"
        ].astype(str)
    )
    eligible = source_obs["primary_malignant"].astype(bool) & source_obs[
        "cell_state_preliminary"
    ].astype(str).isin(recurrent_states)

    symbols = source_var["gene_symbol"].astype(str).str.strip()
    target = target_genes.get_indexer(symbols)
    valid = target >= 0
    projection = sparse.csr_matrix(
        (
            np.ones(int(valid.sum()), dtype=np.int8),
            (np.flatnonzero(valid), target[valid]),
        ),
        shape=(source.n_vars, len(target_genes)),
    )
    obs_columns = [
        "cell_barcode_original",
        "sample_id",
        "sample_label",
        "patient_id",
        "grade_raw",
        "grade_canonical",
        "cell_type_broad",
        "cell_state_preliminary",
        "primary_malignant",
    ]
    manifest_rows = []
    balance_frames = []
    for seed in SEEDS:
        selected_names, balance = choose_balanced_cells(source_obs, eligible, seed=seed)
        positions = source_obs.index.get_indexer(selected_names)
        order = np.argsort(positions)
        positions = positions[order]
        selected_names = np.asarray(selected_names, dtype=object)[order].tolist()
        raw = source.layers["counts"][positions, :]
        if not sparse.issparse(raw):
            raw = sparse.csr_matrix(raw)
        counts = (raw.tocsr() @ projection).tocsr().astype(np.int32)
        counts.sum_duplicates()
        counts.eliminate_zeros()
        obs = source_obs.loc[selected_names, obs_columns].copy()
        obs["gate3_alternate_draw_seed"] = seed
        name = f"GSE184118_balanced_seed_{seed}"
        path = OUTPUT_DIR / f"{name}_counts.h5ad"
        output = ad.AnnData(X=counts, obs=obs, var=target_var.copy())
        output.layers["counts"] = counts.copy()
        output.uns["gate3_alternate_draw"] = {
            "random_seed": seed,
            "selected_k": K,
            "nmf_replicates": N_ITER,
            "hvg_policy": "frozen primary 3000-gene list",
            "gene_universe": "frozen primary 18126 unique filtered symbols",
            "grade_labels_used": False,
        }
        output.strings_to_categoricals()
        output.write_h5ad(path, compression="gzip")
        balance.insert(0, "random_seed", seed)
        balance_frames.append(balance)
        manifest_rows.append(
            {
                "random_seed": seed,
                "analysis_name": name,
                "selected_cells": output.n_obs,
                "patients": output.obs["patient_id"].nunique(),
                "genes": output.n_vars,
                "input_path": str(path.relative_to(ROOT)),
                "hvg_file": str(HVG_FILE.relative_to(ROOT)),
                "selected_k": K,
                "nmf_replicates": N_ITER,
                "grade_labels_used": False,
            }
        )
    source.file.close()
    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(MANIFEST, sep="\t", index=False)
    pd.concat(balance_frames, ignore_index=True).to_csv(BALANCE, sep="\t", index=False)
    checks = [
        ("alternate draws", manifest.shape[0], 5),
        ("seeds", manifest["random_seed"].tolist(), SEEDS),
        ("cells in every draw", sorted(manifest["selected_cells"].unique().tolist()), [EXPECTED_CELLS]),
        ("patients in every draw", sorted(manifest["patients"].unique().tolist()), [6]),
        ("frozen genes in every draw", sorted(manifest["genes"].unique().tolist()), [18126]),
        ("all files exist", all((ROOT / path).exists() for path in manifest["input_path"]), True),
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
        raise RuntimeError(f"Alternate-draw preparation failed: {gate.to_dict('records')}")
    print("PASS: wrote five alternate balanced discovery draws")


if __name__ == "__main__":
    main()
