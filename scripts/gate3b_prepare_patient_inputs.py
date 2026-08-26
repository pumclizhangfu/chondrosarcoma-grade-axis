#!/usr/bin/env python3
"""Build six frozen per-patient count objects for Gate-3b cNMF."""

from __future__ import annotations

import hashlib
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_malignancy_annotated.h5ad"
DISCOVERY = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate3_cnmf_discovery_counts.h5ad"
RECURRENCE = ROOT / "results" / "gate2" / "gse184118_malignant_state_patient_recurrence.tsv"
HVG_FILE = ROOT / "results" / "gate3" / "cnmf" / "GSE184118_balanced" / "GSE184118_balanced.overdispersed_genes.txt"
LOCK = ROOT / "config" / "gate3b_patient_metaprogram_lock.tsv"
OUTPUT_DIR = ROOT / "data" / "interim" / "GSE184118" / "gate3b_patient_inputs"
RESULTS = ROOT / "results" / "gate3b"
MANIFEST = RESULTS / "gse184118_gate3b_patient_input_manifest.tsv"
CELL_AUDIT = RESULTS / "gse184118_gate3b_discovery_cells.tsv.gz"
STATE_COUNTS = RESULTS / "gse184118_gate3b_patient_state_counts.tsv"
GATE = RESULTS / "gate3b_patient_input_gate.tsv"

PATIENT_SEEDS = dict(
    zip(
        ["High_L31", "High_L44", "Low_L07", "Low_L28", "Low_L81", "Med_L63"],
        range(20260830, 20260836),
    )
)
EXPECTED_COUNTS = {
    "High_L31": 2211,
    "High_L44": 1562,
    "Low_L07": 644,
    "Low_L28": 3476,
    "Low_L81": 801,
    "Med_L63": 1234,
}
EXPECTED_CELLS = 9928
EXPECTED_GENES = 18126
EXPECTED_HVGS = 3000


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def make_projection(source_var: pd.DataFrame, target_genes: pd.Index) -> sparse.csr_matrix:
    symbols = source_var["gene_symbol"].astype(str).str.strip()
    target = target_genes.get_indexer(symbols)
    valid = target >= 0
    projection = sparse.csr_matrix(
        (
            np.ones(int(valid.sum()), dtype=np.int8),
            (np.flatnonzero(valid), target[valid]),
        ),
        shape=(len(symbols), len(target_genes)),
    )
    return projection


def gate_frame(checks: list[tuple[str, object, object]]) -> pd.DataFrame:
    return pd.DataFrame(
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


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    if not LOCK.exists():
        raise FileNotFoundError("Gate-3b analysis lock is missing")

    source = ad.read_h5ad(SOURCE, backed="r")
    source_obs = source.obs.copy()
    source_var = source.var.copy()
    if not source_obs.index.is_unique or not source_var.index.is_unique:
        raise RuntimeError("Source observation or variable identifiers are not unique")

    recurrence = pd.read_csv(RECURRENCE, sep="\t")
    recurrent_states = set(
        recurrence.loc[
            recurrence["passes_recurrence_3_patients"].astype(bool), "cell_state_preliminary"
        ].astype(str)
    )
    eligible = source_obs["primary_malignant"].astype(bool) & source_obs[
        "cell_state_preliminary"
    ].astype(str).isin(recurrent_states)
    positions = np.flatnonzero(eligible.to_numpy())
    eligible_obs = source_obs.iloc[positions].copy()

    discovery = ad.read_h5ad(DISCOVERY, backed="r")
    target_genes = discovery.var_names.copy()
    target_var = discovery.var.copy()
    discovery.file.close()
    hvg = pd.Index(HVG_FILE.read_text().splitlines())
    if len(hvg) != EXPECTED_HVGS or bool((target_genes.get_indexer(hvg) < 0).any()):
        raise RuntimeError("Frozen HVG list does not match the frozen Gate-3 gene universe")

    raw = source.layers["counts"][positions, :]
    if not sparse.issparse(raw):
        raw = sparse.csr_matrix(raw)
    raw = raw.tocsr()
    if bool((raw.data < 0).any()) or bool((raw.data != np.floor(raw.data)).any()):
        raise RuntimeError("Source counts are not nonnegative integers")
    counts = (raw @ make_projection(source_var, target_genes)).tocsr().astype(np.int32)
    counts.sum_duplicates()
    counts.eliminate_zeros()
    source.file.close()
    if bool((np.asarray(counts.sum(axis=1)).ravel() <= 0).any()):
        raise RuntimeError("At least one eligible cell has zero counts after frozen-gene mapping")

    obs_columns = [
        "cell_barcode_original",
        "sample_id",
        "sample_label",
        "patient_id",
        "cell_type_broad",
        "cell_state_preliminary",
        "SCEVAN_class",
        "malignancy_consensus",
        "primary_malignant",
    ]
    eligible_obs = eligible_obs.loc[:, obs_columns].copy()
    eligible_obs["gate3b_discovery_eligible"] = True
    eligible_obs.index.name = "cell_id"
    eligible_obs.to_csv(CELL_AUDIT, sep="\t", compression="gzip")

    state_counts = (
        eligible_obs.groupby(["patient_id", "cell_state_preliminary"], observed=True)
        .size()
        .rename("eligible_cells")
        .reset_index()
    )
    state_counts.to_csv(STATE_COUNTS, sep="\t", index=False)

    manifest_rows: list[dict[str, object]] = []
    patients = sorted(eligible_obs["patient_id"].astype(str).unique())
    for patient_index, patient in enumerate(patients, start=1):
        patient_mask = eligible_obs["patient_id"].astype(str).eq(patient).to_numpy()
        patient_counts = counts[patient_mask].tocsr()
        patient_obs = eligible_obs.loc[patient_mask].copy()
        patient_obs["gate3b_patient_model_id"] = f"P{patient_index:02d}"
        name = f"GSE184118_gate3b_P{patient_index:02d}"
        path = OUTPUT_DIR / f"{name}_counts.h5ad"
        output = ad.AnnData(X=patient_counts, obs=patient_obs, var=target_var.copy())
        output.layers["counts"] = patient_counts.copy()
        output.var["gate3b_frozen_hvg"] = output.var_names.isin(hvg)
        output.uns["gate3b_patient_discovery"] = {
            "patient_model_id": f"P{patient_index:02d}",
            "patient_id": patient,
            "source_object": str(SOURCE.relative_to(ROOT)),
            "source_sha256": sha256(SOURCE),
            "discovery_object": str(DISCOVERY.relative_to(ROOT)),
            "discovery_sha256": sha256(DISCOVERY),
            "analysis_lock": str(LOCK.relative_to(ROOT)),
            "analysis_lock_sha256": sha256(LOCK),
            "cell_rule": "primary_malignant and preliminary state recurrent in at least 3 of 6 patients",
            "gene_universe": "frozen Gate-3 18126 unique filtered symbols",
            "hvg_policy": "frozen pooled Gate-3 3000 HVGs",
            "random_seed": PATIENT_SEEDS[patient],
            "candidate_k": list(range(3, 9)),
            "nmf_replicates_per_k": 50,
            "matrix_semantics": "nonnegative integer raw counts",
            "grade_labels_used_for_discovery": False,
        }
        output.strings_to_categoricals()
        output.write_h5ad(path, compression="gzip")
        manifest_rows.append(
            {
                "patient_model_id": f"P{patient_index:02d}",
                "patient_id": patient,
                "analysis_name": name,
                "eligible_cells": output.n_obs,
                "genes": output.n_vars,
                "frozen_hvgs": int(output.var["gate3b_frozen_hvg"].sum()),
                "input_path": str(path.relative_to(ROOT)),
                "input_sha256": sha256(path),
                "hvg_file": str(HVG_FILE.relative_to(ROOT)),
                "random_seed": PATIENT_SEEDS[patient],
                "candidate_k": "3,4,5,6,7,8",
                "nmf_replicates_per_k": 50,
                "grade_labels_used": False,
            }
        )

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(MANIFEST, sep="\t", index=False)
    observed_counts = manifest.set_index("patient_id")["eligible_cells"].astype(int).to_dict()
    checks = [
        ("analysis lock exists", LOCK.exists(), True),
        ("eligible recurrent-state malignant cells", int(eligible.sum()), EXPECTED_CELLS),
        ("patient models", manifest.shape[0], 6),
        ("patient cell counts", observed_counts, EXPECTED_COUNTS),
        ("frozen genes in every model", sorted(manifest["genes"].unique().tolist()), [EXPECTED_GENES]),
        ("frozen HVGs in every model", sorted(manifest["frozen_hvgs"].unique().tolist()), [EXPECTED_HVGS]),
        ("cell identifiers unique", eligible_obs.index.is_unique, True),
        ("all count files exist", all((ROOT / p).exists() for p in manifest["input_path"]), True),
        ("counts sparse", sparse.issparse(counts), True),
        ("counts nonnegative integer", bool((counts.data >= 0).all() and (counts.data == np.floor(counts.data)).all()), True),
        ("zero-sum cells", int((np.asarray(counts.sum(axis=1)).ravel() == 0).sum()), 0),
        ("grade labels used", bool(manifest["grade_labels_used"].any()), False),
    ]
    gate = gate_frame(checks)
    gate.to_csv(GATE, sep="\t", index=False)
    if bool((gate["status"] != "PASS").any()):
        raise RuntimeError(f"Gate-3b patient-input checks failed: {gate.to_dict('records')}")
    print(f"PASS: wrote {len(manifest)} patient objects containing {int(eligible.sum())} cells")


if __name__ == "__main__":
    main()
