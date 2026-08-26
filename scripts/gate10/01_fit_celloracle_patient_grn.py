#!/usr/bin/env python3
"""Build the locked Gate-10 CellOracle object and patient-specific GRNs.

This script contains no perturbation call.  It is intentionally separated from
simulation so the material passport and the fitted network can be audited before
any FOXM1/MYC delta_X is produced.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import anndata as ad
import celloracle as co
import h5py
import numpy as np
import pandas as pd
from scipy.io import mmread


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "processed" / "GSE184118"
REFERENCE = ROOT / "data" / "reference" / "celloracle" / "promoter_base_GRN"
RESULT = ROOT / "results" / "gate10"
INTERMEDIATE = ROOT / "data" / "processed" / "GSE184118" / "gate10_celloracle"

H5AD = DATA / "GSE184118_gate3_programs_final.h5ad"
MTX = DATA / "GSE184118_gate8_virtualko_counts_2000xall_primary.mtx"
GENES_TSV = DATA / "GSE184118_gate8_virtualko_genes_2000.tsv"
CELLS_TSV = DATA / "GSE184118_gate8_virtualko_cells.tsv"
BASE_GRN = REFERENCE / "hg38_TFinfo_dataframe_gimmemotifsv5_fpr2_threshold_10_20210630.parquet"
INTERSECTED_GRN = REFERENCE / "hg38_gimmemotifsv5_fpr2_gate10_2000gene_intersection.parquet"
ORACLE_FILE = INTERMEDIATE / "gate10_patient_grn.celloracle.oracle"

CANDIDATES = ["FOXM1", "MYC"]
CORE = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
PATIENT_ORDER = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
PATIENT_COLORS = ["#4E9AC6", "#4E9AC6", "#4E9AC6", "#B8B8B8", "#D6604D", "#D6604D"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def extract_frozen_umap(cell_ids: list[str]) -> np.ndarray:
    with h5py.File(H5AD, "r") as handle:
        raw_ids = handle["obs"]["cell_id"][:]
        atlas_ids = [value.decode() if isinstance(value, bytes) else str(value) for value in raw_ids]
        atlas_umap = handle["obsm"]["X_umap"][:]
    lookup = {cell_id: index for index, cell_id in enumerate(atlas_ids)}
    missing = [cell_id for cell_id in cell_ids if cell_id not in lookup]
    if missing:
        raise RuntimeError(f"Frozen UMAP is missing {len(missing)} locked cells; first={missing[:3]}")
    return np.asarray(atlas_umap[[lookup[cell_id] for cell_id in cell_ids]], dtype=np.float32)


def write_material_passport(
    genes: list[str], cells: pd.DataFrame, base: pd.DataFrame, restricted: pd.DataFrame
) -> None:
    rows: list[dict[str, object]] = []
    files = [H5AD, MTX, GENES_TSV, CELLS_TSV, BASE_GRN, INTERSECTED_GRN]
    for path in files:
        rows.append(
            {
                "record_type": "file",
                "item": str(path.relative_to(ROOT)),
                "value": path.stat().st_size,
                "sha256": sha256(path),
                "expected": "locked input",
                "pass": True,
            }
        )
    checks = [
        ("gene_universe_n", len(genes), 2000, len(genes) == 2000),
        ("selected_cell_n", int(cells.pooled_selected.sum()), 5624, int(cells.pooled_selected.sum()) == 5624),
        ("patient_n", cells.loc[cells.pooled_selected, "patient_id"].nunique(), 6, cells.loc[cells.pooled_selected, "patient_id"].nunique() == 6),
        ("base_grn_rows", len(base), 39315, len(base) == 39315),
        ("base_grn_columns", base.shape[1], 1096, base.shape[1] == 1096),
        ("intersected_target_n", restricted.gene_short_name.nunique(), ">=1", restricted.gene_short_name.nunique() > 0),
    ]
    for candidate in CANDIDATES:
        target_n = restricted.loc[restricted[candidate] > 0, "gene_short_name"].nunique()
        checks.append((f"{candidate}_promoter_target_n", target_n, ">=1", target_n >= 1))
    for item, value, expected, passed in checks:
        rows.append(
            {
                "record_type": "check",
                "item": item,
                "value": value,
                "sha256": "",
                "expected": expected,
                "pass": bool(passed),
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(RESULT / "gate10_material_passport.tsv", sep="\t", index=False)
    if not frame.loc[frame.record_type.eq("check"), "pass"].all():
        failed = frame.loc[frame.record_type.eq("check") & ~frame["pass"]]
        raise RuntimeError(f"Material-passport hard stop:\n{failed.to_string(index=False)}")


def main() -> None:
    started = time.time()
    RESULT.mkdir(parents=True, exist_ok=True)
    INTERMEDIATE.mkdir(parents=True, exist_ok=True)
    REFERENCE.mkdir(parents=True, exist_ok=True)

    genes_table = pd.read_csv(GENES_TSV, sep="\t")
    cells = pd.read_csv(CELLS_TSV, sep="\t")
    genes = genes_table["gene"].astype(str).tolist()
    if len(genes) != 2000 or len(set(genes)) != 2000:
        raise RuntimeError("Expected exactly 2,000 unique locked genes")
    missing_locked = sorted(set(CANDIDATES + CORE) - set(genes))
    if missing_locked:
        raise RuntimeError(f"Locked gene-universe hard stop: {missing_locked}")
    selected = cells["pooled_selected"].astype(bool).to_numpy()
    selected_cells = cells.loc[selected].copy().reset_index(drop=True)
    observed_patient_order = selected_cells["patient_id"].drop_duplicates().tolist()
    if set(observed_patient_order) != set(PATIENT_ORDER):
        raise RuntimeError(f"Unexpected patient IDs: {observed_patient_order}")

    print("[Gate10] Loading official hg38 promoter base GRN", flush=True)
    base = pd.read_parquet(BASE_GRN)
    retained_tf_columns = [column for column in base.columns if column in set(genes)]
    required_columns = ["peak_id", "gene_short_name"] + retained_tf_columns
    restricted = base.loc[base.gene_short_name.astype(str).isin(genes), required_columns].copy()
    for candidate in CANDIDATES:
        if candidate not in restricted.columns:
            raise RuntimeError(f"{candidate} is absent from the intersected base GRN")
        if restricted.loc[restricted[candidate] > 0, "gene_short_name"].nunique() < 1:
            raise RuntimeError(f"{candidate} retains no promoter-GRN target among the 2,000 genes")
    restricted.to_parquet(INTERSECTED_GRN, index=False)
    write_material_passport(genes, cells, base, restricted)

    coverage_rows = []
    for candidate in CANDIDATES:
        targets = sorted(restricted.loc[restricted[candidate] > 0, "gene_short_name"].unique())
        coverage_rows.append(
            {
                "candidate": candidate,
                "promoter_target_n_in_2000": len(targets),
                "promoter_core_target_n": len(set(targets) & set(CORE)),
                "promoter_core_targets": ",".join(sorted(set(targets) & set(CORE))),
                "coverage_hard_stop_pass": len(targets) >= 1,
            }
        )
    pd.DataFrame(coverage_rows).to_csv(RESULT / "gate10_base_grn_candidate_coverage.tsv", sep="\t", index=False)
    del base

    print("[Gate10] Loading locked MatrixMarket raw counts", flush=True)
    matrix_gene_by_cell = mmread(MTX).tocsr()
    if matrix_gene_by_cell.shape != (len(genes), len(cells)):
        raise RuntimeError(f"Count-matrix shape mismatch: {matrix_gene_by_cell.shape}")
    count_cell_by_gene = matrix_gene_by_cell[:, selected].T.tocsr().astype(np.float32)
    if np.any(count_cell_by_gene.data < 0) or not np.allclose(count_cell_by_gene.data, np.rint(count_cell_by_gene.data)):
        raise RuntimeError("Raw-count matrix is negative or non-integer")
    cell_ids = selected_cells["cell_id"].astype(str).tolist()
    frozen_umap = extract_frozen_umap(cell_ids)

    obs = selected_cells.set_index("cell_id")[["patient_id", "grade_canonical"]].copy()
    obs["patient_id"] = pd.Categorical(obs["patient_id"], categories=PATIENT_ORDER, ordered=True)
    var = pd.DataFrame(index=pd.Index(genes, name="gene"))
    adata = ad.AnnData(X=count_cell_by_gene, obs=obs, var=var)
    adata.obsm["X_umap"] = frozen_umap
    adata.uns["patient_id_colors"] = np.asarray(PATIENT_COLORS, dtype=object)

    print("[Gate10] Importing raw counts and calculating 50-PC balanced KNN", flush=True)
    oracle = co.Oracle()
    oracle.import_anndata_as_raw_count(
        adata=adata,
        cluster_column_name="patient_id",
        embedding_name="X_umap",
        transform="natural_log",
    )
    oracle.perform_PCA(n_components=50)
    oracle.knn_imputation(
        k=140,
        balanced=True,
        b_sight=1120,
        b_maxl=560,
        n_pca_dims=50,
        n_jobs=4,
    )
    oracle.import_TF_data(TF_info_matrix=restricted)

    imputed = np.asarray(oracle.adata.layers["imputed_count"])
    dose_rows = []
    for candidate in CANDIDATES:
        index = genes.index(candidate)
        values = imputed[:, index]
        dose_rows.append(
            {
                "candidate": candidate,
                "imputed_min": float(values.min()),
                "imputed_median": float(np.median(values)),
                "imputed_max_primary_oe": float(values.max()),
                "imputed_1_5x_max_sensitivity": float(1.5 * values.max()),
                "documented_2x_max_ceiling": float(2.0 * values.max()),
                "value_computed_before_delta_X": True,
            }
        )
    pd.DataFrame(dose_rows).to_csv(RESULT / "gate10_locked_oe_doses.tsv", sep="\t", index=False)

    print("[Gate10] Fitting six patient-specific ridge GRNs (alpha=10)", flush=True)
    oracle.fit_GRN_for_simulation(GRN_unit="cluster", alpha=10, verbose_level=1)
    active_by_patient = oracle.extract_active_gene_lists(return_as="indivisual_dict", verbose=False)
    active_rows = []
    for patient in PATIENT_ORDER:
        active = set(active_by_patient[patient])
        for candidate in CANDIDATES:
            active_rows.append(
                {
                    "patient_id": patient,
                    "candidate": candidate,
                    "active_regulator": candidate in active,
                    "active_regulator_n_patient": len(active),
                }
            )
    active_frame = pd.DataFrame(active_rows)
    active_frame.to_csv(RESULT / "gate10_candidate_active_regulator_audit.tsv", sep="\t", index=False)
    for candidate in CANDIDATES:
        if not active_frame.loc[active_frame.candidate.eq(candidate), "active_regulator"].any():
            raise RuntimeError(f"{candidate} is inactive in every patient-specific fitted GRN")

    edge_rows = []
    for patient in PATIENT_ORDER:
        coef = oracle.coef_matrix_per_cluster[patient]
        for candidate in CANDIDATES:
            for target in CORE:
                edge_rows.append(
                    {
                        "patient_id": patient,
                        "source": candidate,
                        "target": target,
                        "ridge_coefficient": float(coef.loc[candidate, target]),
                        "promoter_prior_edge": bool(
                            np.any(
                                restricted.loc[restricted.gene_short_name.eq(target), candidate].to_numpy() > 0
                            )
                        ),
                    }
                )
    pd.DataFrame(edge_rows).to_csv(RESULT / "gate10_candidate_core_patient_grn_edges.tsv", sep="\t", index=False)

    print("[Gate10] Saving fitted Oracle checkpoint", flush=True)
    oracle.to_hdf5(str(ORACLE_FILE))
    run_meta = {
        "celloracle_version": co.__version__,
        "python": sys.version,
        "platform": platform.platform(),
        "cells": int(adata.n_obs),
        "genes": int(adata.n_vars),
        "patients": PATIENT_ORDER,
        "pca_components": 50,
        "knn_k": 140,
        "knn_b_sight": 1120,
        "knn_b_maxl": 560,
        "ridge_alpha": 10,
        "oracle_checkpoint": str(ORACLE_FILE.relative_to(ROOT)),
        "oracle_checkpoint_sha256": sha256(ORACLE_FILE),
        "elapsed_seconds": time.time() - started,
        "perturbation_calls_in_this_script": 0,
    }
    (RESULT / "gate10_fit_run_metadata.json").write_text(json.dumps(run_meta, indent=2) + "\n")
    print(json.dumps(run_meta, indent=2), flush=True)


if __name__ == "__main__":
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/gate10-mpl")
    main()
