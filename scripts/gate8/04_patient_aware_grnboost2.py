#!/usr/bin/env python3
"""Gate 8 phase C: frozen target-centred, patient-aware GRNBoost2."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import platform

from arboreto.core import infer_partial_network, SGBM_KWARGS
import arboreto
import dask
import numpy as np
import pandas as pd
import sklearn


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "data/processed/GSE184118/GSE184118_gate8_grn_input.npz"
PRIOR = ROOT / "results/gate8/gate8_tf_prior_two_resource_consensus_top50.tsv"
OUT = ROOT / "results/gate8"
POOLED_SAMPLE_SEED = 20260820
POOLED_NETWORK_SEEDS = list(range(20260820, 20260830))
PATIENT_NETWORK_SEEDS = list(range(20260830, 20260835))
TOP_K = 5


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def infer_run(
    expression: np.ndarray,
    genes: list[str],
    tfs: list[str],
    targets: list[str],
    rows: np.ndarray,
    context: str,
    patient_id: str,
    seed: int,
) -> tuple[pd.DataFrame, list[dict[str, object]]]:
    tf_indices = [genes.index(g) for g in tfs]
    tf_matrix = expression[np.ix_(rows, tf_indices)]
    outputs = []
    failures = []
    for target in targets:
        y = expression[rows, genes.index(target)]
        links = infer_partial_network(
            regressor_type="GBM",
            regressor_kwargs=SGBM_KWARGS,
            tf_matrix=tf_matrix,
            tf_matrix_gene_names=tfs,
            target_gene_name=target,
            target_gene_expression=y,
            include_meta=False,
            early_stop_window_length=25,
            seed=seed,
        )
        if links.empty:
            failures.append(
                {
                    "context": context,
                    "patient_id": patient_id,
                    "seed": seed,
                    "target": target,
                    "target_nonzero_n": int(np.count_nonzero(y)),
                    "target_variance": float(np.var(y)),
                }
            )
            continue
        links = links.sort_values(
            ["importance", "TF"], ascending=[False, True], kind="mergesort"
        ).reset_index(drop=True)
        links["within_target_rank"] = np.arange(1, len(links) + 1)
        importance_sum = float(links["importance"].sum())
        links["normalized_importance"] = (
            links["importance"] / importance_sum if importance_sum > 0 else 0.0
        )
        links["top5"] = links["within_target_rank"] <= TOP_K
        links["context"] = context
        links["patient_id"] = patient_id
        links["seed"] = seed
        links["n_cells"] = len(rows)
        outputs.append(links)
    if not outputs:
        return pd.DataFrame(), failures
    return pd.concat(outputs, ignore_index=True), failures


def main() -> None:
    payload = np.load(INPUT)
    expression = payload["expression"]
    genes = payload["genes"].tolist()
    tfs = payload["tf_names"].tolist()
    targets = payload["target_names"].tolist()
    patients = payload["patient_id"]
    prior = pd.read_csv(PRIOR, sep="\t")
    prior_rank = dict(zip(prior["tf"], prior["eligible_consensus_rank"]))

    rng = np.random.default_rng(POOLED_SAMPLE_SEED)
    pooled_rows = []
    pooled_sample_n = {}
    for patient in sorted(set(patients.tolist())):
        idx = np.flatnonzero(patients == patient)
        sampled = rng.choice(idx, size=min(1000, len(idx)), replace=False)
        pooled_rows.extend(sampled.tolist())
        pooled_sample_n[patient] = int(len(sampled))
    pooled_rows = np.asarray(sorted(pooled_rows), dtype=int)

    all_edges = []
    failures = []
    for seed in POOLED_NETWORK_SEEDS:
        edges, failed = infer_run(
            expression, genes, tfs, targets, pooled_rows, "pooled", "POOLED", seed
        )
        all_edges.append(edges)
        failures.extend(failed)
    for patient in sorted(set(patients.tolist())):
        rows = np.flatnonzero(patients == patient)
        for seed in PATIENT_NETWORK_SEEDS:
            edges, failed = infer_run(
                expression, genes, tfs, targets, rows, "patient", patient, seed
            )
            all_edges.append(edges)
            failures.extend(failed)
    edges = pd.concat([x for x in all_edges if not x.empty], ignore_index=True)
    edges.to_csv(OUT / "gate8_grnboost2_all_edges.tsv.gz", sep="\t", index=False, compression="gzip")

    pooled = edges.loc[edges["context"] == "pooled"].copy()
    pooled_stability = (
        pooled.groupby(["TF", "target"], sort=False)
        .agg(
            pooled_top5_seed_n=("top5", "sum"),
            pooled_run_n=("seed", "nunique"),
            pooled_median_normalized_importance=("normalized_importance", "median"),
            pooled_median_rank=("within_target_rank", "median"),
        )
        .reset_index()
    )
    pooled_stability["pooled_top5_seed_fraction"] = (
        pooled_stability["pooled_top5_seed_n"] / pooled_stability["pooled_run_n"]
    )
    pooled_stability["pooled_stable"] = pooled_stability["pooled_top5_seed_n"] >= 8
    pooled_stability.to_csv(OUT / "gate8_grnboost2_pooled_stability.tsv", sep="\t", index=False)

    by_patient = edges.loc[edges["context"] == "patient"].copy()
    patient_stability = (
        by_patient.groupby(["patient_id", "TF", "target"], sort=False)
        .agg(
            patient_top5_seed_n=("top5", "sum"),
            patient_run_n=("seed", "nunique"),
            patient_median_normalized_importance=("normalized_importance", "median"),
            patient_median_rank=("within_target_rank", "median"),
        )
        .reset_index()
    )
    patient_stability["patient_top5_seed_fraction"] = (
        patient_stability["patient_top5_seed_n"] / patient_stability["patient_run_n"]
    )
    patient_stability["patient_stable"] = patient_stability["patient_top5_seed_n"] >= 4
    patient_stability.to_csv(OUT / "gate8_grnboost2_patient_stability.tsv", sep="\t", index=False)

    patient_edge_recurrence = (
        patient_stability.groupby(["TF", "target"], sort=False)
        .agg(
            patient_stable_n=("patient_stable", "sum"),
            patient_n=("patient_id", "nunique"),
            patient_median_normalized_importance=("patient_median_normalized_importance", "median"),
        )
        .reset_index()
    )
    score = pooled_stability.merge(patient_edge_recurrence, on=["TF", "target"], how="outer")
    score["pooled_top5_seed_fraction"] = score["pooled_top5_seed_fraction"].fillna(0.0)
    score["patient_stable_n"] = score["patient_stable_n"].fillna(0).astype(int)
    # The biological-replicate denominator is always the six frozen patients.
    # A zero-variance target fit is non-estimable and therefore contributes no
    # stable edge; it must not shrink the denominator and inflate recurrence.
    score["patient_n"] = len(set(patients.tolist()))
    score["patient_stable_fraction"] = score["patient_stable_n"] / score["patient_n"]
    score["combined_recurrence_score"] = 0.5 * (
        score["pooled_top5_seed_fraction"] + score["patient_stable_fraction"]
    )
    score.to_csv(OUT / "gate8_grnboost2_edge_recurrence.tsv", sep="\t", index=False)

    patient_tf = (
        patient_stability.loc[patient_stability["patient_stable"]]
        .groupby(["patient_id", "TF"])["target"]
        .nunique()
        .rename("patient_stable_target_n")
        .reset_index()
    )
    patient_tf["patient_pass_ge2_targets"] = patient_tf["patient_stable_target_n"] >= 2
    patient_recurrence = (
        patient_tf.groupby("TF")
        .agg(
            patient_recurrence_n=("patient_pass_ge2_targets", "sum"),
            union_patient_stable_targets=("patient_stable_target_n", "max"),
        )
        .reset_index()
    )
    pooled_tf = (
        pooled_stability.loc[pooled_stability["pooled_stable"]]
        .groupby("TF")
        .agg(
            pooled_stable_target_n=("target", "nunique"),
            median_normalized_importance=("pooled_median_normalized_importance", "median"),
        )
        .reset_index()
    )
    union_targets = (
        score.loc[(score["pooled_stable"].fillna(False)) | (score["patient_stable_n"] > 0)]
        .groupby("TF")["target"]
        .nunique()
        .rename("union_core_target_n")
        .reset_index()
    )
    summary = pd.DataFrame({"TF": tfs})
    summary["prior_rank"] = summary["TF"].map(prior_rank).astype(int)
    summary = summary.merge(pooled_tf, on="TF", how="left")
    summary = summary.merge(patient_recurrence, on="TF", how="left")
    summary = summary.merge(union_targets, on="TF", how="left")
    for col in [
        "pooled_stable_target_n", "patient_recurrence_n", "union_patient_stable_targets", "union_core_target_n"
    ]:
        summary[col] = summary[col].fillna(0).astype(int)
    summary["median_normalized_importance"] = summary["median_normalized_importance"].fillna(0.0)
    summary["candidate_gate_pass"] = (
        (summary["pooled_stable_target_n"] >= 3)
        & (summary["patient_recurrence_n"] >= 3)
    )
    summary = summary.sort_values(
        [
            "candidate_gate_pass",
            "patient_recurrence_n",
            "union_core_target_n",
            "prior_rank",
            "median_normalized_importance",
            "TF",
        ],
        ascending=[False, False, False, True, False, True],
        kind="mergesort",
    ).reset_index(drop=True)
    summary["candidate_final_rank"] = np.where(
        summary["candidate_gate_pass"],
        np.arange(1, len(summary) + 1),
        np.nan,
    )
    passers = summary.loc[summary["candidate_gate_pass"]].copy()
    passers["candidate_final_rank"] = np.arange(1, len(passers) + 1)
    summary.loc[summary["candidate_gate_pass"], "candidate_final_rank"] = passers[
        "candidate_final_rank"
    ].to_numpy()
    virtualko = passers.head(3).copy()
    summary.to_csv(OUT / "gate8_grnboost2_candidate_summary.tsv", sep="\t", index=False)
    virtualko.to_csv(OUT / "gate8_virtualko_candidates.tsv", sep="\t", index=False)
    patient_tf.to_csv(OUT / "gate8_grnboost2_patient_tf_gate.tsv", sep="\t", index=False)

    failure_df = pd.DataFrame(failures)
    failure_df.to_csv(OUT / "gate8_grnboost2_failures.tsv", sep="\t", index=False)
    audit = {
        "analysis": "Gate 8 patient-aware target-centred GRNBoost2",
        "input_sha256": sha256(INPUT),
        "prior_sha256": sha256(PRIOR),
        "python": platform.python_version(),
        "arboreto": getattr(arboreto, "__version__", "0.1.6 package metadata"),
        "dask": dask.__version__,
        "sklearn": sklearn.__version__,
        "regressor_type": "GBM",
        "regressor_kwargs": SGBM_KWARGS,
        "early_stop_window_length": 25,
        "pooled_sample_seed": POOLED_SAMPLE_SEED,
        "pooled_sample_n_by_patient": pooled_sample_n,
        "pooled_total_cell_n": int(len(pooled_rows)),
        "pooled_network_seeds": POOLED_NETWORK_SEEDS,
        "patient_network_seeds": PATIENT_NETWORK_SEEDS,
        "top_k": TOP_K,
        "expected_fit_n": len(targets)
        * (len(POOLED_NETWORK_SEEDS) + len(set(patients.tolist())) * len(PATIENT_NETWORK_SEEDS)),
        "failed_fit_n": len(failures),
        "candidate_gate_pass_n": int(len(passers)),
        "candidate_gate_pass_tfs": passers["TF"].tolist(),
        "virtualko_candidates": virtualko["TF"].tolist(),
    }
    (OUT / "gate8_grnboost2_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )

    print(summary.to_string(index=False))
    print("\nVirtual-KO candidates:", ", ".join(virtualko["TF"].tolist()) or "NONE")
    print("Failed target fits:", len(failures))


if __name__ == "__main__":
    main()
