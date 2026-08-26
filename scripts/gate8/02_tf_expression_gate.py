#!/usr/bin/env python3
"""Gate 8 phase B: patient-aware TF expression gate in primary malignant cells."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[2]
H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
PRIOR = ROOT / "results/gate8/gate8_tf_prior_two_resource_consensus_top50.tsv"
OUT = ROOT / "results/gate8"
CORE = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def dense(x) -> np.ndarray:
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def main() -> None:
    prior = pd.read_csv(PRIOR, sep="\t")
    candidate_tfs = prior.sort_values("eligible_consensus_rank")["tf"].tolist()
    adata = ad.read_h5ad(H5AD, backed="r")
    primary_mask = adata.obs["primary_malignant"].astype(bool).to_numpy()
    rows = np.flatnonzero(primary_mask)
    available_tfs = [g for g in candidate_tfs if g in adata.var_names]
    missing_tfs = [g for g in candidate_tfs if g not in adata.var_names]
    genes = list(dict.fromkeys(available_tfs + CORE))
    subset = adata[rows, genes].to_memory()
    adata.file.close()

    x = dense(subset.X).astype(np.float32, copy=False)
    counts = dense(subset.layers["counts"])
    obs = subset.obs[["patient_id", "grade_canonical"]].copy()
    obs["patient_id"] = obs["patient_id"].astype(str)
    obs["grade_canonical"] = obs["grade_canonical"].astype(str)
    gene_index = {g: i for i, g in enumerate(genes)}

    rows_out = []
    for patient_id, patient_rows in obs.groupby("patient_id", sort=True).groups.items():
        idx = obs.index.get_indexer(patient_rows)
        grade = obs.iloc[idx]["grade_canonical"].iloc[0]
        for tf in candidate_tfs:
            if tf not in gene_index:
                rows_out.append(
                    {
                        "patient_id": patient_id,
                        "grade_canonical": grade,
                        "tf": tf,
                        "n_cells": len(idx),
                        "detected_n": 0,
                        "detected_fraction": 0.0,
                        "mean_log1p_expression": 0.0,
                        "present_in_assay": False,
                    }
                )
                continue
            j = gene_index[tf]
            detected = counts[idx, j] > 0
            rows_out.append(
                {
                    "patient_id": patient_id,
                    "grade_canonical": grade,
                    "tf": tf,
                    "n_cells": len(idx),
                    "detected_n": int(detected.sum()),
                    "detected_fraction": float(detected.mean()),
                    "mean_log1p_expression": float(x[idx, j].mean()),
                    "present_in_assay": True,
                }
            )
    per_patient = pd.DataFrame(rows_out)
    per_patient.to_csv(OUT / "gate8_tf_expression_by_patient.tsv", sep="\t", index=False)

    summary = (
        per_patient.groupby("tf", sort=False)
        .agg(
            present_in_assay=("present_in_assay", "max"),
            patients_n=("patient_id", "nunique"),
            patients_detection_ge_1pct=("detected_fraction", lambda z: int((z >= 0.01).sum())),
            min_detection_fraction=("detected_fraction", "min"),
            median_detection_fraction=("detected_fraction", "median"),
            max_detection_fraction=("detected_fraction", "max"),
            median_mean_log1p_expression=("mean_log1p_expression", "median"),
        )
        .reset_index()
    )
    summary["expression_gate_pass"] = (
        summary["present_in_assay"] & (summary["patients_detection_ge_1pct"] >= 3)
    )
    summary = prior[["tf", "eligible_consensus_rank", "consensus_score"]].merge(
        summary, on="tf", how="left"
    )
    summary.to_csv(OUT / "gate8_tf_expression_gate.tsv", sep="\t", index=False)

    audit = {
        "analysis": "Gate 8 TF expression gate",
        "h5ad_sha256": sha256(H5AD),
        "prior_sha256": sha256(PRIOR),
        "primary_malignant_cell_n": int(len(rows)),
        "patient_n": int(obs["patient_id"].nunique()),
        "patient_cell_n": obs["patient_id"].value_counts().sort_index().to_dict(),
        "candidate_tf_n": len(candidate_tfs),
        "candidate_tf_present_n": len(available_tfs),
        "candidate_tf_missing": missing_tfs,
        "expression_gate": "detected_fraction >= 0.01 in >= 3 of 6 patients",
        "expression_gate_pass_n": int(summary["expression_gate_pass"].sum()),
        "expression_gate_pass_tfs": summary.loc[
            summary["expression_gate_pass"], "tf"
        ].tolist(),
    }
    (OUT / "gate8_tf_expression_gate_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
