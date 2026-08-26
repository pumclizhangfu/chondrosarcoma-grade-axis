#!/usr/bin/env python3
"""Export frozen raw-count matrices and gene audit for Gate 8 scTenifoldKnk."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


ROOT = Path(__file__).resolve().parents[2]
H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
CANDIDATES = ROOT / "results/gate8/gate8_virtualko_candidates.tsv"
DATA = ROOT / "data/processed/GSE184118"
OUT = ROOT / "results/gate8"
CORE = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]
BALANCE_SEED = 20260820


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    candidates = pd.read_csv(CANDIDATES, sep="\t").sort_values("candidate_final_rank")
    ko_tfs = candidates["TF"].tolist()
    adata = ad.read_h5ad(H5AD, backed="r")
    primary_rows = np.flatnonzero(adata.obs["primary_malignant"].astype(bool).to_numpy())
    primary_obs = adata.obs.iloc[primary_rows][["patient_id", "grade_canonical"]].copy()
    primary_obs["patient_id"] = primary_obs["patient_id"].astype(str)
    primary_obs["grade_canonical"] = primary_obs["grade_canonical"].astype(str)

    rng = np.random.default_rng(BALANCE_SEED)
    balanced_global = []
    for patient in sorted(primary_obs["patient_id"].unique()):
        local = np.flatnonzero(primary_obs["patient_id"].to_numpy() == patient)
        chosen_local = rng.choice(local, size=min(1000, len(local)), replace=False)
        balanced_global.extend(primary_rows[chosen_local].tolist())
    balanced_global = np.asarray(sorted(balanced_global), dtype=int)
    balanced_cell_ids = set(adata.obs_names[balanced_global].astype(str))

    gene_names = adata.var_names.astype(str).to_numpy()
    n_genes = len(gene_names)
    detected = np.zeros(n_genes, dtype=np.int64)
    total = np.zeros(n_genes, dtype=np.float64)
    sum_x = np.zeros(n_genes, dtype=np.float64)
    sum_x2 = np.zeros(n_genes, dtype=np.float64)
    chunk_size = 1000
    for start in range(0, n_genes, chunk_size):
        stop = min(start + chunk_size, n_genes)
        sub = adata[balanced_global, start:stop].to_memory()
        c = sub.layers["counts"]
        x = sub.X
        detected[start:stop] = np.asarray((c > 0).sum(axis=0)).ravel()
        total[start:stop] = np.asarray(c.sum(axis=0)).ravel()
        sum_x[start:stop] = np.asarray(x.sum(axis=0)).ravel()
        sum_x2[start:stop] = np.asarray(x.power(2).sum(axis=0)).ravel() if sparse.issparse(x) else np.square(x).sum(axis=0)
    mean_x = sum_x / len(balanced_global)
    variance = np.maximum(sum_x2 / len(balanced_global) - mean_x**2, 0.0)
    technical = np.array(
        [bool(re.match(r"^(MT-|RPS|RPL)", g.upper())) for g in gene_names], dtype=bool
    )
    eligible = (detected >= 25) & (total >= 75) & (~technical)
    eligible_genes = set(gene_names[eligible])
    mandatory = [g for g in dict.fromkeys(ko_tfs + CORE) if g in eligible_genes]
    ranked = gene_names[eligible][np.argsort(-variance[eligible], kind="mergesort")].tolist()

    def select(n: int) -> list[str]:
        return (mandatory + [g for g in ranked if g not in set(mandatory)])[:n]

    selected_2000 = select(2000)
    selected_1000 = select(1000)
    if not set(ko_tfs).issubset(selected_2000):
        raise RuntimeError(f"KO TF absent after frozen filtering: {sorted(set(ko_tfs)-set(selected_2000))}")
    if len(selected_2000) != 2000 or len(selected_1000) != 1000:
        raise RuntimeError("Fewer eligible genes than required by the frozen universe")

    selected_sub = adata[primary_rows, selected_2000].to_memory()
    counts = selected_sub.layers["counts"].astype(np.float64).T.tocoo()
    adata.file.close()

    matrix_path = DATA / "GSE184118_gate8_virtualko_counts_2000xall_primary.mtx"
    genes_path = DATA / "GSE184118_gate8_virtualko_genes_2000.tsv"
    cells_path = DATA / "GSE184118_gate8_virtualko_cells.tsv"
    genes1000_path = DATA / "GSE184118_gate8_virtualko_genes_1000.tsv"
    mmwrite(matrix_path, counts, field="integer", symmetry="general")
    pd.DataFrame({"gene": selected_2000, "network_rank": np.arange(1, 2001)}).to_csv(
        genes_path, sep="\t", index=False
    )
    pd.DataFrame({"gene": selected_1000, "network_rank": np.arange(1, 1001)}).to_csv(
        genes1000_path, sep="\t", index=False
    )
    cell_table = primary_obs.copy()
    cell_table.insert(0, "cell_id", selected_sub.obs_names.astype(str))
    cell_table["pooled_selected"] = cell_table["cell_id"].isin(balanced_cell_ids)
    cell_table.to_csv(cells_path, sep="\t", index=False)

    audit_table = pd.DataFrame(
        {
            "gene": gene_names,
            "detected_cells_balanced": detected,
            "total_counts_balanced": total,
            "log1p_variance_balanced": variance,
            "technical_namespace_excluded": technical,
            "eligible": eligible,
            "mandatory": np.isin(gene_names, mandatory),
            "selected_2000": np.isin(gene_names, selected_2000),
            "selected_1000": np.isin(gene_names, selected_1000),
        }
    )
    audit_table.to_csv(OUT / "gate8_virtualko_gene_selection_audit.tsv.gz", sep="\t", index=False, compression="gzip")
    audit = {
        "analysis": "Gate 8 scTenifoldKnk matrix export",
        "source_h5ad_sha256": sha256(H5AD),
        "candidate_table_sha256": sha256(CANDIDATES),
        "balance_seed": BALANCE_SEED,
        "all_primary_cell_n": int(len(primary_rows)),
        "pooled_balanced_cell_n": int(len(balanced_global)),
        "pooled_balanced_by_patient": cell_table.loc[cell_table["pooled_selected"], "patient_id"].value_counts().sort_index().to_dict(),
        "eligible_gene_n": int(eligible.sum()),
        "mandatory_genes": mandatory,
        "missing_mandatory_after_filter": sorted(set(ko_tfs + CORE) - set(mandatory)),
        "ko_candidates": ko_tfs,
        "matrix_shape_genes_by_cells": list(counts.shape),
        "files": {
            str(matrix_path.relative_to(ROOT)): sha256(matrix_path),
            str(genes_path.relative_to(ROOT)): sha256(genes_path),
            str(genes1000_path.relative_to(ROOT)): sha256(genes1000_path),
            str(cells_path.relative_to(ROOT)): sha256(cells_path),
        },
    }
    (OUT / "gate8_virtualko_matrix_audit.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
