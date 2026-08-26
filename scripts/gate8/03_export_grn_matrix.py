#!/usr/bin/env python3
"""Export the frozen small Gate 8 matrix for the isolated Arboreto runtime."""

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
GATE = ROOT / "results/gate8/gate8_tf_expression_gate.tsv"
OUT = ROOT / "data/processed/GSE184118/GSE184118_gate8_grn_input.npz"
AUDIT = ROOT / "results/gate8/gate8_grn_input_audit.json"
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


def main() -> None:
    gate = pd.read_csv(GATE, sep="\t")
    tfs = gate.loc[gate["expression_gate_pass"], "tf"].tolist()
    genes = list(dict.fromkeys(tfs + CORE))
    adata = ad.read_h5ad(H5AD, backed="r")
    rows = np.flatnonzero(adata.obs["primary_malignant"].astype(bool).to_numpy())
    sub = adata[rows, genes].to_memory()
    adata.file.close()
    x = sub.X.toarray() if sparse.issparse(sub.X) else np.asarray(sub.X)
    x = x.astype(np.float32, copy=False)
    patient_id = sub.obs["patient_id"].astype(str).to_numpy(dtype="U")
    grade = sub.obs["grade_canonical"].astype(str).to_numpy(dtype="U")
    cell_id = sub.obs_names.astype(str).to_numpy(dtype="U")
    np.savez_compressed(
        OUT,
        expression=x,
        genes=np.asarray(genes, dtype="U"),
        tf_names=np.asarray(tfs, dtype="U"),
        target_names=np.asarray(CORE, dtype="U"),
        patient_id=patient_id,
        grade_canonical=grade,
        cell_id=cell_id,
    )
    audit = {
        "source_h5ad": str(H5AD.relative_to(ROOT)),
        "source_h5ad_sha256": sha256(H5AD),
        "expression_gate_sha256": sha256(GATE),
        "output": str(OUT.relative_to(ROOT)),
        "output_sha256": sha256(OUT),
        "matrix_shape": list(x.shape),
        "matrix_dtype": str(x.dtype),
        "matrix_semantics": "log1p-normalized X, primary_malignant only",
        "tf_names": tfs,
        "target_names": CORE,
        "patient_cell_n": pd.Series(patient_id).value_counts().sort_index().to_dict(),
    }
    AUDIT.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
