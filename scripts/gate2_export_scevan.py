#!/usr/bin/env python3
"""Export strict conventional-central singlet counts for per-sample SCEVAN."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_qc_singlets_counts.h5ad"
ANNOTATED_INPUT = (
    ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_annotated.h5ad"
)
OUTPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate2_scevan_input.h5"
REFERENCE_TABLE = ROOT / "results" / "gate2" / "gse184118_scevan_normal_references.tsv"
REFERENCE_TYPES = {"myeloid", "endothelial", "pericyte"}


def aggregate_gene_symbols(adata: ad.AnnData) -> tuple[sparse.csr_matrix, np.ndarray]:
    symbols = adata.var["gene_symbol"].astype(str).str.strip()
    valid = (~symbols.isin(["", "nan", "None"])) & symbols.notna()
    matrix = adata.X[:, valid.to_numpy()]
    if not sparse.isspmatrix_csr(matrix):
        matrix = sparse.csr_matrix(matrix)
    valid_symbols = symbols.loc[valid].to_numpy(dtype=str)
    codes, unique_symbols = pd.factorize(valid_symbols, sort=False)
    aggregator = sparse.csr_matrix(
        (
            np.ones(len(codes), dtype=np.int8),
            (np.arange(len(codes), dtype=np.int32), codes.astype(np.int32)),
        ),
        shape=(len(codes), len(unique_symbols)),
    )
    aggregated = (matrix @ aggregator).tocsr()
    detected = np.asarray((aggregated > 0).sum(axis=0)).ravel()
    keep = detected >= 3
    return aggregated[:, keep].tocsr(), np.asarray(unique_symbols, dtype=str)[keep]


def main() -> None:
    backed = ad.read_h5ad(INPUT, backed="r")
    annotated = ad.read_h5ad(ANNOTATED_INPUT, backed="r")
    if not backed.obs_names.equals(annotated.obs_names):
        raise RuntimeError("QC count and annotated objects do not have identical cell order")
    strict_ids = list(
        pd.unique(
            backed.obs.loc[
                backed.obs["strict_conventional_central"].astype(bool), "sample_id"
            ].astype(str)
        )
    )
    if len(strict_ids) != 6:
        raise RuntimeError(f"Expected six strict central samples, found {strict_ids}")
    if OUTPUT.exists():
        OUTPUT.unlink()
    string_dtype = h5py.string_dtype(encoding="utf-8")
    reference_rows = []
    with h5py.File(OUTPUT, "w") as store:
        store.attrs["dataset"] = "GSE184118"
        store.attrs["matrix_orientation"] = "genes_by_cells_csc"
        store.attrs["gene_handling"] = "duplicate gene symbols summed; genes detected in >=3 sample cells"
        samples = store.create_group("samples")
        for sample_id in strict_ids:
            indices = np.flatnonzero(np.asarray(backed.obs["sample_id"].astype(str) == sample_id))
            sample = backed[indices, :].to_memory()
            sample_annotation = annotated.obs.iloc[indices]
            reference_mask = sample_annotation["cell_type_broad"].astype(str).isin(REFERENCE_TYPES)
            reference_cells = sample_annotation.index[reference_mask].to_numpy(dtype=str)
            if len(reference_cells) < 10:
                raise RuntimeError(
                    f"Fewer than 10 canonical normal reference cells in {sample_id}: "
                    f"{len(reference_cells)}"
                )
            aggregated, symbols = aggregate_gene_symbols(sample)
            matrix = aggregated.T.tocsc()
            group = samples.create_group(sample_id)
            group.attrs["sample_label"] = str(sample.obs["sample_label"].iloc[0])
            group.create_dataset("data", data=matrix.data, compression="gzip", shuffle=True)
            group.create_dataset("indices", data=matrix.indices, compression="gzip")
            group.create_dataset("indptr", data=matrix.indptr, compression="gzip")
            group.create_dataset("shape", data=np.asarray(matrix.shape, dtype=np.int64))
            group.create_dataset(
                "cell_names", data=np.asarray(sample.obs_names, dtype=object), dtype=string_dtype
            )
            group.create_dataset("gene_names", data=symbols.astype(object), dtype=string_dtype)
            group.create_dataset(
                "normal_reference_cells",
                data=reference_cells.astype(object),
                dtype=string_dtype,
            )
            group.attrs["normal_reference_rule"] = "myeloid OR endothelial OR pericyte"
            for cell_id in reference_cells:
                reference_rows.append(
                    {
                        "cell_id": cell_id,
                        "sample_id": sample_id,
                        "sample_label": str(sample.obs["sample_label"].iloc[0]),
                        "cell_type_broad": str(annotated.obs.loc[cell_id, "cell_type_broad"]),
                    }
                )
            print(
                f"{sample_id}: {matrix.shape[1]} cells x {matrix.shape[0]} unique gene symbols; "
                f"{len(reference_cells)} canonical normal references"
            )
    backed.file.close()
    annotated.file.close()
    REFERENCE_TABLE.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(reference_rows).to_csv(REFERENCE_TABLE, sep="\t", index=False)
    print(f"PASS: wrote six strict-central SCEVAN inputs to {OUTPUT}")


if __name__ == "__main__":
    main()
