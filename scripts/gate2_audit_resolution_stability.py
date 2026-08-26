#!/usr/bin/env python3
"""Audit whether broad annotations remain coherent across locked Leiden resolutions."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_annotated.h5ad"
RESULTS = ROOT / "results" / "gate2"


def main() -> None:
    adata = ad.read_h5ad(INPUT, backed="r")
    obs = adata.obs
    primary = obs["leiden_0.6"].astype(str)
    cluster_rows = []
    resolution_rows = []
    for key in ["leiden_0.2", "leiden_0.4", "leiden_0.8"]:
        table = pd.crosstab(obs[key].astype(str), obs["cell_type_broad"].astype(str))
        sizes = table.sum(axis=1)
        purity = table.max(axis=1) / sizes
        majority = table.idxmax(axis=1)
        for cluster in table.index:
            cluster_rows.append(
                {
                    "resolution_key": key,
                    "cluster": cluster,
                    "cells": int(sizes.loc[cluster]),
                    "majority_broad_cell_type": majority.loc[cluster],
                    "majority_purity": float(purity.loc[cluster]),
                }
            )
        weighted_purity = float((purity * sizes).sum() / sizes.sum())
        resolution_rows.append(
            {
                "resolution_key": key,
                "clusters": table.shape[0],
                "weighted_broad_type_purity": weighted_purity,
                "minimum_cluster_purity": float(purity.min()),
                "ARI_vs_leiden_0.6": adjusted_rand_score(primary, obs[key].astype(str)),
                "NMI_vs_leiden_0.6": normalized_mutual_info_score(primary, obs[key].astype(str)),
                "status": "PASS"
                if weighted_purity >= 0.95
                and normalized_mutual_info_score(primary, obs[key].astype(str)) >= 0.70
                else "FAIL",
            }
        )
    adata.file.close()
    clusters = pd.DataFrame(cluster_rows)
    resolutions = pd.DataFrame(resolution_rows)
    clusters.to_csv(
        RESULTS / "gse184118_annotation_resolution_cluster_purity.tsv", sep="\t", index=False
    )
    resolutions.to_csv(
        RESULTS / "gse184118_annotation_resolution_stability.tsv", sep="\t", index=False
    )
    if (resolutions["status"] != "PASS").any():
        raise RuntimeError("One or more locked Leiden resolutions failed annotation stability")
    print(resolutions.to_string(index=False))


if __name__ == "__main__":
    main()
