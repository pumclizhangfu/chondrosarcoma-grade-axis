#!/usr/bin/env python3
"""Build the locked, publication-standard GSE184118 atlas after Gate-2 QC."""

from __future__ import annotations

import json
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import harmonypy as hm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_qc_singlets_counts.h5ad"
OUTPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_atlas.h5ad"
RESULTS = ROOT / "results" / "gate2"
FIGURES = RESULTS / "figures"
MARKERS = RESULTS / "gse184118_leiden06_top50_markers.tsv.gz"
SCORES = RESULTS / "gse184118_cluster_lineage_scores.tsv"
COMPOSITION = RESULTS / "gse184118_cluster_sample_composition.tsv"
GATE = RESULTS / "gate2_atlas_gate.tsv"

SEED = 20260817
N_HVG = 3000
N_PCS = 50
NEIGHBOR_PCS = 30
N_NEIGHBORS = 15
PRIMARY_CLUSTER = "leiden_0.6"

MARKER_PANELS = {
    "cartilage_lineage": ["COL2A1", "ACAN", "SOX9", "COMP", "COL9A1", "COL9A2", "MATN3", "CHAD"],
    "fibroblast_ecm": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"],
    "endothelial": ["PECAM1", "VWF", "EMCN", "KDR", "RAMP2", "PLVAP"],
    "pericyte_smc": ["RGS5", "CSPG4", "MCAM", "ACTA2", "TAGLN", "PDGFRB"],
    "myeloid": ["LST1", "TYROBP", "FCER1G", "CTSS", "AIF1", "LILRB1"],
    "t_nk": ["CD3D", "CD3E", "TRAC", "NKG7", "GNLY", "KLRD1"],
    "b_cell": ["CD79A", "MS4A1", "CD37", "CD74", "HLA-DRA"],
    "plasma_cell": ["JCHAIN", "MZB1", "SDC1", "IGHG1", "IGKC"],
    "mast_cell": ["TPSAB1", "TPSB2", "KIT", "CPA3", "MS4A2"],
    "erythroid": ["HBB", "HBA1", "HBA2", "ALAS2", "GYPA"],
    "osteogenic": ["RUNX2", "SP7", "BGLAP", "IBSP", "ALPL"],
    "cycling": ["MKI67", "TOP2A", "STMN1", "TUBA1B", "UBE2C"],
}


def write_checks(checks: list[tuple[str, object, object]]) -> None:
    rows = [
        {
            "check": label,
            "observed": observed,
            "expected": expected,
            "status": "PASS" if str(observed) == str(expected) else "FAIL",
        }
        for label, observed, expected in checks
    ]
    pd.DataFrame(rows).to_csv(GATE, sep="\t", index=False)
    failed = [row for row in rows if row["status"] == "FAIL"]
    if failed:
        raise RuntimeError(f"Gate-2 atlas checks failed: {failed}")


def export_markers(adata: ad.AnnData) -> pd.DataFrame:
    frames = []
    for cluster in adata.obs[PRIMARY_CLUSTER].cat.categories:
        table = sc.get.rank_genes_groups_df(adata, group=str(cluster), key="rank_genes_leiden06")
        table.insert(0, "cluster", str(cluster))
        frames.append(table.head(50))
    markers = pd.concat(frames, ignore_index=True)
    markers.to_csv(MARKERS, sep="\t", index=False, compression="gzip")
    return markers


def plot_umaps(adata: ad.AnnData) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    sc.set_figure_params(dpi=100, dpi_save=300, fontsize=8, frameon=False)
    fig = sc.pl.umap(
        adata,
        color=["sample_label", "histology", PRIMARY_CLUSTER],
        ncols=3,
        legend_loc="right margin",
        show=False,
        return_fig=True,
        title=["Sample", "Histology", "Leiden 0.6"],
    )
    fig.set_size_inches(16, 5)
    fig.savefig(FIGURES / "GSE184118_atlas_UMAP.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_atlas_UMAP.pdf", bbox_inches="tight")
    plt.close(fig)

    panel_genes = []
    for genes in MARKER_PANELS.values():
        panel_genes.extend(gene for gene in genes[:4] if gene in adata.var_names)
    dot = sc.pl.dotplot(
        adata,
        var_names=panel_genes,
        groupby=PRIMARY_CLUSTER,
        standard_scale="var",
        dendrogram=False,
        show=False,
        return_fig=True,
    )
    dot.savefig(FIGURES / "GSE184118_leiden06_marker_dotplot.png", dpi=300)
    dot.savefig(FIGURES / "GSE184118_leiden06_marker_dotplot.pdf")
    plt.close("all")


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(INPUT)
    if not sparse.isspmatrix_csr(adata.X):
        adata.X = sparse.csr_matrix(adata.X)
    if np.any(adata.X.data < 0) or np.any(adata.X.data != np.floor(adata.X.data)):
        raise RuntimeError("Atlas input must contain non-negative integer counts")
    adata.layers["counts"] = adata.X.copy()

    sc.pp.normalize_total(adata, target_sum=10000)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(
        adata,
        layer="counts",
        n_top_genes=N_HVG,
        flavor="seurat_v3_paper",
        batch_key="sample_id",
        subset=False,
        check_values=True,
    )
    hvg = adata[:, adata.var["highly_variable"].to_numpy()].copy()
    sc.pp.scale(hvg, zero_center=True, max_value=10)
    sc.pp.pca(hvg, n_comps=N_PCS, svd_solver="arpack", random_state=SEED)
    adata.obsm["X_pca"] = np.asarray(hvg.obsm["X_pca"], dtype=np.float32)
    adata.uns["pca"] = {
        "variance": np.asarray(hvg.uns["pca"]["variance"], dtype=float),
        "variance_ratio": np.asarray(hvg.uns["pca"]["variance_ratio"], dtype=float),
        "params": {
            "n_comps": N_PCS,
            "zero_center": True,
            "use_highly_variable": True,
            "random_state": SEED,
        },
    }
    del hvg

    sc.pp.neighbors(
        adata,
        n_neighbors=N_NEIGHBORS,
        n_pcs=NEIGHBOR_PCS,
        use_rep="X_pca",
        random_state=SEED,
        key_added="neighbors_unintegrated",
    )
    sc.tl.umap(
        adata,
        min_dist=0.3,
        random_state=SEED,
        neighbors_key="neighbors_unintegrated",
        key_added="X_umap_unintegrated",
    )

    harmony = hm.run_harmony(
        np.asarray(adata.obsm["X_pca"]),
        adata.obs,
        ["sample_id"],
        theta=2,
        max_iter_harmony=20,
        random_state=SEED,
        verbose=True,
    )
    harmony_embedding = np.asarray(harmony.Z_corr)
    if harmony_embedding.shape == (N_PCS, adata.n_obs):
        harmony_embedding = harmony_embedding.T
    if harmony_embedding.shape != (adata.n_obs, N_PCS):
        raise RuntimeError(f"Unexpected Harmony output shape: {harmony_embedding.shape}")
    adata.obsm["X_pca_harmony"] = harmony_embedding.astype(np.float32)
    sc.pp.neighbors(
        adata,
        n_neighbors=N_NEIGHBORS,
        n_pcs=NEIGHBOR_PCS,
        use_rep="X_pca_harmony",
        random_state=SEED,
        key_added="neighbors_harmony",
    )
    sc.tl.umap(
        adata,
        min_dist=0.3,
        random_state=SEED,
        neighbors_key="neighbors_harmony",
        key_added="X_umap",
    )
    for resolution in [0.2, 0.4, 0.6, 0.8]:
        key = f"leiden_{resolution:.1f}"
        sc.tl.leiden(
            adata,
            resolution=resolution,
            random_state=SEED,
            key_added=key,
            neighbors_key="neighbors_harmony",
            flavor="igraph",
            n_iterations=2,
            directed=False,
        )

    panel_coverage = {}
    for panel, genes in MARKER_PANELS.items():
        present = [gene for gene in genes if gene in adata.var_names]
        panel_coverage[panel] = {"present": present, "requested": genes}
        if len(present) < 2:
            raise RuntimeError(f"Insufficient genes for marker panel {panel}: {present}")
        sc.tl.score_genes(
            adata,
            gene_list=present,
            score_name=f"score_{panel}",
            random_state=SEED,
            use_raw=False,
        )

    sc.tl.rank_genes_groups(
        adata,
        groupby=PRIMARY_CLUSTER,
        method="wilcoxon",
        n_genes=50,
        pts=True,
        tie_correct=True,
        key_added="rank_genes_leiden06",
        use_raw=False,
    )
    export_markers(adata)

    score_columns = [column for column in adata.obs if column.startswith("score_")]
    cluster_scores = (
        adata.obs.groupby(PRIMARY_CLUSTER, observed=True)[score_columns]
        .agg(["mean", "median"])
    )
    cluster_scores.columns = ["__".join(column) for column in cluster_scores.columns]
    cluster_scores.to_csv(SCORES, sep="\t")
    composition = (
        adata.obs.groupby(["sample_id", "sample_label", PRIMARY_CLUSTER], observed=True)
        .size()
        .rename("cells")
        .reset_index()
    )
    composition["within_sample_fraction"] = composition["cells"] / composition.groupby(
        "sample_id", observed=True
    )["cells"].transform("sum")
    composition.to_csv(COMPOSITION, sep="\t", index=False)

    adata.uns["gate2_atlas"] = {
        "normalization": "normalize_total target_sum=10000; log1p",
        "counts_layer": "raw non-negative integer counts",
        "hvg": "3000 seurat_v3_paper with sample_id batch key",
        "pca": "50 components on scaled HVGs; max_value=10",
        "neighbors": "15 neighbors and first 30 PCs",
        "integration": "Harmony by sample_id, theta=2; annotation/visualization only",
        "umap": "min_dist=0.3",
        "leiden": "resolutions 0.2, 0.4, 0.6 and 0.8; primary=0.6",
        "marker_panels": panel_coverage,
        "random_seed": SEED,
        "versions": {
            "python": sys.version,
            "anndata": version("anndata"),
            "scanpy": version("scanpy"),
            "harmonypy": version("harmonypy"),
            "numpy": version("numpy"),
            "pandas": version("pandas"),
        },
    }
    # Marker tables are exported; omit large test arrays from the reusable object.
    del adata.uns["rank_genes_leiden06"]
    adata.strings_to_categoricals()
    adata.write_h5ad(OUTPUT, compression="gzip")
    plot_umaps(adata)

    checks = [
        ("counts layer retained", "counts" in adata.layers, True),
        ("highly variable genes", int(adata.var["highly_variable"].sum()), N_HVG),
        ("PCA dimensions", adata.obsm["X_pca"].shape[1], N_PCS),
        ("Harmony dimensions", adata.obsm["X_pca_harmony"].shape[1], N_PCS),
        ("integrated UMAP dimensions", adata.obsm["X_umap"].shape[1], 2),
        ("unintegrated UMAP dimensions", adata.obsm["X_umap_unintegrated"].shape[1], 2),
        ("primary cluster key", PRIMARY_CLUSTER in adata.obs, True),
        ("all predefined marker panels scored", len(score_columns), len(MARKER_PANELS)),
        ("strict central samples represented", adata.obs.loc[adata.obs["strict_conventional_central"].astype(bool), "sample_id"].nunique(), 6),
    ]
    write_checks(checks)
    print(
        f"PASS: built atlas with {adata.n_obs} cells, {adata.n_vars} genes and "
        f"{adata.obs[PRIMARY_CLUSTER].nunique()} Leiden-0.6 clusters"
    )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
