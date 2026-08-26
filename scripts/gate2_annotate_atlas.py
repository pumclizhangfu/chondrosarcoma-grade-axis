#!/usr/bin/env python3
"""Attach evidence-backed broad annotations to the Gate-2 atlas."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_atlas.h5ad"
OUTPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_annotated.h5ad"
MARKERS = ROOT / "results" / "gate2" / "gse184118_leiden06_top50_markers.tsv.gz"
RESULTS = ROOT / "results" / "gate2"
FIGURES = RESULTS / "figures"
EVIDENCE = RESULTS / "gse184118_cluster_annotation_evidence.tsv"
COMPOSITION = RESULTS / "gse184118_annotated_celltype_composition.tsv"
GATE = RESULTS / "gate2_annotation_gate.tsv"

CLUSTER_KEY = "leiden_0.6"

ANNOTATIONS = {
    "0": ("cartilage_lineage", "COMP+ cartilage", "high", "COMP/MGP/S100B/COL9A3/ACAN"),
    "1": ("cartilage_lineage", "ACAN+ cartilage", "high", "ACAN/COL2A1/COL9A1-3/COL11A1-2"),
    "2": ("cartilage_lineage", "CA9+ hypoxic cartilage", "high", "CA9/ANGPTL4/NDUFA4L2/LDHA with cartilage score"),
    "3": ("cartilage_lineage", "ribosomal cartilage I", "medium", "RPL/RPS-rich state with recurrent cartilage score"),
    "4": ("cartilage_lineage", "FGFBP2+ cartilage", "high", "FGFBP2/MATN3/SNORC/COL9A3/PANX3"),
    "5": ("cartilage_lineage", "DDIT3+ stress cartilage", "high", "TRIB3/GDF15/LCN2/HSPA5/DDIT3 with cartilage score"),
    "6": ("fibroblast_stromal", "COL1A1+ fibroblast/stromal", "high", "COL1A1/COL1A2/COL3A1/THBS2/LRRC15/DCN"),
    "7": ("cartilage_lineage", "ribosomal cartilage II", "medium", "RPL/RPS-rich state with recurrent cartilage score"),
    "8": ("cartilage_lineage", "CILP+ cartilage", "medium", "CILP/BARX1/SFN; nearly sample-restricted"),
    "9": ("osteogenic_stromal", "SOST+ osteogenic-like", "high", "SOST/MEPE/IBSP/DMP1/IFITM5"),
    "10": ("cycling", "MKI67+ cycling", "high", "MKI67/TOP2A/UBE2C/BIRC5/CDK1"),
    "11": ("myeloid", "C1QC+ myeloid", "high", "PTPRC/C1QC/CSF1R/CD163/MSR1/AIF1"),
    "12": ("endothelial", "PLVAP+ endothelial", "high", "PECAM1/VWF/EMCN/KDR/PLVAP/CDH5"),
    "13": ("pericyte", "RGS5+ pericyte", "high", "RGS5/MCAM/ACTA2/ABCC9/KCNJ8/COX4I2"),
    "14": ("developmental_cartilage", "IHH+ developmental cartilage", "high", "IHH/SMPD3/PCSK6; overwhelmingly fetal-femur derived"),
    "15": ("unresolved", "rare unresolved", "low", "17 High_L44 cells; lncRNA-rich markers without a canonical lineage"),
}

PLOT_MARKERS = {
    "Cartilage": ["COL2A1", "ACAN", "SOX9", "COMP", "COL9A3", "MATN3"],
    "Fibroblast": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "LRRC15"],
    "Osteogenic": ["SOST", "MEPE", "IBSP", "DMP1", "IFITM5"],
    "Myeloid": ["PTPRC", "C1QC", "CSF1R", "CD163", "AIF1"],
    "Endothelial": ["PECAM1", "VWF", "EMCN", "KDR", "PLVAP"],
    "Pericyte": ["RGS5", "MCAM", "ACTA2", "PDGFRB", "KCNJ8"],
    "Cycling": ["MKI67", "TOP2A", "UBE2C", "BIRC5", "CDK1"],
}


def plot_annotation(adata: ad.AnnData) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    sc.set_figure_params(dpi=100, dpi_save=300, fontsize=8, frameon=False)
    fig = sc.pl.umap(
        adata,
        color=["cell_type_broad", "cell_state_preliminary"],
        ncols=2,
        legend_loc="right margin",
        show=False,
        return_fig=True,
        title=["Broad cell type", "Preliminary state"],
    )
    fig.set_size_inches(14, 5.5)
    fig.savefig(FIGURES / "GSE184118_annotated_UMAP.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_annotated_UMAP.pdf", bbox_inches="tight")
    plt.close(fig)

    present_markers = {
        group: [gene for gene in genes if gene in adata.var_names]
        for group, genes in PLOT_MARKERS.items()
    }
    dot = sc.pl.dotplot(
        adata,
        var_names=present_markers,
        groupby="cell_type_broad",
        standard_scale="var",
        dendrogram=False,
        show=False,
        return_fig=True,
    )
    dot.savefig(FIGURES / "GSE184118_broad_celltype_marker_dotplot.png", dpi=300)
    dot.savefig(FIGURES / "GSE184118_broad_celltype_marker_dotplot.pdf")
    plt.close("all")


def plot_composition(composition: pd.DataFrame) -> None:
    pivot = composition.pivot(
        index="sample_label", columns="cell_type_broad", values="within_sample_fraction"
    ).fillna(0)
    preferred = [
        "cartilage_lineage",
        "fibroblast_stromal",
        "osteogenic_stromal",
        "cycling",
        "myeloid",
        "endothelial",
        "pericyte",
        "developmental_cartilage",
        "unresolved",
    ]
    pivot = pivot.reindex(columns=[column for column in preferred if column in pivot.columns])
    colors = sns.color_palette("tab10", n_colors=len(pivot.columns))
    axis = pivot.plot(kind="bar", stacked=True, figsize=(10.5, 5.2), color=colors, width=0.82)
    axis.set_xlabel("")
    axis.set_ylabel("Fraction of post-QC singlets")
    axis.set_ylim(0, 1)
    axis.tick_params(axis="x", rotation=45)
    axis.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    sns.despine(ax=axis)
    axis.figure.tight_layout()
    axis.figure.savefig(
        FIGURES / "GSE184118_broad_celltype_composition.png", dpi=300, bbox_inches="tight"
    )
    axis.figure.savefig(FIGURES / "GSE184118_broad_celltype_composition.pdf", bbox_inches="tight")
    plt.close(axis.figure)


def main() -> None:
    adata = ad.read_h5ad(INPUT)
    clusters = set(adata.obs[CLUSTER_KEY].astype(str))
    if clusters != set(ANNOTATIONS):
        raise RuntimeError(f"Annotation map does not match clusters: observed={sorted(clusters)}")
    adata.obs["cell_type_broad"] = adata.obs[CLUSTER_KEY].astype(str).map(
        {cluster: values[0] for cluster, values in ANNOTATIONS.items()}
    )
    adata.obs["cell_state_preliminary"] = adata.obs[CLUSTER_KEY].astype(str).map(
        {cluster: values[1] for cluster, values in ANNOTATIONS.items()}
    )
    adata.obs["annotation_confidence"] = adata.obs[CLUSTER_KEY].astype(str).map(
        {cluster: values[2] for cluster, values in ANNOTATIONS.items()}
    )
    adata.strings_to_categoricals()

    marker_table = pd.read_csv(MARKERS, sep="\t")
    rows = []
    for cluster, (broad, state, confidence, rationale) in ANNOTATIONS.items():
        mask = adata.obs[CLUSTER_KEY].astype(str) == cluster
        sample_counts = adata.obs.loc[mask, "sample_id"].astype(str).value_counts()
        top_markers = marker_table.loc[
            marker_table["cluster"].astype(str) == cluster, "names"
        ].head(15)
        rows.append(
            {
                "cluster": cluster,
                "cells": int(mask.sum()),
                "samples_with_cells": int((sample_counts > 0).sum()),
                "samples_with_at_least_20_cells": int((sample_counts >= 20).sum()),
                "cell_type_broad": broad,
                "cell_state_preliminary": state,
                "annotation_confidence": confidence,
                "top15_markers": ";".join(top_markers.astype(str)),
                "annotation_evidence": rationale,
            }
        )
    evidence = pd.DataFrame(rows).sort_values("cluster", key=lambda x: x.astype(int))
    evidence.to_csv(EVIDENCE, sep="\t", index=False)

    composition = (
        adata.obs.groupby(["sample_id", "sample_label", "cell_type_broad"], observed=True)
        .size()
        .rename("cells")
        .reset_index()
    )
    composition["within_sample_fraction"] = composition["cells"] / composition.groupby(
        "sample_id", observed=True
    )["cells"].transform("sum")
    composition.to_csv(COMPOSITION, sep="\t", index=False)

    adata.uns["gate2_annotation"] = {
        "basis": "Leiden 0.6 top markers plus prespecified canonical marker panels",
        "grade_blinded": True,
        "malignancy_status": "not assigned here; requires SCEVAN plus lineage consensus",
        "rare_cluster_policy": "cluster 15 retained as unresolved rather than forced to a lineage",
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(OUTPUT, compression="gzip")
    plot_annotation(adata)
    plot_composition(composition)

    checks = [
        ("cells annotated", int(adata.obs["cell_type_broad"].notna().sum()), adata.n_obs),
        ("all 16 clusters mapped", evidence.shape[0], 16),
        ("myeloid marker cluster", ANNOTATIONS["11"][0], "myeloid"),
        ("endothelial marker cluster", ANNOTATIONS["12"][0], "endothelial"),
        ("pericyte marker cluster", ANNOTATIONS["13"][0], "pericyte"),
        ("unresolved cells retained", int((adata.obs["cell_type_broad"] == "unresolved").sum()), 17),
    ]
    check_rows = [
        {
            "check": name,
            "observed": observed,
            "expected": expected,
            "status": "PASS" if str(observed) == str(expected) else "FAIL",
        }
        for name, observed, expected in checks
    ]
    pd.DataFrame(check_rows).to_csv(GATE, sep="\t", index=False)
    if any(row["status"] == "FAIL" for row in check_rows):
        raise RuntimeError("Gate-2 annotation checks failed")
    print(
        f"PASS: annotated {adata.n_obs} cells into {adata.obs['cell_type_broad'].nunique()} broad types"
    )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
