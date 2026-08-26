#!/usr/bin/env python3
"""Merge SCEVAN calls with lineage annotations into a conservative malignancy consensus."""

from __future__ import annotations

import gzip
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_annotated.h5ad"
SCEVAN_CALLS = ROOT / "results" / "gate2" / "gse184118_scevan_calls.tsv.gz"
OUTPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_malignancy_annotated.h5ad"
RESULTS = ROOT / "results" / "gate2"
FIGURES = RESULTS / "figures"
SUMMARY = RESULTS / "gse184118_malignancy_consensus_summary.tsv"
STATE_RECURRENCE = RESULTS / "gse184118_malignant_state_patient_recurrence.tsv"
GATE = RESULTS / "gate2_malignancy_gate.tsv"


def read_scevan() -> pd.DataFrame:
    with gzip.open(SCEVAN_CALLS, "rt", encoding="utf-8") as handle:
        frame = pd.read_csv(handle, sep="\t", index_col="cell_id")
    if not frame.index.is_unique:
        raise RuntimeError("Duplicate cell identifiers in SCEVAN calls")
    return frame


def plot_malignancy(adata: ad.AnnData, summary: pd.DataFrame) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    sc.set_figure_params(dpi=100, dpi_save=300, fontsize=8, frameon=False)
    fig = sc.pl.umap(
        adata,
        color=["SCEVAN_class", "malignancy_consensus"],
        ncols=2,
        legend_loc="right margin",
        show=False,
        return_fig=True,
        title=["SCEVAN", "Lineage + CNV consensus"],
    )
    fig.set_size_inches(14, 5.5)
    fig.savefig(FIGURES / "GSE184118_malignancy_consensus_UMAP.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_malignancy_consensus_UMAP.pdf", bbox_inches="tight")
    plt.close(fig)

    plot_frame = summary[
        [
            "sample_label",
            "high_confidence_malignant",
            "cnv_tumor_noncartilage",
            "lineage_only_ambiguous",
            "non_malignant_or_filtered",
        ]
    ].set_index("sample_label")
    plot_frame = plot_frame.div(plot_frame.sum(axis=1), axis=0)
    colors = ["#B2182B", "#EF8A62", "#FDDBC7", "#67A9CF"]
    axis = plot_frame.plot(kind="bar", stacked=True, figsize=(8.5, 4.8), color=colors, width=0.8)
    axis.set_xlabel("")
    axis.set_ylabel("Fraction of strict-central singlets")
    axis.set_ylim(0, 1)
    axis.tick_params(axis="x", rotation=45)
    axis.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    sns.despine(ax=axis)
    axis.figure.tight_layout()
    axis.figure.savefig(
        FIGURES / "GSE184118_malignancy_consensus_composition.png", dpi=300, bbox_inches="tight"
    )
    axis.figure.savefig(
        FIGURES / "GSE184118_malignancy_consensus_composition.pdf", bbox_inches="tight"
    )
    plt.close(axis.figure)


def main() -> None:
    adata = ad.read_h5ad(INPUT)
    scevan = read_scevan()
    strict_mask = adata.obs["strict_conventional_central"].astype(bool).to_numpy()
    strict_cells = set(adata.obs_names[strict_mask])
    if set(scevan.index) != strict_cells:
        raise RuntimeError(
            f"SCEVAN calls do not match strict-central singlets: {len(scevan)} vs {len(strict_cells)}"
        )

    adata.obs["SCEVAN_class"] = "reference_not_assessed"
    adata.obs["SCEVAN_confident_normal"] = False
    adata.obs["SCEVAN_reference_mode"] = "reference_not_assessed"
    adata.obs.loc[scevan.index, "SCEVAN_class"] = scevan["SCEVAN_class"].astype(str)
    adata.obs.loc[scevan.index, "SCEVAN_confident_normal"] = scevan[
        "SCEVAN_confident_normal"
    ].astype(bool)
    adata.obs.loc[scevan.index, "SCEVAN_reference_mode"] = scevan[
        "SCEVAN_reference_mode"
    ].astype(str)

    lineage_types = {"cartilage_lineage", "cycling"}
    strict = adata.obs["strict_conventional_central"].astype(bool)
    lineage = adata.obs["cell_type_broad"].astype(str).isin(lineage_types)
    cnv_tumor = adata.obs["SCEVAN_class"].astype(str) == "tumor"
    cnv_normal = adata.obs["SCEVAN_class"].astype(str) == "normal"

    consensus = pd.Series("reference_not_assessed", index=adata.obs_names, dtype=object)
    consensus.loc[strict & cnv_normal & ~lineage] = "non_malignant"
    consensus.loc[strict & ~cnv_tumor & lineage] = "lineage_only_ambiguous"
    consensus.loc[strict & cnv_tumor & ~lineage] = "cnv_tumor_noncartilage"
    consensus.loc[strict & cnv_tumor & lineage] = "high_confidence_malignant"
    consensus.loc[strict & ~(cnv_tumor | cnv_normal) & ~lineage] = "filtered_or_unresolved"
    adata.obs["malignancy_consensus"] = consensus
    adata.obs["primary_malignant"] = consensus == "high_confidence_malignant"
    adata.obs["sensitivity_malignant_scevan"] = strict & cnv_tumor
    adata.strings_to_categoricals()

    rows = []
    for (sample_id, sample_label), group in adata.obs.loc[strict].groupby(
        ["sample_id", "sample_label"], observed=True
    ):
        counts = group["malignancy_consensus"].astype(str).value_counts()
        rows.append(
            {
                "sample_id": sample_id,
                "sample_label": sample_label,
                "grade_raw": group["grade_raw"].astype(str).iloc[0],
                "strict_central_singlets": len(group),
                "SCEVAN_tumor": int((group["SCEVAN_class"].astype(str) == "tumor").sum()),
                "SCEVAN_normal": int((group["SCEVAN_class"].astype(str) == "normal").sum()),
                "SCEVAN_filtered": int((group["SCEVAN_class"].astype(str) == "filtered").sum()),
                "high_confidence_malignant": int(counts.get("high_confidence_malignant", 0)),
                "cnv_tumor_noncartilage": int(counts.get("cnv_tumor_noncartilage", 0)),
                "lineage_only_ambiguous": int(counts.get("lineage_only_ambiguous", 0)),
                "non_malignant_or_filtered": int(
                    counts.get("non_malignant", 0) + counts.get("filtered_or_unresolved", 0)
                ),
            }
        )
    summary = pd.DataFrame(rows)
    summary["primary_malignant_fraction"] = (
        summary["high_confidence_malignant"] / summary["strict_central_singlets"]
    )
    summary["scevan_tumor_fraction"] = summary["SCEVAN_tumor"] / summary[
        "strict_central_singlets"
    ]
    summary.to_csv(SUMMARY, sep="\t", index=False)

    recurrence = (
        adata.obs.loc[adata.obs["primary_malignant"].astype(bool)]
        .groupby(["cell_state_preliminary", "sample_id"], observed=True)
        .size()
        .rename("malignant_cells")
        .reset_index()
    )
    state_summary = (
        recurrence.groupby("cell_state_preliminary", observed=True)
        .agg(
            patients_with_state=("sample_id", "nunique"),
            total_malignant_cells=("malignant_cells", "sum"),
            minimum_cells_in_present_patient=("malignant_cells", "min"),
            maximum_cells_in_present_patient=("malignant_cells", "max"),
        )
        .reset_index()
    )
    state_summary["passes_recurrence_3_patients"] = state_summary["patients_with_state"] >= 3
    state_summary.to_csv(STATE_RECURRENCE, sep="\t", index=False)

    adata.uns["gate2_malignancy"] = {
        "scevan_version": "1.0.6",
        "scevan_reference_mode": "annotation-guided fixed normal reference",
        "scevan_reference_cell_types": ["myeloid", "endothelial", "pericyte"],
        "scevan_parallel_cores": 1,
        "primary_rule": "strict central AND SCEVAN tumor AND broad cartilage_lineage/cycling annotation",
        "sensitivity_rule": "strict central AND SCEVAN tumor regardless of broad lineage",
        "lineage_only_policy": "retained as ambiguous; excluded from primary malignant state discovery",
        "noncartilage_cnv_policy": "retained as CNV-tumor sensitivity set; excluded from primary set",
        "state_recurrence_gate": "at least 3 of 6 strict-central patients",
        "causal_scope": "CNV inference and lineage support malignancy; they do not prove grade progression",
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(OUTPUT, compression="gzip")
    plot_malignancy(adata, summary)

    checks = [
        ("strict-central SCEVAN calls", len(scevan), len(strict_cells)),
        ("strict-central samples", summary.shape[0], 6),
        ("all strict cells assigned consensus", int((consensus.loc[list(strict_cells)] != "reference_not_assessed").sum()), len(strict_cells)),
        ("primary malignant cells present in all patients", int((summary["high_confidence_malignant"] > 0).sum()), 6),
        ("nonnegative consensus counts", bool((summary.select_dtypes(include=[np.number]) >= 0).all().all()), True),
    ]
    rows = [
        {
            "check": name,
            "observed": observed,
            "expected": expected,
            "status": "PASS" if str(observed) == str(expected) else "FAIL",
        }
        for name, observed, expected in checks
    ]
    pd.DataFrame(rows).to_csv(GATE, sep="\t", index=False)
    if any(row["status"] == "FAIL" for row in rows):
        raise RuntimeError(f"Gate-2 malignancy checks failed: {rows}")
    print(
        f"PASS: {int(adata.obs['primary_malignant'].sum())} primary malignant cells across six patients"
    )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
