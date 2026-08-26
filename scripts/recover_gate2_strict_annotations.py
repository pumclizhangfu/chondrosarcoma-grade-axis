#!/usr/bin/env python3
"""Restore the frozen strict-cohort Gate-2 annotations from the Gate-7 cell audit.

The original Gate-2 AnnData objects were lost, but Gate 7 retained an exact,
cell-ID-indexed export of every strict conventional-central cell.  This script
overlays only pre-Gate-3 fields and the frozen UMAP coordinates onto a freshly
rebuilt Gate-2 annotated object.  Non-strict cells remain as rebuilt by the
locked Gate-2 workflow.
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_atlas.h5ad"
INPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_annotated.h5ad"
FROZEN = ROOT / "results" / "gate7" / "gate7_cellular_localization_scores.tsv.gz"
GATE = ROOT / "results" / "gate2" / "gate2_strict_annotation_recovery_gate.tsv"

FROZEN_COLUMNS = [
    "cell_barcode_original",
    "sample_id",
    "sample_label",
    "patient_id",
    "histology",
    "grade_raw",
    "grade_canonical",
    "anatomical_site",
    "sex",
    "age",
    "strict_conventional_central",
    "total_counts",
    "n_genes_by_counts",
    "total_counts_mt",
    "pct_counts_mt",
    "pct_counts_ribo",
    "qc_fail_absolute_gene_floor",
    "qc_fail_adaptive_low",
    "qc_fail_mitochondrial",
    "qc_upper_outlier",
    "qc_pass_pre_doublet",
    "scrublet_score",
    "scrublet_predicted_doublet",
    "scrublet_rate_matched_doublet",
    "scDblFinder_score",
    "scDblFinder_class",
    "scDblFinder_predicted_doublet",
    "qc_pass_final",
    "leiden_0.2",
    "leiden_0.4",
    "leiden_0.6",
    "leiden_0.8",
    "score_cartilage_lineage",
    "score_fibroblast_ecm",
    "score_endothelial",
    "score_pericyte_smc",
    "score_myeloid",
    "score_t_nk",
    "score_b_cell",
    "score_plasma_cell",
    "score_mast_cell",
    "score_erythroid",
    "score_osteogenic",
    "score_cycling",
    "cell_type_broad",
    "cell_state_preliminary",
    "annotation_confidence",
]

STRING_COLUMNS = {
    "cell_barcode_original",
    "sample_id",
    "sample_label",
    "patient_id",
    "histology",
    "grade_raw",
    "grade_canonical",
    "anatomical_site",
    "sex",
    "age",
    "scDblFinder_class",
    "leiden_0.2",
    "leiden_0.4",
    "leiden_0.6",
    "leiden_0.8",
    "cell_type_broad",
    "cell_state_preliminary",
    "annotation_confidence",
}


def main() -> None:
    frozen = pd.read_csv(FROZEN, sep="\t", index_col="cell_id")
    if not frozen.index.is_unique:
        raise RuntimeError("Frozen Gate-7 cell identifiers are not unique")

    source = INPUT if INPUT.exists() else ATLAS
    adata = ad.read_h5ad(source)
    if source == ATLAS:
        # These cells never enter Gate 3.  Keep an explicit recovery value rather
        # than pretending the version-shifted 17-cluster solution is the lost
        # original 16-cluster annotation.
        adata.obs["cell_type_broad"] = "not_recovered_non_strict"
        adata.obs["cell_state_preliminary"] = "not_recovered_non_strict"
        adata.obs["annotation_confidence"] = "not_recovered_non_strict"
    strict = adata.obs["strict_conventional_central"].astype(bool)
    strict_ids = adata.obs_names[strict]
    if set(strict_ids) != set(frozen.index):
        missing = frozen.index.difference(strict_ids)
        unexpected = strict_ids.difference(frozen.index)
        raise RuntimeError(
            "Fresh Gate-2 strict cells do not match the frozen Gate-7 audit: "
            f"missing={len(missing)}, unexpected={len(unexpected)}"
        )
    absent_columns = [column for column in FROZEN_COLUMNS if column not in frozen.columns]
    if absent_columns:
        raise RuntimeError(f"Frozen Gate-7 audit lacks required columns: {absent_columns}")

    # Assign through arrays so pandas categorical metadata cannot silently alter values.
    for column in FROZEN_COLUMNS:
        if column not in adata.obs:
            adata.obs[column] = np.nan
        if column in STRING_COLUMNS:
            adata.obs[column] = adata.obs[column].astype(str)
            values = frozen[column].astype(str).to_numpy()
        else:
            dtype = adata.obs[column].dtype
            values = frozen[column].astype(dtype).to_numpy()
        adata.obs.loc[frozen.index, column] = values

    if "X_umap" not in adata.obsm or adata.obsm["X_umap"].shape != (adata.n_obs, 2):
        adata.obsm["X_umap"] = np.full((adata.n_obs, 2), np.nan, dtype=np.float32)
    positions = adata.obs_names.get_indexer(frozen.index)
    adata.obsm["X_umap"][positions, 0] = frozen["umap_1"].to_numpy(dtype=np.float32)
    adata.obsm["X_umap"][positions, 1] = frozen["umap_2"].to_numpy(dtype=np.float32)

    adata.uns["gate2_strict_annotation_recovery"] = {
        "source": str(FROZEN.relative_to(ROOT)),
        "scope": "strict conventional-central cells only",
        "cells_restored": int(len(frozen)),
        "fields_restored": FROZEN_COLUMNS,
        "umap_restored": True,
        "reason": "original Gate-2 AnnData missing; exact downstream cell audit survived",
        "non_strict_policy": (
            "retain rebuilt atlas values but do not infer the lost original annotation; "
            "non-strict cells are outside Gate-3 discovery and projection"
        ),
    }
    adata.strings_to_categoricals()
    adata.write_h5ad(INPUT, compression="gzip")

    checks = [
        ("frozen strict cells", len(frozen), 22863),
        ("fresh strict cells", int(strict.sum()), 22863),
        ("strict cell IDs identical", set(strict_ids) == set(frozen.index), True),
        ("strict patients", frozen["patient_id"].nunique(), 6),
        ("strict UMAP finite", np.isfinite(frozen[["umap_1", "umap_2"]]).all().all(), True),
        ("frozen unresolved cells", int((frozen["cell_type_broad"] == "unresolved").sum()), 17),
    ]
    gate = pd.DataFrame(
        [
            {
                "check": name,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if str(observed) == str(expected) else "FAIL",
            }
            for name, observed, expected in checks
        ]
    )
    gate.to_csv(GATE, sep="\t", index=False)
    if (gate["status"] != "PASS").any():
        raise RuntimeError(f"Strict annotation recovery failed: {gate.to_dict('records')}")
    print(f"PASS: restored {len(frozen)} exact strict-cohort annotations and UMAP coordinates")


if __name__ == "__main__":
    main()
