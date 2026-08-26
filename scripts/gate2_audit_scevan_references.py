#!/usr/bin/env python3
"""Audit fixed normal references and the available unsupervised SCEVAN sensitivity run."""

from __future__ import annotations

import gzip
from pathlib import Path

import anndata as ad
import pandas as pd
from sklearn.metrics import cohen_kappa_score


ROOT = Path(__file__).resolve().parents[1]
ANNOTATED = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_annotated.h5ad"
RESULTS = ROOT / "results" / "gate2"
REFERENCES = RESULTS / "gse184118_scevan_normal_references.tsv"
CALLS = RESULTS / "gse184118_scevan_calls.tsv.gz"
AUTO_LOW_L07 = (
    RESULTS
    / "scevan"
    / "GSM5578181"
    / "Low_L07_scevan_calls_unsupervised_sensitivity.tsv.gz"
)


def read_calls(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return pd.read_csv(handle, sep="\t")


def main() -> None:
    references = pd.read_csv(REFERENCES, sep="\t")
    calls = read_calls(CALLS)
    ref_calls = references.merge(
        calls[["cell_id", "SCEVAN_class"]], on="cell_id", how="left", validate="one_to_one"
    )
    if ref_calls["SCEVAN_class"].isna().any():
        raise RuntimeError("One or more fixed normal references lack a final SCEVAN call")
    audit = (
        ref_calls.assign(is_normal=ref_calls["SCEVAN_class"] == "normal")
        .groupby(["sample_id", "sample_label"], observed=True)
        .agg(
            fixed_reference_cells=("cell_id", "size"),
            fixed_references_called_normal=("is_normal", "sum"),
            fixed_reference_normal_fraction=("is_normal", "mean"),
        )
        .reset_index()
    )
    audit["interpretation"] = audit["fixed_reference_normal_fraction"].map(
        lambda value: "concordant_majority" if value >= 0.5 else "discordant_majority_review"
    )
    audit.to_csv(RESULTS / "gse184118_scevan_reference_audit.tsv", sep="\t", index=False)

    if AUTO_LOW_L07.exists():
        primary = calls.loc[calls["sample_id"] == "GSM5578181"].set_index("cell_id")
        automatic = read_calls(AUTO_LOW_L07).set_index("cell_id")
        joined = automatic[["SCEVAN_class"]].join(
            primary[["SCEVAN_class"]], lsuffix="_unsupervised", rsuffix="_reference_guided"
        )
        confusion = (
            joined.groupby(
                ["SCEVAN_class_unsupervised", "SCEVAN_class_reference_guided"],
                observed=True,
            )
            .size()
            .rename("cells")
            .reset_index()
        )
        kappa = cohen_kappa_score(
            joined["SCEVAN_class_unsupervised"], joined["SCEVAN_class_reference_guided"]
        )
        automatic_tumor = set(
            joined.index[joined["SCEVAN_class_unsupervised"].astype(str) == "tumor"]
        )
        primary_tumor = set(
            joined.index[joined["SCEVAN_class_reference_guided"].astype(str) == "tumor"]
        )
        union = automatic_tumor | primary_tumor
        confusion["cohen_kappa_all_cells"] = kappa
        confusion["tumor_call_jaccard"] = (
            len(automatic_tumor & primary_tumor) / len(union) if union else 1.0
        )
        confusion.to_csv(
            RESULTS / "gse184118_scevan_lowL07_reference_sensitivity.tsv",
            sep="\t",
            index=False,
        )

        annotated = ad.read_h5ad(ANNOTATED, backed="r")
        lineages = annotated.obs.loc[joined.index, ["cell_type_broad"]]
        annotated.file.close()
        lineage_audit = (
            lineages.join(joined)
            .groupby(
                [
                    "cell_type_broad",
                    "SCEVAN_class_unsupervised",
                    "SCEVAN_class_reference_guided",
                ],
                observed=True,
            )
            .size()
            .rename("cells")
            .reset_index()
        )
        lineage_audit.to_csv(
            RESULTS / "gse184118_scevan_lowL07_lineage_sensitivity.tsv",
            sep="\t",
            index=False,
        )
    print("PASS: wrote fixed-reference and available unsupervised SCEVAN audits")


if __name__ == "__main__":
    main()
