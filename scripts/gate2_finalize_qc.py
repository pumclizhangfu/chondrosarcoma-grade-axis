#!/usr/bin/env python3
"""Merge primary/sensitivity doublet calls and create the QC-filtered count object."""

from __future__ import annotations

import gzip
import json
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse
from sklearn.metrics import cohen_kappa_score


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_raw_prefilter.h5ad"
FLAGS = ROOT / "results" / "gate2" / "gse184118_cell_qc_flags.tsv.gz"
SCRUBLET = ROOT / "results" / "gate2" / "gse184118_scrublet_calls.tsv.gz"
SCDBL = ROOT / "results" / "gate2" / "gse184118_scdblfinder_calls.tsv.gz"
OUTPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_qc_singlets_counts.h5ad"
RESULTS = ROOT / "results" / "gate2"
FIGURES = RESULTS / "figures"
SUMMARY = RESULTS / "gse184118_qc_doublet_sample_summary.tsv"
CONCORDANCE = RESULTS / "gse184118_doublet_concordance.tsv"
SCRUBLET_RATE_THRESHOLDS = RESULTS / "gse184118_scrublet_rate_matched_thresholds.tsv"
GATE = RESULTS / "gate2_qc_gate.tsv"

SEED = 20260817


def read_gzip_tsv(path: Path, index_col: str = "cell_id") -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return pd.read_csv(handle, sep="\t", index_col=index_col)


def write_checks(checks: list[tuple[str, object, object]]) -> None:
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
    failed = [row for row in rows if row["status"] == "FAIL"]
    if failed:
        raise RuntimeError(f"Gate-2 QC checks failed: {failed}")


def plot_qc_violin(adata: ad.AnnData) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="paper")
    labels = list(pd.unique(adata.obs["sample_label"].astype(str)))
    metrics = [
        ("n_genes_by_counts", "Detected genes"),
        ("total_counts", "UMI counts"),
        ("pct_counts_mt", "Mitochondrial counts (%)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    for axis, (column, title) in zip(axes, metrics):
        sns.violinplot(
            data=adata.obs,
            x="sample_label",
            y=column,
            order=labels,
            inner="quartile",
            cut=0,
            linewidth=0.5,
            color="#4C78A8",
            ax=axis,
        )
        axis.set_title(title)
        axis.set_xlabel("")
        axis.tick_params(axis="x", rotation=55, labelsize=7)
        if column in {"n_genes_by_counts", "total_counts"}:
            axis.set_yscale("log")
    fig.suptitle("GSE184118 post-QC singlets", y=1.02, fontsize=12)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_postQC_QC_violin.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_postQC_QC_violin.pdf", bbox_inches="tight")
    plt.close(fig)


def plot_retention(summary: pd.DataFrame) -> None:
    frame = summary.melt(
        id_vars=["sample_label"],
        value_vars=["cells_prefilter", "cells_after_cell_qc", "cells_final_singlets"],
        var_name="stage",
        value_name="cells",
    )
    labels = {
        "cells_prefilter": "GEO filtered matrix",
        "cells_after_cell_qc": "After cell QC",
        "cells_final_singlets": "After scDblFinder",
    }
    frame["stage"] = frame["stage"].map(labels)
    fig, axis = plt.subplots(figsize=(10.5, 4.8))
    sns.barplot(
        data=frame,
        x="sample_label",
        y="cells",
        hue="stage",
        palette=["#B9C6D8", "#72A6C6", "#2B6F9C"],
        ax=axis,
    )
    axis.set_xlabel("")
    axis.set_ylabel("Cells")
    axis.tick_params(axis="x", rotation=45)
    axis.legend(title="", frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.14))
    sns.despine(ax=axis)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_QC_cell_retention.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_QC_cell_retention.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    flags = read_gzip_tsv(FLAGS)
    scrublet = read_gzip_tsv(SCRUBLET)
    scdbl = read_gzip_tsv(SCDBL)
    if not flags.index.is_unique or not scdbl.index.is_unique:
        raise RuntimeError("Duplicate cell identifiers in QC or scDblFinder table")
    expected_scdbl = set(flags.index[flags["qc_pass_pre_doublet"].astype(bool)])
    if set(scdbl.index) != expected_scdbl:
        raise RuntimeError("scDblFinder cell identifiers do not match pre-doublet QC cells")

    annotations = flags.join(
        scrublet[["scrublet_score", "scrublet_predicted_doublet"]], how="left"
    ).join(
        scdbl[["scDblFinder_score", "scDblFinder_class"]], how="left"
    )
    annotations["scDblFinder_predicted_doublet"] = (
        annotations["scDblFinder_class"] == "doublet"
    )
    annotations["scrublet_rate_matched_doublet"] = False
    rate_rows = []
    for sample_id, index in annotations.groupby("sample_id", observed=True).groups.items():
        eligible_index = [cell for cell in index if bool(annotations.at[cell, "qc_pass_pre_doublet"])]
        scores = annotations.loc[eligible_index, "scrublet_score"].astype(float)
        expected_rate = float(min(0.15, max(0.008, 0.008 * len(scores) / 1000.0)))
        threshold = float(scores.quantile(1.0 - expected_rate))
        annotations.loc[eligible_index, "scrublet_rate_matched_doublet"] = np.asarray(
            scores >= threshold, dtype=bool
        )
        rate_rows.append(
            {
                "sample_id": sample_id,
                "cells_tested": len(scores),
                "expected_doublet_rate": expected_rate,
                "rate_matched_threshold": threshold,
                "rate_matched_doublets": int((scores >= threshold).sum()),
            }
        )
    annotations["scrublet_rate_matched_doublet"] = annotations[
        "scrublet_rate_matched_doublet"
    ].astype(bool)
    pd.DataFrame(rate_rows).to_csv(SCRUBLET_RATE_THRESHOLDS, sep="\t", index=False)
    annotations["qc_pass_final"] = annotations["qc_pass_pre_doublet"].astype(bool) & ~annotations[
        "scDblFinder_predicted_doublet"
    ]

    tested = annotations[annotations["qc_pass_pre_doublet"].astype(bool)].copy()
    scdbl_bool = tested["scDblFinder_predicted_doublet"].astype(bool)
    concordance_rows = []
    kappa_values = {}
    for sensitivity_mode, column in {
        "automatic_threshold": "scrublet_predicted_doublet",
        "expected_rate_matched": "scrublet_rate_matched_doublet",
    }.items():
        scrub_bool = tested[column].eq(True)
        kappa = float(cohen_kappa_score(scdbl_bool, scrub_bool))
        kappa_values[sensitivity_mode] = kappa
        confusion = pd.crosstab(
            scdbl_bool.map({False: "scDblFinder_singlet", True: "scDblFinder_doublet"}),
            scrub_bool.map({False: "Scrublet_singlet", True: "Scrublet_doublet"}),
        )
        for primary in ["scDblFinder_singlet", "scDblFinder_doublet"]:
            for sensitivity in ["Scrublet_singlet", "Scrublet_doublet"]:
                concordance_rows.append(
                    {
                        "sensitivity_mode": sensitivity_mode,
                        "scDblFinder_call": primary,
                        "Scrublet_call": sensitivity,
                        "cells": int(confusion.reindex(index=[primary], columns=[sensitivity], fill_value=0).iloc[0, 0]),
                        "cohen_kappa": kappa,
                    }
                )
    pd.DataFrame(concordance_rows).to_csv(CONCORDANCE, sep="\t", index=False)

    raw = ad.read_h5ad(INPUT, backed="r")
    final_mask = annotations.loc[raw.obs_names, "qc_pass_final"].to_numpy(dtype=bool)
    adata = raw[final_mask, :].to_memory()
    raw.file.close()
    if not sparse.isspmatrix_csr(adata.X):
        adata.X = sparse.csr_matrix(adata.X)
    gene_cells = np.asarray((adata.X > 0).sum(axis=0)).ravel().astype(np.int32)
    gene_mask = gene_cells >= 3
    adata = adata[:, gene_mask].copy()
    adata.var["n_cells_after_qc"] = gene_cells[gene_mask]

    add_columns = [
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
    ]
    for column in add_columns:
        values = annotations.loc[adata.obs_names, column]
        if column in {
            "qc_fail_absolute_gene_floor",
            "qc_fail_adaptive_low",
            "qc_fail_mitochondrial",
            "qc_upper_outlier",
            "qc_pass_pre_doublet",
            "scrublet_predicted_doublet",
            "scrublet_rate_matched_doublet",
            "scDblFinder_predicted_doublet",
            "qc_pass_final",
        }:
            values = values.astype(bool)
        adata.obs[column] = values.to_numpy()
    adata.strings_to_categoricals()
    adata.uns["gate2_qc"] = {
        "primary_doublet_method": "scDblFinder 1.26.7, per sample, clusters=True",
        "sensitivity_doublet_method": "Scrublet 0.2.3, per sample",
        "final_cell_rule": "locked cell QC pass AND scDblFinder singlet",
        "gene_rule": "detected in at least 3 final cells",
        "ambient_rna": "not corrected; unfiltered droplets unavailable",
        "random_seed": SEED,
        "versions": {
            "python": sys.version,
            "anndata": version("anndata"),
            "numpy": version("numpy"),
            "pandas": version("pandas"),
        },
    }

    rows: list[dict[str, object]] = []
    for sample_id, group in annotations.groupby("sample_id", observed=True):
        tested_group = group[group["qc_pass_pre_doublet"].astype(bool)]
        rows.append(
            {
                "sample_id": sample_id,
                "sample_label": group["sample_label"].iloc[0],
                "strict_conventional_central": bool(group["strict_conventional_central"].iloc[0]),
                "cells_prefilter": len(group),
                "cells_fail_low_quality": int(group["qc_fail_low_quality"].sum()),
                "cells_fail_mitochondrial": int(group["qc_fail_mitochondrial"].sum()),
                "cells_after_cell_qc": int(group["qc_pass_pre_doublet"].sum()),
                "scDblFinder_doublets": int(tested_group["scDblFinder_predicted_doublet"].sum()),
                "scrublet_doublets": int(
                    tested_group["scrublet_predicted_doublet"].eq(True).sum()
                ),
                "scrublet_rate_matched_doublets": int(
                    tested_group["scrublet_rate_matched_doublet"].sum()
                ),
                "doublet_consensus": int(
                    (
                        tested_group["scDblFinder_predicted_doublet"]
                        & tested_group["scrublet_predicted_doublet"].eq(True)
                    ).sum()
                ),
                "doublet_consensus_rate_matched": int(
                    (
                        tested_group["scDblFinder_predicted_doublet"]
                        & tested_group["scrublet_rate_matched_doublet"]
                    ).sum()
                ),
                "cells_final_singlets": int(group["qc_pass_final"].sum()),
                "retention_percent": 100.0 * float(group["qc_pass_final"].mean()),
            }
        )
    summary = pd.DataFrame(rows)
    summary.to_csv(SUMMARY, sep="\t", index=False)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(OUTPUT, compression="gzip")
    plot_qc_violin(adata)
    plot_retention(summary)

    checks = [
        ("input cells represented in QC table", len(flags), 53919),
        ("pre-doublet cells represented in primary calls", len(scdbl), int(flags["qc_pass_pre_doublet"].sum())),
        ("unique final cell identifiers", adata.obs_names.is_unique, True),
        ("unique final gene identifiers", adata.var_names.is_unique, True),
        ("negative final counts", bool(np.any(adata.X.data < 0)), False),
        ("non-integer final counts", bool(np.any(adata.X.data != np.floor(adata.X.data))), False),
        ("all retained cells final-pass", bool(adata.obs["qc_pass_final"].all()), True),
        ("all retained genes detected in at least 3 cells", bool((adata.var["n_cells_after_qc"] >= 3).all()), True),
    ]
    write_checks(checks)
    print(
        f"PASS: finalized {adata.n_obs} singlets x {adata.n_vars} genes; "
        f"scDblFinder-Scrublet rate-matched kappa={kappa_values['expected_rate_matched']:.4f}"
    )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
