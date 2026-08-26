#!/usr/bin/env python3
"""Apply locked sample-wise QC rules and prepare doublet-detection inputs.

This script does not remove doublets. It creates deterministic QC flags, runs
Scrublet as a sensitivity analysis, and exports sparse per-sample raw counts for
the pre-registered primary scDblFinder analysis in R.
"""

from __future__ import annotations

import gzip
import json
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_raw_prefilter.h5ad"
RESULTS = ROOT / "results" / "gate2"
INTERIM = ROOT / "data" / "interim" / "GSE184118"
FLAGS = RESULTS / "gse184118_cell_qc_flags.tsv.gz"
THRESHOLDS = RESULTS / "gse184118_sample_qc_thresholds.tsv"
SCRUBLET_CALLS = RESULTS / "gse184118_scrublet_calls.tsv.gz"
SCRUBLET_SUMMARY = RESULTS / "gse184118_scrublet_summary.tsv"
SCD_INPUT = INTERIM / "GSE184118_gate2_scdblfinder_input.h5"
PARAMETERS = RESULTS / "gate2_qc_parameters.json"

SEED = 20260817
ABSOLUTE_GENE_FLOOR = 200
LOW_MAD = 3.0
UPPER_MAD = 3.0
MT_MAD = 3.0
MT_MIN = 10.0
MT_MAX = 25.0


def median_mad(values: pd.Series | np.ndarray) -> tuple[float, float]:
    array = np.asarray(values, dtype=float)
    median = float(np.median(array))
    mad = float(np.median(np.abs(array - median)))
    return median, mad


def write_tsv_gzip(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        frame.to_csv(handle, sep="\t", index=True, index_label="cell_id")


def calculate_qc_flags(obs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    flags = obs[
        [
            "sample_id",
            "sample_label",
            "patient_id",
            "histology",
            "grade_raw",
            "grade_canonical",
            "strict_conventional_central",
            "total_counts",
            "n_genes_by_counts",
            "pct_counts_mt",
            "pct_counts_ribo",
        ]
    ].copy()
    flags["qc_fail_absolute_gene_floor"] = flags["n_genes_by_counts"] < ABSOLUTE_GENE_FLOOR
    flags["qc_fail_adaptive_low"] = False
    flags["qc_fail_mitochondrial"] = False
    flags["qc_upper_outlier"] = False
    threshold_rows: list[dict[str, object]] = []

    for sample_id, index in flags.groupby("sample_id", observed=True).groups.items():
        sample = flags.loc[index]
        log_counts = np.log10(np.maximum(sample["total_counts"].astype(float), 1.0))
        log_genes = np.log10(np.maximum(sample["n_genes_by_counts"].astype(float), 1.0))
        counts_median, counts_mad = median_mad(log_counts)
        genes_median, genes_mad = median_mad(log_genes)
        mt_median, mt_mad = median_mad(sample["pct_counts_mt"])
        low_counts_threshold = counts_median - LOW_MAD * counts_mad
        low_genes_threshold = genes_median - LOW_MAD * genes_mad
        upper_counts_threshold = counts_median + UPPER_MAD * counts_mad
        upper_genes_threshold = genes_median + UPPER_MAD * genes_mad
        mt_threshold = min(MT_MAX, max(MT_MIN, mt_median + MT_MAD * mt_mad))

        flags.loc[index, "qc_fail_adaptive_low"] = np.asarray(
            (log_counts < low_counts_threshold) | (log_genes < low_genes_threshold),
            dtype=bool,
        )
        flags.loc[index, "qc_fail_mitochondrial"] = np.asarray(
            sample["pct_counts_mt"].astype(float) > mt_threshold,
            dtype=bool,
        )
        flags.loc[index, "qc_upper_outlier"] = np.asarray(
            (log_counts > upper_counts_threshold) | (log_genes > upper_genes_threshold),
            dtype=bool,
        )
        threshold_rows.append(
            {
                "sample_id": sample_id,
                "sample_label": sample["sample_label"].iloc[0],
                "cells_prefilter": len(index),
                "log10_counts_median": counts_median,
                "log10_counts_mad": counts_mad,
                "log10_counts_lower": low_counts_threshold,
                "log10_counts_upper": upper_counts_threshold,
                "log10_genes_median": genes_median,
                "log10_genes_mad": genes_mad,
                "log10_genes_lower": low_genes_threshold,
                "log10_genes_upper": upper_genes_threshold,
                "pct_mt_median": mt_median,
                "pct_mt_mad": mt_mad,
                "pct_mt_threshold": mt_threshold,
            }
        )

    flags["qc_fail_low_quality"] = (
        flags["qc_fail_absolute_gene_floor"] | flags["qc_fail_adaptive_low"]
    )
    flags["qc_pass_pre_doublet"] = ~(
        flags["qc_fail_low_quality"] | flags["qc_fail_mitochondrial"]
    )
    for column in [
        "qc_fail_absolute_gene_floor",
        "qc_fail_adaptive_low",
        "qc_fail_mitochondrial",
        "qc_upper_outlier",
        "qc_fail_low_quality",
        "qc_pass_pre_doublet",
    ]:
        flags[column] = flags[column].astype(bool)
    return flags, pd.DataFrame(threshold_rows)


def expected_doublet_rate(n_cells: int) -> float:
    # Match scDblFinder's default dbr.per1k=0.008 while retaining sensible bounds.
    return float(min(0.15, max(0.008, 0.008 * n_cells / 1000.0)))


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    INTERIM.mkdir(parents=True, exist_ok=True)
    backed = ad.read_h5ad(INPUT, backed="r")
    if backed.shape != (53919, 33538):
        raise RuntimeError(f"Unexpected input shape: {backed.shape}")
    if not backed.obs_names.is_unique or not backed.var_names.is_unique:
        raise RuntimeError("Input observation or variable identifiers are not unique")

    flags, thresholds = calculate_qc_flags(backed.obs.copy())
    write_tsv_gzip(flags, FLAGS)
    thresholds.to_csv(THRESHOLDS, sep="\t", index=False)

    string_dtype = h5py.string_dtype(encoding="utf-8")
    scrublet_frames: list[pd.DataFrame] = []
    scrublet_summaries: list[dict[str, object]] = []
    if SCD_INPUT.exists():
        SCD_INPUT.unlink()
    with h5py.File(SCD_INPUT, "w") as store:
        store.attrs["dataset"] = "GSE184118"
        store.attrs["matrix_orientation"] = "genes_by_cells_csc"
        store.attrs["cell_rule"] = "qc_pass_pre_doublet"
        store.attrs["random_seed"] = SEED
        samples_group = store.create_group("samples")

        sample_ids = list(pd.unique(backed.obs["sample_id"].astype(str)))
        for sample_number, sample_id in enumerate(sample_ids):
            sample_mask = np.asarray(backed.obs["sample_id"] == sample_id)
            pass_mask = np.asarray(flags["qc_pass_pre_doublet"], dtype=bool)
            indices = np.flatnonzero(sample_mask & pass_mask)
            sample = backed[indices, :].to_memory()
            if not sparse.isspmatrix_csr(sample.X):
                sample.X = sparse.csr_matrix(sample.X)
            count_sum_before = int(sample.X.sum())
            rate = expected_doublet_rate(sample.n_obs)

            scrub = sample.copy()
            sc.pp.filter_genes(scrub, min_cells=3)
            sc.pp.scrublet(
                scrub,
                expected_doublet_rate=rate,
                sim_doublet_ratio=2.0,
                n_prin_comps=30,
                random_state=SEED + sample_number,
                verbose=False,
            )
            threshold = float(scrub.uns.get("scrublet", {}).get("threshold", np.nan))
            scrublet_frame = pd.DataFrame(
                {
                    "sample_id": sample_id,
                    "scrublet_score": np.asarray(scrub.obs["doublet_score"], dtype=float),
                    "scrublet_predicted_doublet": np.asarray(
                        scrub.obs["predicted_doublet"], dtype=bool
                    ),
                },
                index=scrub.obs_names,
            )
            scrublet_frames.append(scrublet_frame)
            scrublet_summaries.append(
                {
                    "sample_id": sample_id,
                    "sample_label": sample.obs["sample_label"].iloc[0],
                    "cells_tested": sample.n_obs,
                    "expected_doublet_rate": rate,
                    "scrublet_threshold": threshold,
                    "scrublet_doublets": int(
                        scrublet_frame["scrublet_predicted_doublet"].sum()
                    ),
                    "scrublet_doublet_rate": float(
                        scrublet_frame["scrublet_predicted_doublet"].mean()
                    ),
                }
            )

            matrix = sample.X.T.tocsc()
            if int(matrix.sum()) != count_sum_before:
                raise RuntimeError(f"Count sum changed during transpose for {sample_id}")
            group = samples_group.create_group(str(sample_id))
            group.attrs["sample_label"] = str(sample.obs["sample_label"].iloc[0])
            group.attrs["expected_doublet_rate"] = rate
            group.create_dataset("data", data=matrix.data, compression="gzip", shuffle=True)
            group.create_dataset("indices", data=matrix.indices, compression="gzip")
            group.create_dataset("indptr", data=matrix.indptr, compression="gzip")
            group.create_dataset("shape", data=np.asarray(matrix.shape, dtype=np.int64))
            group.create_dataset(
                "cell_names", data=np.asarray(sample.obs_names, dtype=object), dtype=string_dtype
            )
            group.create_dataset(
                "gene_names", data=np.asarray(sample.var_names, dtype=object), dtype=string_dtype
            )

    scrublet_calls = pd.concat(scrublet_frames).reindex(flags.index)
    # Cells removed before doublet detection have missing Scrublet values by design.
    write_tsv_gzip(scrublet_calls, SCRUBLET_CALLS)
    pd.DataFrame(scrublet_summaries).to_csv(SCRUBLET_SUMMARY, sep="\t", index=False)

    parameters = {
        "input": str(INPUT.relative_to(ROOT)),
        "random_seed": SEED,
        "absolute_gene_floor": ABSOLUTE_GENE_FLOOR,
        "low_quality_mad": LOW_MAD,
        "upper_outlier_mad": UPPER_MAD,
        "mitochondrial_mad": MT_MAD,
        "mitochondrial_floor_percent": MT_MIN,
        "mitochondrial_cap_percent": MT_MAX,
        "doublet_primary": "scDblFinder per sample; executed separately in R",
        "doublet_sensitivity": "Scrublet per sample",
        "versions": {
            "python": sys.version,
            "anndata": version("anndata"),
            "scanpy": version("scanpy"),
            "scrublet": version("scrublet"),
            "numpy": version("numpy"),
            "scipy": version("scipy"),
        },
    }
    PARAMETERS.write_text(json.dumps(parameters, ensure_ascii=False, indent=2) + "\n")
    backed.file.close()

    print(
        "PASS: Gate-2 pre-doublet QC prepared; "
        f"{int(flags['qc_pass_pre_doublet'].sum())}/{len(flags)} cells pass locked cell QC"
    )
    print(f"Wrote {SCD_INPUT}")


if __name__ == "__main__":
    main()
