#!/usr/bin/env python3
"""Create frozen GSE299759 predictions without loading external grade labels."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit


EXPECTED_AUTHORIZATION = "我授权解封 GSE299759 外部表达矩阵，并按冻结方案执行 Gate 6"
EPSILON = 1e-8


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def array_hash(values: np.ndarray) -> str:
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes()).hexdigest()


def require_text(path: Path, expected: str) -> None:
    observed = path.read_text(encoding="utf-8").strip()
    if observed != expected:
        raise RuntimeError(f"Gate status mismatch for {path}: {observed!r}")


def read_biomart(path: Path) -> pd.DataFrame:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[-1] != "[success]":
        raise RuntimeError("BioMart response is missing the required [success] completion stamp")
    mapping = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, skipfooter=1, engine="python")
    if mapping.columns.tolist() != ["Gene stable ID", "HGNC symbol"]:
        raise RuntimeError(f"Unexpected BioMart columns: {mapping.columns.tolist()}")
    return mapping


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output-name", default="gate6")
    args = parser.parse_args()
    root = args.project_root.resolve()
    output = root / "results" / args.output_name
    output.mkdir(parents=True, exist_ok=True)

    final_status = root / "results" / "gate6" / "gate6_external_evaluation_status.txt"
    if final_status.is_file() and final_status.read_text(encoding="utf-8").startswith("COMPLETE"):
        raise RuntimeError("Gate 6 external evaluation is already complete; label-blind predictions are immutable")

    authorization_path = root / "results" / "gate6" / "EXTERNAL_OPEN_AUTHORIZATION.txt"
    authorization = pd.read_csv(authorization_path, sep="\t", header=None, names=["field", "value"], dtype=str)
    authorization = authorization.set_index("field").value.to_dict()
    if authorization.get("authorization_status") != "AUTHORIZED" or authorization.get("authorization_text") != EXPECTED_AUTHORIZATION:
        raise RuntimeError("Explicit Gate 6 authorization was not recovered exactly")

    require_text(root / "results" / "gate5_permutations" / "gate5_permutation_postprocess_status.txt", "COMPLETE\t200/200")
    require_text(root / "results" / "gate5_sensitivity" / "gate5_sensitivity_scheduler_status.txt", "COMPLETE\tNY006_100/100\tCENTER_4/4")
    require_text(
        root / "results" / "gate5_final_model_freeze" / "gate5_final_freeze_scheduler_status.txt",
        "COMPLETE\tREADY_FOR_EXPLICIT_EXTERNAL_OPEN_AUTHORIZATION",
    )
    open_gate = pd.read_csv(root / "results" / "gate5_external_open_gate.tsv", sep="\t", dtype=str, keep_default_na=False)
    if open_gate.empty or open_gate.status.ne("PASS").any():
        raise RuntimeError("Gate 5 external-open gate is not entirely PASS")

    gate5_fingerprints = pd.read_csv(
        root / "results" / "gate5_final_model_freeze" / "gate5_external_open_gate_fingerprints.tsv", sep="\t"
    )
    for row in gate5_fingerprints.itertuples(index=False):
        path = root / row.relative_path
        if path.stat().st_size != int(row.bytes) or sha256_file(path) != row.sha256:
            raise RuntimeError(f"Frozen Gate 5 fingerprint mismatch: {row.relative_path}")

    raw_path = root / "data" / "raw" / "GSE299759" / "GSE299759_raw_counts.tsv.gz"
    gate1_lock_path = root / "results" / "gate1" / "gse299759_external_lock.json"
    gate1_lock = json.loads(gate1_lock_path.read_text(encoding="utf-8"))
    raw_sha256 = sha256_file(raw_path)
    if raw_sha256 != gate1_lock["matrix_sha256"] or raw_path.stat().st_size != gate1_lock["matrix_bytes"]:
        raise RuntimeError("GSE299759 raw count matrix no longer matches its Gate 1 lock")

    mapping_path = root / "data" / "reference" / "ensembl_release116_hsapiens_gene_hgnc.tsv"
    mapping = read_biomart(mapping_path)
    nonblank = mapping.loc[mapping["HGNC symbol"].ne("")].drop_duplicates()
    symbol_counts = nonblank.groupby("Gene stable ID")["HGNC symbol"].nunique()
    ambiguous_ensembl = set(symbol_counts.loc[symbol_counts.gt(1)].index)
    unambiguous = nonblank.loc[~nonblank["Gene stable ID"].isin(ambiguous_ensembl)].drop_duplicates("Gene stable ID")
    ensembl_to_symbol = unambiguous.set_index("Gene stable ID")["HGNC symbol"]

    counts = pd.read_csv(raw_path, sep="\t", index_col=0)
    if counts.shape != (62703, 54):
        raise RuntimeError(f"Unexpected raw count shape: {counts.shape}")
    if counts.index.has_duplicates or counts.columns.has_duplicates:
        raise RuntimeError("Raw count identifiers are not unique")
    count_values = counts.to_numpy()
    if not np.issubdtype(count_values.dtype, np.integer) or (count_values < 0).any():
        raise RuntimeError("Raw matrix is not a non-negative integer count matrix")

    locked_samples = gate1_lock["primary_sample_ids_sorted"]
    if len(locked_samples) != 47 or not set(locked_samples).issubset(counts.columns):
        raise RuntimeError("The 47 locked external sample IDs were not recovered")

    mapped_mask = counts.index.isin(ensembl_to_symbol.index)
    mapped = counts.loc[mapped_mask, locked_samples].copy()
    mapped_symbols = ensembl_to_symbol.loc[mapped.index]
    mapped.index = mapped_symbols.to_numpy()
    symbol_source_count = pd.Series(mapped.index).value_counts()
    gene_counts = mapped.groupby(level=0, sort=True).sum()
    library_size = gene_counts.sum(axis=0).astype(float)
    if (library_size <= 0).any():
        raise RuntimeError("At least one mapped-gene library size is non-positive")
    log_cpm = np.log2(gene_counts.divide(library_size, axis=1) * 1_000_000.0 + 1.0)

    gene_parameters_path = root / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_gene_parameters.tsv"
    gene_parameters = pd.read_csv(gene_parameters_path, sep="\t")
    genes = gene_parameters.gene_symbol.tolist()
    if len(genes) != 30 or len(set(genes)) != 30:
        raise RuntimeError("Frozen 30-gene order was not recovered")
    missing = [gene for gene in genes if gene not in log_cpm.index]
    if missing:
        raise RuntimeError(f"HARD STOP: missing frozen genes after deterministic HGNC mapping: {missing}")

    external_log_cpm = log_cpm.loc[genes, locked_samples].T
    external_mean = external_log_cpm.mean(axis=0)
    external_sd = external_log_cpm.std(axis=0, ddof=0)
    zero_variance = external_sd.eq(0)
    safe_sd = external_sd.mask(zero_variance, 1.0)
    external_z = (external_log_cpm - external_mean) / safe_sd
    if zero_variance.any():
        external_z.loc[:, zero_variance] = 0.0

    parameters_path = root / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_parameters.npz"
    parameters = np.load(parameters_path)
    expected_shapes = {
        "pca_mean": (30,),
        "pca_components": (5, 30),
        "ridge_intercept": (1,),
        "ridge_coefficients": (1, 5),
        "calibration_intercept": (1,),
        "calibration_slope": (1,),
        "youden_threshold": (1,),
    }
    for key, shape in expected_shapes.items():
        if key not in parameters.files or parameters[key].shape != shape:
            raise RuntimeError(f"Frozen parameter {key} has unexpected shape")

    z_values = external_z.to_numpy(dtype=float)
    pc_scores = (z_values - parameters["pca_mean"]) @ parameters["pca_components"].T
    raw_logit = pc_scores @ parameters["ridge_coefficients"][0] + parameters["ridge_intercept"][0]
    raw_probability = expit(raw_logit)
    calibration_intercept = float(parameters["calibration_intercept"][0])
    calibration_slope = float(parameters["calibration_slope"][0])
    probability = expit(calibration_intercept + calibration_slope * raw_logit)
    threshold = float(parameters["youden_threshold"][0])

    standardized_gene_coefficient = parameters["pca_components"].T @ parameters["ridge_coefficients"][0]
    direct_logit = z_values @ standardized_gene_coefficient + float(parameters["ridge_intercept"][0]) - float(
        parameters["pca_mean"] @ standardized_gene_coefficient
    )
    direct_probability = expit(calibration_intercept + calibration_slope * direct_logit)
    direct_max_difference = float(np.max(np.abs(direct_probability - probability)))
    if direct_max_difference > 1e-12:
        raise RuntimeError("Direct 30-gene replay differs from frozen PCA5+Ridge prediction")

    prediction = pd.DataFrame(
        {
            "sample_id": locked_samples,
            "raw_probability_G3": raw_probability,
            "calibrated_probability_G3": probability,
            "predicted_G3_at_frozen_threshold": (probability >= threshold).astype(int),
        }
    )
    prediction.to_csv(output / "gate6_label_blind_predictions.tsv", sep="\t", index=False)
    external_log_cpm.T.to_csv(output / "gate6_external_30gene_log2cpm.tsv.gz", sep="\t", index_label="sample_id", compression="gzip")
    external_z.to_csv(output / "gate6_external_30gene_zscore.tsv.gz", sep="\t", index_label="sample_id", compression="gzip")
    pd.DataFrame(pc_scores, index=locked_samples, columns=[f"PC{i}" for i in range(1, 6)]).to_csv(
        output / "gate6_external_pc_scores.tsv", sep="\t", index_label="sample_id"
    )

    sources = (
        unambiguous.loc[unambiguous["HGNC symbol"].isin(genes)]
        .groupby("HGNC symbol")["Gene stable ID"]
        .agg(lambda values: ";".join(sorted(set(values))))
    )
    transform = pd.DataFrame(
        {
            "gene_symbol": genes,
            "source_ensembl_ids": [sources.get(gene, "") for gene in genes],
            "source_ensembl_count": [int(symbol_source_count.get(gene, 0)) for gene in genes],
            "external_log2cpm_mean": external_mean.loc[genes].to_numpy(),
            "external_log2cpm_sd_ddof0": external_sd.loc[genes].to_numpy(),
            "zero_external_variance": zero_variance.loc[genes].to_numpy(),
        }
    )
    transform.to_csv(output / "gate6_external_gene_transform.tsv", sep="\t", index=False)

    mapping_audit = pd.DataFrame(
        [
            ("raw_features", len(counts), 62703),
            ("raw_samples", counts.shape[1], 54),
            ("locked_external_samples", len(locked_samples), 47),
            ("biomart_rows", len(mapping), len(mapping)),
            ("ambiguous_ensembl_ids_dropped", len(ambiguous_ensembl), 2),
            ("raw_unambiguous_hgnc_mapped_ensembl", int(mapped_mask.sum()), 41798),
            ("mapped_hgnc_symbols_after_sum", len(gene_counts), 41670),
            ("duplicate_hgnc_symbols_summed", int((symbol_source_count > 1).sum()), 127),
            ("frozen_gene_coverage", len(genes) - len(missing), 30),
            ("zero_variance_frozen_genes", int(zero_variance.sum()), 0),
        ],
        columns=["check", "observed", "expected"],
    )
    mapping_audit["status"] = np.where(
        mapping_audit.observed.astype(str).eq(mapping_audit.expected.astype(str)), "PASS", "FAIL"
    )
    mapping_audit.to_csv(output / "gate6_external_mapping_audit.tsv", sep="\t", index=False)

    checks = pd.DataFrame(
        [
            ("gate5_external_open_gate", bool(open_gate.status.eq("PASS").all()), True),
            ("raw_matrix_sha256", raw_sha256, gate1_lock["matrix_sha256"]),
            ("label_blind_prediction_rows", len(prediction), 47),
            ("unique_prediction_samples", prediction.sample_id.nunique(), 47),
            ("frozen_genes", len(genes), 30),
            ("finite_zscores", bool(np.isfinite(z_values).all()), True),
            ("finite_probabilities", bool(np.isfinite(probability).all()), True),
            ("unit_interval_probabilities", bool(((probability >= 0) & (probability <= 1)).all()), True),
            ("direct_gene_replay_within_1e-12", direct_max_difference <= 1e-12, True),
            ("grade_labels_loaded", False, False),
        ],
        columns=["check", "observed", "expected"],
    )
    checks["status"] = np.where(checks.observed.astype(str).eq(checks.expected.astype(str)), "PASS", "FAIL")
    checks.to_csv(output / "gate6_label_blind_integrity_audit.tsv", sep="\t", index=False)
    if mapping_audit.status.ne("PASS").any() or checks.status.ne("PASS").any():
        raise RuntimeError("Gate 6 label-blind integrity audit failed")

    input_paths = [
        raw_path,
        gate1_lock_path,
        mapping_path,
        root / "config" / "gate6_ensembl_biomart_query.xml",
        root / "config" / "gate6_mapping_source.tsv",
        root / "config" / "gate6_external_evaluation_lock.tsv",
        parameters_path,
        gene_parameters_path,
        authorization_path,
    ]
    fingerprints = pd.DataFrame(
        [
            {
                "relative_path": str(path.relative_to(root)),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
            for path in input_paths
        ]
    )
    fingerprints.to_csv(output / "gate6_external_input_fingerprints.tsv", sep="\t", index=False)
    summary = {
        "status": "LABEL_BLIND_PREDICTIONS_FROZEN_BEFORE_EXTERNAL_LABEL_MERGE",
        "output_name": args.output_name,
        "external_dataset": "GSE299759",
        "external_samples": 47,
        "model": "frozen PCA5+Ridge; C=0.01; 30 genes; PCA5",
        "count_transform": "unambiguous Ensembl-to-HGNC duplicate-symbol sum; CPM; log2(CPM+1)",
        "cross_platform_transform": "within locked 47-sample cohort gene-wise z-score; ddof=0; grade-label blind",
        "threshold": threshold,
        "raw_probability_sha256": array_hash(raw_probability),
        "calibrated_probability_sha256": array_hash(probability),
        "zscore_matrix_sha256": array_hash(z_values),
        "pc_score_matrix_sha256": array_hash(pc_scores),
        "direct_gene_replay_max_abs_difference": direct_max_difference,
        "grade_labels_loaded": False,
        "external_model_revision_allowed": False,
    }
    (output / "gate6_label_blind_prediction_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    manifest_path = output / "gate6_label_blind_output_manifest.tsv"
    candidates = sorted(path for path in output.iterdir() if path.is_file() and path != manifest_path)
    manifest = pd.DataFrame(
        [
            {"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for path in candidates
        ]
    )
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(mapping_audit.to_string(index=False))
    print(checks.to_string(index=False))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
