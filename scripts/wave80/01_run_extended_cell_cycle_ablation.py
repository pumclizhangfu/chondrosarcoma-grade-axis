#!/usr/bin/env python3
"""Wave80: frozen broad cell-cycle/proliferation partition and transport audit."""

from __future__ import annotations

import hashlib
import json
import platform
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.special import expit, logit
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results" / "wave80_extended_cell_cycle_ablation"
RESULTS.mkdir(parents=True, exist_ok=True)
SEED = 20260818
BOOTSTRAP_SEED = 800026
C_GRID = np.logspace(-3, 3, 7)
EPSILON = 1e-6

PATHS = {
    "lock": ROOT / "config" / "wave80_extended_cell_cycle_ablation_lock.tsv",
    "msigdb_source_manifest": ROOT / "config" / "wave80_msigdb_source_manifest.tsv",
    "gene_set_membership": ROOT / "config" / "wave80_extended_cell_cycle_membership.tsv.gz",
    "gene_set_union": ROOT / "config" / "wave80_extended_cell_cycle_union.tsv",
    "gene_set_summary": ROOT / "config" / "wave80_extended_cell_cycle_source_summary.tsv",
    "gene_symbol_aliases": ROOT / "config" / "wave79_gene_symbol_alias_resolution.tsv",
    "development_matrix": ROOT / "results" / "gate4" / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz",
    "development_metadata": ROOT / "results" / "gate4" / "emtab7264_G2_G3_development_sample_map.tsv",
    "outer_splits": ROOT / "results" / "gate5" / "gate5_outer_split_assignments.tsv.gz",
    "original_patient_oof": ROOT / "results" / "gate5_final_model_freeze" / "gate5_final_calibration_oof_predictions.tsv",
    "original_gene_parameters": ROOT / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_gene_parameters.tsv",
    "external_matrix": ROOT / "results" / "gate17" / "gate17_external_full_gene_log2cpm.tsv.gz",
    "external_predictions": ROOT / "results" / "gate6" / "gate6_external_evaluated_predictions.tsv",
    "wave79_selected_oof": ROOT / "results" / "wave79_cell_cycle_ablation" / "wave79_selected_patient_mean_oof_predictions.tsv",
    "wave79_external_predictions": ROOT / "results" / "wave79_cell_cycle_ablation" / "wave79_external_predictions.tsv",
    "wave79_final_genes": ROOT / "results" / "wave79_cell_cycle_ablation" / "wave79_final_selected_genes.tsv",
    "wave79_model_details": ROOT / "results" / "wave79_cell_cycle_ablation" / "wave79_final_model_details.json",
    "wave79_verification": ROOT / "results" / "wave79_cell_cycle_ablation" / "wave79_verification.tsv",
}

NEW_MODELS = {
    "ExtendedCycleOnly_PCA5_Ridge",
    "ExtendedCycleExcluded_PCA5_Ridge",
}
ALL_MODELS = {
    "Original_Model30",
    "HallmarkExcluded_Wave79",
    *NEW_MODELS,
}


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def metric_triplet(y: np.ndarray, probability: np.ndarray) -> tuple[float, float, float]:
    probability = np.asarray(probability, dtype=float)
    return (
        float(roc_auc_score(y, probability)),
        float(average_precision_score(y, probability)),
        float(brier_score_loss(y, probability)),
    )


def fit_platt(y: np.ndarray, raw_probability: np.ndarray) -> tuple[float, float, np.ndarray]:
    predictor = logit(np.clip(np.asarray(raw_probability, dtype=float), EPSILON, 1 - EPSILON)).reshape(-1, 1)
    calibrator = LogisticRegression(C=np.inf, solver="lbfgs", max_iter=5000, random_state=SEED)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        calibrator.fit(predictor, y)
    calibrated = calibrator.predict_proba(predictor)[:, 1]
    return float(calibrator.intercept_[0]), float(calibrator.coef_[0, 0]), calibrated


def apply_platt(intercept: float, slope: float, raw_probability: np.ndarray) -> np.ndarray:
    raw_logit = logit(np.clip(np.asarray(raw_probability, dtype=float), EPSILON, 1 - EPSILON))
    return expit(intercept + slope * raw_logit)


def fold_local_screen(
    x_train: pd.DataFrame,
    y_train: np.ndarray,
    allowed_genes: set[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    columns = [gene for gene in x_train.columns if gene in allowed_genes]
    x_train = x_train.loc[:, columns]
    variance = x_train.var(axis=0, ddof=1)
    variance = variance[np.isfinite(variance) & (variance > 0)].sort_values(ascending=False)
    top_variance = variance.head(min(2000, len(variance))).index
    candidate = x_train.loc[:, top_variance]
    group0 = candidate.loc[y_train == 0]
    group1 = candidate.loc[y_train == 1]
    pooled_sd = np.sqrt((group0.var(axis=0, ddof=1) + group1.var(axis=0, ddof=1)) / 2.0)
    smd = (group1.mean(axis=0) - group0.mean(axis=0)) / pooled_sd.replace(0, np.nan)
    smd = smd.replace([np.inf, -np.inf], np.nan).dropna()
    selected = smd.abs().sort_values(ascending=False).head(min(30, len(smd))).index
    if len(selected) != 30:
        raise RuntimeError(f"Fold-local screen recovered {len(selected)} rather than 30 genes")
    audit = pd.DataFrame(
        {
            "gene_symbol": selected,
            "training_variance": variance.loc[selected].to_numpy(),
            "standardized_mean_difference_G3_minus_G2": smd.loc[selected].to_numpy(),
            "absolute_smd_rank": np.arange(1, 31),
        }
    )
    return x_train.loc[:, selected], audit


def prepare_pca_fold(
    matrix: pd.DataFrame,
    train_ids: list[str],
    test_ids: list[str],
    y_train: np.ndarray,
    allowed_genes: set[str],
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame]:
    train = matrix.loc[:, train_ids].T.copy()
    test = matrix.loc[:, test_ids].T.copy()
    screened, audit = fold_local_screen(train, y_train, allowed_genes)
    genes = audit.gene_symbol.tolist()
    scaler = StandardScaler().fit(screened)
    train_z = scaler.transform(screened)
    test_z = scaler.transform(test.loc[:, genes])
    pca = PCA(n_components=5, svd_solver="full").fit(train_z)
    return pca.transform(train_z), pca.transform(test_z), audit


def fit_final_pca_process(
    model_name: str,
    matrix: pd.DataFrame,
    external: pd.DataFrame,
    sample_ids: list[str],
    y: np.ndarray,
    allowed_genes: set[str],
    c_value: float,
    external_aliases: dict[str, str],
) -> tuple[np.ndarray, pd.DataFrame, dict[str, object]]:
    train = matrix.loc[:, sample_ids].T.copy()
    screened, audit = fold_local_screen(train, y, allowed_genes)
    genes = audit.gene_symbol.tolist()
    external_rows = [
        gene if gene in external.index else external_aliases.get(gene, "")
        for gene in genes
    ]
    missing = [gene for gene, ext_gene in zip(genes, external_rows) if ext_gene not in external.index]
    if missing:
        raise RuntimeError(f"{model_name}: selected genes missing externally: {missing}")
    if len(set(external_rows)) != len(external_rows):
        raise RuntimeError(f"{model_name}: external symbol resolution is not one-to-one")

    scaler = StandardScaler().fit(screened)
    train_z = scaler.transform(screened)
    pca = PCA(n_components=5, svd_solver="full").fit(train_z)
    model = LogisticRegression(C=float(c_value), solver="lbfgs", max_iter=5000, random_state=SEED)
    model.fit(pca.transform(train_z), y)

    ext_values = external.loc[external_rows].T.astype(float)
    ext_values.columns = genes
    ext_mean = ext_values.mean(axis=0)
    ext_sd = ext_values.std(axis=0, ddof=0)
    zero_variance = ext_sd.eq(0)
    ext_z = (ext_values - ext_mean) / ext_sd.mask(zero_variance, 1.0)
    if zero_variance.any():
        ext_z.loc[:, zero_variance] = 0.0
    raw_probability = model.predict_proba(pca.transform(ext_z.loc[:, genes].to_numpy()))[:, 1]

    audit = audit.copy()
    audit.insert(0, "model", model_name)
    details = {
        "model": model_name,
        "C": float(c_value),
        "genes": genes,
        "external_symbol_resolution": {
            gene: ext_gene for gene, ext_gene in zip(genes, external_rows) if gene != ext_gene
        },
        "zero_external_variance_genes": sorted(ext_sd.index[zero_variance].tolist()),
        "ridge_intercept": float(model.intercept_[0]),
        "ridge_pc_coefficients": model.coef_[0].astype(float).tolist(),
        "pca_explained_variance_ratio": pca.explained_variance_ratio_.astype(float).tolist(),
    }
    return raw_probability, audit, details


def percentile_interval(values: np.ndarray) -> tuple[float, float]:
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def bootstrap_two_sided_p(values: np.ndarray) -> float:
    n = len(values)
    lower = (1 + int(np.sum(values <= 0))) / (n + 1)
    upper = (1 + int(np.sum(values >= 0))) / (n + 1)
    return float(min(1.0, 2 * min(lower, upper)))


def bh(values: pd.Series) -> np.ndarray:
    p = values.to_numpy(float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.minimum(ranked, 1.0)
    return out


def main() -> None:
    if not all(path.is_file() for path in PATHS.values()):
        missing = [name for name, path in PATHS.items() if not path.is_file()]
        raise RuntimeError(f"Missing locked inputs: {missing}")

    fingerprints = pd.DataFrame(
        [
            {
                "input": name,
                "relative_path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            }
            for name, path in PATHS.items()
        ]
    )
    fingerprints.to_csv(RESULTS / "wave80_input_fingerprints.tsv", sep="\t", index=False)

    matrix = pd.read_csv(PATHS["development_matrix"], sep="\t").set_index("gene_symbol")
    metadata = pd.read_csv(
        PATHS["development_metadata"], sep="\t", dtype=str, keep_default_na=False
    ).set_index("sample_id")
    outer = pd.read_csv(PATHS["outer_splits"], sep="\t", dtype=str, keep_default_na=False)
    external = pd.read_csv(PATHS["external_matrix"], sep="\t", index_col=0)
    ext_meta = pd.read_csv(PATHS["external_predictions"], sep="\t").set_index("sample_id")
    union_table = pd.read_csv(PATHS["gene_set_union"], sep="\t", dtype=str, keep_default_na=False)
    source_summary = pd.read_csv(PATHS["gene_set_summary"], sep="\t", dtype=str, keep_default_na=False)
    alias_table = pd.read_csv(PATHS["gene_symbol_aliases"], sep="\t", dtype=str, keep_default_na=False)
    upstream_verification = pd.read_csv(PATHS["wave79_verification"], sep="\t")

    if alias_table.mapping_status.ne("one_to_one_same_gene").any():
        raise RuntimeError("Alias table contains a mapping that is not one-to-one same-gene")
    if alias_table.development_symbol.duplicated().any() or alias_table.external_symbol.duplicated().any():
        raise RuntimeError("Alias table is not one-to-one")
    if not upstream_verification["pass"].all():
        raise RuntimeError("Wave79 upstream verification is not fully passing")
    external_aliases = dict(zip(alias_table.development_symbol, alias_table.external_symbol))

    sample_ids = metadata.index.tolist()
    external_ids = ext_meta.index.tolist()
    external = external.loc[:, external_ids]
    y = metadata.grade_binary.eq("G3").astype(int).to_numpy()
    y_external = ext_meta.outcome_G3.astype(int).to_numpy()
    extended_union = set(union_table.gene_symbol)
    shared_evaluable = {
        gene
        for gene in matrix.index
        if gene in external.index or external_aliases.get(gene) in external.index
    }
    extended_cycle = extended_union & shared_evaluable
    extended_excluded = shared_evaluable - extended_union

    original_genes = pd.read_csv(PATHS["original_gene_parameters"], sep="\t").gene_symbol.tolist()
    wave79_gene_table = pd.read_csv(PATHS["wave79_final_genes"], sep="\t")
    wave79_genes = wave79_gene_table.loc[
        wave79_gene_table.model.eq("NonCycle_PCA5_Ridge"), "gene_symbol"
    ].tolist()

    expected_sources = {
        "GOBP_CELL_CYCLE": 1754,
        "REACTOME_CELL_CYCLE": 688,
        "HALLMARK_E2F_TARGETS": 200,
        "HALLMARK_G2M_CHECKPOINT": 200,
        "BENPORATH_PROLIFERATION": 147,
        "EXTENDED_CELL_CYCLE_UNION": 2196,
    }
    observed_sources = {
        row.source_set: int(row.unique_genes)
        for row in source_summary.itertuples(index=False)
    }
    if (
        matrix.shape != (26013, 56)
        or external.shape != (41670, 47)
        or len(outer) != 5600
        or outer.outer_split_id.nunique() != 100
        or len(extended_union) != 2196
        or len(shared_evaluable) != 23584
        or len(extended_cycle) != 2070
        or len(extended_excluded) != 21514
        or len(original_genes) != 30
        or len(wave79_genes) != 30
        or observed_sources != expected_sources
        or set(matrix.columns) != set(sample_ids)
        or set(external.columns) != set(external_ids)
    ):
        raise RuntimeError("Frozen Wave80 dimensions or memberships were not recovered")

    universe_audit = pd.DataFrame(
        [
            ("extended_union_unique_genes", len(extended_union)),
            ("shared_external_evaluable_genes", len(shared_evaluable)),
            ("extended_cycle_measurable_genes", len(extended_cycle)),
            ("extended_cycle_excluded_genes", len(extended_excluded)),
            ("original_Model30_inside_extended_union", len(set(original_genes) & extended_union)),
            ("original_Model30_outside_extended_union", len(set(original_genes) - extended_union)),
            ("Wave79_HallmarkExcluded_inside_extended_union", len(set(wave79_genes) & extended_union)),
            ("Wave79_HallmarkExcluded_outside_extended_union", len(set(wave79_genes) - extended_union)),
        ],
        columns=["item", "value"],
    )
    universe_audit.to_csv(RESULTS / "wave80_gene_universe_audit.tsv", sep="\t", index=False)

    process_specs = {
        "ExtendedCycleOnly_PCA5_Ridge": extended_cycle,
        "ExtendedCycleExcluded_PCA5_Ridge": extended_excluded,
    }
    prediction_rows: list[dict[str, object]] = []
    feature_rows: list[dict[str, object]] = []
    outer_ids = sorted(outer.outer_split_id.unique())
    progress_path = RESULTS / "wave80_progress.tsv"

    for outer_index, outer_id in enumerate(outer_ids, start=1):
        rows = outer.loc[outer.outer_split_id.eq(outer_id)]
        train_ids = rows.loc[rows.role.eq("train"), "sample_id"].tolist()
        test_ids = rows.loc[rows.role.eq("test"), "sample_id"].tolist()
        y_train = metadata.loc[train_ids].grade_binary.eq("G3").astype(int).to_numpy()
        y_test = metadata.loc[test_ids].grade_binary.eq("G3").astype(int).to_numpy()
        for model_name, allowed in process_specs.items():
            x_train, x_test, audit = prepare_pca_fold(matrix, train_ids, test_ids, y_train, allowed)
            feature_rows.extend(
                {
                    "model": model_name,
                    "outer_split_id": outer_id,
                    "rank": int(row.absolute_smd_rank),
                    "gene_symbol": row.gene_symbol,
                    "training_variance": float(row.training_variance),
                    "standardized_mean_difference_G3_minus_G2": float(
                        row.standardized_mean_difference_G3_minus_G2
                    ),
                }
                for row in audit.itertuples(index=False)
            )
            for c_value in C_GRID:
                model = LogisticRegression(
                    C=float(c_value), solver="lbfgs", max_iter=5000, random_state=SEED
                )
                model.fit(x_train, y_train)
                probability = model.predict_proba(x_test)[:, 1]
                prediction_rows.extend(
                    {
                        "model": model_name,
                        "outer_split_id": outer_id,
                        "sample_id": sample_id,
                        "outcome_G3": int(outcome),
                        "C": float(c_value),
                        "raw_probability_G3": float(value),
                    }
                    for sample_id, outcome, value in zip(test_ids, y_test, probability)
                )
        if outer_index == 1 or outer_index % 10 == 0:
            pd.DataFrame(
                [{"stage": "OOF", "complete": outer_index, "total": len(outer_ids)}]
            ).to_csv(progress_path, sep="\t", index=False)

    repeated_oof = pd.DataFrame(prediction_rows)
    outer_features = pd.DataFrame(feature_rows)
    if len(repeated_oof) != 15680 or len(outer_features) != 6000:
        raise RuntimeError("Wave80 repeated OOF or feature row count differs from the frozen design")
    repeated_oof.to_csv(
        RESULTS / "wave80_new_models_repeated_oof_predictions.tsv.gz",
        sep="\t", index=False, compression="gzip",
    )
    outer_features.to_csv(
        RESULTS / "wave80_new_models_outer_fold_features.tsv.gz",
        sep="\t", index=False, compression="gzip",
    )

    patient_oof = (
        repeated_oof.groupby(["model", "C", "sample_id", "outcome_G3"], as_index=False)
        .agg(
            raw_probability_G3=("raw_probability_G3", "mean"),
            prediction_repeats=("outer_split_id", "size"),
        )
    )
    if (
        len(patient_oof) != 784
        or patient_oof.prediction_repeats.min() != 20
        or patient_oof.prediction_repeats.max() != 20
    ):
        raise RuntimeError("Wave80 patient-mean OOF aggregation failed")
    patient_oof.to_csv(
        RESULTS / "wave80_new_models_patient_mean_oof_all_C.tsv", sep="\t", index=False
    )

    candidate_rows: list[dict[str, object]] = []
    for (model_name, c_value), group in patient_oof.groupby(["model", "C"]):
        auc, auprc, brier = metric_triplet(
            group.outcome_G3.to_numpy(), group.raw_probability_G3.to_numpy()
        )
        candidate_rows.append(
            {
                "model": model_name,
                "C": float(c_value),
                "OOF_AUROC": auc,
                "OOF_AUPRC": auprc,
                "OOF_Brier": brier,
            }
        )
    candidates = pd.DataFrame(candidate_rows).sort_values(
        ["model", "OOF_AUROC", "OOF_Brier", "OOF_AUPRC", "C"],
        ascending=[True, False, True, False, True],
    )
    candidates["rank_within_model"] = candidates.groupby("model").cumcount() + 1
    candidates.to_csv(RESULTS / "wave80_new_models_C_selection.tsv", sep="\t", index=False)
    selected_c = candidates.loc[candidates.rank_within_model.eq(1)].set_index("model").C.to_dict()
    if set(selected_c) != NEW_MODELS:
        raise RuntimeError("Wave80 did not select one C for each new model")

    new_selected_rows: list[pd.DataFrame] = []
    calibration: dict[str, dict[str, float]] = {}
    for model_name in sorted(selected_c):
        group = patient_oof.loc[
            patient_oof.model.eq(model_name)
            & patient_oof.C.eq(float(selected_c[model_name]))
        ].sort_values("sample_id").copy()
        intercept, slope, calibrated = fit_platt(
            group.outcome_G3.to_numpy(), group.raw_probability_G3.to_numpy()
        )
        group["calibrated_probability_G3"] = calibrated
        calibration[model_name] = {
            "intercept": intercept,
            "slope": slope,
            "selected_C": float(selected_c[model_name]),
        }
        new_selected_rows.append(group)
    new_selected = pd.concat(new_selected_rows, ignore_index=True)
    new_selected.to_csv(
        RESULTS / "wave80_new_models_selected_patient_mean_oof_predictions.tsv",
        sep="\t", index=False,
    )

    original_oof = pd.read_csv(PATHS["original_patient_oof"], sep="\t").copy()
    original_oof.insert(0, "model", "Original_Model30")
    original_oof = original_oof.drop(columns=["predicted_G3"])
    wave79_oof = pd.read_csv(PATHS["wave79_selected_oof"], sep="\t")
    wave79_oof = wave79_oof.loc[wave79_oof.model.eq("NonCycle_PCA5_Ridge")].copy()
    wave79_oof["model"] = "HallmarkExcluded_Wave79"
    if (
        len(original_oof) != 56
        or len(wave79_oof) != 56
        or not np.allclose(original_oof.C, 0.01)
        or not np.allclose(wave79_oof.C, 0.01)
    ):
        raise RuntimeError("Fixed upstream OOF models were not recovered")
    selected_oof = pd.concat([original_oof, wave79_oof, new_selected], ignore_index=True)
    selected_oof = selected_oof.sort_values(["model", "sample_id"]).reset_index(drop=True)
    if len(selected_oof) != 224 or set(selected_oof.model) != ALL_MODELS:
        raise RuntimeError("Combined selected OOF table failed")
    selected_oof.to_csv(
        RESULTS / "wave80_all_models_selected_patient_mean_oof_predictions.tsv",
        sep="\t", index=False,
    )

    external_rows: list[pd.DataFrame] = []
    final_feature_rows: list[pd.DataFrame] = []
    final_details: dict[str, object] = {}
    for model_name, allowed in process_specs.items():
        raw_probability, audit, details = fit_final_pca_process(
            model_name,
            matrix,
            external,
            sample_ids,
            y,
            allowed,
            float(selected_c[model_name]),
            external_aliases,
        )
        calibrated = apply_platt(
            calibration[model_name]["intercept"],
            calibration[model_name]["slope"],
            raw_probability,
        )
        final_feature_rows.append(audit)
        final_details[model_name] = details
        external_rows.append(
            pd.DataFrame(
                {
                    "model": model_name,
                    "sample_id": external_ids,
                    "outcome_G3": y_external,
                    "raw_probability_G3": raw_probability,
                    "calibrated_probability_G3": calibrated,
                }
            )
        )

    original_external = ext_meta.reset_index().loc[
        :, ["sample_id", "outcome_G3", "raw_probability_G3", "calibrated_probability_G3"]
    ].copy()
    original_external.insert(0, "model", "Original_Model30")
    wave79_external = pd.read_csv(PATHS["wave79_external_predictions"], sep="\t")
    wave79_external = wave79_external.loc[
        wave79_external.model.eq("NonCycle_PCA5_Ridge")
    ].copy()
    wave79_external["model"] = "HallmarkExcluded_Wave79"
    original_external = original_external.set_index("sample_id").loc[external_ids].reset_index()
    wave79_external = wave79_external.set_index("sample_id").loc[external_ids].reset_index()
    if (
        not np.array_equal(original_external.outcome_G3.to_numpy(), y_external)
        or not np.array_equal(wave79_external.outcome_G3.to_numpy(), y_external)
    ):
        raise RuntimeError("Fixed upstream external labels differ")
    external_rows.extend([original_external, wave79_external])

    external_predictions = pd.concat(external_rows, ignore_index=True)
    external_predictions = external_predictions.sort_values(["model", "sample_id"]).reset_index(drop=True)
    if len(external_predictions) != 188 or set(external_predictions.model) != ALL_MODELS:
        raise RuntimeError("Combined external prediction table failed")
    external_predictions.to_csv(
        RESULTS / "wave80_external_predictions.tsv", sep="\t", index=False
    )
    final_genes = pd.concat(final_feature_rows, ignore_index=True)
    final_genes["inside_extended_union"] = final_genes.gene_symbol.isin(extended_union)
    if (
        len(final_genes) != 60
        or not final_genes.loc[
            final_genes.model.eq("ExtendedCycleOnly_PCA5_Ridge"), "inside_extended_union"
        ].all()
        or final_genes.loc[
            final_genes.model.eq("ExtendedCycleExcluded_PCA5_Ridge"), "inside_extended_union"
        ].any()
    ):
        raise RuntimeError("Final partition membership failed")
    final_genes.to_csv(RESULTS / "wave80_final_selected_genes.tsv", sep="\t", index=False)
    (RESULTS / "wave80_final_model_details.json").write_text(
        json.dumps(
            {
                "calibration": calibration,
                "new_models": final_details,
                "fixed_models": {
                    "Original_Model30": {
                        "source": str(PATHS["external_predictions"].relative_to(ROOT)),
                        "genes": original_genes,
                    },
                    "HallmarkExcluded_Wave79": {
                        "source": str(PATHS["wave79_external_predictions"].relative_to(ROOT)),
                        "genes": wave79_genes,
                    },
                },
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    oof_metric_rows: list[dict[str, object]] = []
    selected_c_all = {
        "Original_Model30": 0.01,
        "HallmarkExcluded_Wave79": 0.01,
        **{key: float(value) for key, value in selected_c.items()},
    }
    for model_name, group in selected_oof.groupby("model"):
        auc, auprc, brier = metric_triplet(
            group.outcome_G3.to_numpy(), group.calibrated_probability_G3.to_numpy()
        )
        oof_metric_rows.append(
            {
                "model": model_name,
                "selected_C": selected_c_all[model_name],
                "n": len(group),
                "patient_mean_OOF_AUROC": auc,
                "patient_mean_OOF_AUPRC": auprc,
                "patient_mean_OOF_Brier": brier,
                "analysis_role": "development_selected_C_descriptive",
            }
        )
    pd.DataFrame(oof_metric_rows).to_csv(
        RESULTS / "wave80_development_OOF_metrics.tsv", sep="\t", index=False
    )

    model_rows: list[dict[str, object]] = []
    for model_name, group in external_predictions.groupby("model"):
        auc, auprc, brier = metric_triplet(
            group.outcome_G3.to_numpy(), group.calibrated_probability_G3.to_numpy()
        )
        model_rows.append(
            {
                "model": model_name,
                "n": len(group),
                "G2_n": int((group.outcome_G3 == 0).sum()),
                "G3_n": int((group.outcome_G3 == 1).sum()),
                "G3_prevalence": float(group.outcome_G3.mean()),
                "AUROC": auc,
                "AUPRC": auprc,
                "Brier": brier,
            }
        )
    external_metrics = pd.DataFrame(model_rows)

    model_order = sorted(external_predictions.model.unique())
    prediction_matrix = external_predictions.pivot(
        index="sample_id", columns="model", values="calibrated_probability_G3"
    ).loc[external_ids]
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    g2 = np.flatnonzero(y_external == 0)
    g3 = np.flatnonzero(y_external == 1)
    bootstrap_rows: list[dict[str, object]] = []
    for iteration in range(1, 5001):
        sampled = np.concatenate(
            [rng.choice(g2, len(g2), replace=True), rng.choice(g3, len(g3), replace=True)]
        )
        yb = y_external[sampled]
        for model_name in model_order:
            auc, auprc, brier = metric_triplet(
                yb, prediction_matrix[model_name].to_numpy()[sampled]
            )
            bootstrap_rows.append(
                {
                    "iteration": iteration,
                    "model": model_name,
                    "AUROC": auc,
                    "AUPRC": auprc,
                    "Brier": brier,
                }
            )
        if iteration == 1 or iteration % 500 == 0:
            pd.DataFrame(
                [{"stage": "bootstrap", "complete": iteration, "total": 5000}]
            ).to_csv(progress_path, sep="\t", index=False)
    bootstrap = pd.DataFrame(bootstrap_rows)
    bootstrap.to_csv(
        RESULTS / "wave80_external_model_bootstrap_5000.tsv.gz",
        sep="\t", index=False, compression="gzip",
    )

    summary_rows: list[dict[str, object]] = []
    for row in external_metrics.itertuples(index=False):
        boot = bootstrap.loc[bootstrap.model.eq(row.model)]
        auc_ci = percentile_interval(boot.AUROC.to_numpy())
        auprc_ci = percentile_interval(boot.AUPRC.to_numpy())
        brier_ci = percentile_interval(boot.Brier.to_numpy())
        summary_rows.append(
            {
                **row._asdict(),
                "AUROC_ci_low": auc_ci[0],
                "AUROC_ci_high": auc_ci[1],
                "AUPRC_ci_low": auprc_ci[0],
                "AUPRC_ci_high": auprc_ci[1],
                "Brier_ci_low": brier_ci[0],
                "Brier_ci_high": brier_ci[1],
                "bootstraps": 5000,
            }
        )
    model_summary = pd.DataFrame(summary_rows)
    model_summary.to_csv(
        RESULTS / "wave80_external_model_metrics.tsv", sep="\t", index=False
    )

    comparisons = [
        ("Original_Model30", "ExtendedCycleOnly_PCA5_Ridge"),
        ("Original_Model30", "ExtendedCycleExcluded_PCA5_Ridge"),
        ("HallmarkExcluded_Wave79", "ExtendedCycleExcluded_PCA5_Ridge"),
    ]
    paired_rows: list[dict[str, object]] = []
    paired_boot_rows: list[dict[str, object]] = []
    summary_index = model_summary.set_index("model")
    for reference, comparator in comparisons:
        ref_boot = bootstrap.loc[bootstrap.model.eq(reference)].set_index("iteration")
        comp_boot = bootstrap.loc[bootstrap.model.eq(comparator)].set_index("iteration")
        ref_point = summary_index.loc[reference]
        comp_point = summary_index.loc[comparator]
        delta_auc = ref_boot.AUROC - comp_boot.AUROC
        delta_auprc = ref_boot.AUPRC - comp_boot.AUPRC
        delta_brier = comp_boot.Brier - ref_boot.Brier
        paired_boot_rows.extend(
            {
                "iteration": int(iteration),
                "reference": reference,
                "comparator": comparator,
                "delta_AUROC": float(delta_auc.loc[iteration]),
                "delta_AUPRC": float(delta_auprc.loc[iteration]),
                "Brier_improvement": float(delta_brier.loc[iteration]),
            }
            for iteration in delta_auc.index
        )
        auc_ci = percentile_interval(delta_auc.to_numpy())
        auprc_ci = percentile_interval(delta_auprc.to_numpy())
        brier_ci = percentile_interval(delta_brier.to_numpy())
        paired_rows.append(
            {
                "reference": reference,
                "comparator": comparator,
                "reference_AUROC": float(ref_point.AUROC),
                "comparator_AUROC": float(comp_point.AUROC),
                "delta_AUROC": float(ref_point.AUROC - comp_point.AUROC),
                "delta_AUROC_ci_low": auc_ci[0],
                "delta_AUROC_ci_high": auc_ci[1],
                "delta_AUROC_p_two_sided": bootstrap_two_sided_p(delta_auc.to_numpy()),
                "reference_AUPRC": float(ref_point.AUPRC),
                "comparator_AUPRC": float(comp_point.AUPRC),
                "delta_AUPRC": float(ref_point.AUPRC - comp_point.AUPRC),
                "delta_AUPRC_ci_low": auprc_ci[0],
                "delta_AUPRC_ci_high": auprc_ci[1],
                "delta_AUPRC_p_two_sided": bootstrap_two_sided_p(delta_auprc.to_numpy()),
                "reference_Brier": float(ref_point.Brier),
                "comparator_Brier": float(comp_point.Brier),
                "Brier_improvement": float(comp_point.Brier - ref_point.Brier),
                "Brier_improvement_ci_low": brier_ci[0],
                "Brier_improvement_ci_high": brier_ci[1],
                "Brier_improvement_p_two_sided": bootstrap_two_sided_p(delta_brier.to_numpy()),
                "bootstraps": 5000,
            }
        )
    paired = pd.DataFrame(paired_rows)
    paired["delta_AUROC_p_BH"] = bh(paired.delta_AUROC_p_two_sided)
    paired["delta_AUPRC_p_BH"] = bh(paired.delta_AUPRC_p_two_sided)
    paired["Brier_improvement_p_BH"] = bh(paired.Brier_improvement_p_two_sided)
    paired.to_csv(
        RESULTS / "wave80_external_paired_differences.tsv", sep="\t", index=False
    )
    pd.DataFrame(paired_boot_rows).to_csv(
        RESULTS / "wave80_external_paired_bootstrap_5000.tsv.gz",
        sep="\t", index=False, compression="gzip",
    )

    metric_index = model_summary.set_index("model")
    cycle = metric_index.loc["ExtendedCycleOnly_PCA5_Ridge"]
    excluded = metric_index.loc["ExtendedCycleExcluded_PCA5_Ridge"]
    cycle_excludes_half = bool(cycle.AUROC_ci_low > 0.5)
    excluded_excludes_half = bool(excluded.AUROC_ci_low > 0.5)
    cycle_includes_half = bool(cycle.AUROC_ci_low <= 0.5 <= cycle.AUROC_ci_high)
    excluded_includes_half = bool(excluded.AUROC_ci_low <= 0.5 <= excluded.AUROC_ci_high)
    pair_index = paired.set_index(["reference", "comparator"])
    attenuation = pair_index.loc[
        ("HallmarkExcluded_Wave79", "ExtendedCycleExcluded_PCA5_Ridge")
    ]
    original_vs_cycle = pair_index.loc[
        ("Original_Model30", "ExtendedCycleOnly_PCA5_Ridge")
    ]

    if cycle_excludes_half and excluded_excludes_half:
        decision = "BOTH_BROAD_AXES_TRANSPORT"
    elif excluded_excludes_half and cycle_includes_half:
        decision = "BROAD_EXCLUDED_SIGNAL_TRANSPORT"
    elif (
        cycle_excludes_half
        and excluded_includes_half
        and attenuation.delta_AUROC_ci_low > 0
    ):
        decision = "BROAD_CYCLE_DOMINANT"
    elif cycle_includes_half and excluded_includes_half:
        decision = "NO_STABLE_EXTENDED_SIGNAL"
    else:
        decision = "MIXED"
    model30_increment = bool(
        original_vs_cycle.delta_AUROC_ci_low > 0
        and original_vs_cycle.Brier_improvement_ci_low > 0
    )

    decision_record = {
        "status": "WAVE80_COMPLETE_POST_EXTERNAL_EXTENDED_CELL_CYCLE_ABLATION",
        "decision": decision,
        "model30_increment_over_extended_cycle": model30_increment,
        "main_figure_eligible": False,
        "supplementary_figure_candidate": decision
        in {
            "BOTH_BROAD_AXES_TRANSPORT",
            "BROAD_EXCLUDED_SIGNAL_TRANSPORT",
            "BROAD_CYCLE_DOMINANT",
        },
        "extended_union_genes": len(extended_union),
        "extended_cycle_measurable_genes": len(extended_cycle),
        "extended_excluded_genes": len(extended_excluded),
        "ExtendedCycleOnly_AUROC": float(cycle.AUROC),
        "ExtendedCycleOnly_AUROC_CI": [float(cycle.AUROC_ci_low), float(cycle.AUROC_ci_high)],
        "ExtendedCycleExcluded_AUROC": float(excluded.AUROC),
        "ExtendedCycleExcluded_AUROC_CI": [
            float(excluded.AUROC_ci_low),
            float(excluded.AUROC_ci_high),
        ],
        "selected_C": selected_c_all,
        "upstream_wave79_verification_checks": int(len(upstream_verification)),
        "upstream_wave79_all_pass": bool(upstream_verification["pass"].all()),
        "external_bootstraps": 5000,
        "claim_limit": (
            "Post-external mechanistic audit; the broad union is not exhaustive, "
            "non-significant differences do not establish equivalence, and predictive partitioning is not causal."
        ),
    }
    (RESULTS / "wave80_decision_gate.json").write_text(
        json.dumps(decision_record, indent=2) + "\n", encoding="utf-8"
    )

    fallacies = pd.DataFrame(
        [
            ("Simpson's paradox", "NOTE", "Primary external estimates are cohort-wide; no unplanned subgroup promotion is used."),
            ("Ecological fallacy", "PASS", "Predictions and bootstrap units are individual patients."),
            ("Berkson's paradox", "CAUTION", "Both public cohorts are selected profiled tumors and may not represent all conventional central chondrosarcoma."),
            ("Collider bias", "NOTE", "No clinical covariate or purity adjustment is performed in this partition audit."),
            ("Base rate neglect", "CAUTION", "AUROC is accompanied by AUPRC, Brier score, and the external G3 prevalence."),
            ("Regression to the mean", "PASS", "No extreme-value pre/post comparison is used."),
            ("Survivorship bias", "CAUTION", "Only cases with released expression and grade data are represented."),
            ("Look-elsewhere effect", "CAUTION", "Five published sources were frozen as one union; all four models and all three paired comparisons are reported with BH correction."),
            ("Garden of forking paths", "CAUTION", "The union and gates were frozen before Wave80 fitting, but after prior external results were known."),
            ("Correlation is not causation", "CAUTION", "Predictive partitioning cannot establish that cell-cycle or excluded genes cause grade progression."),
            ("Reverse causality", "CAUTION", "Cross-sectional expression cannot establish whether programs precede or follow dedifferentiation."),
        ],
        columns=["fallacy", "severity", "detail"],
    )
    fallacies.to_csv(
        RESULTS / "wave80_fallacy_scan_11_of_11.tsv", sep="\t", index=False
    )

    environment = {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "sklearn": sklearn.__version__,
        "model_seed": SEED,
        "bootstrap_seed": BOOTSTRAP_SEED,
        "command": "python3 scripts/wave80/01_run_extended_cell_cycle_ablation.py",
    }
    (RESULTS / "wave80_environment.json").write_text(
        json.dumps(environment, indent=2) + "\n", encoding="utf-8"
    )
    (RESULTS / "wave80_status.txt").write_text(
        f"WAVE80_COMPLETE\t{decision}\tSUPPLEMENT_ONLY\n", encoding="utf-8"
    )
    pd.DataFrame([{"stage": "complete", "complete": 1, "total": 1}]).to_csv(
        progress_path, sep="\t", index=False
    )

    output_files = sorted(
        path
        for path in RESULTS.iterdir()
        if path.is_file()
        and path.name not in {"wave80_output_manifest.tsv", "wave80_verification.tsv"}
    )
    manifest = pd.DataFrame(
        [
            {"file": path.name, "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for path in output_files
        ]
    )
    manifest.to_csv(RESULTS / "wave80_output_manifest.tsv", sep="\t", index=False)

    print("WAVE80_COMPLETE")
    print(f"Decision: {decision}")
    print(f"Model30 increment over extended cycle: {model30_increment}")
    print(
        model_summary.loc[
            :, ["model", "AUROC", "AUROC_ci_low", "AUROC_ci_high", "AUPRC", "Brier"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
