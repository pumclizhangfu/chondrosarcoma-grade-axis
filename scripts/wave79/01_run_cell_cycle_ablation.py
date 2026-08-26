#!/usr/bin/env python3
"""Wave79: frozen post-external cell-cycle baseline and ablation audit."""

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
RESULTS = ROOT / "results" / "wave79_cell_cycle_ablation"
RESULTS.mkdir(parents=True, exist_ok=True)
SEED = 20260818
BOOTSTRAP_SEED = 790026
C_GRID = np.logspace(-3, 3, 7)
EPSILON = 1e-6

PATHS = {
    "lock": ROOT / "config" / "wave79_cell_cycle_ablation_lock.tsv",
    "development_matrix": ROOT / "results" / "gate4" / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz",
    "development_metadata": ROOT / "results" / "gate4" / "emtab7264_G2_G3_development_sample_map.tsv",
    "outer_splits": ROOT / "results" / "gate5" / "gate5_outer_split_assignments.tsv.gz",
    "hallmarks": ROOT / "config" / "msigdb_hallmark_v2026.1.Hs.symbols.gmt",
    "gene_symbol_aliases": ROOT / "config" / "wave79_gene_symbol_alias_resolution.tsv",
    "wave77_scores": ROOT / "results" / "wave77_published_signature_benchmark" / "wave77_patient_signature_scores.tsv",
    "original_repeated_oof": ROOT / "results" / "gate5_final_model_freeze" / "gate5_final_c_all_repeated_oof_predictions.tsv.gz",
    "original_patient_oof": ROOT / "results" / "gate5_final_model_freeze" / "gate5_final_calibration_oof_predictions.tsv",
    "original_gene_parameters": ROOT / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_gene_parameters.tsv",
    "external_matrix": ROOT / "results" / "gate17" / "gate17_external_full_gene_log2cpm.tsv.gz",
    "external_predictions": ROOT / "results" / "gate6" / "gate6_external_evaluated_predictions.tsv",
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


def read_gmt(path: Path) -> dict[str, set[str]]:
    output: dict[str, set[str]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        output[fields[0]] = set(fields[2:])
    return output


def fold_local_screen(
    x_train: pd.DataFrame, y_train: np.ndarray, allowed_genes: set[str] | None = None
) -> tuple[pd.DataFrame, pd.DataFrame]:
    if allowed_genes is not None:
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
    allowed_genes: set[str] | None,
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
    allowed_genes: set[str] | None,
    c_value: float,
    external_aliases: dict[str, str],
) -> tuple[np.ndarray, pd.DataFrame, dict[str, object]]:
    train = matrix.loc[:, sample_ids].T.copy()
    screened, audit = fold_local_screen(train, y, allowed_genes)
    genes = audit.gene_symbol.tolist()
    missing = [
        gene
        for gene in genes
        if gene not in external.index and external_aliases.get(gene) not in external.index
    ]
    if missing:
        raise RuntimeError(f"{model_name}: final selected genes missing externally: {missing}")
    scaler = StandardScaler().fit(screened)
    train_z = scaler.transform(screened)
    pca = PCA(n_components=5, svd_solver="full").fit(train_z)
    model = LogisticRegression(C=float(c_value), solver="lbfgs", max_iter=5000, random_state=SEED)
    model.fit(pca.transform(train_z), y)
    external_rows = [gene if gene in external.index else external_aliases[gene] for gene in genes]
    if len(set(external_rows)) != len(external_rows):
        raise RuntimeError(f"{model_name}: external symbol resolution is not one-to-one")
    ext_values = external.loc[external_rows].T.astype(float)
    ext_values.columns = genes
    ext_mean = ext_values.mean(axis=0)
    ext_sd = ext_values.std(axis=0, ddof=0)
    zero_variance = ext_sd.eq(0)
    ext_z = (ext_values - ext_mean) / ext_sd.mask(zero_variance, 1.0)
    if zero_variance.any():
        ext_z.loc[:, zero_variance] = 0.0
    raw_probability = model.predict_proba(pca.transform(ext_z.loc[:, genes]))[:, 1]
    audit = audit.copy()
    audit.insert(0, "model", model_name)
    details = {
        "model": model_name,
        "C": float(c_value),
        "genes": genes,
        "external_symbol_resolution": {
            gene: external_symbol for gene, external_symbol in zip(genes, external_rows) if gene != external_symbol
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


def main() -> None:
    if not all(path.is_file() for path in PATHS.values()):
        missing = [name for name, path in PATHS.items() if not path.is_file()]
        raise RuntimeError(f"Missing locked inputs: {missing}")

    fingerprints = pd.DataFrame(
        [
            {"input": name, "relative_path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha256_file(path)}
            for name, path in PATHS.items()
        ]
    )
    fingerprints.to_csv(RESULTS / "wave79_input_fingerprints.tsv", sep="\t", index=False)

    matrix = pd.read_csv(PATHS["development_matrix"], sep="\t").set_index("gene_symbol")
    metadata = pd.read_csv(PATHS["development_metadata"], sep="\t", dtype=str, keep_default_na=False).set_index("sample_id")
    outer = pd.read_csv(PATHS["outer_splits"], sep="\t", dtype=str, keep_default_na=False)
    external = pd.read_csv(PATHS["external_matrix"], sep="\t", index_col=0)
    ext_meta = pd.read_csv(PATHS["external_predictions"], sep="\t").set_index("sample_id")
    scores = pd.read_csv(PATHS["wave77_scores"], sep="\t")
    score_features = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"]
    dev_scores = scores.loc[scores.cohort.eq("E-MTAB-7264")].set_index("sample_id").loc[:, score_features]
    ext_scores = scores.loc[scores.cohort.eq("GSE299759")].set_index("sample_id").loc[:, score_features]
    hallmarks = read_gmt(PATHS["hallmarks"])
    alias_table = pd.read_csv(PATHS["gene_symbol_aliases"], sep="\t", dtype=str, keep_default_na=False)
    if alias_table.mapping_status.ne("one_to_one_same_gene").any():
        raise RuntimeError("Wave79 alias table contains a mapping that is not one-to-one same-gene")
    if alias_table.development_symbol.duplicated().any() or alias_table.external_symbol.duplicated().any():
        raise RuntimeError("Wave79 alias table is not one-to-one")
    external_aliases = dict(zip(alias_table.development_symbol, alias_table.external_symbol))
    cycle_union = hallmarks["HALLMARK_E2F_TARGETS"] | hallmarks["HALLMARK_G2M_CHECKPOINT"]
    cycle_measured = cycle_union & set(matrix.index) & set(external.index)
    noncycle = set(matrix.index) - cycle_union
    original_genes = pd.read_csv(PATHS["original_gene_parameters"], sep="\t").gene_symbol.tolist()

    sample_ids = metadata.index.tolist()
    external_ids = ext_meta.index.tolist()
    y = metadata.grade_binary.eq("G3").astype(int).to_numpy()
    y_external = ext_meta.grade_canonical.eq("G3").astype(int).to_numpy()
    if (
        matrix.shape != (26013, 56)
        or external.shape != (41670, 47)
        or len(outer) != 5600
        or outer.outer_split_id.nunique() != 100
        or len(cycle_union) != 327
        or len(cycle_measured) != 312
        or len(set(original_genes) & cycle_union) != 13
        or len(set(original_genes) - cycle_union) != 17
        or set(dev_scores.index) != set(sample_ids)
        or set(ext_scores.index) != set(external_ids)
    ):
        raise RuntimeError("Frozen Wave79 input dimensions or memberships were not recovered")
    external = external.loc[:, external_ids]
    dev_scores = dev_scores.loc[sample_ids]
    ext_scores = ext_scores.loc[external_ids]

    process_specs = {
        "Original_Model30": None,
        "CycleOnly_PCA5_Ridge": cycle_measured,
        "NonCycle_PCA5_Ridge": noncycle,
    }
    prediction_rows: list[dict[str, object]] = []
    feature_rows: list[dict[str, object]] = []
    outer_ids = sorted(outer.outer_split_id.unique())
    progress_path = RESULTS / "wave79_progress.tsv"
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
                    "standardized_mean_difference_G3_minus_G2": float(row.standardized_mean_difference_G3_minus_G2),
                }
                for row in audit.itertuples(index=False)
            )
            for c_value in C_GRID:
                model = LogisticRegression(C=float(c_value), solver="lbfgs", max_iter=5000, random_state=SEED)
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

        # Frozen single-sample E2F/G2M two-score model.
        scaler = StandardScaler().fit(dev_scores.loc[train_ids])
        x_train = scaler.transform(dev_scores.loc[train_ids])
        x_test = scaler.transform(dev_scores.loc[test_ids])
        for feature_rank, feature in enumerate(score_features, start=1):
            feature_rows.append(
                {
                    "model": "E2F_G2M_2score_Ridge",
                    "outer_split_id": outer_id,
                    "rank": feature_rank,
                    "gene_symbol": feature,
                    "training_variance": float(dev_scores.loc[train_ids, feature].var(ddof=1)),
                    "standardized_mean_difference_G3_minus_G2": np.nan,
                }
            )
        for c_value in C_GRID:
            model = LogisticRegression(C=float(c_value), solver="lbfgs", max_iter=5000, random_state=SEED)
            model.fit(x_train, y_train)
            probability = model.predict_proba(x_test)[:, 1]
            prediction_rows.extend(
                {
                    "model": "E2F_G2M_2score_Ridge",
                    "outer_split_id": outer_id,
                    "sample_id": sample_id,
                    "outcome_G3": int(outcome),
                    "C": float(c_value),
                    "raw_probability_G3": float(value),
                }
                for sample_id, outcome, value in zip(test_ids, y_test, probability)
            )
        if outer_index == 1 or outer_index % 10 == 0:
            pd.DataFrame([{"stage": "OOF", "complete": outer_index, "total": len(outer_ids)}]).to_csv(
                progress_path, sep="\t", index=False
            )

    repeated_oof = pd.DataFrame(prediction_rows)
    outer_features = pd.DataFrame(feature_rows)
    repeated_oof.to_csv(RESULTS / "wave79_all_repeated_oof_predictions.tsv.gz", sep="\t", index=False, compression="gzip")
    outer_features.to_csv(RESULTS / "wave79_outer_fold_features.tsv.gz", sep="\t", index=False, compression="gzip")

    # Exact original-process replay gate.
    original = pd.read_csv(PATHS["original_repeated_oof"], sep="\t")
    replay = repeated_oof.loc[repeated_oof.model.eq("Original_Model30")].drop(columns="model")
    sort_cols = ["C", "outer_split_id", "sample_id"]
    original = original.sort_values(sort_cols).reset_index(drop=True)
    replay = replay.sort_values(sort_cols).reset_index(drop=True)
    if original.shape != replay.shape or not original.loc[:, sort_cols + ["outcome_G3"]].equals(replay.loc[:, sort_cols + ["outcome_G3"]]):
        raise RuntimeError("Original Gate5 OOF replay keys differ")
    oof_replay_max_difference = float(np.max(np.abs(original.raw_probability_G3 - replay.raw_probability_G3)))
    if oof_replay_max_difference > 1e-12:
        raise RuntimeError(f"Original Gate5 OOF replay differs by {oof_replay_max_difference}")

    patient_oof = (
        repeated_oof.groupby(["model", "C", "sample_id", "outcome_G3"], as_index=False)
        .agg(raw_probability_G3=("raw_probability_G3", "mean"), prediction_repeats=("outer_split_id", "size"))
    )
    if len(patient_oof) != 1568 or patient_oof.prediction_repeats.min() != 20 or patient_oof.prediction_repeats.max() != 20:
        raise RuntimeError("Patient-mean OOF aggregation failed")
    patient_oof.to_csv(RESULTS / "wave79_patient_mean_oof_all_C.tsv", sep="\t", index=False)

    candidate_rows: list[dict[str, object]] = []
    for (model_name, c_value), group in patient_oof.groupby(["model", "C"]):
        auc, auprc, brier = metric_triplet(group.outcome_G3.to_numpy(), group.raw_probability_G3.to_numpy())
        candidate_rows.append(
            {"model": model_name, "C": float(c_value), "OOF_AUROC": auc, "OOF_AUPRC": auprc, "OOF_Brier": brier}
        )
    candidates = pd.DataFrame(candidate_rows)
    candidates = candidates.sort_values(
        ["model", "OOF_AUROC", "OOF_Brier", "OOF_AUPRC", "C"],
        ascending=[True, False, True, False, True],
    )
    candidates["rank_within_model"] = candidates.groupby("model").cumcount() + 1
    candidates.to_csv(RESULTS / "wave79_C_selection.tsv", sep="\t", index=False)
    selected_c = candidates.loc[candidates.rank_within_model.eq(1)].set_index("model").C.to_dict()
    if float(selected_c["Original_Model30"]) != 0.01:
        raise RuntimeError("Original Gate5 C=0.01 was not replayed")

    selected_oof_rows: list[pd.DataFrame] = []
    calibration: dict[str, dict[str, float]] = {}
    original_oof = pd.read_csv(PATHS["original_patient_oof"], sep="\t").sort_values("sample_id")
    for model_name in sorted(selected_c):
        group = patient_oof.loc[
            patient_oof.model.eq(model_name) & patient_oof.C.eq(float(selected_c[model_name]))
        ].sort_values("sample_id").copy()
        if model_name == "Original_Model30":
            max_raw = float(np.max(np.abs(group.raw_probability_G3.to_numpy() - original_oof.raw_probability_G3.to_numpy())))
            if max_raw > 1e-12:
                raise RuntimeError("Original patient-mean raw OOF replay differs")
            group["calibrated_probability_G3"] = original_oof.calibrated_probability_G3.to_numpy()
            intercept, slope, replay_cal = fit_platt(group.outcome_G3.to_numpy(), group.raw_probability_G3.to_numpy())
            if np.max(np.abs(replay_cal - group.calibrated_probability_G3)) > 1e-12:
                raise RuntimeError("Original OOF calibration replay differs")
        else:
            intercept, slope, calibrated = fit_platt(group.outcome_G3.to_numpy(), group.raw_probability_G3.to_numpy())
            group["calibrated_probability_G3"] = calibrated
        calibration[model_name] = {"intercept": intercept, "slope": slope, "selected_C": float(selected_c[model_name])}
        selected_oof_rows.append(group)
    selected_oof = pd.concat(selected_oof_rows, ignore_index=True)
    selected_oof.to_csv(RESULTS / "wave79_selected_patient_mean_oof_predictions.tsv", sep="\t", index=False)

    # Final external predictions.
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
        calibrated = apply_platt(calibration[model_name]["intercept"], calibration[model_name]["slope"], raw_probability)
        if model_name == "Original_Model30":
            external_raw_difference = float(np.max(np.abs(raw_probability - ext_meta.raw_probability_G3.to_numpy())))
            external_calibrated_difference = float(
                np.max(np.abs(calibrated - ext_meta.calibrated_probability_G3.to_numpy()))
            )
            if external_raw_difference > 1e-12 or external_calibrated_difference > 1e-12:
                raise RuntimeError("Original Gate6 external replay differs")
            if details["genes"] != original_genes:
                raise RuntimeError("Original final gene order differs")
            raw_probability = ext_meta.raw_probability_G3.to_numpy()
            calibrated = ext_meta.calibrated_probability_G3.to_numpy()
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

    # E2F/G2M two-score final model.
    score_scaler = StandardScaler().fit(dev_scores)
    score_model = LogisticRegression(
        C=float(selected_c["E2F_G2M_2score_Ridge"]), solver="lbfgs", max_iter=5000, random_state=SEED
    )
    score_model.fit(score_scaler.transform(dev_scores), y)
    score_raw = score_model.predict_proba(score_scaler.transform(ext_scores))[:, 1]
    score_cal = apply_platt(
        calibration["E2F_G2M_2score_Ridge"]["intercept"],
        calibration["E2F_G2M_2score_Ridge"]["slope"],
        score_raw,
    )
    external_rows.append(
        pd.DataFrame(
            {
                "model": "E2F_G2M_2score_Ridge",
                "sample_id": external_ids,
                "outcome_G3": y_external,
                "raw_probability_G3": score_raw,
                "calibrated_probability_G3": score_cal,
            }
        )
    )
    final_details["E2F_G2M_2score_Ridge"] = {
        "model": "E2F_G2M_2score_Ridge",
        "C": float(selected_c["E2F_G2M_2score_Ridge"]),
        "features": score_features,
        "ridge_intercept": float(score_model.intercept_[0]),
        "ridge_coefficients": score_model.coef_[0].astype(float).tolist(),
        "score_scaler_mean": score_scaler.mean_.astype(float).tolist(),
        "score_scaler_scale": score_scaler.scale_.astype(float).tolist(),
    }
    external_predictions = pd.concat(external_rows, ignore_index=True)
    external_predictions = external_predictions.sort_values(["model", "sample_id"]).reset_index(drop=True)
    external_predictions.to_csv(RESULTS / "wave79_external_predictions.tsv", sep="\t", index=False)
    pd.concat(final_feature_rows, ignore_index=True).to_csv(
        RESULTS / "wave79_final_selected_genes.tsv", sep="\t", index=False
    )
    (RESULTS / "wave79_final_model_details.json").write_text(
        json.dumps({"calibration": calibration, "models": final_details}, indent=2) + "\n", encoding="utf-8"
    )

    model_rows: list[dict[str, object]] = []
    for model_name, group in external_predictions.groupby("model"):
        auc, auprc, brier = metric_triplet(group.outcome_G3.to_numpy(), group.calibrated_probability_G3.to_numpy())
        model_rows.append({"model": model_name, "n": len(group), "G2_n": int((group.outcome_G3 == 0).sum()),
                           "G3_n": int((group.outcome_G3 == 1).sum()), "AUROC": auc, "AUPRC": auprc, "Brier": brier})
    external_metrics = pd.DataFrame(model_rows)

    # Shared external patient bootstrap.
    model_order = sorted(external_predictions.model.unique())
    prediction_matrix = external_predictions.pivot(index="sample_id", columns="model", values="calibrated_probability_G3").loc[external_ids]
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    g2 = np.flatnonzero(y_external == 0)
    g3 = np.flatnonzero(y_external == 1)
    bootstrap_rows: list[dict[str, object]] = []
    for b in range(1, 5001):
        sampled = np.concatenate([rng.choice(g2, len(g2), replace=True), rng.choice(g3, len(g3), replace=True)])
        yb = y_external[sampled]
        for model_name in model_order:
            auc, auprc, brier = metric_triplet(yb, prediction_matrix[model_name].to_numpy()[sampled])
            bootstrap_rows.append(
                {"iteration": b, "model": model_name, "AUROC": auc, "AUPRC": auprc, "Brier": brier}
            )
        if b == 1 or b % 500 == 0:
            pd.DataFrame([{"stage": "bootstrap", "complete": b, "total": 5000}]).to_csv(
                progress_path, sep="\t", index=False
            )
    bootstrap = pd.DataFrame(bootstrap_rows)
    bootstrap.to_csv(RESULTS / "wave79_external_model_bootstrap_5000.tsv.gz", sep="\t", index=False, compression="gzip")
    summary_rows: list[dict[str, object]] = []
    for row in external_metrics.itertuples(index=False):
        b = bootstrap.loc[bootstrap.model.eq(row.model)]
        auc_ci = percentile_interval(b.AUROC.to_numpy())
        auprc_ci = percentile_interval(b.AUPRC.to_numpy())
        brier_ci = percentile_interval(b.Brier.to_numpy())
        summary_rows.append(
            {**row._asdict(), "AUROC_ci_low": auc_ci[0], "AUROC_ci_high": auc_ci[1],
             "AUPRC_ci_low": auprc_ci[0], "AUPRC_ci_high": auprc_ci[1],
             "Brier_ci_low": brier_ci[0], "Brier_ci_high": brier_ci[1], "bootstraps": 5000}
        )
    model_summary = pd.DataFrame(summary_rows)
    model_summary.to_csv(RESULTS / "wave79_external_model_metrics.tsv", sep="\t", index=False)

    comparators = ["E2F_G2M_2score_Ridge", "CycleOnly_PCA5_Ridge", "NonCycle_PCA5_Ridge"]
    paired_rows: list[dict[str, object]] = []
    paired_boot_rows: list[dict[str, object]] = []
    reference = "Original_Model30"
    ref_b = bootstrap.loc[bootstrap.model.eq(reference)].set_index("iteration")
    ref_point = model_summary.set_index("model").loc[reference]
    for comparator in comparators:
        comp_b = bootstrap.loc[bootstrap.model.eq(comparator)].set_index("iteration")
        comp_point = model_summary.set_index("model").loc[comparator]
        delta_auc = ref_b.AUROC - comp_b.AUROC
        delta_auprc = ref_b.AUPRC - comp_b.AUPRC
        delta_brier = comp_b.Brier - ref_b.Brier
        paired_boot_rows.extend(
            {"iteration": int(iteration), "reference": reference, "comparator": comparator,
             "delta_AUROC": float(delta_auc.loc[iteration]), "delta_AUPRC": float(delta_auprc.loc[iteration]),
             "Brier_improvement": float(delta_brier.loc[iteration])}
            for iteration in delta_auc.index
        )
        auc_ci = percentile_interval(delta_auc.to_numpy())
        auprc_ci = percentile_interval(delta_auprc.to_numpy())
        brier_ci = percentile_interval(delta_brier.to_numpy())
        paired_rows.append(
            {"reference": reference, "comparator": comparator,
             "reference_AUROC": float(ref_point.AUROC), "comparator_AUROC": float(comp_point.AUROC),
             "delta_AUROC": float(ref_point.AUROC - comp_point.AUROC),
             "delta_AUROC_ci_low": auc_ci[0], "delta_AUROC_ci_high": auc_ci[1],
             "delta_AUROC_p_two_sided": bootstrap_two_sided_p(delta_auc.to_numpy()),
             "reference_AUPRC": float(ref_point.AUPRC), "comparator_AUPRC": float(comp_point.AUPRC),
             "delta_AUPRC": float(ref_point.AUPRC - comp_point.AUPRC),
             "delta_AUPRC_ci_low": auprc_ci[0], "delta_AUPRC_ci_high": auprc_ci[1],
             "delta_AUPRC_p_two_sided": bootstrap_two_sided_p(delta_auprc.to_numpy()),
             "reference_Brier": float(ref_point.Brier), "comparator_Brier": float(comp_point.Brier),
             "Brier_improvement": float(comp_point.Brier - ref_point.Brier),
             "Brier_improvement_ci_low": brier_ci[0], "Brier_improvement_ci_high": brier_ci[1],
             "Brier_improvement_p_two_sided": bootstrap_two_sided_p(delta_brier.to_numpy()),
             "bootstraps": 5000}
        )
    paired = pd.DataFrame(paired_rows)
    paired_boot = pd.DataFrame(paired_boot_rows)
    def bh(values: pd.Series) -> np.ndarray:
        p = values.to_numpy(float)
        order = np.argsort(p)
        ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        out = np.empty_like(ranked)
        out[order] = np.minimum(ranked, 1.0)
        return out
    paired["delta_AUROC_p_BH"] = bh(paired.delta_AUROC_p_two_sided)
    paired["delta_AUPRC_p_BH"] = bh(paired.delta_AUPRC_p_two_sided)
    paired["Brier_improvement_p_BH"] = bh(paired.Brier_improvement_p_two_sided)
    paired.to_csv(RESULTS / "wave79_external_paired_differences.tsv", sep="\t", index=False)
    paired_boot.to_csv(RESULTS / "wave79_external_paired_bootstrap_5000.tsv.gz", sep="\t", index=False, compression="gzip")

    # Descriptive development OOF metrics after development-only C selection.
    oof_metric_rows: list[dict[str, object]] = []
    for model_name, group in selected_oof.groupby("model"):
        auc, auprc, brier = metric_triplet(group.outcome_G3.to_numpy(), group.calibrated_probability_G3.to_numpy())
        oof_metric_rows.append(
            {"model": model_name, "selected_C": float(selected_c[model_name]), "n": len(group),
             "patient_mean_OOF_AUROC": auc, "patient_mean_OOF_AUPRC": auprc, "patient_mean_OOF_Brier": brier,
             "analysis_role": "development_selected_C_descriptive"}
        )
    pd.DataFrame(oof_metric_rows).to_csv(RESULTS / "wave79_development_OOF_metrics.tsv", sep="\t", index=False)

    pair_index = paired.set_index("comparator")
    noncycle_metric = model_summary.set_index("model").loc["NonCycle_PCA5_Ridge"]
    cycle_comparators = ["E2F_G2M_2score_Ridge", "CycleOnly_PCA5_Ridge"]
    auc_both_positive = all(pair_index.loc[c].delta_AUROC_ci_low > 0 for c in cycle_comparators)
    brier_both_positive = all(pair_index.loc[c].Brier_improvement_ci_low > 0 for c in cycle_comparators)
    any_cycle_superior = any(pair_index.loc[c].delta_AUROC_ci_high < 0 for c in cycle_comparators)
    both_auc_include_zero = all(
        pair_index.loc[c].delta_AUROC_ci_low <= 0 <= pair_index.loc[c].delta_AUROC_ci_high
        for c in cycle_comparators
    )
    noncycle_excludes_half = bool(noncycle_metric.AUROC_ci_low > 0.5)
    noncycle_includes_half = bool(noncycle_metric.AUROC_ci_low <= 0.5 <= noncycle_metric.AUROC_ci_high)
    if auc_both_positive and brier_both_positive and noncycle_excludes_half:
        decision = "NONCYCLE_INCREMENT_DEMONSTRATED"
    elif auc_both_positive:
        decision = "DISCRIMINATION_INCREMENT_ONLY"
    elif any_cycle_superior:
        decision = "CYCLE_BASELINE_SUPERIOR"
    elif both_auc_include_zero and noncycle_includes_half:
        decision = "NO_DEMONSTRATED_INCREMENT"
    else:
        decision = "MIXED"

    decision_record = {
        "status": "WAVE79_COMPLETE_POST_EXTERNAL_CELL_CYCLE_ABLATION",
        "decision": decision,
        "main_figure_eligible": decision == "NONCYCLE_INCREMENT_DEMONSTRATED",
        "conditional_main_figure": decision == "DISCRIMINATION_INCREMENT_ONLY",
        "original_model_AUROC": float(model_summary.set_index("model").loc["Original_Model30"].AUROC),
        "E2F_G2M_2score_AUROC": float(model_summary.set_index("model").loc["E2F_G2M_2score_Ridge"].AUROC),
        "CycleOnly_AUROC": float(model_summary.set_index("model").loc["CycleOnly_PCA5_Ridge"].AUROC),
        "NonCycle_AUROC": float(noncycle_metric.AUROC),
        "NonCycle_AUROC_CI": [float(noncycle_metric.AUROC_ci_low), float(noncycle_metric.AUROC_ci_high)],
        "selected_C": {key: float(value) for key, value in selected_c.items()},
        "original_OOF_replay_max_abs_difference": oof_replay_max_difference,
        "original_external_raw_replay_max_abs_difference": external_raw_difference,
        "original_external_calibrated_replay_max_abs_difference": external_calibrated_difference,
        "external_bootstraps": 5000,
        "claim_limit": "Post-external ablation audit; non-significant differences do not establish equivalence or cell-cycle sufficiency.",
    }
    (RESULTS / "wave79_decision_gate.json").write_text(json.dumps(decision_record, indent=2) + "\n", encoding="utf-8")

    fallacies = pd.DataFrame(
        [
            ("Simpson's paradox", "NOTE", "Primary external estimates are cohort-wide; center-stratified development claims are not made."),
            ("Ecological fallacy", "PASS", "Every prediction and bootstrap unit is an individual patient."),
            ("Berkson's paradox", "CAUTION", "Both retrospective public cohorts are selected profiled tumors and may not represent all conventional central chondrosarcoma."),
            ("Collider bias", "NOTE", "No post-external clinical covariate adjustment or outcome-conditioned sample filtering is used."),
            ("Base rate neglect", "CAUTION", "AUROC is accompanied by AUPRC, Brier score, and explicit G3 prevalence; transport to other prevalences is not assumed."),
            ("Regression to the mean", "PASS", "No extreme-value pre/post comparison is used."),
            ("Survivorship bias", "CAUTION", "Only tumors with released expression data are represented."),
            ("Look-elsewhere effect", "CAUTION", "Four prespecified models and three paired comparisons are fully reported with finite-family BH correction."),
            ("Garden of forking paths", "CAUTION", "This is a post-external audit; rules were frozen before ablation fitting but after the original external result was known."),
            ("Correlation is not causation", "CAUTION", "Predictive ablation cannot establish that cell-cycle activity causally drives grade."),
            ("Reverse causality", "CAUTION", "Cross-sectional tumor expression cannot determine whether cell-cycle activity precedes or follows grade progression."),
        ],
        columns=["fallacy", "severity", "detail"],
    )
    fallacies.to_csv(RESULTS / "wave79_fallacy_scan_11_of_11.tsv", sep="\t", index=False)

    environment = {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "sklearn": sklearn.__version__,
        "model_seed": SEED,
        "bootstrap_seed": BOOTSTRAP_SEED,
        "command": "python3 scripts/wave79/01_run_cell_cycle_ablation.py",
    }
    (RESULTS / "wave79_environment.json").write_text(json.dumps(environment, indent=2) + "\n", encoding="utf-8")
    (RESULTS / "wave79_status.txt").write_text(
        f"WAVE79_COMPLETE\t{decision}\t"
        f"{'MAIN_FIGURE_ELIGIBLE' if decision == 'NONCYCLE_INCREMENT_DEMONSTRATED' else 'SUPPLEMENT_ONLY'}\n",
        encoding="utf-8",
    )
    pd.DataFrame([{"stage": "complete", "complete": 1, "total": 1}]).to_csv(progress_path, sep="\t", index=False)

    output_files = sorted(path for path in RESULTS.iterdir() if path.is_file() and path.name != "wave79_output_manifest.tsv")
    manifest = pd.DataFrame(
        [{"file": path.name, "bytes": path.stat().st_size, "sha256": sha256_file(path)} for path in output_files]
    )
    manifest.to_csv(RESULTS / "wave79_output_manifest.tsv", sep="\t", index=False)
    print("WAVE79_COMPLETE")
    print(f"Decision: {decision}")
    print(model_summary.loc[:, ["model", "AUROC", "AUROC_ci_low", "AUROC_ci_high", "AUPRC", "Brier"]].to_string(index=False))


if __name__ == "__main__":
    main()
