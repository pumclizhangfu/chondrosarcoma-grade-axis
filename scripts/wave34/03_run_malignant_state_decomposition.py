#!/usr/bin/env python3
"""Wave34 patient-level P7-state abundance and within-state decomposition.

Implements config/wave34_malignant_state_decomposition_lock.tsv.  All
inferential summaries use patients, never cells, as biological replicates.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import platform
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from anndata._io.specs.registry import IOSpec, _REGISTRY
from scipy import sparse


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results" / "wave34_state_decomposition"
H5AD = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate3_programs_final.h5ad"
MODEL = ROOT / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_gene_parameters.tsv"
GATE7_SCORE = ROOT / "results" / "gate7" / "gate7_patient_malignant_pseudobulk_scores.tsv"
LOCK = ROOT / "config" / "wave34_malignant_state_decomposition_lock.tsv"

CORE12 = [
    "ASPM",
    "CCNA2",
    "CDCA8",
    "CENPE",
    "CENPF",
    "CKAP2L",
    "DEPDC1",
    "KIF20A",
    "NUSAP1",
    "PLK1",
    "SGO1",
    "TOP2A",
]
N_DRAWS = 200
BASE_SEED = 20260820
CELL_CAP = 1000
MIN_STATE_CELLS = 20


# The frozen H5AD was written by anndata>=0.11, which encodes Python None as
# IOSpec("null", "0.1.0").  anndata 0.10.x cannot read that metadata-only
# scalar. Registering its exact semantic value leaves the expression object
# unchanged and makes clean replay possible in both runtime generations.
@_REGISTRY.register_read(h5py.Dataset, IOSpec("null", "0.1.0"))
def read_h5ad_null_scalar(_elem, *, _reader):
    return None


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def dense_sum(matrix, indices: np.ndarray) -> np.ndarray:
    value = matrix[indices].sum(axis=0)
    return np.asarray(value).ravel().astype(float)


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.10g")


def pseudobulk(
    counts,
    total_counts: np.ndarray,
    patient: np.ndarray,
    patients: list[str],
    selected: dict[str, np.ndarray] | None = None,
    keep_mask: np.ndarray | None = None,
    minimum_cells: int = 1,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    profiles = []
    metadata = []
    for name in patients:
        indices = np.flatnonzero(patient == name) if selected is None else selected[name]
        if keep_mask is not None:
            indices = indices[keep_mask[indices]]
        eligible = len(indices) >= minimum_cells
        if eligible:
            library = float(total_counts[indices].sum())
            if library <= 0:
                raise RuntimeError(f"Nonpositive pseudobulk library: {name}")
            summed = dense_sum(counts, indices)
            profile = np.log2(summed / library * 1e6 + 1.0)
        else:
            library = np.nan
            profile = np.full(counts.shape[1], np.nan)
        profiles.append(profile)
        metadata.append(
            {
                "patient_id": name,
                "n_cells": len(indices),
                "eligible": eligible,
                "library_size": library,
            }
        )
    return pd.DataFrame(profiles, index=patients), pd.DataFrame(metadata)


def derive_reference(profile: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    values = profile.to_numpy(dtype=float)
    means = np.nanmean(values, axis=0)
    scales = np.nanstd(values, axis=0, ddof=0)
    zero = (~np.isfinite(scales)) | (scales == 0)
    safe = scales.copy()
    safe[zero] = 1.0
    return means, safe, zero


def apply_score(profile: pd.DataFrame, means: np.ndarray, scales: np.ndarray, zero: np.ndarray, weights: np.ndarray) -> np.ndarray:
    z = (profile.to_numpy(dtype=float) - means) / scales
    z[:, zero] = 0.0
    return np.asarray(z @ weights / np.sum(np.abs(weights)), dtype=float)


def exact_high_low(values: pd.Series, grades: pd.Series) -> tuple[float, float, int]:
    keep = grades.isin(["low", "high"]) & values.notna()
    x = values.loc[keep].to_numpy(dtype=float)
    g = grades.loc[keep].to_numpy(dtype=str)
    n_high = int(np.sum(g == "high"))
    observed = float(np.mean(x[g == "high"]) - np.mean(x[g == "low"]))
    null = []
    for combo in itertools.combinations(range(len(x)), n_high):
        high = np.zeros(len(x), dtype=bool)
        high[list(combo)] = True
        null.append(float(np.mean(x[high]) - np.mean(x[~high])))
    null_array = np.asarray(null)
    pvalue = float(np.mean(np.abs(null_array) >= abs(observed) - 1e-12))
    return observed, pvalue, len(null)


def profile_long(profile: pd.DataFrame, meta: pd.DataFrame, genes: list[str], state: str, grades: pd.Series) -> pd.DataFrame:
    out = profile.copy()
    out.columns = genes
    out.index.name = "patient_id"
    out = out.reset_index().melt(id_vars="patient_id", var_name="gene", value_name="log2_cpm")
    out["state"] = state
    out["grade"] = out["patient_id"].map(grades)
    out = out.merge(meta[["patient_id", "n_cells", "eligible", "library_size"]], on="patient_id", how="left", validate="many_to_one")
    return out


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    input_paths = [H5AD, MODEL, GATE7_SCORE, LOCK]
    fingerprints = pd.DataFrame(
        [
            {"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in input_paths
        ]
    )
    write_tsv(fingerprints, RESULTS / "wave34_state_input_fingerprints.tsv")

    model = pd.read_csv(MODEL, sep="\t")
    genes = model["gene_symbol"].astype(str).tolist()
    weights_model30 = model["calibrated_standardized_logit_coefficient"].to_numpy(dtype=float)
    if len(genes) != 30 or len(set(genes)) != 30:
        raise RuntimeError("Frozen model30 is not exactly 30 unique genes")
    if not set(CORE12).issubset(genes):
        raise RuntimeError("core12 is not a subset of the frozen model30")
    core_index = np.asarray([genes.index(gene) for gene in CORE12], dtype=int)

    adata = ad.read_h5ad(H5AD, backed="r")
    obs = adata.obs.copy()
    mask = obs["strict_conventional_central"].astype(bool).to_numpy() & obs["primary_malignant"].astype(bool).to_numpy()
    sub = adata[mask, genes].to_memory()
    sub_obs = obs.loc[mask].copy()
    adata.file.close()
    counts = sub.layers["counts"]
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(np.asarray(counts))
    counts = counts.tocsr()
    if counts.shape != (10108, 30):
        raise RuntimeError(f"Unexpected malignant signature matrix dimensions: {counts.shape}")
    if np.any(counts.data < 0) or not np.allclose(counts.data, np.round(counts.data)):
        raise RuntimeError("layers[counts] is not nonnegative integer expression")

    patient = sub_obs["patient_id"].astype(str).to_numpy()
    total_counts = pd.to_numeric(sub_obs["total_counts"], errors="raise").to_numpy(dtype=float)
    p7_high = sub_obs["cnmf_P7_high_usage"].astype(bool).to_numpy()
    grade_order = {"low": 0, "intermediate": 1, "high": 2}
    patient_meta = (
        sub_obs[["patient_id", "grade_canonical"]]
        .drop_duplicates()
        .assign(_order=lambda frame: frame["grade_canonical"].astype(str).map(grade_order))
        .sort_values(["_order", "patient_id"])
    )
    patients = patient_meta["patient_id"].astype(str).tolist()
    grades = patient_meta.set_index(patient_meta["patient_id"].astype(str))["grade_canonical"].astype(str).reindex(patients)
    if len(patients) != 6:
        raise RuntimeError("State decomposition did not retain exactly six patients")

    count_rows = []
    for name in patients:
        idx = np.flatnonzero(patient == name)
        n_high = int(p7_high[idx].sum())
        count_rows.append(
            {
                "patient_id": name,
                "grade": grades.loc[name],
                "n_primary_malignant": len(idx),
                "n_p7_high": n_high,
                "n_p7_non_high": len(idx) - n_high,
                "p7_high_fraction": n_high / len(idx),
                "p7_high_pseudobulk_eligible_20": n_high >= MIN_STATE_CELLS,
            }
        )
    state_counts = pd.DataFrame(count_rows)
    write_tsv(state_counts, RESULTS / "wave34_state_patient_counts.tsv")

    all_profile, all_meta = pseudobulk(counts, total_counts, patient, patients)
    all_profile.columns = genes
    non_profile, non_meta = pseudobulk(
        counts,
        total_counts,
        patient,
        patients,
        keep_mask=~p7_high,
    )
    non_profile.columns = genes
    high_profile, high_meta = pseudobulk(
        counts,
        total_counts,
        patient,
        patients,
        keep_mask=p7_high,
        minimum_cells=MIN_STATE_CELLS,
    )
    high_profile.columns = genes

    all_means, all_scales, all_zero = derive_reference(all_profile)
    normalization = pd.DataFrame(
        {
            "gene": genes,
            "all_malignant_mean_log2cpm": all_means,
            "all_malignant_population_sd": all_scales,
            "zero_variance": all_zero,
        }
    )
    write_tsv(normalization, RESULTS / "wave34_state_score_normalization.tsv")

    signatures = {
        "model30": (np.arange(30, dtype=int), weights_model30),
        "core12_post_external": (core_index, np.ones(len(core_index), dtype=float)),
    }
    score_rows = []
    effect_rows = []
    state_profiles = [
        ("all_malignant", all_profile, all_meta),
        ("p7_non_high", non_profile, non_meta),
        ("p7_high", high_profile, high_meta),
    ]
    score_lookup: dict[tuple[str, str], pd.Series] = {}
    for signature, (indices, weights) in signatures.items():
        for state, profile, meta in state_profiles:
            score = apply_score(
                profile.iloc[:, indices],
                all_means[indices],
                all_scales[indices],
                all_zero[indices],
                weights,
            )
            series = pd.Series(score, index=patients, dtype=float)
            series.loc[~meta.set_index("patient_id").loc[patients, "eligible"].to_numpy(dtype=bool)] = np.nan
            score_lookup[(signature, state)] = series
            for name in patients:
                meta_row = meta.set_index("patient_id").loc[name]
                score_rows.append(
                    {
                        "signature": signature,
                        "state": state,
                        "patient_id": name,
                        "grade": grades.loc[name],
                        "n_cells": int(meta_row["n_cells"]),
                        "eligible": bool(meta_row["eligible"]),
                        "score": series.loc[name],
                    }
                )
        all_effect, all_p, all_perm = exact_high_low(score_lookup[(signature, "all_malignant")], grades)
        non_effect, non_p, non_perm = exact_high_low(score_lookup[(signature, "p7_non_high")], grades)
        attenuation = (all_effect - non_effect) / abs(all_effect) if all_effect != 0 else np.nan
        effect_rows.extend(
            [
                {
                    "signature": signature,
                    "state": "all_malignant",
                    "high_minus_low_effect": all_effect,
                    "exact_two_sided_p": all_p,
                    "permutations": all_perm,
                    "attenuation_after_p7_high_removal": np.nan,
                },
                {
                    "signature": signature,
                    "state": "p7_non_high",
                    "high_minus_low_effect": non_effect,
                    "exact_two_sided_p": non_p,
                    "permutations": non_perm,
                    "attenuation_after_p7_high_removal": attenuation,
                },
            ]
        )
    patient_scores = pd.DataFrame(score_rows)
    effects = pd.DataFrame(effect_rows)
    write_tsv(patient_scores, RESULTS / "wave34_state_patient_scores.tsv")
    write_tsv(effects, RESULTS / "wave34_state_grade_effects.tsv")

    profile_table = pd.concat(
        [
            profile_long(all_profile, all_meta, genes, "all_malignant", grades),
            profile_long(non_profile, non_meta, genes, "p7_non_high", grades),
            profile_long(high_profile, high_meta, genes, "p7_high", grades),
        ],
        ignore_index=True,
    )
    write_tsv(profile_table, RESULTS / "wave34_state_pseudobulk_log2cpm_long.tsv")

    abundance_series = state_counts.set_index("patient_id")["p7_high_fraction"].reindex(patients)
    abundance_effect, abundance_p, abundance_perm = exact_high_low(abundance_series, grades)
    abundance = pd.DataFrame(
        [
            {
                "endpoint": "p7_high_fraction",
                "high_minus_low_effect": abundance_effect,
                "exact_two_sided_p": abundance_p,
                "permutations": abundance_perm,
                "n_low_high_patients": 5,
            }
        ]
    )
    write_tsv(abundance, RESULTS / "wave34_state_abundance_effect.tsv")

    patient_indices = {name: np.flatnonzero(patient == name) for name in patients}
    draw_rows = []
    for draw in range(N_DRAWS):
        rng = np.random.default_rng(BASE_SEED + draw)
        selected = {
            name: np.sort(rng.choice(indices, size=min(CELL_CAP, len(indices)), replace=False))
            for name, indices in patient_indices.items()
        }
        draw_all, _ = pseudobulk(counts, total_counts, patient, patients, selected=selected)
        draw_non, _ = pseudobulk(counts, total_counts, patient, patients, selected=selected, keep_mask=~p7_high)
        draw_all.columns = genes
        draw_non.columns = genes
        draw_means, draw_scales, draw_zero = derive_reference(draw_all)
        for signature, (indices, weights) in signatures.items():
            all_score = pd.Series(
                apply_score(
                    draw_all.iloc[:, indices],
                    draw_means[indices],
                    draw_scales[indices],
                    draw_zero[indices],
                    weights,
                ),
                index=patients,
            )
            non_score = pd.Series(
                apply_score(
                    draw_non.iloc[:, indices],
                    draw_means[indices],
                    draw_scales[indices],
                    draw_zero[indices],
                    weights,
                ),
                index=patients,
            )
            all_effect, _, _ = exact_high_low(all_score, grades)
            non_effect, _, _ = exact_high_low(non_score, grades)
            attenuation = (all_effect - non_effect) / abs(all_effect) if all_effect != 0 else np.nan
            draw_rows.append(
                {
                    "draw": draw + 1,
                    "seed": BASE_SEED + draw,
                    "cell_cap": CELL_CAP,
                    "signature": signature,
                    "all_malignant_high_minus_low": all_effect,
                    "p7_non_high_high_minus_low": non_effect,
                    "attenuation_after_p7_high_removal": attenuation,
                    "non_high_smaller_than_all": non_effect < all_effect,
                    "non_high_effect_positive": non_effect > 0,
                }
            )
    draws = pd.DataFrame(draw_rows)
    write_tsv(draws, RESULTS / "wave34_state_patient_balanced_draws.tsv")

    decision_rows = []
    for signature in signatures:
        signature_draws = draws.loc[draws["signature"].eq(signature)]
        primary_all = effects.loc[(effects["signature"].eq(signature)) & effects["state"].eq("all_malignant"), "high_minus_low_effect"].iloc[0]
        primary_non = effects.loc[(effects["signature"].eq(signature)) & effects["state"].eq("p7_non_high"), "high_minus_low_effect"].iloc[0]
        decision_rows.append(
            {
                "signature": signature,
                "primary_all_effect": primary_all,
                "primary_non_high_effect": primary_non,
                "primary_attenuation": (primary_all - primary_non) / abs(primary_all) if primary_all != 0 else np.nan,
                "median_draw_attenuation": float(signature_draws["attenuation_after_p7_high_removal"].median()),
                "fraction_draws_non_high_smaller": float(signature_draws["non_high_smaller_than_all"].mean()),
                "fraction_draws_non_high_positive": float(signature_draws["non_high_effect_positive"].mean()),
            }
        )
    decisions = pd.DataFrame(decision_rows)
    composition_dominant = bool(
        decisions["primary_all_effect"].gt(0).all()
        and decisions["median_draw_attenuation"].ge(0.20).all()
        and decisions["fraction_draws_non_high_smaller"].ge(0.80).all()
    )
    within_retained = bool(
        decisions["primary_non_high_effect"].gt(0).all()
        and decisions["fraction_draws_non_high_positive"].ge(0.80).all()
    )
    if composition_dominant and within_retained:
        decision = "MIXED_COMPOSITION_AND_WITHIN_STATE"
    elif composition_dominant:
        decision = "COMPOSITION_DOMINANT"
    elif within_retained:
        decision = "WITHIN_STATE_RETAINED"
    else:
        decision = "INCONCLUSIVE_SMALL_N"
    decisions["composition_dominant_criterion"] = composition_dominant
    decisions["within_state_retained_criterion"] = within_retained
    decisions["overall_decision"] = decision
    write_tsv(decisions, RESULTS / "wave34_state_decision_metrics.tsv")

    published_gate7 = pd.read_csv(GATE7_SCORE, sep="\t").set_index("patient_id").loc[patients]
    replay_error = float(
        np.max(
            np.abs(
                score_lookup[("model30", "all_malignant")].to_numpy(dtype=float)
                - published_gate7["score"].to_numpy(dtype=float)
            )
        )
    )
    if replay_error > 1e-12:
        raise RuntimeError(f"Gate7 model30 score replay failed: {replay_error}")

    summary = pd.DataFrame(
        [
            {
                "status": "COMPLETE_POST_EXTERNAL_EXPLANATORY",
                "overall_decision": decision,
                "composition_dominant_criterion": composition_dominant,
                "within_state_retained_criterion": within_retained,
                "p7_high_fraction_high_minus_low": abundance_effect,
                "p7_high_fraction_exact_p": abundance_p,
                "p7_high_evaluable_patients_20_cells": int(state_counts["p7_high_pseudobulk_eligible_20"].sum()),
                "gate7_model30_replay_max_abs_error": replay_error,
                "interpretation": "Exploratory six-patient decomposition; no causal mediation claim",
            }
        ]
    )
    write_tsv(summary, RESULTS / "wave34_state_gate_summary.tsv")
    (RESULTS / "wave34_state_status.txt").write_text(decision + "\n")

    environment = {
        "python": platform.python_version(),
        "anndata": version("anndata"),
        "numpy": version("numpy"),
        "pandas": version("pandas"),
        "scipy": version("scipy"),
        "script": str(Path(__file__).relative_to(ROOT)),
        "chronology": "POST_EXTERNAL_EXPLANATORY_WAVE34",
    }
    (RESULTS / "wave34_state_environment.json").write_text(
        json.dumps(environment, indent=2, sort_keys=True) + "\n"
    )

    print(state_counts.to_string(index=False))
    print(effects.to_string(index=False))
    print(decisions.to_string(index=False))
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
