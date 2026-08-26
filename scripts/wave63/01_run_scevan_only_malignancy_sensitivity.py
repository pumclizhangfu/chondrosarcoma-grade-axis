#!/usr/bin/env python3
"""Wave63 SCEVAN-tumor-only malignant-set sensitivity.

All inference is patient-level.  The analysis reuses frozen model30, core12,
P7-top30 and P7-high definitions and never modifies the source AnnData object.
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
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "wave63_scevan_only_sensitivity"
H5AD = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate3_programs_final.h5ad"
MODEL = ROOT / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_gene_parameters.tsv"
PROGRAMS = ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv"
GATE7 = ROOT / "results" / "gate7" / "gate7_patient_malignant_pseudobulk_scores.tsv"
LOCK = ROOT / "config" / "wave63_scevan_only_malignancy_sensitivity_lock.tsv"

CORE12 = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]


@_REGISTRY.register_read(h5py.Dataset, IOSpec("null", "0.1.0"))
def read_h5ad_null_scalar(_elem, *, _reader):
    """Compatibility reader for h5ad files written by anndata >=0.11."""
    return None


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.10g")


def dense_sum(matrix, indices: np.ndarray) -> np.ndarray:
    return np.asarray(matrix[indices].sum(axis=0)).ravel().astype(float)


def pseudobulk(counts, total_counts: np.ndarray, patient: np.ndarray, patients: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    profiles, metadata = [], []
    for name in patients:
        indices = np.flatnonzero(patient == name)
        if len(indices) == 0:
            raise RuntimeError(f"No cells for patient {name}")
        library = float(total_counts[indices].sum())
        if library <= 0:
            raise RuntimeError(f"Nonpositive library for patient {name}")
        profile = np.log2(dense_sum(counts, indices) / library * 1e6 + 1.0)
        profiles.append(profile)
        metadata.append({"patient_id": name, "n_cells": len(indices), "library_size": library})
    return pd.DataFrame(profiles, index=patients), pd.DataFrame(metadata)


def reference(profile: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    values = profile.to_numpy(dtype=float)
    means = values.mean(axis=0)
    scales = values.std(axis=0, ddof=0)
    zero = (~np.isfinite(scales)) | (scales == 0)
    safe = scales.copy()
    safe[zero] = 1.0
    return means, safe, zero


def score(profile: pd.DataFrame, means: np.ndarray, scales: np.ndarray, zero: np.ndarray, indices: np.ndarray, weights: np.ndarray) -> np.ndarray:
    z = (profile.iloc[:, indices].to_numpy(dtype=float) - means[indices]) / scales[indices]
    z[:, zero[indices]] = 0.0
    return np.asarray(z @ weights / np.sum(np.abs(weights)), dtype=float)


def exact_high_low(values: pd.Series, grades: pd.Series) -> tuple[float, float, int]:
    keep = grades.isin(["low", "high"]) & values.notna()
    x = values.loc[keep].to_numpy(dtype=float)
    g = grades.loc[keep].to_numpy(dtype=str)
    n_high = int(np.sum(g == "high"))
    observed = float(x[g == "high"].mean() - x[g == "low"].mean())
    null = []
    for combo in itertools.combinations(range(len(x)), n_high):
        high = np.zeros(len(x), dtype=bool)
        high[list(combo)] = True
        null.append(float(x[high].mean() - x[~high].mean()))
    null = np.asarray(null)
    pvalue = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
    return observed, pvalue, len(null)


def exact_ordinal(values: pd.Series, grades: pd.Series) -> tuple[float, float, int]:
    grade_code = grades.map({"low": 1.0, "intermediate": 2.0, "high": 3.0}).to_numpy(dtype=float)
    x = values.to_numpy(dtype=float)
    observed = float(spearmanr(x, grade_code).statistic)
    unique = sorted(set(itertools.permutations(grade_code.tolist())))
    null = np.asarray([spearmanr(x, np.asarray(labels)).statistic for labels in unique], dtype=float)
    pvalue = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
    return observed, pvalue, len(unique)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    inputs = [H5AD, MODEL, PROGRAMS, GATE7, LOCK]
    write_tsv(
        pd.DataFrame([
            {"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in inputs
        ]),
        OUT / "wave63_scevan_input_fingerprints.tsv",
    )

    model = pd.read_csv(MODEL, sep="\t")
    model_genes = model["gene_symbol"].astype(str).tolist()
    model_weights = model["calibrated_standardized_logit_coefficient"].to_numpy(dtype=float)
    if len(model_genes) != 30 or len(set(model_genes)) != 30:
        raise RuntimeError("Frozen model30 is not 30 unique genes")

    programs = pd.read_csv(PROGRAMS, sep="\t")
    p7_top30 = (
        programs.loc[programs["program"].eq("P7") & programs["rank"].between(1, 30)]
        .sort_values("rank")["gene"].astype(str).tolist()
    )
    if len(p7_top30) != 30 or len(set(p7_top30)) != 30:
        raise RuntimeError("Frozen P7 top30 is not 30 unique genes")

    union_genes = list(dict.fromkeys(model_genes + p7_top30))
    adata = ad.read_h5ad(H5AD, backed="r")
    obs = adata.obs.copy()
    missing = sorted(set(union_genes) - set(adata.var_names.astype(str)))
    if missing:
        raise RuntimeError(f"Missing frozen genes: {missing}")

    strict = obs["strict_conventional_central"].astype(bool).to_numpy()
    masks = {
        "primary_lineage_or_cycling": strict & obs["primary_malignant"].astype(bool).to_numpy(),
        "scevan_tumor_only": strict & obs["sensitivity_malignant_scevan"].astype(bool).to_numpy(),
    }
    if np.any(masks["primary_lineage_or_cycling"] & ~masks["scevan_tumor_only"]):
        raise RuntimeError("Primary malignant set is not a subset of the SCEVAN-only set")

    grade_order = {"low": 0, "intermediate": 1, "high": 2}
    primary_meta = (
        obs.loc[masks["primary_lineage_or_cycling"], ["patient_id", "grade_canonical"]]
        .drop_duplicates()
        .assign(_order=lambda frame: frame["grade_canonical"].astype(str).map(grade_order))
        .sort_values(["_order", "patient_id"])
    )
    patients = primary_meta["patient_id"].astype(str).tolist()
    grades = primary_meta.set_index(primary_meta["patient_id"].astype(str))["grade_canonical"].astype(str).reindex(patients)
    if len(patients) != 6:
        raise RuntimeError(f"Expected six strict patients, found {len(patients)}")

    profiles, metadata = {}, {}
    definition_obs = {}
    for definition, mask in masks.items():
        sub = adata[mask, union_genes].to_memory()
        sub_obs = obs.loc[mask].copy()
        counts = sub.layers["counts"]
        if not sparse.issparse(counts):
            counts = sparse.csr_matrix(np.asarray(counts))
        counts = counts.tocsr()
        if np.any(counts.data < 0) or not np.allclose(counts.data, np.round(counts.data)):
            raise RuntimeError(f"Invalid integer counts for {definition}")
        patient = sub_obs["patient_id"].astype(str).to_numpy()
        total_counts = pd.to_numeric(sub_obs["total_counts"], errors="raise").to_numpy(dtype=float)
        profile, meta = pseudobulk(counts, total_counts, patient, patients)
        profile.columns = union_genes
        profiles[definition], metadata[definition], definition_obs[definition] = profile, meta, sub_obs
    adata.file.close()

    primary_profile = profiles["primary_lineage_or_cycling"]
    means, scales, zero = reference(primary_profile)
    write_tsv(
        pd.DataFrame({"gene": union_genes, "primary_mean_log2cpm": means, "primary_population_sd": scales, "zero_variance": zero}),
        OUT / "wave63_scevan_primary_reference.tsv",
    )

    signatures = {
        "model30": (np.asarray([union_genes.index(g) for g in model_genes]), model_weights),
        "core12_post_external": (np.asarray([union_genes.index(g) for g in CORE12]), np.ones(len(CORE12))),
        "P7_top30": (np.asarray([union_genes.index(g) for g in p7_top30]), np.ones(len(p7_top30))),
    }

    score_rows, effect_rows, delta_rows = [], [], []
    score_lookup = {}
    for signature, (indices, weights) in signatures.items():
        for definition in masks:
            values = pd.Series(score(profiles[definition], means, scales, zero, indices, weights), index=patients)
            score_lookup[(signature, definition)] = values
            meta = metadata[definition].set_index("patient_id")
            for patient in patients:
                score_rows.append({
                    "signature": signature,
                    "definition": definition,
                    "patient_id": patient,
                    "grade": grades.loc[patient],
                    "n_cells": int(meta.loc[patient, "n_cells"]),
                    "library_size": float(meta.loc[patient, "library_size"]),
                    "score": float(values.loc[patient]),
                })
            high_low, high_low_p, n_perm = exact_high_low(values, grades)
            rho, rho_p, n_ordinal = exact_ordinal(values, grades)
            effect_rows.append({
                "signature": signature,
                "definition": definition,
                "high_minus_low_effect": high_low,
                "exact_two_sided_p": high_low_p,
                "high_low_permutations": n_perm,
                "ordinal_spearman_rho": rho,
                "ordinal_exact_two_sided_p": rho_p,
                "ordinal_permutations": n_ordinal,
            })
        primary_values = score_lookup[(signature, "primary_lineage_or_cycling")]
        sensitivity_values = score_lookup[(signature, "scevan_tumor_only")]
        for patient in patients:
            delta_rows.append({
                "signature": signature,
                "patient_id": patient,
                "grade": grades.loc[patient],
                "primary_score": float(primary_values.loc[patient]),
                "scevan_only_score": float(sensitivity_values.loc[patient]),
                "scevan_minus_primary": float(sensitivity_values.loc[patient] - primary_values.loc[patient]),
            })

    patient_scores = pd.DataFrame(score_rows)
    effects = pd.DataFrame(effect_rows)
    paired_deltas = pd.DataFrame(delta_rows)
    write_tsv(patient_scores, OUT / "wave63_scevan_patient_scores.tsv")
    write_tsv(effects, OUT / "wave63_scevan_grade_effects.tsv")
    write_tsv(paired_deltas, OUT / "wave63_scevan_paired_definition_deltas.tsv")

    count_rows, composition_rows, usage_rows = [], [], []
    for definition, sub_obs in definition_obs.items():
        for patient in patients:
            frame = sub_obs.loc[sub_obs["patient_id"].astype(str).eq(patient)]
            p7 = pd.to_numeric(frame["cnmf_P7_usage"], errors="coerce")
            if p7.isna().any():
                raise RuntimeError(f"Missing P7 usage in {definition}, {patient}")
            count_rows.append({
                "definition": definition,
                "patient_id": patient,
                "grade": grades.loc[patient],
                "n_cells": len(frame),
                "n_p7_high": int(frame["cnmf_P7_high_usage"].astype(bool).sum()),
                "p7_high_fraction": float(frame["cnmf_P7_high_usage"].astype(bool).mean()),
                "mean_p7_usage": float(p7.mean()),
                "median_p7_usage": float(p7.median()),
            })
            for cell_type, group in frame.groupby("cell_type_broad", observed=True):
                composition_rows.append({
                    "definition": definition,
                    "patient_id": patient,
                    "grade": grades.loc[patient],
                    "cell_type_broad": str(cell_type),
                    "n_cells": len(group),
                    "fraction_within_patient_definition": len(group) / len(frame),
                })

    counts = pd.DataFrame(count_rows)
    composition = pd.DataFrame(composition_rows)
    write_tsv(counts, OUT / "wave63_scevan_patient_counts_and_p7.tsv")
    write_tsv(composition, OUT / "wave63_scevan_celltype_composition.tsv")

    for endpoint in ["p7_high_fraction", "mean_p7_usage"]:
        for definition in masks:
            values = counts.loc[counts["definition"].eq(definition)].set_index("patient_id")[endpoint].reindex(patients)
            effect, pvalue, n_perm = exact_high_low(values, grades)
            rho, rho_p, n_ordinal = exact_ordinal(values, grades)
            usage_rows.append({
                "endpoint": endpoint,
                "definition": definition,
                "high_minus_low_effect": effect,
                "exact_two_sided_p": pvalue,
                "high_low_permutations": n_perm,
                "ordinal_spearman_rho": rho,
                "ordinal_exact_two_sided_p": rho_p,
                "ordinal_permutations": n_ordinal,
            })
    usage_effects = pd.DataFrame(usage_rows)
    write_tsv(usage_effects, OUT / "wave63_scevan_p7_usage_effects.tsv")

    comparisons = []
    robust = True
    for signature in signatures:
        primary_effect = float(effects.loc[(effects["signature"].eq(signature)) & effects["definition"].eq("primary_lineage_or_cycling"), "high_minus_low_effect"].iloc[0])
        sensitivity_effect = float(effects.loc[(effects["signature"].eq(signature)) & effects["definition"].eq("scevan_tumor_only"), "high_minus_low_effect"].iloc[0])
        same_positive_direction = primary_effect > 0 and sensitivity_effect > 0
        robust = robust and same_positive_direction
        comparisons.append({
            "signature": signature,
            "primary_high_minus_low": primary_effect,
            "scevan_only_high_minus_low": sensitivity_effect,
            "scevan_to_primary_effect_ratio": sensitivity_effect / primary_effect if primary_effect != 0 else np.nan,
            "same_positive_direction": same_positive_direction,
        })
    comparison = pd.DataFrame(comparisons)
    write_tsv(comparison, OUT / "wave63_scevan_definition_effect_comparison.tsv")

    gate7 = pd.read_csv(GATE7, sep="\t").set_index("patient_id").loc[patients, "score"]
    replay_error = float(np.max(np.abs(score_lookup[("model30", "primary_lineage_or_cycling")].to_numpy() - gate7.to_numpy())))
    if replay_error > 1e-10:
        raise RuntimeError(f"Gate7 model30 replay failed: {replay_error}")

    n_primary = int(masks["primary_lineage_or_cycling"].sum())
    n_sensitivity = int(masks["scevan_tumor_only"].sum())
    if (n_primary, n_sensitivity) != (10108, 10988):
        raise RuntimeError(f"Unexpected malignant-set sizes: {(n_primary, n_sensitivity)}")
    decision = "ROBUST_DIRECTIONALLY" if robust else "SENSITIVE_TO_MALIGNANT_DEFINITION"
    summary = pd.DataFrame([{
        "status": "COMPLETE_POST_EXTERNAL_SENSITIVITY",
        "decision": decision,
        "n_primary_cells": n_primary,
        "n_scevan_only_cells": n_sensitivity,
        "n_added_cells": n_sensitivity - n_primary,
        "n_patients": len(patients),
        "all_three_signature_directions_preserved": robust,
        "gate7_model30_replay_max_abs_error": replay_error,
        "interpretation": "Six-patient patient-level sensitivity; not independent validation or temporal progression evidence",
    }])
    write_tsv(summary, OUT / "wave63_scevan_gate_summary.tsv")
    (OUT / "wave63_scevan_status.txt").write_text(decision + "\n")

    environment = {
        "python": platform.python_version(),
        "anndata": version("anndata"),
        "numpy": version("numpy"),
        "pandas": version("pandas"),
        "scipy": version("scipy"),
        "script": str(Path(__file__).relative_to(ROOT)),
        "chronology": "POST_EXTERNAL_REVIEW_REQUESTED_WAVE63",
    }
    (OUT / "wave63_scevan_environment.json").write_text(json.dumps(environment, indent=2, sort_keys=True) + "\n")

    print(summary.to_string(index=False))
    print(comparison.to_string(index=False))
    print(usage_effects.to_string(index=False))


if __name__ == "__main__":
    main()
