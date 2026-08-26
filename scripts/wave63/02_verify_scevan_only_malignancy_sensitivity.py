#!/usr/bin/env python3
"""Independent numerical verification of the Wave63 SCEVAN-only sensitivity."""

from __future__ import annotations

import itertools
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from anndata._io.specs.registry import IOSpec, _REGISTRY
from scipy import sparse


ROOT = Path(__file__).resolve().parents[2]
H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
MODEL = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
PROGRAMS = ROOT / "results/gate3/gse184118_cnmf_program_top_genes.tsv"
OUT = ROOT / "results/wave63_scevan_only_sensitivity"
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]


@_REGISTRY.register_read(h5py.Dataset, IOSpec("null", "0.1.0"))
def read_h5ad_null_scalar(_elem, *, _reader):
    return None


def exact_effect(values: np.ndarray, grades: np.ndarray) -> tuple[float, float]:
    keep = np.isin(grades, ["low", "high"])
    x, g = values[keep], grades[keep]
    observed = float(x[g == "high"].mean() - x[g == "low"].mean())
    null = []
    for pair in itertools.combinations(range(len(x)), 2):
        high = np.zeros(len(x), dtype=bool)
        high[list(pair)] = True
        null.append(float(x[high].mean() - x[~high].mean()))
    pvalue = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
    return observed, pvalue


def main() -> None:
    model = pd.read_csv(MODEL, sep="\t")
    model_genes = model["gene_symbol"].astype(str).tolist()
    model_weights = model["calibrated_standardized_logit_coefficient"].to_numpy(float)
    p7 = pd.read_csv(PROGRAMS, sep="\t")
    p7_genes = p7.loc[p7["program"].eq("P7") & p7["rank"].between(1, 30)].sort_values("rank")["gene"].astype(str).tolist()
    genes = list(dict.fromkeys(model_genes + p7_genes))

    adata = ad.read_h5ad(H5AD, backed="r")
    obs = adata.obs.copy()
    strict = obs["strict_conventional_central"].astype(bool).to_numpy()
    masks = {
        "primary_lineage_or_cycling": strict & obs["primary_malignant"].astype(bool).to_numpy(),
        "scevan_tumor_only": strict & obs["sensitivity_malignant_scevan"].astype(bool).to_numpy(),
    }
    patients = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
    grades = np.asarray(["low", "low", "low", "intermediate", "high", "high"])
    profiles = {}
    for definition, mask in masks.items():
        block = adata[mask, genes].to_memory()
        block_obs = obs.loc[mask]
        counts = block.layers["counts"]
        counts = counts.tocsr() if sparse.issparse(counts) else sparse.csr_matrix(counts)
        patient = block_obs["patient_id"].astype(str).to_numpy()
        libraries = pd.to_numeric(block_obs["total_counts"]).to_numpy(float)
        rows = []
        for name in patients:
            idx = np.flatnonzero(patient == name)
            summed = np.asarray(counts[idx].sum(axis=0)).ravel()
            rows.append(np.log2(summed / libraries[idx].sum() * 1e6 + 1))
        profiles[definition] = np.vstack(rows)
    adata.file.close()

    mean = profiles["primary_lineage_or_cycling"].mean(axis=0)
    sd = profiles["primary_lineage_or_cycling"].std(axis=0, ddof=0)
    sd[sd == 0] = 1
    definitions = list(masks)
    signatures = {
        "model30": ([genes.index(g) for g in model_genes], model_weights),
        "core12_post_external": ([genes.index(g) for g in CORE12], np.ones(12)),
        "P7_top30": ([genes.index(g) for g in p7_genes], np.ones(30)),
    }
    expected_scores = pd.read_csv(OUT / "wave63_scevan_patient_scores.tsv", sep="\t")
    expected_effects = pd.read_csv(OUT / "wave63_scevan_grade_effects.tsv", sep="\t")
    rows = []
    for signature, (idx, weights) in signatures.items():
        idx = np.asarray(idx)
        for definition in definitions:
            z = (profiles[definition][:, idx] - mean[idx]) / sd[idx]
            score = z @ weights / np.abs(weights).sum()
            observed_effect, observed_p = exact_effect(score, grades)
            expected_score = expected_scores.loc[
                expected_scores["signature"].eq(signature) & expected_scores["definition"].eq(definition)
            ].set_index("patient_id").loc[patients, "score"].to_numpy(float)
            expected_row = expected_effects.loc[
                expected_effects["signature"].eq(signature) & expected_effects["definition"].eq(definition)
            ].iloc[0]
            score_error = float(np.max(np.abs(score - expected_score)))
            effect_error = abs(observed_effect - float(expected_row["high_minus_low_effect"]))
            p_error = abs(observed_p - float(expected_row["exact_two_sided_p"]))
            rows.append({
                "signature": signature,
                "definition": definition,
                "max_abs_patient_score_error": score_error,
                "abs_high_low_effect_error": effect_error,
                "abs_exact_p_error": p_error,
                "status": "PASS" if max(score_error, effect_error, p_error) < 1e-8 else "FAIL",
            })
    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "wave63_scevan_independent_verification.tsv", sep="\t", index=False, float_format="%.12g")
    if not audit["status"].eq("PASS").all():
        raise RuntimeError(audit.to_string(index=False))
    (OUT / "wave63_scevan_verification_status.txt").write_text("PASS\n")
    print(audit.to_string(index=False))


if __name__ == "__main__":
    main()
