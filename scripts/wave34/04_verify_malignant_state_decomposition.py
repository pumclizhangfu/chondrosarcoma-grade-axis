#!/usr/bin/env python3
"""Independent replay of Wave34 malignant-state decomposition."""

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
RESULTS = ROOT / "results" / "wave34_state_decomposition"
H5AD = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate3_programs_final.h5ad"
MODEL = ROOT / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_gene_parameters.tsv"
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
BASE_SEED = 20260820


# Compatibility reader for metadata-only None values written by anndata>=0.11.
# It does not touch observations, variables, counts or analysis parameters.
@_REGISTRY.register_read(h5py.Dataset, IOSpec("null", "0.1.0"))
def read_h5ad_null_scalar(_elem, *, _reader):
    return None


def add(rows, check, observed, expected, tolerance=0.0):
    if isinstance(observed, (list, tuple, np.ndarray, pd.Series)) or isinstance(expected, (list, tuple, np.ndarray, pd.Series)):
        a = np.asarray(observed, dtype=float)
        b = np.asarray(expected, dtype=float)
        error = float(np.nanmax(np.abs(a - b))) if a.size else 0.0
        passed = a.shape == b.shape and error <= tolerance
    elif isinstance(observed, (float, np.floating)) or isinstance(expected, (float, np.floating)):
        error = abs(float(observed) - float(expected))
        passed = error <= tolerance
    else:
        error = 0.0
        passed = observed == expected
    rows.append({"check": check, "max_abs_error": error, "status": "PASS" if passed else "FAIL", "observed": str(observed), "expected": str(expected)})


def pb(counts, totals, patient, patients, selected=None, keep=None):
    profiles = []
    ns = []
    for name in patients:
        idx = np.flatnonzero(patient == name) if selected is None else selected[name]
        if keep is not None:
            idx = idx[keep[idx]]
        profiles.append(np.log2(np.asarray(counts[idx].sum(axis=0)).ravel() / totals[idx].sum() * 1e6 + 1))
        ns.append(len(idx))
    return np.vstack(profiles), np.asarray(ns)


def score(profile, means, scales, indices, weights):
    z = (profile[:, indices] - means[indices]) / scales[indices]
    return z @ weights / np.abs(weights).sum()


def exact(values, grades):
    keep = np.isin(grades, ["low", "high"])
    x = values[keep]
    g = grades[keep]
    n_high = int(np.sum(g == "high"))
    observed = float(x[g == "high"].mean() - x[g == "low"].mean())
    null = []
    for combo in itertools.combinations(range(len(x)), n_high):
        high = np.zeros(len(x), dtype=bool)
        high[list(combo)] = True
        null.append(x[high].mean() - x[~high].mean())
    p = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
    return observed, p


def main():
    rows = []
    model = pd.read_csv(MODEL, sep="\t")
    genes = model["gene_symbol"].astype(str).tolist()
    weights = model["calibrated_standardized_logit_coefficient"].to_numpy(float)
    core_idx = np.asarray([genes.index(g) for g in CORE12])

    a = ad.read_h5ad(H5AD, backed="r")
    obs = a.obs.copy()
    mask = obs["strict_conventional_central"].astype(bool).to_numpy() & obs["primary_malignant"].astype(bool).to_numpy()
    sub = a[mask, genes].to_memory()
    o = obs.loc[mask].copy()
    a.file.close()
    counts = sub.layers["counts"]
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)
    counts = counts.tocsr()
    patient = o["patient_id"].astype(str).to_numpy()
    totals = o["total_counts"].to_numpy(float)
    p7 = o["cnmf_P7_high_usage"].astype(bool).to_numpy()
    grade_order = {"low": 0, "intermediate": 1, "high": 2}
    meta = o[["patient_id", "grade_canonical"]].drop_duplicates()
    meta["_order"] = meta["grade_canonical"].astype(str).map(grade_order)
    meta = meta.sort_values(["_order", "patient_id"])
    patients = meta["patient_id"].astype(str).tolist()
    grades = meta["grade_canonical"].astype(str).to_numpy()

    all_profile, n_all = pb(counts, totals, patient, patients)
    non_profile, n_non = pb(counts, totals, patient, patients, keep=~p7)
    means = all_profile.mean(axis=0)
    scales = all_profile.std(axis=0, ddof=0)
    scales[scales == 0] = 1
    stored_scores = pd.read_csv(RESULTS / "wave34_state_patient_scores.tsv", sep="\t")
    stored_effects = pd.read_csv(RESULTS / "wave34_state_grade_effects.tsv", sep="\t")

    signature_info = {
        "model30": (np.arange(30), weights),
        "core12_post_external": (core_idx, np.ones(12)),
    }
    for signature, (indices, signature_weights) in signature_info.items():
        all_score = score(all_profile, means, scales, indices, signature_weights)
        non_score = score(non_profile, means, scales, indices, signature_weights)
        expected_all = stored_scores[(stored_scores.signature == signature) & (stored_scores.state == "all_malignant")].set_index("patient_id").loc[patients, "score"]
        expected_non = stored_scores[(stored_scores.signature == signature) & (stored_scores.state == "p7_non_high")].set_index("patient_id").loc[patients, "score"]
        add(rows, f"{signature} all score replay", all_score, expected_all, 1e-9)
        add(rows, f"{signature} non-high score replay", non_score, expected_non, 1e-9)
        all_effect, all_p = exact(all_score, grades)
        non_effect, non_p = exact(non_score, grades)
        row_all = stored_effects[(stored_effects.signature == signature) & (stored_effects.state == "all_malignant")].iloc[0]
        row_non = stored_effects[(stored_effects.signature == signature) & (stored_effects.state == "p7_non_high")].iloc[0]
        add(rows, f"{signature} all effect replay", all_effect, row_all.high_minus_low_effect, 1e-9)
        add(rows, f"{signature} all P replay", all_p, row_all.exact_two_sided_p, 1e-12)
        add(rows, f"{signature} non-high effect replay", non_effect, row_non.high_minus_low_effect, 1e-9)
        add(rows, f"{signature} non-high P replay", non_p, row_non.exact_two_sided_p, 1e-12)

    stored_counts = pd.read_csv(RESULTS / "wave34_state_patient_counts.tsv", sep="\t").set_index("patient_id").loc[patients]
    replay_high = np.asarray([p7[patient == name].sum() for name in patients])
    add(rows, "P7-high cell counts replay", replay_high, stored_counts.n_p7_high, 0)
    fractions = replay_high / n_all
    abundance_effect, abundance_p = exact(fractions, grades)
    abundance = pd.read_csv(RESULTS / "wave34_state_abundance_effect.tsv", sep="\t").iloc[0]
    add(rows, "P7-high abundance effect replay", abundance_effect, abundance.high_minus_low_effect, 1e-9)
    add(rows, "P7-high abundance P replay", abundance_p, abundance.exact_two_sided_p, 1e-12)

    expected_draws = pd.read_csv(RESULTS / "wave34_state_patient_balanced_draws.tsv", sep="\t")
    replay_draws = []
    patient_indices = {name: np.flatnonzero(patient == name) for name in patients}
    for draw in range(200):
        rng = np.random.default_rng(BASE_SEED + draw)
        selected = {name: np.sort(rng.choice(idx, size=min(1000, len(idx)), replace=False)) for name, idx in patient_indices.items()}
        draw_all, _ = pb(counts, totals, patient, patients, selected=selected)
        draw_non, _ = pb(counts, totals, patient, patients, selected=selected, keep=~p7)
        draw_means = draw_all.mean(axis=0)
        draw_scales = draw_all.std(axis=0, ddof=0)
        draw_scales[draw_scales == 0] = 1
        for signature, (indices, signature_weights) in signature_info.items():
            all_score = score(draw_all, draw_means, draw_scales, indices, signature_weights)
            non_score = score(draw_non, draw_means, draw_scales, indices, signature_weights)
            all_effect, _ = exact(all_score, grades)
            non_effect, _ = exact(non_score, grades)
            replay_draws.append((draw + 1, signature, all_effect, non_effect, (all_effect - non_effect) / abs(all_effect)))
    replay_draws = pd.DataFrame(replay_draws, columns=["draw", "signature", "all", "non", "attenuation"])
    expected_draws = expected_draws.sort_values(["draw", "signature"]).reset_index(drop=True)
    replay_draws = replay_draws.sort_values(["draw", "signature"]).reset_index(drop=True)
    add(rows, "200-draw all effects replay", replay_draws["all"], expected_draws["all_malignant_high_minus_low"], 1e-9)
    add(rows, "200-draw non-high effects replay", replay_draws["non"], expected_draws["p7_non_high_high_minus_low"], 1e-9)
    add(rows, "200-draw attenuation replay", replay_draws["attenuation"], expected_draws["attenuation_after_p7_high_removal"], 1e-9)

    decision_metrics = pd.read_csv(RESULTS / "wave34_state_decision_metrics.tsv", sep="\t")
    for signature in signature_info:
        current = replay_draws[replay_draws.signature == signature]
        stored = decision_metrics[decision_metrics.signature == signature].iloc[0]
        add(rows, f"{signature} median attenuation decision replay", float(current.attenuation.median()), stored.median_draw_attenuation, 1e-9)
        add(rows, f"{signature} smaller fraction decision replay", float((current.non < current['all']).mean()), stored.fraction_draws_non_high_smaller, 1e-12)
        add(rows, f"{signature} positive fraction decision replay", float((current.non > 0).mean()), stored.fraction_draws_non_high_positive, 1e-12)

    audit = pd.DataFrame(rows)
    audit.to_csv(RESULTS / "wave34_state_independent_replay_audit.tsv", sep="\t", index=False)
    status = "PASS" if audit.status.eq("PASS").all() else "FAIL"
    (RESULTS / "wave34_state_verification_status.txt").write_text(status + "\n")
    print(audit[["check", "max_abs_error", "status"]].to_string(index=False))
    print(f"Independent replay: {audit.status.eq('PASS').sum()}/{len(audit)} PASS")
    if status != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
