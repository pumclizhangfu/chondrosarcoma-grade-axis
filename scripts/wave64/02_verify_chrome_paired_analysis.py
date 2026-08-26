#!/usr/bin/env python3
"""Independent Python replay of Wave64 paired CHROME analysis invariants."""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import spearmanr, t as student_t


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/wave64_chrome_paired_analysis"
SEED = 640135


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def add(rows: list[dict[str, object]], check: str, observed: object, expected: object,
        passed: bool, tolerance: str = "exact") -> None:
    rows.append({
        "check": check,
        "observed": observed,
        "expected": expected,
        "tolerance": tolerance,
        "status": "PASS" if passed else "FAIL",
    })


def standardize(values: np.ndarray) -> np.ndarray:
    # R scale() uses sample SD (ddof=1).
    return (values - values.mean()) / values.std(ddof=1)


def efron_log_partial_likelihood(beta: float, time: np.ndarray, event: np.ndarray,
                                  score: np.ndarray) -> float:
    linear = beta * score
    risk = np.exp(linear)
    loglik = 0.0
    for current_time in np.sort(np.unique(time[event == 1])):
        event_index = (time == current_time) & (event == 1)
        deaths = int(event_index.sum())
        risk_index = time >= current_time
        death_risk = risk[event_index].sum()
        loglik += linear[event_index].sum()
        for offset in range(deaths):
            denominator = risk[risk_index].sum() - offset * death_risk / deaths
            loglik -= math.log(denominator)
    return float(loglik)


def cox_beta(time: np.ndarray, event: np.ndarray, score: np.ndarray) -> float:
    result = minimize_scalar(
        lambda beta: -efron_log_partial_likelihood(beta, time, event, score),
        method="brent",
        options={"xtol": 1e-12, "maxiter": 10000},
    )
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.x)


def hc3_score_coefficient(chrome: np.ndarray, score: np.ndarray,
                          grade_g3: np.ndarray, idh_wt: np.ndarray) -> tuple[float, float, float]:
    y = standardize(chrome)
    x = np.column_stack([np.ones(len(y)), standardize(score), grade_g3, idh_wt])
    xtx_inverse = np.linalg.inv(x.T @ x)
    beta = xtx_inverse @ x.T @ y
    residual = y - x @ beta
    leverage = np.einsum("ij,jk,ik->i", x, xtx_inverse, x)
    adjusted_squared_residual = (residual / (1 - leverage)) ** 2
    meat = x.T @ (x * adjusted_squared_residual[:, None])
    covariance = xtx_inverse @ meat @ xtx_inverse
    standard_error = math.sqrt(float(covariance[1, 1]))
    statistic = float(beta[1] / standard_error)
    p_value = float(2 * student_t.sf(abs(statistic), df=len(y) - x.shape[1]))
    return float(beta[1]), standard_error, p_value


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("Usage: 02_verify_chrome_paired_analysis.py /path/to/GSE280135_metadata.csv.gz")
    chrome_path = Path(sys.argv[1]).resolve(strict=True)
    paired_path = OUT / "wave64_paired_analysis_dataset.tsv"
    cross_path = OUT / "wave64_crossomic_correlations.tsv"
    adjusted_path = OUT / "wave64_crossomic_grade_idh_adjusted_models.tsv"
    cox_path = OUT / "wave64_univariable_dfs_cox_models.tsv"
    loo_path = OUT / "wave64_leave_one_patient_out_summary.tsv"

    paired = pd.read_csv(paired_path, sep="\t", na_values="NA")
    cross = pd.read_csv(cross_path, sep="\t", na_values="NA").set_index("score")
    adjusted = pd.read_csv(adjusted_path, sep="\t", na_values="NA").set_index("score")
    cox = pd.read_csv(cox_path, sep="\t", na_values="NA").set_index("score")
    loo = pd.read_csv(loo_path, sep="\t", na_values="NA").set_index("score")
    chrome = pd.read_csv(chrome_path)

    rows: list[dict[str, object]] = []
    add(rows, "paired sample count", len(paired), 44, len(paired) == 44)
    add(rows, "one row per patient", paired["join_id"].nunique(), 44,
        paired["join_id"].nunique() == 44)
    add(rows, "strict grades", sorted(paired["grade_canonical"].unique().tolist()), ["G2", "G3"],
        set(paired["grade_canonical"]) == {"G2", "G3"})
    add(rows, "paired DFS events", int(paired["dfs_event"].sum()), 12,
        int(paired["dfs_event"].sum()) == 12)

    chrome_dates = {
        column: pd.to_datetime(chrome[column], format="%d-%m-%Y", errors="coerce")
        for column in ["Date_of_Recurrence", "Date_of_Metastasis"]
    }
    publication_events = (
        chrome_dates["Date_of_Recurrence"].notna()
        | chrome_dates["Date_of_Metastasis"].notna()
        | chrome["Status"].eq("dead of disease")
    )
    add(rows, "published discovery event definition replay", int(publication_events.sum()), 13,
        int(publication_events.sum()) == 13)

    score_columns = {
        "model30_probability": "calibrated_probability_G3",
        "core12_post_external": "core12_score",
        "P7_top30": "P7_top30_score",
    }
    chrome_score = paired["CHROME_NUMERICAL"].to_numpy(float)
    for name, column in score_columns.items():
        score = paired[column].to_numpy(float)
        rho = float(spearmanr(score, chrome_score).statistic)
        expected_rho = float(cross.loc[name, "spearman_rho"])
        add(rows, f"{name} Spearman rho", rho, expected_rho,
            abs(rho - expected_rho) < 1e-12, "1e-12")

        leave_one_out = np.array([
            spearmanr(np.delete(score, i), np.delete(chrome_score, i)).statistic
            for i in range(len(score))
        ], dtype=float)
        expected_min = float(loo.loc[name, "minimum_rho"])
        expected_max = float(loo.loc[name, "maximum_rho"])
        add(rows, f"{name} leave-one-out minimum", float(leave_one_out.min()), expected_min,
            abs(float(leave_one_out.min()) - expected_min) < 1e-12, "1e-12")
        add(rows, f"{name} leave-one-out maximum", float(leave_one_out.max()), expected_max,
            abs(float(leave_one_out.max()) - expected_max) < 1e-12, "1e-12")

        beta, robust_se, robust_p = hc3_score_coefficient(
            chrome_score,
            score,
            paired["grade_canonical"].eq("G3").to_numpy(int),
            paired["IDH_Status_General"].eq("WT").to_numpy(int),
        )
        add(rows, f"{name} adjusted standardized beta", beta,
            float(adjusted.loc[name, "standardized_beta"]),
            abs(beta - float(adjusted.loc[name, "standardized_beta"])) < 1e-10, "1e-10")
        add(rows, f"{name} adjusted HC3 SE", robust_se,
            float(adjusted.loc[name, "HC3_standard_error"]),
            abs(robust_se - float(adjusted.loc[name, "HC3_standard_error"])) < 1e-10, "1e-10")
        add(rows, f"{name} adjusted HC3 P", robust_p,
            float(adjusted.loc[name, "HC3_p_two_sided"]),
            abs(robust_p - float(adjusted.loc[name, "HC3_p_two_sided"])) < 1e-10, "1e-10")

        beta_cox = cox_beta(
            paired["dfs_months"].to_numpy(float),
            paired["dfs_event"].to_numpy(int),
            standardize(score),
        )
        expected_cox = float(cox.loc[name, "beta_per_SD"])
        add(rows, f"{name} Cox beta", beta_cox, expected_cox,
            abs(beta_cox - expected_cox) < 1e-7, "1e-7")

    rng = np.random.default_rng(SEED)
    x_rank = paired["calibrated_probability_G3"].rank(method="average").to_numpy(float)
    y_rank = paired["CHROME_NUMERICAL"].rank(method="average").to_numpy(float)
    x_centered = x_rank - x_rank.mean()
    y_centered = y_rank - y_rank.mean()
    denominator = math.sqrt(float(np.sum(x_centered**2) * np.sum(y_centered**2)))
    observed = float(cross.loc["model30_probability", "spearman_rho"])
    permuted = np.empty(100_000, dtype=float)
    for i in range(len(permuted)):
        permuted[i] = float(np.sum(x_centered * rng.permutation(y_centered)) / denominator)
    independent_p = float((1 + np.sum(np.abs(permuted) >= abs(observed))) / (len(permuted) + 1))
    reported_p = float(cross.loc["model30_probability", "permutation_p_two_sided"])
    add(rows, "primary permutation P independent RNG", independent_p, reported_p,
        abs(independent_p - reported_p) < 0.005, "Monte Carlo absolute difference <0.005")

    primary_gate = (
        cross.loc["model30_probability", "spearman_rho"] > 0
        and cross.loc["model30_probability", "permutation_p_two_sided"] < 0.05
        and bool(loo.loc["model30_probability", "direction_positive_all_omissions"])
    )
    add(rows, "prelocked main-figure gate", primary_gate, True, bool(primary_gate))

    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "wave64_independent_verification.tsv", sep="\t", index=False)
    failures = audit.loc[audit["status"].ne("PASS")]

    fingerprint_paths = [
        chrome_path,
        ROOT / "results/gate6/gate6_external_evaluated_predictions.tsv",
        ROOT / "results/gate17/gate17_external_feature_scores.tsv",
        ROOT / "results/wave63_conditional_methylation_audit/gse280135_gse299759_exact_patient_overlap.tsv",
        ROOT / "config/wave64_chrome_paired_analysis_lock.tsv",
        ROOT / "scripts/wave64/01_run_chrome_paired_analysis.R",
    ]
    fingerprints = pd.DataFrame([
        {"asset": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)}
        for path in fingerprint_paths
    ])
    fingerprints.to_csv(OUT / "wave64_input_fingerprints.tsv", sep="\t", index=False)

    status = {
        "status": "PASS" if failures.empty else "FAIL",
        "checks": int(len(audit)),
        "failures": int(len(failures)),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "seed_independent_permutation": SEED,
    }
    (OUT / "wave64_independent_verification_status.json").write_text(
        json.dumps(status, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(status, indent=2))
    if not failures.empty:
        print(failures.to_string(index=False))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
