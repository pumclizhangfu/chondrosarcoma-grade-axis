#!/usr/bin/env python3
"""Independent Python replay of the frozen Gate 21 R analysis."""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats


ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "gate21"
FIG = ROOT / "figures" / "gate21"
SEED = 210303334
CORE12 = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def add_check(rows, check, observed, expected, tolerance=0.0, detail=""):
    if isinstance(observed, (float, np.floating)) or isinstance(expected, (float, np.floating)):
        passed = bool(np.isfinite(observed) and np.isfinite(expected) and abs(observed - expected) <= tolerance)
    else:
        passed = observed == expected
    rows.append({
        "check": check,
        "pass": passed,
        "observed": observed,
        "expected": expected,
        "tolerance": tolerance,
        "detail": detail,
    })


def hedges_g(x_low, x_high):
    x_low = np.asarray(x_low, dtype=float)
    x_high = np.asarray(x_high, dtype=float)
    n1, n2 = len(x_low), len(x_high)
    df = n1 + n2 - 2
    sp = np.sqrt(((n1 - 1) * np.var(x_low, ddof=1) + (n2 - 1) * np.var(x_high, ddof=1)) / df)
    d = (np.mean(x_high) - np.mean(x_low)) / sp
    return (1 - 3 / (4 * df - 1)) * d


def cliff_delta(x_low, x_high):
    x_low = np.asarray(x_low, dtype=float)
    x_high = np.asarray(x_high, dtype=float)
    return np.sign(x_high[:, None] - x_low[None, :]).mean()


def pdf_size_mm(path: Path):
    out = subprocess.check_output(["pdfinfo", str(path)], text=True)
    line = next(x for x in out.splitlines() if x.startswith("Page size:"))
    parts = line.split()
    width_pt, height_pt = float(parts[2]), float(parts[4])
    return width_pt * 25.4 / 72, height_pt * 25.4 / 72


def main():
    checks = []
    expr = pd.read_csv(RES / "gate21_gse303334_log2cpm_gene_matrix.tsv.gz", sep="\t", index_col=0)
    meta = pd.read_csv(ROOT / "config" / "gate21_sample_lock.tsv", sep="\t")
    reported_scores = pd.read_csv(RES / "gate21_patient_program_scores.tsv", sep="\t").set_index("sample_id")
    ordinal_tests = pd.read_csv(RES / "gate21_ordinal_primary_tests.tsv", sep="\t").set_index("feature")
    pairwise = pd.read_csv(RES / "gate21_pairwise_grade_sensitivities.tsv", sep="\t")
    idh = pd.read_csv(RES / "gate21_idh_adjusted_grade_models.tsv", sep="\t").set_index("feature")
    p7 = pd.read_csv(ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv", sep="\t")
    p7_top30 = p7.loc[(p7["program"] == "P7") & (p7["rank"] <= 30), "gene"].tolist()

    primary = meta.loc[meta["primary_ordinal"].astype(str).str.upper() == "TRUE"].copy()
    samples = meta["sample_id"].tolist()
    primary_samples = primary["sample_id"].tolist()
    genes = list(dict.fromkeys(CORE12 + p7_top30))
    primary_expr = expr.loc[genes, primary_samples]
    means = primary_expr.mean(axis=1)
    sds = primary_expr.std(axis=1, ddof=1)
    z = expr.loc[genes, samples].sub(means, axis=0).div(sds, axis=0)
    replay_scores = pd.DataFrame({
        "core12_score": z.loc[CORE12].mean(axis=0),
        "P7_top30_score": z.loc[p7_top30].mean(axis=0),
    })

    add_check(checks, "released_sample_count", len(meta), 29)
    add_check(checks, "primary_sample_count", len(primary), 22)
    add_check(checks, "core12_coverage", sum(g in expr.index for g in CORE12), 12)
    add_check(checks, "P7_top30_coverage", sum(g in expr.index for g in p7_top30), 30)
    for feature in ["core12_score", "P7_top30_score"]:
        max_delta = np.max(np.abs(replay_scores.loc[samples, feature].to_numpy() - reported_scores.loc[samples, feature].to_numpy()))
        add_check(checks, f"{feature}_max_abs_score_delta", max_delta, 0.0, 1e-12)

    grades = primary.set_index("sample_id").loc[primary_samples, "grade_numeric"].to_numpy(dtype=float)
    rng = np.random.default_rng(SEED)
    for feature in ["core12_score", "P7_top30_score"]:
        x = replay_scores.loc[primary_samples, feature].to_numpy()
        tau = stats.kendalltau(x, grades, variant="b").statistic
        reported_tau = ordinal_tests.loc[feature, "kendall_tau_b"]
        add_check(checks, f"{feature}_kendall_tau_b", tau, reported_tau, 1e-12)
        # Independent RNG and 200,000 permutations: agreement is assessed by Monte Carlo tolerance.
        ge = 0
        for _ in range(200_000):
            perm_tau = stats.kendalltau(x, rng.permutation(grades), variant="b").statistic
            ge += perm_tau >= tau - 1e-15
        p_independent = (1 + ge) / 200_001
        reported_p = ordinal_tests.loc[feature, "permutation_p_one_sided"]
        add_check(checks, f"{feature}_independent_permutation_p", p_independent, reported_p, 0.01,
                  "200,000 permutations with NumPy RNG; R used 100,000 permutations with a different RNG")

        # Independent ordinary least-squares coefficient check; inferential HC3 SE remains in the R result.
        d = primary.set_index("sample_id").loc[primary_samples]
        y = (x - x.mean()) / x.std(ddof=1)
        idh_mutant = (d["idh_status"] != "WT").astype(float).to_numpy()
        design = np.column_stack([np.ones(len(d)), grades, idh_mutant])
        beta = np.linalg.lstsq(design, y, rcond=None)[0][1]
        add_check(checks, f"{feature}_idh_adjusted_grade_beta", beta,
                  idh.loc[feature, "grade_beta_per_level"], 1e-12)

        for contrast, low, high in [("G1_vs_G2", "G1", "G2"), ("G2_vs_G3", "G2", "G3")]:
            low_ids = primary.loc[primary["grade_label"] == low, "sample_id"]
            high_ids = primary.loc[primary["grade_label"] == high, "sample_id"]
            x_low = replay_scores.loc[low_ids, feature]
            x_high = replay_scores.loc[high_ids, feature]
            row = pairwise.loc[(pairwise["feature"] == feature) & (pairwise["contrast"] == contrast)].iloc[0]
            add_check(checks, f"{feature}_{contrast}_hedges_g", hedges_g(x_low, x_high), row["hedges_g"], 1e-12)
            add_check(checks, f"{feature}_{contrast}_cliff_delta", cliff_delta(x_low, x_high),
                      row["cliff_delta_high_minus_low"], 1e-12)

    fig_manifest = pd.read_csv(RES / "gate21_figure_provenance_manifest.tsv", sep="\t")
    for _, row in fig_manifest.iterrows():
        path = FIG / row["file"]
        add_check(checks, f"figure_exists_{row['file']}", path.exists(), True)
        if path.exists():
            add_check(checks, f"figure_sha256_{row['file']}", sha256(path), row["sha256"])
            add_check(checks, f"figure_nontrivial_bytes_{row['file']}", path.stat().st_size > 10_000, True)
            if path.suffix.lower() == ".pdf":
                width_mm, height_mm = pdf_size_mm(path)
                # PDF page boxes are stored in whole/rounded PostScript points; allow 0.5 mm conversion drift.
                add_check(checks, f"figure_width_mm_{row['file']}", width_mm, float(row["width_mm"]), 0.5)
                add_check(checks, f"figure_height_mm_{row['file']}", height_mm, float(row["height_mm"]), 0.5)

    status = (RES / "gate21_status.txt").read_text().strip()
    add_check(checks, "frozen_gate_status", status, "COMPLETE_PRIMARY_ORDINAL_TREND_NOT_SUPPORTED")

    audit = pd.DataFrame(checks)
    audit.to_csv(RES / "gate21_independent_replay_audit.tsv", sep="\t", index=False)
    all_pass = bool(audit["pass"].all())
    verified_status = "PASS_INDEPENDENT_REPLAY_GATE21_NEGATIVE_RESULT_VERIFIED" if all_pass else "FAIL_INDEPENDENT_REPLAY"
    (RES / "gate21_verified_status.txt").write_text(verified_status + "\n")

    environment = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "seed": SEED,
        "independent_permutations_per_program": 200_000,
    }
    (RES / "gate21_verification_environment.json").write_text(json.dumps(environment, indent=2) + "\n")

    manifest_paths = sorted(
        [p for p in RES.iterdir() if p.is_file() and p.name != "gate21_output_manifest.tsv"]
        + [p for p in FIG.iterdir() if p.is_file()]
        + [ROOT / "reports" / "62_gate21_gse303334_preregistration.md",
           ROOT / "reports" / "63_gate21_gse303334_results.md",
           ROOT / "config" / "gate21_gse303334_lock.tsv",
           ROOT / "config" / "gate21_sample_lock.tsv",
           ROOT / "config" / "gate21_figure_contract.tsv"],
        key=lambda p: str(p.relative_to(ROOT)),
    )
    manifest = pd.DataFrame([
        {"file": str(p.relative_to(ROOT)), "bytes": p.stat().st_size, "sha256": sha256(p)}
        for p in manifest_paths
    ])
    manifest.to_csv(RES / "gate21_output_manifest.tsv", sep="\t", index=False)
    print(verified_status)
    print(f"checks={len(audit)} passed={int(audit['pass'].sum())} failed={int((~audit['pass']).sum())}")
    if not all_pass:
        print(audit.loc[~audit["pass"]].to_string(index=False))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
