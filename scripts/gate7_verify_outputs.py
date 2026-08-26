#!/usr/bin/env python3
"""Independent Gate-7 output verification from frozen inputs."""

from __future__ import annotations

import hashlib
import itertools
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import hypergeom, spearmanr


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/gate7"
FIG = ROOT / "figures/gate7"
H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
PARAM = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
TOP = ROOT / "results/gate3/gse184118_cnmf_program_top_genes.tsv"
BASE_SEED = 20260820


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def score_from_logcpm(logcpm: np.ndarray, weights: np.ndarray) -> np.ndarray:
    mean = logcpm.mean(axis=0)
    sd = logcpm.std(axis=0, ddof=0)
    sd[sd == 0] = 1.0
    z = np.clip((logcpm - mean) / sd, -5.0, 5.0)
    return z @ weights / np.abs(weights).sum()


def exact_high_low(scores: np.ndarray, grades: np.ndarray) -> tuple[float, float]:
    keep = np.isin(grades, ["low", "high"])
    s, g = scores[keep], grades[keep]
    n_high = int(np.sum(g == "high"))
    observed = float(s[g == "high"].mean() - s[g == "low"].mean())
    null = []
    for combo in itertools.combinations(range(len(s)), n_high):
        flag = np.zeros(len(s), dtype=bool)
        flag[list(combo)] = True
        null.append(float(s[flag].mean() - s[~flag].mean()))
    p = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
    return observed, p


def check(name: str, observed, expected, tol: float | None = None) -> dict:
    if tol is None:
        status = bool(observed == expected)
    else:
        status = bool(np.allclose(observed, expected, atol=tol, rtol=0, equal_nan=True))
    return {"check": name, "observed": str(observed), "expected": str(expected), "status": "PASS" if status else "FAIL"}


def main() -> None:
    rows = []
    params = pd.read_csv(PARAM, sep="\t")
    genes = params["gene_symbol"].astype(str).tolist()
    weights = params["calibrated_standardized_logit_coefficient"].to_numpy(float)
    published_pb = pd.read_csv(OUT / "gate7_patient_malignant_pseudobulk_scores.tsv", sep="\t")
    patient_order = published_pb["patient_id"].astype(str).tolist()

    a = ad.read_h5ad(H5AD, backed="r")
    obs = a.obs.copy()
    strict = obs["strict_conventional_central"].astype(bool).to_numpy()
    rows.append(check("signature gene coverage", int(pd.Index(genes).isin(a.var_names).sum()), 30))
    sub = a[strict, genes].to_memory()
    counts = dense(sub.layers["counts"]).astype(float)
    strict_obs = obs.loc[strict].copy()
    primary = strict_obs["primary_malignant"].astype(bool).to_numpy()
    pc = counts[primary]
    pp = strict_obs.loc[primary, "patient_id"].astype(str).to_numpy()
    total = strict_obs.loc[primary, "total_counts"].to_numpy(float)

    sums, libs = [], []
    for patient in patient_order:
        idx = np.flatnonzero(pp == patient)
        sums.append(pc[idx].sum(axis=0))
        libs.append(total[idx].sum())
    logcpm = np.log2(np.vstack(sums) / np.asarray(libs)[:, None] * 1e6 + 1)
    replay_score = score_from_logcpm(logcpm, weights)
    rows.append(check("primary pseudobulk scores exact replay", replay_score, published_pb["score"].to_numpy(float), 1e-12))
    source_logcpm = pd.read_csv(OUT / "gate7_patient_malignant_log2cpm.tsv", sep="\t", index_col=0).loc[patient_order, genes].to_numpy(float)
    rows.append(check("pseudobulk log2CPM exact replay", logcpm, source_logcpm, 1e-12))

    effect, pvalue = exact_high_low(replay_score, published_pb["grade"].astype(str).to_numpy())
    stats = pd.read_csv(OUT / "gate7_locked_statistics.tsv", sep="\t").set_index("analysis")
    rows.append(check("high-low effect exact replay", effect, float(stats.loc["pseudobulk_high_minus_low", "estimate"]), 1e-12))
    rows.append(check("high-low exact P replay", pvalue, float(stats.loc["pseudobulk_high_minus_low", "p_value"]), 1e-12))

    # Independently replay every patient-balanced draw.
    expected_draws = pd.read_csv(OUT / "gate7_patient_balanced_resampling_200.tsv", sep="\t")
    replay_effects = []
    for i in range(200):
        rng = np.random.default_rng(BASE_SEED + i)
        draw_sums, draw_libs = [], []
        for patient in patient_order:
            idx = np.flatnonzero(pp == patient)
            chosen = np.sort(rng.choice(idx, size=min(1000, len(idx)), replace=False))
            draw_sums.append(pc[chosen].sum(axis=0))
            draw_libs.append(total[chosen].sum())
        draw_logcpm = np.log2(np.vstack(draw_sums) / np.asarray(draw_libs)[:, None] * 1e6 + 1)
        draw_score = score_from_logcpm(draw_logcpm, weights)
        draw_effect, _ = exact_high_low(draw_score, published_pb["grade"].astype(str).to_numpy())
        replay_effects.append(draw_effect)
    rows.append(check("200 balanced-draw effects exact replay", np.asarray(replay_effects), expected_draws["effect_high_minus_low"].to_numpy(float), 1e-12))

    # Independently replay P7 correlation and all top-50 overlap counts/P values.
    rho = float(spearmanr(published_pb["score"], published_pb["mean_malignant_P7_usage"]).statistic)
    rows.append(check("patient score-P7 rho replay", rho, float(stats.loc["pseudobulk_score_vs_mean_P7", "estimate"]), 1e-12))
    top = pd.read_csv(TOP, sep="\t")
    top = top.loc[top["rank"] <= 50]
    overlap = pd.read_csv(OUT / "gate7_signature_cnmf_top50_overlap.tsv", sep="\t").set_index("program")
    for program in [f"P{i}" for i in range(1, 8)]:
        pgenes = set(top.loc[top["program"] == program, "gene"].astype(str))
        k = len(set(genes) & pgenes)
        p = float(hypergeom.sf(k - 1, 18126, 30, len(pgenes)))
        rows.append(check(f"{program} overlap count replay", k, int(overlap.loc[program, "overlap_count"])))
        rows.append(check(f"{program} overlap P replay", p, float(overlap.loc[program, "hypergeometric_p"]), 1e-30))

    a.file.close()

    # Hash manifest and required conventional figures.
    manifest = pd.read_csv(OUT / "gate7_output_manifest.tsv", sep="\t")
    hash_ok = []
    for record in manifest.itertuples():
        path = ROOT / record.path
        hash_ok.append(path.is_file() and path.stat().st_size == record.bytes and sha256(path) == record.sha256)
    rows.append(check("manifest file hashes", all(hash_ok), True))
    required = [
        FIG / f"G7_F{i:02d}_{suffix}.png"
        for i, suffix in [
            (1, "signature_score_UMAP"),
            (2, "signature_gene_celltype_dotplot"),
            (3, "patient_pseudobulk_score_by_grade"),
            (4, "patient_by_signature_gene_heatmap"),
            (5, "signature_cnmf_overlap_dotplot"),
            (6, "patient_score_vs_P7_scatter"),
            (7, "signature_score_by_celltype_violin"),
        ]
    ]
    rows.append(check("seven contracted nonspatial PNG figures", all(p.is_file() and p.stat().st_size > 0 for p in required), True))
    rows.append(check("spatial branch remains absent", not any(FIG.glob("G7_F08*")), True))

    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "gate7_independent_recalculation_audit.tsv", sep="\t", index=False)
    status = "PASS" if (audit["status"] == "PASS").all() else "FAIL"
    (OUT / "gate7_verification_status.txt").write_text(status + "\n")
    final_manifest_paths = []
    final_manifest_paths.extend(p for p in OUT.glob("*") if p.name != "gate7_final_output_manifest.tsv")
    final_manifest_paths.extend(FIG.glob("*"))
    final_manifest_paths.extend(
        [
            ROOT / "config/gate7_singlecell_mechanism_lock.tsv",
            ROOT / "config/gate7_figure_contract.tsv",
            ROOT / "reports/13_gate7_singlecell_spatial_preregistration.md",
            ROOT / "reports/14_gate7_singlecell_localization_results.md",
            ROOT / "scripts/gate7_audit_and_localize_signature.py",
            ROOT / "scripts/gate7_verify_outputs.py",
        ]
    )
    final_manifest = pd.DataFrame(
        [
            {"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in sorted(set(final_manifest_paths))
            if path.is_file()
        ]
    )
    final_manifest.to_csv(OUT / "gate7_final_output_manifest.tsv", sep="\t", index=False)
    print(audit.to_string(index=False))
    print("VERIFICATION", status)
    if status != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
