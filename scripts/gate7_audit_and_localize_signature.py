#!/usr/bin/env python3
"""Gate 7 locked single-cell localization and proliferation-axis audit.

This script is intentionally descriptive/exploratory at the patient level. It
does not retrain, recalibrate, or otherwise revise the frozen Gate-5 model.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse
from scipy.stats import binomtest, hypergeom, spearmanr


ROOT = Path(__file__).resolve().parents[1]
INPUT_H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
PARAMETERS = ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_gene_parameters.tsv"
PROGRAM_GENES = ROOT / "results/gate3/gse184118_cnmf_program_top_genes.tsv"
CELL_CYCLE_GENES = ROOT / "config/gate3b_cell_cycle_genes.txt"
LOCK = ROOT / "config/gate7_singlecell_mechanism_lock.tsv"
FIGURE_LOCK = ROOT / "config/gate7_figure_contract.tsv"
OUT = ROOT / "results/gate7"
FIG = ROOT / "figures/gate7"
BASE_SEED = 20260820
N_RESAMPLES = 200
MIN_CATEGORY_CELLS = 20
CNMF_UNIVERSE = 18126


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def dense(x) -> np.ndarray:
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def gene_zscore(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    means = np.nanmean(matrix, axis=0)
    scales = np.nanstd(matrix, axis=0, ddof=0)
    zero = (~np.isfinite(scales)) | (scales == 0)
    safe = scales.copy()
    safe[zero] = 1.0
    z = (matrix - means) / safe
    z[:, zero] = 0.0
    return np.clip(z, -5.0, 5.0), means, scales


def weighted_score(z: np.ndarray, weights: np.ndarray) -> np.ndarray:
    return np.asarray(z @ weights / np.sum(np.abs(weights)), dtype=float)


def exact_high_low_test(scores: pd.Series, grades: pd.Series) -> dict[str, float]:
    keep = grades.isin(["low", "high"])
    s = scores.loc[keep].to_numpy(dtype=float)
    g = grades.loc[keep].to_numpy()
    n_high = int(np.sum(g == "high"))
    observed = float(np.mean(s[g == "high"]) - np.mean(s[g == "low"]))
    null = []
    for combo in itertools.combinations(range(len(s)), n_high):
        high = np.zeros(len(s), dtype=bool)
        high[list(combo)] = True
        null.append(float(np.mean(s[high]) - np.mean(s[~high])))
    null_arr = np.asarray(null)
    p = float(np.mean(np.abs(null_arr) >= abs(observed) - 1e-12))
    return {"effect_high_minus_low": observed, "exact_two_sided_p": p, "permutations": len(null)}


def exact_ordinal_spearman(scores: pd.Series, grades: pd.Series) -> dict[str, float]:
    coding = {"low": 1.0, "intermediate": 2.0, "high": 3.0}
    y = grades.map(coding).to_numpy(dtype=float)
    x = scores.to_numpy(dtype=float)
    observed = float(spearmanr(x, y).statistic)
    unique = sorted(set(itertools.permutations(y.tolist())))
    null = np.asarray([spearmanr(x, np.asarray(v)).statistic for v in unique], dtype=float)
    p = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
    return {"spearman_rho": observed, "exact_two_sided_p": p, "permutations": len(unique)}


def exact_spearman_permutation(x: np.ndarray, y: np.ndarray) -> tuple[float, float, int]:
    observed = float(spearmanr(x, y).statistic)
    null = np.asarray([spearmanr(x, y[list(p)]).statistic for p in itertools.permutations(range(len(y)))])
    p = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
    return observed, p, len(null)


def patient_pseudobulk(
    count_matrix: np.ndarray,
    total_counts: np.ndarray,
    patient: np.ndarray,
    patient_order: list[str],
    weights: np.ndarray,
    selected: dict[str, np.ndarray] | None = None,
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    summed = []
    libraries = []
    n_cells = []
    for p in patient_order:
        idx = np.flatnonzero(patient == p) if selected is None else selected[p]
        summed.append(np.asarray(count_matrix[idx].sum(axis=0), dtype=float))
        libraries.append(float(total_counts[idx].sum()))
        n_cells.append(int(len(idx)))
    summed_arr = np.vstack(summed)
    lib = np.asarray(libraries)
    log_cpm = np.log2(summed_arr / lib[:, None] * 1e6 + 1.0)
    z, _, _ = gene_zscore(log_cpm)
    scores = weighted_score(z, weights)
    table = pd.DataFrame({"patient_id": patient_order, "n_primary_malignant_cells": n_cells, "library_size": lib, "score": scores})
    return table, log_cpm, z


def savefig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="paper")

    params = pd.read_csv(PARAMETERS, sep="\t")
    genes = params["gene_symbol"].astype(str).tolist()
    weights = params["calibrated_standardized_logit_coefficient"].to_numpy(dtype=float)
    if len(genes) != 30 or len(set(genes)) != 30:
        raise RuntimeError("Frozen signature is not exactly 30 unique genes")

    adata = ad.read_h5ad(INPUT_H5AD, backed="r")
    obs_all = adata.obs.copy()
    var_index = pd.Index(adata.var_names.astype(str))
    coverage = params[["gene_symbol", "calibrated_standardized_logit_coefficient"]].copy()
    coverage["present_in_h5ad"] = coverage["gene_symbol"].isin(var_index)
    coverage["var_index_occurrences"] = coverage["gene_symbol"].map(pd.Series(var_index).value_counts()).fillna(0).astype(int)
    coverage.to_csv(OUT / "gate7_signature_gene_coverage.tsv", sep="\t", index=False)
    available = coverage.loc[coverage["present_in_h5ad"], "gene_symbol"].tolist()
    if len(available) < 27:
        raise RuntimeError(f"Only {len(available)}/30 frozen genes present; locked coverage gate failed")
    if available != genes:
        raise RuntimeError("A missing signature gene would require a predeclared partial-score implementation; halted")

    strict_mask = obs_all["strict_conventional_central"].astype(bool).to_numpy()
    strict_obs = obs_all.loc[strict_mask].copy()
    strict_cells = strict_obs.index.astype(str)
    strict = adata[strict_mask, genes].to_memory()
    x = dense(strict.X).astype(float)
    counts = dense(strict.layers["counts"]).astype(float)
    if counts.size == 0 or not np.allclose(counts, np.round(counts)) or np.nanmin(counts) < 0:
        raise RuntimeError("layers[counts] is not a nonnegative integer matrix")
    if np.allclose(x, np.round(x)):
        raise RuntimeError("adata.X unexpectedly appears integer rather than log-normalized")

    # Patient-internal cellular localization score.
    cellular_z = np.zeros_like(x, dtype=float)
    zero_variance_rows = []
    for p in strict_obs["patient_id"].astype(str).unique():
        idx = np.flatnonzero(strict_obs["patient_id"].astype(str).to_numpy() == p)
        z, _, scales = gene_zscore(x[idx])
        cellular_z[idx] = z
        for gene, scale in zip(genes, scales):
            if not np.isfinite(scale) or scale == 0:
                zero_variance_rows.append({"patient_id": p, "gene_symbol": gene})
    strict_obs["gate7_localization_score"] = weighted_score(cellular_z, weights)
    strict_obs["gate7_P7_usage"] = pd.to_numeric(strict_obs["cnmf_P7_usage"], errors="coerce")
    strict_obs["umap_1"] = np.asarray(adata.obsm["X_umap"])[strict_mask, 0]
    strict_obs["umap_2"] = np.asarray(adata.obsm["X_umap"])[strict_mask, 1]
    strict_obs.reset_index(names="cell_id").to_csv(OUT / "gate7_cellular_localization_scores.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(zero_variance_rows, columns=["patient_id", "gene_symbol"]).to_csv(
        OUT / "gate7_within_patient_zero_variance_genes.tsv", sep="\t", index=False
    )

    # Patient-balanced cell-type summaries and gene dot-plot source data.
    patient_values = []
    gene_values = []
    patient_arr_strict = strict_obs["patient_id"].astype(str).to_numpy()
    celltype_arr = strict_obs["cell_type_broad"].astype(str).to_numpy()
    for (p, ct), frame in strict_obs.groupby(["patient_id", "cell_type_broad"], observed=True):
        idx = np.flatnonzero((patient_arr_strict == str(p)) & (celltype_arr == str(ct)))
        eligible = len(idx) >= MIN_CATEGORY_CELLS
        patient_values.append(
            {
                "patient_id": str(p),
                "grade": str(frame["grade_canonical"].iloc[0]),
                "cell_type_broad": str(ct),
                "n_cells": len(idx),
                "eligible_20_cells": eligible,
                "median_localization_score": float(frame["gate7_localization_score"].median()),
                "mean_localization_score": float(frame["gate7_localization_score"].mean()),
            }
        )
        if eligible:
            for j, gene in enumerate(genes):
                gene_values.append(
                    {
                        "patient_id": str(p),
                        "cell_type_broad": str(ct),
                        "gene_symbol": gene,
                        "n_cells": len(idx),
                        "detection_fraction": float(np.mean(counts[idx, j] > 0)),
                        "mean_log1p_expression": float(np.mean(x[idx, j])),
                    }
                )
    patient_celltype = pd.DataFrame(patient_values)
    patient_celltype.to_csv(OUT / "gate7_patient_celltype_score_summary.tsv", sep="\t", index=False)
    gene_celltype_patient = pd.DataFrame(gene_values)
    gene_celltype_patient.to_csv(OUT / "gate7_patient_celltype_gene_summary.tsv.gz", sep="\t", index=False, compression="gzip")
    celltype_summary = (
        patient_celltype.loc[patient_celltype["eligible_20_cells"]]
        .groupby("cell_type_broad", observed=True)
        .agg(
            n_eligible_patients=("patient_id", "nunique"),
            patient_balanced_median_score=("median_localization_score", "mean"),
            median_of_patient_medians=("median_localization_score", "median"),
        )
        .reset_index()
    )
    celltype_summary.to_csv(OUT / "gate7_celltype_localization_summary.tsv", sep="\t", index=False)

    dot = (
        gene_celltype_patient.groupby(["cell_type_broad", "gene_symbol"], observed=True)
        .agg(
            n_eligible_patients=("patient_id", "nunique"),
            patient_balanced_detection=("detection_fraction", "mean"),
            patient_balanced_mean_log1p=("mean_log1p_expression", "mean"),
        )
        .reset_index()
    )
    dot["expression_z_across_celltypes"] = dot.groupby("gene_symbol")["patient_balanced_mean_log1p"].transform(
        lambda v: (v - v.mean()) / (v.std(ddof=0) if v.std(ddof=0) > 0 else 1.0)
    )
    dot.to_csv(OUT / "gate7_celltype_gene_dotplot_source.tsv", sep="\t", index=False)

    # Malignant-versus-other paired patient summaries.
    paired = []
    for p, frame in strict_obs.groupby("patient_id", observed=True):
        malignant = frame.loc[frame["primary_malignant"].astype(bool), "gate7_localization_score"]
        other = frame.loc[~frame["primary_malignant"].astype(bool), "gate7_localization_score"]
        paired.append(
            {
                "patient_id": str(p),
                "grade": str(frame["grade_canonical"].iloc[0]),
                "n_primary_malignant": len(malignant),
                "n_other_strict_central": len(other),
                "median_primary_malignant": float(malignant.median()) if len(malignant) else np.nan,
                "median_other": float(other.median()) if len(other) else np.nan,
                "median_difference_malignant_minus_other": float(malignant.median() - other.median()) if len(malignant) and len(other) else np.nan,
            }
        )
    paired_df = pd.DataFrame(paired)
    paired_df.to_csv(OUT / "gate7_malignant_specificity_patient_pairs.tsv", sep="\t", index=False)
    valid_diff = paired_df["median_difference_malignant_minus_other"].dropna()
    sign_p = float(binomtest(int((valid_diff > 0).sum()), len(valid_diff), 0.5, alternative="two-sided").pvalue) if len(valid_diff) else np.nan

    # Patient-level primary malignant pseudobulk.
    primary_mask = strict_obs["primary_malignant"].astype(bool).to_numpy()
    primary_counts = counts[primary_mask]
    primary_patient = strict_obs.loc[primary_mask, "patient_id"].astype(str).to_numpy()
    primary_total = strict_obs.loc[primary_mask, "total_counts"].to_numpy(dtype=float)
    grade_order = {"low": 0, "intermediate": 1, "high": 2}
    patient_meta = (
        strict_obs.loc[primary_mask, ["patient_id", "grade_canonical"]]
        .drop_duplicates()
        .assign(_order=lambda d: d["grade_canonical"].astype(str).map(grade_order))
        .sort_values(["_order", "patient_id"])
    )
    patient_order = patient_meta["patient_id"].astype(str).tolist()
    grade_series = patient_meta.set_index(patient_meta["patient_id"].astype(str))["grade_canonical"].astype(str).reindex(patient_order)
    pb, log_cpm, pb_z = patient_pseudobulk(primary_counts, primary_total, primary_patient, patient_order, weights)
    pb["grade"] = grade_series.to_numpy()
    p7_patient = strict_obs.loc[primary_mask].groupby("patient_id", observed=True)["gate7_P7_usage"].mean()
    pb["mean_malignant_P7_usage"] = pb["patient_id"].map(p7_patient).astype(float)
    pb.to_csv(OUT / "gate7_patient_malignant_pseudobulk_scores.tsv", sep="\t", index=False)
    pd.DataFrame(log_cpm, index=patient_order, columns=genes).rename_axis("patient_id").to_csv(
        OUT / "gate7_patient_malignant_log2cpm.tsv", sep="\t"
    )
    pd.DataFrame(pb_z, index=patient_order, columns=genes).rename_axis("patient_id").to_csv(
        OUT / "gate7_patient_malignant_gene_zscores.tsv", sep="\t"
    )

    score_series = pb.set_index("patient_id")["score"].reindex(patient_order)
    grades = pb.set_index("patient_id")["grade"].reindex(patient_order)
    high_low = exact_high_low_test(score_series, grades)
    ordinal = exact_ordinal_spearman(score_series, grades)
    p7_rho, p7_p, p7_perm = exact_spearman_permutation(
        pb["score"].to_numpy(dtype=float), pb["mean_malignant_P7_usage"].to_numpy(dtype=float)
    )

    # 200 patient-balanced malignant-cell resamples.
    primary_index_by_patient = {p: np.flatnonzero(primary_patient == p) for p in patient_order}
    resample_rows = []
    for i in range(N_RESAMPLES):
        rng = np.random.default_rng(BASE_SEED + i)
        selected = {
            p: np.sort(rng.choice(idx, size=min(1000, len(idx)), replace=False))
            for p, idx in primary_index_by_patient.items()
        }
        draw, _, _ = patient_pseudobulk(primary_counts, primary_total, primary_patient, patient_order, weights, selected=selected)
        draw_scores = draw.set_index("patient_id")["score"].reindex(patient_order)
        test = exact_high_low_test(draw_scores, grades)
        ord_test = exact_ordinal_spearman(draw_scores, grades)
        resample_rows.append(
            {
                "draw": i + 1,
                "seed": BASE_SEED + i,
                "cells_per_patient_target": 1000,
                **test,
                "ordinal_spearman_rho": ord_test["spearman_rho"],
                "ordinal_exact_two_sided_p": ord_test["exact_two_sided_p"],
            }
        )
    resamples = pd.DataFrame(resample_rows)
    resamples.to_csv(OUT / "gate7_patient_balanced_resampling_200.tsv", sep="\t", index=False)

    # Within-patient cellular concordance with P7; no cell-level inference P values.
    within_p7 = []
    for p, frame in strict_obs.loc[strict_obs["primary_malignant"].astype(bool)].groupby("patient_id", observed=True):
        valid = frame[["gate7_localization_score", "gate7_P7_usage"]].dropna()
        rho = float(spearmanr(valid.iloc[:, 0], valid.iloc[:, 1]).statistic) if len(valid) >= 3 else np.nan
        within_p7.append({"patient_id": str(p), "grade": str(frame["grade_canonical"].iloc[0]), "n_cells": len(valid), "spearman_rho": rho})
    within_p7_df = pd.DataFrame(within_p7)
    within_p7_df.to_csv(OUT / "gate7_within_patient_score_P7_correlations.tsv", sep="\t", index=False)

    # Locked top-50 cNMF overlap.
    top = pd.read_csv(PROGRAM_GENES, sep="\t")
    top = top.loc[top["rank"] <= 50].copy()
    program_labels = top[["program", "program_label"]].drop_duplicates().set_index("program")["program_label"]
    signature_set = set(genes)
    overlap_rows = []
    for program in [f"P{i}" for i in range(1, 8)]:
        pgenes = set(top.loc[top["program"] == program, "gene"].astype(str))
        overlap = sorted(signature_set & pgenes)
        k = len(overlap)
        pvalue = float(hypergeom.sf(k - 1, CNMF_UNIVERSE, len(signature_set), len(pgenes)))
        overlap_rows.append(
            {
                "program": program,
                "program_label": program_labels.get(program, ""),
                "top_gene_set_size": len(pgenes),
                "signature_size": len(signature_set),
                "overlap_count": k,
                "overlap_genes": ";".join(overlap),
                "hypergeometric_p": pvalue,
            }
        )
    overlaps = pd.DataFrame(overlap_rows)
    overlaps["BH_FDR"] = bh_fdr(overlaps["hypergeometric_p"].to_numpy())
    overlaps.to_csv(OUT / "gate7_signature_cnmf_top50_overlap.tsv", sep="\t", index=False)

    cycle = {line.strip() for line in CELL_CYCLE_GENES.read_text().splitlines() if line.strip()}
    cycle_overlap = sorted(signature_set & cycle)

    # Compact, machine-readable statistics table.
    statistics = pd.DataFrame(
        [
            {"analysis": "pseudobulk_high_minus_low", "estimate": high_low["effect_high_minus_low"], "p_value": high_low["exact_two_sided_p"], "n_units": 5, "interpretation": "exploratory exact patient-label permutation"},
            {"analysis": "pseudobulk_ordinal_grade", "estimate": ordinal["spearman_rho"], "p_value": ordinal["exact_two_sided_p"], "n_units": 6, "interpretation": "exploratory exact multiset permutation"},
            {"analysis": "pseudobulk_score_vs_mean_P7", "estimate": p7_rho, "p_value": p7_p, "n_units": 6, "interpretation": "patient-level exact Spearman permutation"},
            {"analysis": "malignant_minus_other_sign", "estimate": float(np.nanmedian(valid_diff)) if len(valid_diff) else np.nan, "p_value": sign_p, "n_units": len(valid_diff), "interpretation": "paired patient median difference; exact sign test"},
            {"analysis": "within_patient_score_P7_median_rho", "estimate": float(within_p7_df["spearman_rho"].median()), "p_value": np.nan, "n_units": len(within_p7_df), "interpretation": "descriptive median of patient-specific cell-level correlations"},
        ]
    )
    statistics.to_csv(OUT / "gate7_locked_statistics.tsv", sep="\t", index=False)

    # G7_F01: standard UMAP feature plot.
    fig, ax = plt.subplots(figsize=(6.3, 5.2))
    score = strict_obs["gate7_localization_score"].to_numpy(dtype=float)
    lim = float(np.nanquantile(np.abs(score), 0.98))
    plot_order = np.argsort(score)
    sca = ax.scatter(
        strict_obs["umap_1"].to_numpy()[plot_order],
        strict_obs["umap_2"].to_numpy()[plot_order],
        c=score[plot_order], s=2.2, linewidths=0, cmap="coolwarm", norm=TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim), rasterized=True,
    )
    ax.set(title="Frozen 30-gene localization score", xlabel="UMAP 1", ylabel="UMAP 2")
    fig.colorbar(sca, ax=ax, label="within-patient centered score")
    savefig(fig, "G7_F01_signature_score_UMAP")

    # G7_F02: standard dot plot.
    ct_order = celltype_summary.sort_values("patient_balanced_median_score")["cell_type_broad"].astype(str).tolist()
    dot_plot = dot.loc[dot["cell_type_broad"].astype(str).isin(ct_order)].copy()
    dot_plot["ct_code"] = pd.Categorical(dot_plot["cell_type_broad"].astype(str), categories=ct_order, ordered=True).codes
    dot_plot["gene_code"] = pd.Categorical(dot_plot["gene_symbol"], categories=genes, ordered=True).codes
    fig, ax = plt.subplots(figsize=(12.5, max(4.2, 0.48 * len(ct_order) + 1.5)))
    points = ax.scatter(
        dot_plot["gene_code"], dot_plot["ct_code"],
        s=10 + 115 * dot_plot["patient_balanced_detection"],
        c=dot_plot["expression_z_across_celltypes"], cmap="RdBu_r", vmin=-2.5, vmax=2.5, edgecolors="black", linewidths=0.18,
    )
    ax.set_xticks(range(len(genes)), genes, rotation=90)
    ax.set_yticks(range(len(ct_order)), ct_order)
    ax.set(xlabel="Frozen model gene", ylabel="Broad cell type", title="Patient-balanced expression and detection")
    fig.colorbar(points, ax=ax, label="mean expression z-score")
    savefig(fig, "G7_F02_signature_gene_celltype_dotplot")

    # G7_F03: patient score by grade.
    grade_categories = ["low", "intermediate", "high"]
    fig, ax = plt.subplots(figsize=(5.0, 4.6))
    sns.boxplot(data=pb, x="grade", y="score", order=grade_categories, width=0.48, showfliers=False, color="white", ax=ax)
    sns.stripplot(data=pb, x="grade", y="score", order=grade_categories, hue="grade", palette={"low": "#4C78A8", "intermediate": "#F2CF5B", "high": "#D62728"}, size=7, jitter=0.08, legend=False, ax=ax)
    for _, row in pb.iterrows():
        xpos = grade_categories.index(row["grade"])
        ax.text(xpos + 0.08, row["score"], row["patient_id"], fontsize=7, va="center")
    ax.set(title=f"Malignant pseudobulk score (exact P={high_low['exact_two_sided_p']:.3g})", xlabel="Grade", ylabel="frozen-weight score")
    savefig(fig, "G7_F03_patient_pseudobulk_score_by_grade")

    # G7_F04: standard patient x gene heatmap, no supervised clustering.
    row_labels = [f"{p} ({g})" for p, g in zip(patient_order, grades.to_numpy())]
    fig, ax = plt.subplots(figsize=(12.5, 4.5))
    sns.heatmap(pd.DataFrame(pb_z, index=row_labels, columns=genes), cmap="RdBu_r", center=0, vmin=-2.5, vmax=2.5, ax=ax, cbar_kws={"label": "patient gene z-score"})
    ax.set(xlabel="Frozen model gene", ylabel="Patient", title="Primary-malignant pseudobulk expression")
    savefig(fig, "G7_F04_patient_by_signature_gene_heatmap")

    # G7_F05: standard enrichment dot plot showing every program.
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    plot_overlap = overlaps.iloc[::-1].copy()
    y = np.arange(len(plot_overlap))
    neglog = -np.log10(np.maximum(plot_overlap["BH_FDR"].to_numpy(dtype=float), 1e-300))
    dots = ax.scatter(plot_overlap["overlap_count"], y, s=45 + 35 * plot_overlap["overlap_count"], c=neglog, cmap="viridis", edgecolors="black", linewidths=0.4)
    ax.set_yticks(y, [f"{r.program}: {r.program_label}" for r in plot_overlap.itertuples()])
    ax.set(xlabel="30-gene overlap with program top 50", ylabel="cNMF program", title="Locked hypergeometric overlap")
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True))
    fig.colorbar(dots, ax=ax, label="−log10(BH FDR)")
    savefig(fig, "G7_F05_signature_cnmf_overlap_dotplot")

    # G7_F06: patient-level score versus P7.
    fig, ax = plt.subplots(figsize=(5.2, 4.6))
    palette = {"low": "#4C78A8", "intermediate": "#F2CF5B", "high": "#D62728"}
    for _, row in pb.iterrows():
        ax.scatter(row["mean_malignant_P7_usage"], row["score"], s=55, color=palette[row["grade"]], edgecolor="black", linewidth=0.5)
        ax.text(row["mean_malignant_P7_usage"], row["score"], " " + row["patient_id"], fontsize=7, va="center")
    ax.set(xlabel="mean malignant-cell cNMF P7 usage", ylabel="pseudobulk 30-gene score", title=f"Patient-level proliferation concordance\nSpearman ρ={p7_rho:.2f}, exact P={p7_p:.3g}")
    savefig(fig, "G7_F06_patient_score_vs_P7_scatter")

    # G7_F07: conventional violin/strip rendering with deterministic cap.
    render = []
    for ct, frame in strict_obs.groupby("cell_type_broad", observed=True):
        if len(frame) > 1000:
            frame = frame.sample(1000, random_state=BASE_SEED)
        render.append(frame)
    render_df = pd.concat(render)
    ct_order_violin = celltype_summary.sort_values("patient_balanced_median_score")["cell_type_broad"].astype(str).tolist()
    fig, ax = plt.subplots(figsize=(8.0, max(4.8, 0.55 * len(ct_order_violin))))
    sns.violinplot(data=render_df, y="cell_type_broad", x="gate7_localization_score", order=ct_order_violin, inner=None, cut=0, color="#B7C9E2", linewidth=0.5, ax=ax)
    eligible_pts = patient_celltype.loc[patient_celltype["eligible_20_cells"]]
    sns.stripplot(data=eligible_pts, y="cell_type_broad", x="median_localization_score", order=ct_order_violin, color="black", size=3.5, jitter=0.12, ax=ax)
    ax.axvline(0, color="grey", linewidth=0.8, linestyle="--")
    ax.set(xlabel="within-patient centered localization score", ylabel="Broad cell type", title="Cellular distribution with patient medians")
    savefig(fig, "G7_F07_signature_score_by_celltype_violin")

    audit = {
        "status": "COMPLETE",
        "model_revision_performed": False,
        "external_GSE299759_used_for_revision": False,
        "input_h5ad": str(INPUT_H5AD.relative_to(ROOT)),
        "input_h5ad_sha256": sha256(INPUT_H5AD),
        "lock_sha256": sha256(LOCK),
        "figure_lock_sha256": sha256(FIGURE_LOCK),
        "parameter_file_sha256": sha256(PARAMETERS),
        "n_all_cells": int(adata.n_obs),
        "n_strict_central_cells": int(strict_mask.sum()),
        "n_strict_central_patients": int(strict_obs["patient_id"].nunique()),
        "n_primary_malignant_cells": int(primary_mask.sum()),
        "signature_coverage": int(len(available)),
        "counts_nonnegative_integer": True,
        "X_noninteger_log_normalized": True,
        "cell_cycle_reference_overlap_count": len(cycle_overlap),
        "cell_cycle_reference_overlap_genes": cycle_overlap,
        "spatial_status": "NOT_EVALUABLE_NO_DISEASE_MATCHED_LOCAL_ASSET",
        "spatial_excluded_asset": "GSE293065_osteosarcoma",
        "primary_high_minus_low": high_low,
        "ordinal_grade_sensitivity": ordinal,
        "patient_score_vs_P7": {"spearman_rho": p7_rho, "exact_two_sided_p": p7_p, "permutations": p7_perm},
        "resampling": {
            "draws": N_RESAMPLES,
            "fraction_positive_high_minus_low": float(np.mean(resamples["effect_high_minus_low"] > 0)),
            "median_high_minus_low": float(resamples["effect_high_minus_low"].median()),
            "min_high_minus_low": float(resamples["effect_high_minus_low"].min()),
            "max_high_minus_low": float(resamples["effect_high_minus_low"].max()),
        },
    }
    (OUT / "gate7_audit_summary.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n")
    adata.file.close()

    # Manifest last, excluding itself.
    manifest_rows = []
    for path in sorted(list(OUT.glob("*")) + list(FIG.glob("*"))):
        if path.is_file() and path.name != "gate7_output_manifest.tsv":
            manifest_rows.append({"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(manifest_rows).to_csv(OUT / "gate7_output_manifest.tsv", sep="\t", index=False)
    print(json.dumps(audit, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
