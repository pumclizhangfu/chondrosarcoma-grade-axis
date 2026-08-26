#!/usr/bin/env python3
"""Project frozen Gate-3 cNMF programs and audit patient recurrence."""

from __future__ import annotations

import hashlib
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from cnmf import cNMF
from cnmf.cnmf import load_df_from_npz
from scipy import sparse
from scipy.optimize import linear_sum_assignment


plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_malignancy_annotated.h5ad"
DISCOVERY = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate3_cnmf_discovery_counts.h5ad"
OUTPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate3_programs.h5ad"
RESULTS = ROOT / "results" / "gate3"
FIGURES = RESULTS / "figures"
CNMF_DIR = RESULTS / "cnmf"
CNMF_NAME = "GSE184118_balanced"
USAGE_OUT = RESULTS / "gse184118_cnmf_projected_usage.tsv.gz"
RECURRENCE_OUT = RESULTS / "gse184118_cnmf_program_patient_recurrence.tsv"
PROGRAM_SUMMARY_OUT = RESULTS / "gse184118_cnmf_program_summary.tsv"
TOP_GENES_OUT = RESULTS / "gse184118_cnmf_program_top_genes.tsv"
STATE_USAGE_OUT = RESULTS / "gse184118_cnmf_state_usage.tsv"
PATIENT_USAGE_OUT = RESULTS / "gse184118_cnmf_patient_usage.tsv"
DENSITY_SENSITIVITY_OUT = RESULTS / "gse184118_cnmf_density_sensitivity.tsv"
GATE = RESULTS / "gate3_cnmf_projection_recurrence_gate.tsv"

K = 7
DENSITY = 0.5
HVGS = 3000
ACTIVITY_THRESHOLD = 0.10
MIN_ACTIVE_CELLS = 20
MIN_ACTIVE_FRACTION = 0.01

PROGRAM_LABELS = {
    "P1": "Translation-hypoxia/stress",
    "P2": "PRRX1-VCAN mesenchymal",
    "P3": "Ribosomal-collagen remodeling",
    "P4": "FRZB-CYTL1 stromal differentiation",
    "P5": "ACAN-MATN cartilage matrix",
    "P6": "AP-1/ECM stress response",
    "P7": "Cell cycle/proliferation",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def aggregate_to_discovery_genes(
    raw_counts: sparse.csr_matrix, source_var: pd.DataFrame, discovery_genes: pd.Index
) -> sparse.csr_matrix:
    symbols = source_var["gene_symbol"].astype(str).str.strip()
    target = discovery_genes.get_indexer(symbols)
    valid = target >= 0
    projection = sparse.csr_matrix(
        (
            np.ones(int(valid.sum()), dtype=np.int8),
            (np.flatnonzero(valid), target[valid]),
        ),
        shape=(len(symbols), len(discovery_genes)),
    )
    aggregated = (raw_counts @ projection).tocsr().astype(np.float64)
    aggregated.sum_duplicates()
    aggregated.eliminate_zeros()
    return aggregated


def cosine_alignment(base: pd.DataFrame, other: pd.DataFrame) -> pd.DataFrame:
    genes = base.index.intersection(other.index)
    left = base.loc[genes].to_numpy(dtype=float).T
    right = other.loc[genes].to_numpy(dtype=float).T
    left /= np.linalg.norm(left, axis=1, keepdims=True)
    right /= np.linalg.norm(right, axis=1, keepdims=True)
    similarity = left @ right.T
    rows, cols = linear_sum_assignment(-similarity)
    return pd.DataFrame(
        {
            "primary_program": [f"P{x + 1}" for x in rows],
            "sensitivity_program": [f"P{x + 1}" for x in cols],
            "cosine_similarity": [float(similarity[x, y]) for x, y in zip(rows, cols)],
        }
    )


def plot_results(
    obs: pd.DataFrame,
    umap: np.ndarray,
    primary_positions: np.ndarray,
    normalized_usage: pd.DataFrame,
    spectra_scores: pd.DataFrame,
    top_genes: pd.DataFrame,
    patient_usage: pd.DataFrame,
    recurrence: pd.DataFrame,
) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="white", font_scale=0.8)
    primary_cells = obs.index[primary_positions]
    primary_usage = normalized_usage.loc[primary_cells]
    primary_umap = umap[primary_positions]

    fig, axes = plt.subplots(2, 4, figsize=(14, 7.2), constrained_layout=True)
    for index, program in enumerate(PROGRAM_LABELS):
        ax = axes.flat[index]
        values = primary_usage[program].to_numpy()
        order = np.argsort(values)
        scatter = ax.scatter(
            primary_umap[order, 0],
            primary_umap[order, 1],
            c=values[order],
            s=2,
            cmap="viridis",
            linewidths=0,
            rasterized=True,
        )
        ax.set_title(f"{program}  {PROGRAM_LABELS[program]}", fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        fig.colorbar(scatter, ax=ax, fraction=0.046, pad=0.02)
    axes.flat[-1].axis("off")
    fig.savefig(FIGURES / "GSE184118_cnmf_program_usage_UMAP.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_cnmf_program_usage_UMAP.pdf", bbox_inches="tight")
    plt.close(fig)

    chosen_genes: list[str] = []
    for column in top_genes.columns:
        for gene in top_genes[column].head(10).astype(str):
            if gene not in chosen_genes:
                chosen_genes.append(gene)
    heat = spectra_scores.loc[chosen_genes, range(1, K + 1)].T.copy()
    heat.index = [f"P{x}" for x in range(1, K + 1)]
    heat = heat.apply(lambda col: (col - col.mean()) / (col.std(ddof=0) or 1), axis=0)
    fig, ax = plt.subplots(figsize=(6.5, 2.4))
    sns.heatmap(
        heat,
        cmap="vlag",
        center=0,
        xticklabels=True,
        yticklabels=True,
        ax=ax,
        cbar_kws={"shrink": 0.78},
    )
    ax.set_xlabel("Top program genes")
    ax.set_ylabel("cNMF program")
    ax.tick_params(axis="x", labelrotation=90, labelsize=6)
    ax.tick_params(axis="y", labelsize=7)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_cnmf_top_gene_heatmap.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_cnmf_top_gene_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)

    patient_heat = patient_usage.pivot(index="patient_id", columns="program", values="mean_usage")
    patient_heat = patient_heat.loc[:, list(PROGRAM_LABELS)]
    fig, ax = plt.subplots(figsize=(3.25, 2.25))
    sns.heatmap(
        patient_heat,
        cmap="mako",
        vmin=0,
        vmax=1,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 6.5},
        cbar_kws={"shrink": 0.80},
        ax=ax,
    )
    ax.set_xlabel("Program")
    ax.set_ylabel("Patient")
    ax.tick_params(axis="both", labelsize=6.5)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_cnmf_patient_mean_usage_heatmap.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_cnmf_patient_mean_usage_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)

    program_recurrence = recurrence.groupby("program", observed=True)["patient_presence"].sum().reindex(PROGRAM_LABELS)
    fig, ax = plt.subplots(figsize=(6.5, 2.2))
    sns.barplot(x=program_recurrence.index, y=program_recurrence.to_numpy(), color="#4C78A8", ax=ax)
    ax.axhline(3, color="#B2182B", linestyle="--", linewidth=1, label="3/6 recurrence gate")
    ax.set_ylim(0, 6.5)
    ax.set_xlabel("Program")
    ax.set_ylabel("Patients meeting presence rule")
    ax.legend(frameon=False)
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_cnmf_patient_recurrence_barplot.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_cnmf_patient_recurrence_barplot.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    cnmf = cNMF(output_dir=str(CNMF_DIR), name=CNMF_NAME)
    discovery_usage, spectra_scores, spectra_tpm, top_genes = cnmf.load_results(
        K, DENSITY, n_top_genes=100, norm_usage=True
    )
    programs = [f"P{x}" for x in range(1, K + 1)]
    discovery_usage.columns = programs

    source = ad.read_h5ad(SOURCE, backed="r")
    source_obs = source.obs.copy()
    source_var = source.var.copy()
    primary_mask = source_obs["primary_malignant"].astype(bool).to_numpy()
    sensitivity_mask = source_obs["sensitivity_malignant_scevan"].astype(bool).to_numpy()
    projection_mask = primary_mask | sensitivity_mask
    projection_positions = np.flatnonzero(projection_mask)
    primary_positions = np.flatnonzero(primary_mask)
    raw = source.layers["counts"][projection_positions, :]
    if not sparse.issparse(raw):
        raw = sparse.csr_matrix(raw)
    raw = raw.tocsr()

    discovery = ad.read_h5ad(DISCOVERY, backed="r")
    discovery_genes = discovery.var_names.copy()
    discovery.file.close()
    counts = aggregate_to_discovery_genes(raw, source_var, discovery_genes)
    library_size = np.asarray(counts.sum(axis=1)).ravel()
    if bool((library_size <= 0).any()):
        raise RuntimeError("Projection includes cells with zero counts after discovery-gene mapping")
    tpm = sparse.diags(1e6 / library_size) @ counts

    hvg_file = CNMF_DIR / CNMF_NAME / f"{CNMF_NAME}.overdispersed_genes.txt"
    hvg = pd.Index(hvg_file.read_text().splitlines())
    hvg_positions = discovery_genes.get_indexer(hvg)
    if bool((hvg_positions < 0).any()) or len(hvg) != HVGS:
        raise RuntimeError("Frozen cNMF HVGs do not match the discovery gene universe")
    tpm_stats = load_df_from_npz(cnmf.paths["tpm_stats"])
    std = tpm_stats.loc[hvg, "__std"].to_numpy(dtype=float)
    if bool((std <= 0).any()) or bool((~np.isfinite(std)).any()):
        raise RuntimeError("Invalid frozen TPM standard deviations")
    scaled_tpm = tpm[:, hvg_positions].multiply(1 / std).tocsr()
    frozen_spectra = spectra_tpm.loc[hvg, range(1, K + 1)].to_numpy(dtype=float).T / std
    raw_usage = cnmf.refit_usage(scaled_tpm, frozen_spectra)
    raw_usage = pd.DataFrame(raw_usage, index=source_obs.index[projection_positions], columns=programs)
    normalized_usage = raw_usage.div(raw_usage.sum(axis=1), axis=0)
    if bool((~np.isfinite(normalized_usage.to_numpy())).any()):
        raise RuntimeError("Non-finite projected program usage")

    shared = discovery_usage.index.intersection(normalized_usage.index)
    validation_correlations = {
        program: float(np.corrcoef(discovery_usage.loc[shared, program], normalized_usage.loc[shared, program])[0, 1])
        for program in programs
    }

    usage_export = normalized_usage.copy()
    usage_export.insert(0, "cell_id", usage_export.index)
    usage_export.insert(1, "primary_malignant", source_obs.loc[usage_export.index, "primary_malignant"].astype(bool).to_numpy())
    usage_export.insert(2, "sensitivity_malignant_scevan", source_obs.loc[usage_export.index, "sensitivity_malignant_scevan"].astype(bool).to_numpy())
    usage_export.to_csv(USAGE_OUT, sep="\t", index=False, compression="gzip")

    primary_cells = source_obs.index[primary_mask]
    primary_usage = normalized_usage.loc[primary_cells]
    recurrence_rows: list[dict[str, object]] = []
    for patient_id in sorted(source_obs.loc[primary_cells, "patient_id"].astype(str).unique()):
        cells = source_obs.index[primary_mask & source_obs["patient_id"].astype(str).eq(patient_id).to_numpy()]
        for program in programs:
            values = primary_usage.loc[cells, program]
            active = values >= ACTIVITY_THRESHOLD
            active_cells = int(active.sum())
            active_fraction = active_cells / len(values)
            recurrence_rows.append(
                {
                    "patient_id": patient_id,
                    "program": program,
                    "program_label": PROGRAM_LABELS[program],
                    "primary_malignant_cells": len(values),
                    "active_cells_usage_ge_0_10": active_cells,
                    "active_fraction": active_fraction,
                    "mean_usage": float(values.mean()),
                    "median_usage": float(values.median()),
                    "patient_presence": active_cells >= MIN_ACTIVE_CELLS and active_fraction >= MIN_ACTIVE_FRACTION,
                }
            )
    recurrence = pd.DataFrame(recurrence_rows)
    recurrence.to_csv(RECURRENCE_OUT, sep="\t", index=False)

    metadata = source_obs.loc[primary_cells, ["patient_id", "cell_state_preliminary"]].copy()
    usage_meta = primary_usage.join(metadata)
    state_usage = (
        usage_meta.groupby("cell_state_preliminary", observed=True)[programs]
        .agg(["mean", "median"])
    )
    state_usage.columns = [f"{program}_{stat}" for program, stat in state_usage.columns]
    state_usage.reset_index().to_csv(STATE_USAGE_OUT, sep="\t", index=False)
    patient_usage_wide = usage_meta.groupby("patient_id", observed=True)[programs].agg(["mean", "median"])
    patient_usage = patient_usage_wide.stack(level=0, future_stack=True).reset_index()
    patient_usage.columns = ["patient_id", "program", "mean_usage", "median_usage"]
    patient_usage["program_label"] = patient_usage["program"].map(PROGRAM_LABELS)
    patient_usage.to_csv(PATIENT_USAGE_OUT, sep="\t", index=False)

    top_long = []
    for program_number in range(1, K + 1):
        program = f"P{program_number}"
        for rank, gene in enumerate(top_genes[program_number].astype(str), start=1):
            top_long.append(
                {
                    "program": program,
                    "program_label": PROGRAM_LABELS[program],
                    "rank": rank,
                    "gene": gene,
                    "spectra_score": float(spectra_scores.loc[gene, program_number]),
                }
            )
    top_long_frame = pd.DataFrame(top_long)
    top_long_frame.to_csv(TOP_GENES_OUT, sep="\t", index=False)

    summary_rows = []
    for program in programs:
        patient_means = patient_usage.loc[patient_usage["program"] == program].sort_values(
            "mean_usage", ascending=False
        )
        recurrent_patients = int(recurrence.loc[recurrence["program"] == program, "patient_presence"].sum())
        top50 = top_long_frame.loc[
            (top_long_frame["program"] == program) & (top_long_frame["rank"] <= 50), "gene"
        ].tolist()
        ribosomal_fraction = np.mean([gene.startswith("RPL") or gene.startswith("RPS") for gene in top50])
        summary_rows.append(
            {
                "program": program,
                "program_label": PROGRAM_LABELS[program],
                "top_10_genes": ";".join(top50[:10]),
                "top_50_ribosomal_fraction": ribosomal_fraction,
                "highest_mean_usage_patient": patient_means.iloc[0]["patient_id"],
                "highest_patient_mean_usage": float(patient_means.iloc[0]["mean_usage"]),
                "second_highest_patient_mean_usage": float(patient_means.iloc[1]["mean_usage"]),
                "patient_dominance_ratio": float(
                    patient_means.iloc[0]["mean_usage"] / patient_means["mean_usage"].sum()
                ),
                "patients_meeting_presence_rule": recurrent_patients,
                "passes_recurrence_3_of_6": recurrent_patients >= 3,
                "projection_validation_correlation": validation_correlations[program],
            }
        )
    program_summary = pd.DataFrame(summary_rows)
    program_summary.to_csv(PROGRAM_SUMMARY_OUT, sep="\t", index=False)

    density_rows = []
    for sensitivity_density in [0.3, 0.7]:
        _, _, sensitivity_tpm, _ = cnmf.load_results(K, sensitivity_density, n_top_genes=50, norm_usage=True)
        aligned = cosine_alignment(spectra_tpm, sensitivity_tpm)
        aligned.insert(0, "sensitivity_density_threshold", sensitivity_density)
        density_rows.append(aligned)
    density_sensitivity = pd.concat(density_rows, ignore_index=True)
    density_sensitivity.to_csv(DENSITY_SENSITIVITY_OUT, sep="\t", index=False)

    source.file.close()
    final = ad.read_h5ad(SOURCE)
    full_usage = np.full((final.n_obs, K), np.nan, dtype=np.float32)
    full_usage[projection_positions, :] = normalized_usage.to_numpy(dtype=np.float32)
    final.obsm["X_cnmf_usage"] = full_usage
    dominant = np.full(final.n_obs, "not_projected", dtype=object)
    dominant[projection_positions] = np.asarray(programs, dtype=object)[np.argmax(full_usage[projection_positions], axis=1)]
    final.obs["cnmf_dominant_program"] = pd.Categorical(dominant, categories=["not_projected"] + programs)
    final.obs["cnmf_max_usage"] = np.nanmax(full_usage, axis=1)
    for index, program in enumerate(programs):
        final.obs[f"cnmf_{program}_usage"] = full_usage[:, index]
    final.uns["gate3_cnmf"] = {
        "cnmf_version": "1.7.1",
        "selected_k": K,
        "density_threshold": DENSITY,
        "local_neighborhood_fraction": 0.30,
        "nmf_replicates_per_k": 100,
        "candidate_k": list(range(4, 13)),
        "high_variance_genes": HVGS,
        "program_columns": programs,
        "program_labels": PROGRAM_LABELS,
        "usage_semantics": "row-normalized fixed-spectra cNMF usage on standard-deviation-scaled TPM HVGs",
        "projection_scope": "primary malignant union broader SCEVAN-tumor sensitivity set",
        "primary_recurrence_rule": "at least 20 cells and 1 percent of patient cells with normalized usage >=0.10",
        "grade_labels_used_for_discovery": False,
        "source_sha256": sha256(SOURCE),
        "discovery_sha256": sha256(DISCOVERY),
    }
    final.write_h5ad(OUTPUT, compression="gzip")

    plot_results(
        final.obs,
        np.asarray(final.obsm["X_umap"]),
        primary_positions,
        normalized_usage,
        spectra_scores,
        top_genes,
        patient_usage,
        recurrence,
    )

    checks = [
        ("selected K", K, 7),
        ("primary malignant cells projected", len(primary_cells), 10108),
        ("broader SCEVAN-tumor cells projected", int(sensitivity_mask.sum()), 10988),
        ("projected usage finite", bool(np.isfinite(normalized_usage.to_numpy()).all()), True),
        ("projected usage rows sum to one", bool(np.allclose(normalized_usage.sum(axis=1), 1)), True),
        ("minimum discovery reprojection correlation", min(validation_correlations.values()) >= 0.999, True),
        ("density sensitivity minimum cosine", float(density_sensitivity["cosine_similarity"].min()) >= 0.99, True),
        ("program summary complete", program_summary.shape[0], K),
        ("recurrence rows complete", recurrence.shape[0], 6 * K),
        ("final program usage matrix shape", str(final.obsm["X_cnmf_usage"].shape), str((final.n_obs, K))),
    ]
    gate = pd.DataFrame(
        [
            {
                "check": name,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if str(observed) == str(expected) else "FAIL",
            }
            for name, observed, expected in checks
        ]
    )
    gate.to_csv(GATE, sep="\t", index=False)
    if bool((gate["status"] != "PASS").any()):
        raise RuntimeError(f"Gate-3 projection checks failed: {gate.to_dict('records')}")
    print(
        f"PASS: projected K={K} programs to {len(normalized_usage)} SCEVAN-tumor cells; "
        f"{len(primary_cells)} primary malignant"
    )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
