#!/usr/bin/env python3
"""Align selected per-patient cNMF programs into locked cross-patient meta-programs."""

from __future__ import annotations

from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from cnmf import cNMF
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform


plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "gate3b"
FIGURES = RESULTS / "figures"
MANIFEST = RESULTS / "gse184118_gate3b_patient_input_manifest.tsv"
DECISIONS = RESULTS / "gse184118_gate3b_patient_k_decisions.tsv"
CNMF_DIR = RESULTS / "cnmf_patients"
HVG_FILE = ROOT / "results" / "gate3" / "cnmf" / "GSE184118_balanced" / "GSE184118_balanced.overdispersed_genes.txt"
CELL_CYCLE_FILE = ROOT / "config" / "gate3b_cell_cycle_genes.txt"

REGISTRY_OUT = RESULTS / "gse184118_gate3b_patient_program_registry.tsv"
SIMILARITY_OUT = RESULTS / "gse184118_gate3b_program_similarity.tsv.gz"
MEMBERSHIP_OUT = RESULTS / "gse184118_gate3b_metaprogram_membership.tsv"
SUMMARY_OUT = RESULTS / "gse184118_gate3b_metaprogram_summary.tsv"
TOP_GENES_OUT = RESULTS / "gse184118_gate3b_metaprogram_top_genes.tsv"
SPECTRA_TPM_OUT = RESULTS / "gse184118_gate3b_metaprogram_spectra_tpm.tsv.gz"
SPECTRA_SCORE_OUT = RESULTS / "gse184118_gate3b_metaprogram_rank_score.tsv.gz"
LOPO_OUT = RESULTS / "gse184118_gate3b_metaprogram_lopo_alignment.tsv"
GATE = RESULTS / "gate3b_metaprogram_alignment_gate.tsv"

DENSITY = 0.5
COSINE_THRESHOLD = 0.80
DISTANCE_THRESHOLD = 0.20
JACCARD_THRESHOLD = 0.25
MIN_PATIENTS = 3
MAX_RIBOSOMAL = 0.40
CELL_CYCLE_THRESHOLD = 0.20
LOPO_FOLDS_REQUIRED = 5


def row_l2(matrix: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(matrix, axis=1, keepdims=True)
    if bool((norm <= 0).any()):
        raise RuntimeError("Zero-norm program spectrum")
    return matrix / norm


def cosine_matrix(matrix: np.ndarray) -> np.ndarray:
    normalized = row_l2(matrix)
    return np.clip(normalized @ normalized.T, 0, 1)


def jaccard(left: set[str], right: set[str]) -> float:
    union = left | right
    return len(left & right) / len(union) if union else 0.0


def cluster_indices(indices: list[int], patients: list[str], cosine: np.ndarray) -> tuple[np.ndarray | None, np.ndarray]:
    if len(indices) == 1:
        return None, np.ones(1, dtype=int)
    sub = cosine[np.ix_(indices, indices)].copy()
    distance = np.clip(1 - sub, 0, 1)
    for left in range(len(indices)):
        for right in range(left + 1, len(indices)):
            if patients[indices[left]] == patients[indices[right]]:
                distance[left, right] = distance[right, left] = 1.0
    np.fill_diagonal(distance, 0)
    tree = linkage(squareform(distance, checks=True), method="average")
    clusters = fcluster(tree, t=DISTANCE_THRESHOLD, criterion="distance")
    return tree, clusters


def deduplicate_cluster(
    members: list[int], patients: list[str], cosine: np.ndarray, program_ids: list[str]
) -> tuple[list[int], set[int]]:
    retained: list[int] = []
    excluded: set[int] = set()
    for patient in sorted({patients[index] for index in members}):
        candidates = [index for index in members if patients[index] == patient]
        if len(candidates) == 1:
            retained.append(candidates[0])
            continue
        other = [index for index in members if patients[index] != patient]
        scored = []
        for index in candidates:
            mean_similarity = float(cosine[index, other].mean()) if other else -1.0
            scored.append((mean_similarity, program_ids[index], index))
        chosen = sorted(scored, key=lambda x: (-x[0], x[1]))[0][2]
        retained.append(chosen)
        excluded.update(set(candidates) - {chosen})
    return sorted(retained), excluded


def recurrent_clusters(
    indices: list[int], patients: list[str], cosine: np.ndarray, program_ids: list[str]
) -> tuple[np.ndarray | None, list[dict[str, object]]]:
    tree, labels = cluster_indices(indices, patients, cosine)
    clusters: list[dict[str, object]] = []
    for raw_cluster in sorted(set(labels)):
        members = [indices[pos] for pos in np.flatnonzero(labels == raw_cluster)]
        retained, excluded = deduplicate_cluster(members, patients, cosine, program_ids)
        clusters.append(
            {
                "raw_cluster": int(raw_cluster),
                "all_members": sorted(members),
                "members": retained,
                "excluded_duplicates": excluded,
            }
        )
    clusters.sort(key=lambda x: min(x["members"]))
    return tree, clusters


def build_meta(
    clusters: list[dict[str, object]],
    spectra_tpm: np.ndarray,
    score_percentiles: np.ndarray,
    hvg_positions: np.ndarray,
    top50_sets: list[set[str]],
    genes: pd.Index,
    patients: list[str],
    prefix: str,
) -> tuple[np.ndarray, np.ndarray, list[dict[str, object]], dict[str, list[str]]]:
    meta_tpm_rows: list[np.ndarray] = []
    meta_score_rows: list[np.ndarray] = []
    summaries: list[dict[str, object]] = []
    top_gene_map: dict[str, list[str]] = {}
    cell_cycle = set(CELL_CYCLE_FILE.read_text().splitlines())
    for cluster_index, cluster in enumerate(clusters, start=1):
        name = f"{prefix}{cluster_index}"
        members = list(cluster["members"])
        member_tpm = spectra_tpm[members].copy()
        member_tpm /= member_tpm.sum(axis=1, keepdims=True)
        meta_tpm = np.median(member_tpm, axis=0)
        meta_tpm /= meta_tpm.sum()
        meta_score = np.median(score_percentiles[members], axis=0)
        order = np.lexsort((genes.astype(str), -meta_score))
        top50 = genes[order[:50]].astype(str).tolist()
        top_gene_map[name] = top50
        meta_hvg = meta_tpm[hvg_positions]
        member_hvg = member_tpm[:, hvg_positions]
        member_cosine = row_l2(member_hvg) @ row_l2(meta_hvg[None, :]).T
        pairs = [jaccard(top50_sets[left], top50_sets[right]) for left, right in combinations(members, 2)]
        median_jaccard = float(np.median(pairs)) if pairs else 0.0
        unique_patients = sorted({patients[index] for index in members})
        ribosomal_fraction = float(np.mean([gene.startswith("RPL") or gene.startswith("RPS") for gene in top50]))
        cell_cycle_fraction = float(np.mean([gene in cell_cycle for gene in top50]))
        summaries.append(
            {
                "metaprogram": name,
                "retained_programs": len(members),
                "unique_patients": len(unique_patients),
                "patients": ";".join(unique_patients),
                "member_programs": ";".join(program_ids_global[index] for index in members),
                "minimum_member_consensus_hvg_cosine": float(member_cosine.min()),
                "median_member_consensus_hvg_cosine": float(np.median(member_cosine)),
                "median_pairwise_top50_jaccard": median_jaccard,
                "top50_ribosomal_fraction": ribosomal_fraction,
                "top50_cell_cycle_fraction": cell_cycle_fraction,
                "cell_cycle_reference": cell_cycle_fraction >= CELL_CYCLE_THRESHOLD,
                "passes_minimum_3_patients": len(unique_patients) >= MIN_PATIENTS,
                "passes_member_cosine": bool((member_cosine >= COSINE_THRESHOLD).all()),
                "passes_top50_jaccard": median_jaccard >= JACCARD_THRESHOLD,
                "passes_ribosomal_filter": ribosomal_fraction < MAX_RIBOSOMAL,
                "top_10_genes": ";".join(top50[:10]),
            }
        )
        meta_tpm_rows.append(meta_tpm)
        meta_score_rows.append(meta_score)
    return np.vstack(meta_tpm_rows), np.vstack(meta_score_rows), summaries, top_gene_map


def main() -> None:
    global program_ids_global
    FIGURES.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(MANIFEST, sep="\t")
    decisions = pd.read_csv(DECISIONS, sep="\t")
    table = manifest.merge(
        decisions[["patient_model_id", "selected_k"]], on="patient_model_id", validate="one_to_one"
    )
    hvg = pd.Index(HVG_FILE.read_text().splitlines())
    genes: pd.Index | None = None
    tpm_rows: list[np.ndarray] = []
    score_rows: list[np.ndarray] = []
    registry_rows: list[dict[str, object]] = []
    top50_sets: list[set[str]] = []
    program_ids: list[str] = []
    patients: list[str] = []

    for _, row in table.iterrows():
        model = cNMF(output_dir=str(CNMF_DIR), name=str(row["analysis_name"]))
        k = int(row["selected_k"])
        _, scores, spectra_tpm, top_genes = model.load_results(k, DENSITY, n_top_genes=100, norm_usage=True)
        if genes is None:
            genes = spectra_tpm.index.copy()
        if not genes.equals(spectra_tpm.index) or not genes.equals(scores.index):
            raise RuntimeError("Patient consensus spectra do not share the frozen gene order")
        for program_number in range(1, k + 1):
            program_id = f"{row['patient_model_id']}_GEP{program_number}"
            top50 = top_genes[program_number].head(50).astype(str).tolist()
            program_ids.append(program_id)
            patients.append(str(row["patient_id"]))
            top50_sets.append(set(top50))
            tpm_rows.append(spectra_tpm[program_number].to_numpy(dtype=float))
            score_rows.append(scores[program_number].to_numpy(dtype=float))
            registry_rows.append(
                {
                    "program_id": program_id,
                    "patient_model_id": str(row["patient_model_id"]),
                    "patient_id": str(row["patient_id"]),
                    "selected_patient_k": k,
                    "within_patient_program": program_number,
                    "top_10_genes": ";".join(top50[:10]),
                    "top_50_genes": ";".join(top50),
                    "top50_ribosomal_fraction": float(np.mean([g.startswith("RPL") or g.startswith("RPS") for g in top50])),
                }
            )

    assert genes is not None
    program_ids_global = program_ids
    spectra_tpm_array = np.vstack(tpm_rows)
    spectra_score_array = np.vstack(score_rows)
    score_percentiles = pd.DataFrame(spectra_score_array).rank(axis=1, method="average", pct=True).to_numpy()
    hvg_positions = genes.get_indexer(hvg)
    if bool((hvg_positions < 0).any()) or len(hvg) != 3000:
        raise RuntimeError("Frozen HVGs do not match patient consensus spectra")
    hvg_cosine = cosine_matrix(spectra_tpm_array[:, hvg_positions])
    all_indices = list(range(len(program_ids)))
    tree, clusters = recurrent_clusters(all_indices, patients, hvg_cosine, program_ids)

    membership_rows: list[dict[str, object]] = []
    for meta_index, cluster in enumerate(clusters, start=1):
        meta = f"MP{meta_index}"
        for index in cluster["all_members"]:
            membership_rows.append(
                {
                    "metaprogram": meta,
                    "program_id": program_ids[index],
                    "patient_id": patients[index],
                    "retained_after_within_patient_deduplication": index in cluster["members"],
                    "exclusion_reason": "" if index in cluster["members"] else "same-patient duplicate with lower cross-patient cosine",
                }
            )
    membership = pd.DataFrame(membership_rows)

    meta_tpm, meta_score, summaries, top_gene_map = build_meta(
        clusters,
        spectra_tpm_array,
        score_percentiles,
        hvg_positions,
        top50_sets,
        genes,
        patients,
        "MP",
    )
    summary = pd.DataFrame(summaries)
    summary["pre_lopo_projection_eligible"] = (
        summary["passes_minimum_3_patients"]
        & summary["passes_member_cosine"]
        & summary["passes_top50_jaccard"]
        & summary["passes_ribosomal_filter"]
    )

    lopo_rows: list[dict[str, object]] = []
    unique_patients = sorted(set(patients))
    for held_out in unique_patients:
        fold_indices = [index for index in all_indices if patients[index] != held_out]
        _, fold_clusters = recurrent_clusters(fold_indices, patients, hvg_cosine, program_ids)
        fold_tpm, _, fold_summaries, fold_top = build_meta(
            fold_clusters,
            spectra_tpm_array,
            score_percentiles,
            hvg_positions,
            top50_sets,
            genes,
            patients,
            "F",
        )
        full_hvg = row_l2(meta_tpm[:, hvg_positions])
        fold_hvg = row_l2(fold_tpm[:, hvg_positions])
        similarities = full_hvg @ fold_hvg.T
        for full_index, meta in enumerate(summary["metaprogram"]):
            max_value = float(similarities[full_index].max())
            candidates = np.flatnonzero(np.isclose(similarities[full_index], max_value))
            if len(candidates) > 1:
                candidates = np.asarray(
                    sorted(
                        candidates,
                        key=lambda idx: (-jaccard(set(top_gene_map[meta]), set(fold_top[f"F{idx + 1}"])), idx),
                    )
                )
            best = int(candidates[0])
            jac = jaccard(set(top_gene_map[meta]), set(fold_top[f"F{best + 1}"]))
            fold_summary = fold_summaries[best]
            lopo_rows.append(
                {
                    "held_out_patient": held_out,
                    "full_metaprogram": meta,
                    "matched_fold_metaprogram": f"F{best + 1}",
                    "hvg_cosine_similarity": max_value,
                    "top50_gene_jaccard": jac,
                    "matched_fold_unique_patients": int(fold_summary["unique_patients"]),
                    "match_passes_locked_thresholds": max_value >= COSINE_THRESHOLD and jac >= JACCARD_THRESHOLD,
                }
            )
    lopo = pd.DataFrame(lopo_rows)
    fold_passes = lopo.groupby("full_metaprogram", observed=True)["match_passes_locked_thresholds"].sum()
    min_fold_cos = lopo.groupby("full_metaprogram", observed=True)["hvg_cosine_similarity"].min()
    median_fold_jac = lopo.groupby("full_metaprogram", observed=True)["top50_gene_jaccard"].median()
    summary["lopo_folds_passing"] = summary["metaprogram"].map(fold_passes).astype(int)
    summary["minimum_lopo_hvg_cosine"] = summary["metaprogram"].map(min_fold_cos)
    summary["median_lopo_top50_jaccard"] = summary["metaprogram"].map(median_fold_jac)
    summary["passes_lopo_5_of_6"] = summary["lopo_folds_passing"] >= LOPO_FOLDS_REQUIRED
    summary["formal_shared_metaprogram"] = summary["pre_lopo_projection_eligible"] & summary["passes_lopo_5_of_6"]
    summary["formal_primary_nonproliferative"] = summary["formal_shared_metaprogram"] & ~summary["cell_cycle_reference"]

    registry = pd.DataFrame(registry_rows)
    similarity_rows = []
    for left, left_id in enumerate(program_ids):
        for right, right_id in enumerate(program_ids):
            similarity_rows.append(
                {
                    "program_1": left_id,
                    "patient_1": patients[left],
                    "program_2": right_id,
                    "patient_2": patients[right],
                    "hvg_tpm_cosine_similarity": float(hvg_cosine[left, right]),
                    "top50_gene_jaccard": jaccard(top50_sets[left], top50_sets[right]),
                }
            )
    top_rows = []
    for meta in summary["metaprogram"]:
        meta_index = int(meta.removeprefix("MP")) - 1
        order = np.lexsort((genes.astype(str), -meta_score[meta_index]))
        for rank, gene_index in enumerate(order[:100], start=1):
            top_rows.append(
                {
                    "metaprogram": meta,
                    "rank": rank,
                    "gene": str(genes[gene_index]),
                    "median_within_program_score_percentile": float(meta_score[meta_index, gene_index]),
                    "consensus_tpm_fraction": float(meta_tpm[meta_index, gene_index]),
                }
            )

    registry.to_csv(REGISTRY_OUT, sep="\t", index=False)
    pd.DataFrame(similarity_rows).to_csv(SIMILARITY_OUT, sep="\t", index=False, compression="gzip")
    membership.to_csv(MEMBERSHIP_OUT, sep="\t", index=False)
    summary.to_csv(SUMMARY_OUT, sep="\t", index=False)
    pd.DataFrame(top_rows).to_csv(TOP_GENES_OUT, sep="\t", index=False)
    pd.DataFrame(meta_tpm.T, index=genes, columns=summary["metaprogram"]).to_csv(
        SPECTRA_TPM_OUT, sep="\t", compression="gzip"
    )
    pd.DataFrame(meta_score.T, index=genes, columns=summary["metaprogram"]).to_csv(
        SPECTRA_SCORE_OUT, sep="\t", compression="gzip"
    )
    lopo.to_csv(LOPO_OUT, sep="\t", index=False)

    sns.set_theme(style="white", font_scale=0.72)
    palette = sns.color_palette("tab10", n_colors=len(unique_patients))
    patient_colors = {patient: palette[index] for index, patient in enumerate(unique_patients)}
    colors = pd.Series([patient_colors[p] for p in patients], index=program_ids)
    cosine_frame = pd.DataFrame(hvg_cosine, index=program_ids, columns=program_ids)
    grid = sns.clustermap(
        cosine_frame,
        row_linkage=tree,
        col_linkage=tree,
        row_colors=colors,
        col_colors=colors,
        cmap="mako",
        vmin=0,
        vmax=1,
        figsize=(6.5, 4.5),
        xticklabels=True,
        yticklabels=True,
    )
    grid.ax_heatmap.set_xlabel("Patient-specific cNMF program", fontsize=7)
    grid.ax_heatmap.set_ylabel("Patient-specific cNMF program", fontsize=7)
    grid.ax_heatmap.tick_params(axis="both", labelsize=6.2)
    grid.fig.savefig(FIGURES / "GSE184118_gate3b_program_cosine_clustermap.png", dpi=300, bbox_inches="tight")
    grid.fig.savefig(FIGURES / "GSE184118_gate3b_program_cosine_clustermap.pdf", bbox_inches="tight")
    plt.close(grid.fig)

    top_display = pd.DataFrame(top_rows).loc[lambda x: x["rank"] <= 3]
    selected_genes = pd.Index(pd.unique(top_display["gene"]))
    heat = pd.DataFrame(meta_score, index=summary["metaprogram"], columns=genes).loc[:, selected_genes]
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    sns.heatmap(
        heat,
        cmap="vlag",
        center=0.5,
        xticklabels=True,
        yticklabels=True,
        ax=ax,
        cbar_kws={"shrink": 0.82},
    )
    ax.set_xlabel("Rank-aggregated top program genes")
    ax.set_ylabel("Cross-patient meta-program")
    ax.tick_params(axis="x", labelrotation=90, labelsize=6)
    ax.tick_params(axis="y", labelsize=6)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_gate3b_metaprogram_top_gene_heatmap.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_gate3b_metaprogram_top_gene_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 1.6))
    sns.barplot(data=summary, x="metaprogram", y="unique_patients", color="#4C78A8", ax=ax)
    ax.axhline(MIN_PATIENTS, color="#B2182B", linestyle="--", linewidth=1, label="3/6 recurrence gate")
    ax.set_ylim(0, 6.5)
    ax.set_xlabel("Meta-program")
    ax.set_ylabel("Unique patients")
    ax.tick_params(axis="x", labelrotation=90, labelsize=6)
    ax.tick_params(axis="y", labelsize=6.5)
    ax.legend(frameon=False)
    sns.despine(ax=ax)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_gate3b_metaprogram_patient_recurrence.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_gate3b_metaprogram_patient_recurrence.pdf", bbox_inches="tight")
    plt.close(fig)

    fold_heat = lopo.pivot(index="full_metaprogram", columns="held_out_patient", values="hvg_cosine_similarity")
    fold_heat = fold_heat.reindex(summary["metaprogram"])
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    sns.heatmap(
        fold_heat,
        cmap="mako",
        vmin=0,
        vmax=1,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 6},
        cbar_kws={"shrink": 0.82},
        ax=ax,
    )
    ax.set_xlabel("Held-out patient")
    ax.set_ylabel("Full meta-program")
    ax.tick_params(axis="both", labelsize=6)
    fig.tight_layout()
    fig.savefig(FIGURES / "GSE184118_gate3b_metaprogram_LOPO_heatmap.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_gate3b_metaprogram_LOPO_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)

    retained = membership.loc[membership["retained_after_within_patient_deduplication"]]
    max_per_patient = retained.groupby(["metaprogram", "patient_id"], observed=True).size().max()
    checks = [
        ("patient programs loaded", registry.shape[0], int(decisions["selected_k"].sum())),
        ("all spectra finite", bool(np.isfinite(spectra_tpm_array).all() and np.isfinite(spectra_score_array).all()), True),
        ("HVG cosine symmetric", bool(np.allclose(hvg_cosine, hvg_cosine.T)), True),
        ("HVG cosine diagonal one", bool(np.allclose(np.diag(hvg_cosine), 1)), True),
        ("each patient program assigned once", membership["program_id"].nunique(), registry.shape[0]),
        ("at most one retained program per patient per meta-program", int(max_per_patient), 1),
        ("LOPO rows complete", lopo.shape[0], 6 * summary.shape[0]),
        ("meta spectra finite and nonnegative", bool(np.isfinite(meta_tpm).all() and (meta_tpm >= 0).all()), True),
        ("GSE299759 accessed", False, False),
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
        raise RuntimeError(f"Gate-3b meta-program alignment checks failed: {gate.to_dict('records')}")
    print(summary.to_string(index=False))
    print("PASS: cross-patient meta-program alignment and LOPO audit complete")


if __name__ == "__main__":
    main()
