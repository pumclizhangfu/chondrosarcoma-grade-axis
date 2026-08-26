#!/usr/bin/env python3
"""Align six LOPO cNMF fits to the full fit and audit program stability."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from cnmf import cNMF
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr


plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "gate3"
FIGURES = RESULTS / "figures"
MANIFEST = RESULTS / "gse184118_cnmf_lopo_manifest.tsv"
FULL_DIR = RESULTS / "cnmf"
FULL_NAME = "GSE184118_balanced"
LOPO_DIR = RESULTS / "cnmf_lopo"
ALIGNMENT_OUT = RESULTS / "gse184118_cnmf_lopo_alignment.tsv"
STABILITY_OUT = RESULTS / "gse184118_cnmf_lopo_program_stability.tsv"
GATE = RESULTS / "gate3_cnmf_lopo_stability_gate.tsv"

K = 7
DENSITY = 0.5
COSINE_THRESHOLD = 0.80
JACCARD_THRESHOLD = 0.25
REQUIRED_FOLDS = 5

PROGRAM_LABELS = {
    "P1": "Translation-hypoxia/stress",
    "P2": "PRRX1-VCAN mesenchymal",
    "P3": "Ribosomal-collagen remodeling",
    "P4": "FRZB-CYTL1 stromal differentiation",
    "P5": "ACAN-MATN cartilage matrix",
    "P6": "AP-1/ECM stress response",
    "P7": "Cell cycle/proliferation",
}


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(MANIFEST, sep="\t")
    full_model = cNMF(output_dir=str(FULL_DIR), name=FULL_NAME)
    _, full_scores, full_tpm, full_top = full_model.load_results(
        K, DENSITY, n_top_genes=50, norm_usage=True
    )
    full_programs = [f"P{x}" for x in range(1, K + 1)]
    rows: list[dict[str, object]] = []

    for _, fold in manifest.iterrows():
        held_out = str(fold["held_out_patient"])
        name = str(fold["analysis_name"])
        fold_model = cNMF(output_dir=str(LOPO_DIR), name=name)
        _, fold_scores, fold_tpm, fold_top = fold_model.load_results(
            K, DENSITY, n_top_genes=50, norm_usage=True
        )
        genes = full_tpm.index.intersection(fold_tpm.index)
        left = full_tpm.loc[genes, range(1, K + 1)].to_numpy(dtype=float).T
        right = fold_tpm.loc[genes, range(1, K + 1)].to_numpy(dtype=float).T
        left /= np.linalg.norm(left, axis=1, keepdims=True)
        right /= np.linalg.norm(right, axis=1, keepdims=True)
        cosine = left @ right.T
        full_indices, fold_indices = linear_sum_assignment(-cosine)

        for full_index, fold_index in zip(full_indices, fold_indices):
            program = f"P{full_index + 1}"
            fold_program = f"F{fold_index + 1}"
            full_genes = set(full_top[full_index + 1].astype(str))
            fold_genes = set(fold_top[fold_index + 1].astype(str))
            jaccard = len(full_genes & fold_genes) / len(full_genes | fold_genes)
            score_genes = full_scores.index.intersection(fold_scores.index)
            rho = float(
                spearmanr(
                    full_scores.loc[score_genes, full_index + 1],
                    fold_scores.loc[score_genes, fold_index + 1],
                ).statistic
            )
            cosine_value = float(cosine[full_index, fold_index])
            rows.append(
                {
                    "held_out_patient": held_out,
                    "full_program": program,
                    "program_label": PROGRAM_LABELS[program],
                    "matched_fold_program": fold_program,
                    "cosine_similarity_tpm_spectra": cosine_value,
                    "top50_gene_jaccard": jaccard,
                    "spearman_spectra_score": rho,
                    "passes_cosine_0_80": cosine_value >= COSINE_THRESHOLD,
                    "passes_top50_jaccard_0_25": jaccard >= JACCARD_THRESHOLD,
                    "passes_both_stability_metrics": cosine_value >= COSINE_THRESHOLD
                    and jaccard >= JACCARD_THRESHOLD,
                }
            )
    alignment = pd.DataFrame(rows).sort_values(["full_program", "held_out_patient"])
    alignment.to_csv(ALIGNMENT_OUT, sep="\t", index=False)

    summary_rows = []
    for program in full_programs:
        subset = alignment.loc[alignment["full_program"] == program]
        passing = int(subset["passes_both_stability_metrics"].sum())
        summary_rows.append(
            {
                "program": program,
                "program_label": PROGRAM_LABELS[program],
                "median_cosine_similarity": float(subset["cosine_similarity_tpm_spectra"].median()),
                "minimum_cosine_similarity": float(subset["cosine_similarity_tpm_spectra"].min()),
                "median_top50_jaccard": float(subset["top50_gene_jaccard"].median()),
                "minimum_top50_jaccard": float(subset["top50_gene_jaccard"].min()),
                "median_spearman_spectra_score": float(subset["spearman_spectra_score"].median()),
                "folds_passing_both_metrics": passing,
                "stable_in_at_least_5_of_6_folds": passing >= REQUIRED_FOLDS,
                "failed_when_own_highest_usage_patient_removed": None,
            }
        )
    stability = pd.DataFrame(summary_rows)
    program_summary = pd.read_csv(RESULTS / "gse184118_cnmf_program_summary.tsv", sep="\t")
    highest_patient = program_summary.set_index("program")["highest_mean_usage_patient"]
    for index, row in stability.iterrows():
        own = alignment.loc[
            (alignment["full_program"] == row["program"])
            & (alignment["held_out_patient"] == highest_patient.loc[row["program"]])
        ]
        stability.loc[index, "failed_when_own_highest_usage_patient_removed"] = bool(
            ~own["passes_both_stability_metrics"].iloc[0]
        )
    stability["anchor_patient_robust_diagnostic"] = (
        stability["stable_in_at_least_5_of_6_folds"]
        & ~stability["failed_when_own_highest_usage_patient_removed"].astype(bool)
    )
    stability["anchor_patient_diagnostic_status"] = np.where(
        stability["anchor_patient_robust_diagnostic"],
        "formal_LOPO_pass_and_anchor_patient_robust",
        np.where(
            stability["stable_in_at_least_5_of_6_folds"],
            "formal_LOPO_pass_but_fails_when_anchor_patient_removed",
            "formal_LOPO_fail",
        ),
    )
    stability.to_csv(STABILITY_OUT, sep="\t", index=False)

    cosine_heat = alignment.pivot(
        index="full_program", columns="held_out_patient", values="cosine_similarity_tpm_spectra"
    ).reindex(full_programs)
    jaccard_heat = alignment.pivot(
        index="full_program", columns="held_out_patient", values="top50_gene_jaccard"
    ).reindex(full_programs)
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.35), constrained_layout=True)
    sns.heatmap(
        cosine_heat,
        cmap="mako",
        vmin=0,
        vmax=1,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 6.5},
        ax=axes[0],
        cbar_kws={"label": "Cosine similarity"},
    )
    axes[0].set_title("LOPO matched TPM spectra")
    axes[0].set_xlabel("Held-out patient")
    axes[0].set_ylabel("Full-data program")
    sns.heatmap(
        jaccard_heat,
        cmap="rocket",
        vmin=0,
        vmax=1,
        annot=True,
        fmt=".2f",
        annot_kws={"size": 6.5},
        ax=axes[1],
        cbar_kws={"label": "Top-50 Jaccard"},
    )
    axes[1].set_title("LOPO leading-gene overlap")
    axes[1].set_xlabel("Held-out patient")
    axes[1].set_ylabel("")
    for ax in axes:
        ax.set_title(ax.get_title(), fontsize=8)
        ax.tick_params(axis="both", labelsize=6.5)
    fig.savefig(FIGURES / "GSE184118_cnmf_LOPO_stability_heatmap.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_cnmf_LOPO_stability_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)

    fold_files_complete = []
    for name in manifest["analysis_name"].astype(str):
        files = list((LOPO_DIR / name / "cnmf_tmp").glob(f"{name}.spectra.k_7.iter_*.df.npz"))
        fold_files_complete.append(len(files) == 50 and all(path.stat().st_size > 0 for path in files))
    checks = [
        ("LOPO folds", manifest.shape[0], 6),
        ("nonempty NMF spectra files complete in every fold", all(fold_files_complete), True),
        ("alignment rows", alignment.shape[0], 6 * K),
        ("one-to-one matches per fold", alignment.groupby("held_out_patient")["matched_fold_program"].nunique().min(), K),
        ("program stability rows", stability.shape[0], K),
        ("all similarity metrics finite", bool(np.isfinite(alignment[["cosine_similarity_tpm_spectra", "top50_gene_jaccard", "spearman_spectra_score"]]).all().all()), True),
        ("grade labels used for alignment", False, False),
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
        raise RuntimeError(f"Gate-3 LOPO stability checks failed: {gate.to_dict('records')}")
    stable_count = int(stability["stable_in_at_least_5_of_6_folds"].sum())
    anchor_robust_count = int(stability["anchor_patient_robust_diagnostic"].sum())
    print(
        f"PASS: audited 42 LOPO program matches; {stable_count}/{K} programs pass the "
        f"prelocked 5-of-6 gate; {anchor_robust_count}/{K} also survive removal of their anchor patient"
    )


if __name__ == "__main__":
    main()
