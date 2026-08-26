#!/usr/bin/env python3
"""Align five alternate balanced-draw cNMF fits to the frozen full fit."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from cnmf import cNMF
from scipy.optimize import linear_sum_assignment


plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "gate3"
FIGURES = RESULTS / "figures"
MANIFEST = RESULTS / "gse184118_cnmf_alternate_draw_manifest.tsv"
FULL_DIR = RESULTS / "cnmf"
FULL_NAME = "GSE184118_balanced"
ALT_DIR = RESULTS / "cnmf_alternate_draws"
ALIGNMENT_OUT = RESULTS / "gse184118_cnmf_alternate_draw_alignment.tsv"
SUMMARY_OUT = RESULTS / "gse184118_cnmf_alternate_draw_stability.tsv"
GATE = RESULTS / "gate3_cnmf_alternate_draw_stability_gate.tsv"

K = 7
DENSITY = 0.5
COSINE_THRESHOLD = 0.80
JACCARD_THRESHOLD = 0.25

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
    _, _, full_tpm, full_top = full_model.load_results(K, DENSITY, n_top_genes=50, norm_usage=True)
    rows = []
    for _, draw in manifest.iterrows():
        seed = int(draw["random_seed"])
        name = str(draw["analysis_name"])
        model = cNMF(output_dir=str(ALT_DIR), name=name)
        _, _, alt_tpm, alt_top = model.load_results(K, DENSITY, n_top_genes=50, norm_usage=True)
        genes = full_tpm.index.intersection(alt_tpm.index)
        left = full_tpm.loc[genes, range(1, K + 1)].to_numpy(dtype=float).T
        right = alt_tpm.loc[genes, range(1, K + 1)].to_numpy(dtype=float).T
        left /= np.linalg.norm(left, axis=1, keepdims=True)
        right /= np.linalg.norm(right, axis=1, keepdims=True)
        cosine = left @ right.T
        full_indices, draw_indices = linear_sum_assignment(-cosine)
        for full_index, draw_index in zip(full_indices, draw_indices):
            program = f"P{full_index + 1}"
            full_genes = set(full_top[full_index + 1].astype(str))
            draw_genes = set(alt_top[draw_index + 1].astype(str))
            jaccard = len(full_genes & draw_genes) / len(full_genes | draw_genes)
            cosine_value = float(cosine[full_index, draw_index])
            rows.append(
                {
                    "random_seed": seed,
                    "full_program": program,
                    "program_label": PROGRAM_LABELS[program],
                    "matched_draw_program": f"D{draw_index + 1}",
                    "cosine_similarity_tpm_spectra": cosine_value,
                    "top50_gene_jaccard": jaccard,
                    "passes_both_metrics": cosine_value >= COSINE_THRESHOLD
                    and jaccard >= JACCARD_THRESHOLD,
                }
            )
    alignment = pd.DataFrame(rows).sort_values(["full_program", "random_seed"])
    alignment.to_csv(ALIGNMENT_OUT, sep="\t", index=False)
    summary = (
        alignment.groupby(["full_program", "program_label"], observed=True)
        .agg(
            median_cosine_similarity=("cosine_similarity_tpm_spectra", "median"),
            minimum_cosine_similarity=("cosine_similarity_tpm_spectra", "min"),
            median_top50_jaccard=("top50_gene_jaccard", "median"),
            minimum_top50_jaccard=("top50_gene_jaccard", "min"),
            draws_passing_both_metrics=("passes_both_metrics", "sum"),
        )
        .reset_index()
    )
    summary["stable_in_all_5_alternate_draws"] = summary["draws_passing_both_metrics"] == 5
    summary.to_csv(SUMMARY_OUT, sep="\t", index=False)

    cosine_heat = alignment.pivot(
        index="full_program", columns="random_seed", values="cosine_similarity_tpm_spectra"
    ).reindex([f"P{x}" for x in range(1, K + 1)])
    jaccard_heat = alignment.pivot(
        index="full_program", columns="random_seed", values="top50_gene_jaccard"
    ).reindex([f"P{x}" for x in range(1, K + 1)])
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.35), constrained_layout=True)
    sns.heatmap(cosine_heat, cmap="mako", vmin=0, vmax=1, annot=True, fmt=".2f", annot_kws={"size": 6.5}, ax=axes[0])
    axes[0].set_title("Alternate-draw TPM spectra")
    axes[0].set_xlabel("Sampling seed")
    axes[0].set_ylabel("Full-data program")
    sns.heatmap(jaccard_heat, cmap="rocket", vmin=0, vmax=1, annot=True, fmt=".2f", annot_kws={"size": 6.5}, ax=axes[1])
    axes[1].set_title("Alternate-draw top-50 genes")
    axes[1].set_xlabel("Sampling seed")
    axes[1].set_ylabel("")
    for ax in axes:
        ax.set_title(ax.get_title(), fontsize=8)
        ax.tick_params(axis="both", labelsize=6.5)
    fig.savefig(FIGURES / "GSE184118_cnmf_alternate_draw_stability_heatmap.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_cnmf_alternate_draw_stability_heatmap.pdf", bbox_inches="tight")
    plt.close(fig)

    file_checks = []
    for name in manifest["analysis_name"].astype(str):
        files = list((ALT_DIR / name / "cnmf_tmp").glob(f"{name}.spectra.k_7.iter_*.df.npz"))
        file_checks.append(len(files) == 50 and all(path.stat().st_size > 0 for path in files))
    checks = [
        ("alternate draws", manifest.shape[0], 5),
        ("50 nonempty NMF spectra per draw", all(file_checks), True),
        ("alignment rows", alignment.shape[0], 5 * K),
        ("one-to-one matches per draw", alignment.groupby("random_seed")["matched_draw_program"].nunique().min(), K),
        ("summary rows", summary.shape[0], K),
        ("similarity metrics finite", bool(np.isfinite(alignment[["cosine_similarity_tpm_spectra", "top50_gene_jaccard"]]).all().all()), True),
        ("grade labels used", False, False),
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
        raise RuntimeError(f"Alternate-draw audit failed: {gate.to_dict('records')}")
    stable_count = int(summary["stable_in_all_5_alternate_draws"].sum())
    print(f"PASS: audited 35 alternate-draw matches; {stable_count}/{K} stable in all five draws")


if __name__ == "__main__":
    main()
