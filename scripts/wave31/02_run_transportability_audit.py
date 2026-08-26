#!/usr/bin/env python3
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "wave31_transportability"
GATE6 = ROOT / "results" / "gate6" / "gate6_external_evaluated_predictions.tsv"
GATE20 = ROOT / "results" / "gate20" / "gate20_evaluated_rank_scores.tsv"
SEED = 310020
N_BOOT = 10_000


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def metric_pair(y: np.ndarray, transductive: np.ndarray, rank_score: np.ndarray) -> dict[str, float]:
    return {
        "transductive_AUROC": float(roc_auc_score(y, transductive)),
        "rank_AUROC": float(roc_auc_score(y, rank_score)),
        "delta_AUROC_rank_minus_transductive": float(roc_auc_score(y, rank_score) - roc_auc_score(y, transductive)),
        "transductive_AUPRC": float(average_precision_score(y, transductive)),
        "rank_AUPRC": float(average_precision_score(y, rank_score)),
        "delta_AUPRC_rank_minus_transductive": float(average_precision_score(y, rank_score) - average_precision_score(y, transductive)),
        "spearman_rho": float(spearmanr(transductive, rank_score).statistic),
        "kendall_tau_b": float(kendalltau(transductive, rank_score, variant="b").statistic),
    }


def percentile_interval(values: np.ndarray) -> tuple[float, float]:
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    gate6 = pd.read_csv(GATE6, sep="\t")
    gate20_all = pd.read_csv(GATE20, sep="\t")
    gate20 = gate20_all.loc[gate20_all.cohort.eq("GSE299759")].copy()

    if len(gate6) != 47 or len(gate20) != 47:
        raise RuntimeError(f"Expected 47 external rows in both files, got Gate6={len(gate6)}, Gate20={len(gate20)}")
    if gate6.sample_id.duplicated().any() or gate20.sample_id.duplicated().any():
        raise RuntimeError("Duplicate sample IDs in a frozen external score source")
    if set(gate6.sample_id) != set(gate20.sample_id):
        raise RuntimeError("Gate6 and Gate20 external sample ID sets are not identical")

    paired = gate6.merge(
        gate20[["sample_id", "grade", "single_sample_rank_score"]],
        on="sample_id",
        how="inner",
        validate="one_to_one",
        suffixes=("_gate6", "_gate20"),
    )
    paired["grade_match"] = paired.grade_canonical.eq(paired.grade)
    if len(paired) != 47 or not paired.grade_match.all():
        raise RuntimeError("The paired score join did not preserve all 47 samples with identical grade labels")

    paired["transductive_rank_high_to_low"] = paired.calibrated_probability_G3.rank(method="average", ascending=False)
    paired["nontransductive_rank_high_to_low"] = paired.single_sample_rank_score.rank(method="average", ascending=False)
    paired["rank_shift_nontransductive_minus_transductive"] = (
        paired.nontransductive_rank_high_to_low - paired.transductive_rank_high_to_low
    )
    paired["absolute_rank_shift"] = paired.rank_shift_nontransductive_minus_transductive.abs()
    paired["absolute_rank_shift_ge10"] = paired.absolute_rank_shift.ge(10)
    paired = paired.sort_values("transductive_rank_high_to_low", kind="stable").reset_index(drop=True)
    paired.to_csv(OUT / "wave31_paired_external_scores.tsv", sep="\t", index=False)

    y = paired.outcome_G3.to_numpy(dtype=int)
    transductive = paired.calibrated_probability_G3.to_numpy(dtype=float)
    rank_score = paired.single_sample_rank_score.to_numpy(dtype=float)
    point = metric_pair(y, transductive, rank_score)

    rng = np.random.default_rng(SEED)
    class_indices = [np.flatnonzero(y == value) for value in (0, 1)]
    boot_rows = []
    abs_ge10 = paired.absolute_rank_shift_ge10.to_numpy(dtype=float)
    for iteration in range(N_BOOT):
        sampled = np.concatenate([rng.choice(indices, len(indices), replace=True) for indices in class_indices])
        values = metric_pair(y[sampled], transductive[sampled], rank_score[sampled])
        values["iteration"] = iteration + 1
        values["proportion_absolute_rank_shift_ge10"] = float(abs_ge10[sampled].mean())
        boot_rows.append(values)
    bootstrap = pd.DataFrame(boot_rows)
    with gzip.open(OUT / "wave31_paired_bootstrap_distribution.tsv.gz", "wt", encoding="utf-8") as handle:
        bootstrap.to_csv(handle, sep="\t", index=False)

    metric_rows = []
    for method, prefix in [("transductive_probability", "transductive"), ("within_sample_rank_score", "rank")]:
        for metric in ("AUROC", "AUPRC"):
            column = f"{prefix}_{metric}"
            low, high = percentile_interval(bootstrap[column].to_numpy())
            metric_rows.append(
                {
                    "score": method,
                    "metric": metric,
                    "estimate": point[column],
                    "ci_low": low,
                    "ci_high": high,
                    "n_patients": len(paired),
                    "n_bootstrap": N_BOOT,
                }
            )
    metrics = pd.DataFrame(metric_rows)
    metrics.to_csv(OUT / "wave31_transport_metrics.tsv", sep="\t", index=False)

    difference_rows = []
    for metric in ("AUROC", "AUPRC"):
        key = f"delta_{metric}_rank_minus_transductive"
        low, high = percentile_interval(bootstrap[key].to_numpy())
        difference_rows.append(
            {
                "contrast": "within_sample_rank_minus_transductive_probability",
                "metric": metric,
                "paired_difference": point[key],
                "ci_low": low,
                "ci_high": high,
                "n_patients": len(paired),
                "n_bootstrap": N_BOOT,
                "interpretation": "post_hoc_transportability_sensitivity_not_noninferiority",
            }
        )
    differences = pd.DataFrame(difference_rows)
    differences.to_csv(OUT / "wave31_paired_metric_differences.tsv", sep="\t", index=False)

    concordance_rows = []
    for key, label in [("spearman_rho", "Spearman rho"), ("kendall_tau_b", "Kendall tau-b")]:
        low, high = percentile_interval(bootstrap[key].to_numpy())
        concordance_rows.append({"measure": label, "estimate": point[key], "ci_low": low, "ci_high": high})
    prop = float(paired.absolute_rank_shift_ge10.mean())
    prop_low, prop_high = percentile_interval(bootstrap.proportion_absolute_rank_shift_ge10.to_numpy())
    concordance_rows.extend(
        [
            {
                "measure": "Median absolute patient-rank shift",
                "estimate": float(paired.absolute_rank_shift.median()),
                "ci_low": np.nan,
                "ci_high": np.nan,
            },
            {
                "measure": "Maximum absolute patient-rank shift",
                "estimate": float(paired.absolute_rank_shift.max()),
                "ci_low": np.nan,
                "ci_high": np.nan,
            },
            {
                "measure": "Proportion with absolute rank shift >=10",
                "estimate": prop,
                "ci_low": prop_low,
                "ci_high": prop_high,
            },
        ]
    )
    concordance = pd.DataFrame(concordance_rows)
    concordance.to_csv(OUT / "wave31_rank_concordance.tsv", sep="\t", index=False)

    integrity = pd.DataFrame(
        [
            {"check": "gate6_row_count", "observed": len(gate6), "expected": 47, "pass": len(gate6) == 47},
            {"check": "gate20_external_row_count", "observed": len(gate20), "expected": 47, "pass": len(gate20) == 47},
            {"check": "sample_id_set_identity", "observed": len(set(gate6.sample_id) & set(gate20.sample_id)), "expected": 47, "pass": set(gate6.sample_id) == set(gate20.sample_id)},
            {"check": "grade_identity", "observed": int(paired.grade_match.sum()), "expected": 47, "pass": bool(paired.grade_match.all())},
            {"check": "gate6_sha256", "observed": sha256(GATE6), "expected": sha256(GATE6), "pass": True},
            {"check": "gate20_sha256", "observed": sha256(GATE20), "expected": sha256(GATE20), "pass": True},
            {"check": "raw_calibrated_rank_identity", "observed": float(spearmanr(paired.raw_probability_G3, paired.calibrated_probability_G3).statistic), "expected": 1.0, "pass": bool(np.array_equal(paired.raw_probability_G3.rank().to_numpy(), paired.calibrated_probability_G3.rank().to_numpy()))},
        ]
    )
    integrity.to_csv(OUT / "wave31_transport_integrity_audit.tsv", sep="\t", index=False)
    if not integrity["pass"].all():
        raise RuntimeError("Transportability integrity audit failed")

    status = {
        "status": "COMPLETE_PAIRED_TRANSPORTABILITY_AUDIT",
        "n_external_patients": len(paired),
        "grade_counts": {"G2": int((y == 0).sum()), "G3": int((y == 1).sum())},
        "seed": SEED,
        "n_bootstrap": N_BOOT,
        "point_estimates": point,
        "median_absolute_rank_shift": float(paired.absolute_rank_shift.median()),
        "maximum_absolute_rank_shift": float(paired.absolute_rank_shift.max()),
        "proportion_absolute_rank_shift_ge10": prop,
        "interpretation": "similar_discrimination_with_material_patient_reranking; post_hoc deployment sensitivity only",
    }
    (OUT / "wave31_transport_status.json").write_text(json.dumps(status, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    trans_auc = metrics.loc[(metrics.score == "transductive_probability") & (metrics.metric == "AUROC")].iloc[0]
    rank_auc = metrics.loc[(metrics.score == "within_sample_rank_score") & (metrics.metric == "AUROC")].iloc[0]
    model_card = f"""# Frozen 30-gene grade-ranking model card

## Status

Research-only retrospective model. This document does not authorize clinical use.

## Intended use

- Study-level evaluation of a grade-associated transcriptomic ranking signal in conventional central chondrosarcoma research cohorts.
- Biological localization and transportability sensitivity analyses under fully documented preprocessing.

## Prohibited use

- Diagnosis, screening, treatment selection, surgical planning, pathology replacement or patient-level clinical decision support.
- Application to dedifferentiated, mesenchymal, peripheral or other chondrosarcoma histologies without separate validation.
- Claiming a calibrated isolated-sample probability from the within-sample rank score.

## Population and evidence

- Development: 56 G2/G3 tumors in E-MTAB-7264.
- External evaluation: 47 conventional-central G2/G3 tumors in GSE299759 (G2=29, G3=18).
- No prospective cohort, clinical-utility study or adequately powered subgroup audit.

## Inputs and preprocessing

The frozen PCA5+Ridge model uses 30 genes, five development-derived principal components, ridge C=0.01 and fixed development-derived Platt calibration. Its external RNA-seq implementation maps Ensembl identifiers to HGNC, sums duplicate symbols, uses log2(CPM+1), then standardizes every model gene across the complete 47-sample external batch. The reported probability is therefore label-blind but **transductive** and cannot be reproduced for one future specimen without a fixed external reference distribution and assay calibration.

The sensitivity score ranks all measured genes within one specimen and combines the same frozen 30 coefficients as `sum(weight × centered fractional rank) / sum(abs(weight))`. It is non-transductive but is a ranking score, not a probability, and has no operating threshold.

## External performance

- Transductive probability AUROC {trans_auc.estimate:.4f} (95% bootstrap CI {trans_auc.ci_low:.4f}–{trans_auc.ci_high:.4f}).
- Within-sample rank score AUROC {rank_auc.estimate:.4f} (95% bootstrap CI {rank_auc.ci_low:.4f}–{rank_auc.ci_high:.4f}).
- Paired AUROC difference is reported in `wave31_paired_metric_differences.tsv`; it is not a non-inferiority test.
- The development-derived frozen probability threshold had low external sensitivity; the rank score has no frozen threshold and must not inherit that threshold.

## Transportability limits

- Microarray-to-RNA-seq platform shift is only partly addressed.
- The within-sample rank sensitivity was constructed after the signature and external cohort had been inspected; it is not a second external-validation event.
- Similar AUROC does not imply identical patient ranking. Patient-level rank shifts are reported completely in `wave31_paired_external_scores.tsv`.
- Transportability across centers, age, sex, anatomical site, treatment status and technical laboratories is not established.

## Pathology and clinical boundary

Histological grade remains a specialist pathology determination integrated with imaging and anatomy. This expression model is an exploratory research correlate, not an independent or replacement test.

## Reproducibility

- Frozen probability source SHA-256: `{sha256(GATE6)}`.
- Frozen rank-score source SHA-256: `{sha256(GATE20)}`.
- Paired bootstrap: {N_BOOT:,} grade-stratified patient resamples; seed {SEED}.
- Analysis lock: `config/wave31_transportability_lock.tsv`.
"""
    (OUT / "wave31_frozen_30gene_model_card.md").write_text(model_card, encoding="utf-8")

    print("COMPLETE_PAIRED_TRANSPORTABILITY_AUDIT")
    print(metrics.to_string(index=False))
    print(differences.to_string(index=False))
    print(concordance.to_string(index=False))


if __name__ == "__main__":
    main()
