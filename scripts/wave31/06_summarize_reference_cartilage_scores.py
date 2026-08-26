#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "wave31_reference_cartilage"
SEED = 31_267_139
N_BOOT = 10_000

SCORES = [
    "core12_score",
    "p7_top30_score",
    "overlapfree_e2f_score",
    "overlapfree_g2m_score",
    "cartilage_context_score",
    "model30_rank_score",
]
TARGETS = ["core12_score", "p7_top30_score", "model30_rank_score"]
CONTROLS = ["overlapfree_e2f_score", "overlapfree_g2m_score"]


def bootstrap_correlation(x: np.ndarray, y: np.ndarray, method: str, rng: np.random.Generator) -> tuple[float, float, int]:
    n = len(x)
    estimates: list[float] = []
    for _ in range(N_BOOT):
        index = rng.integers(0, n, size=n)
        if method == "spearman":
            value = spearmanr(x[index], y[index]).statistic
        else:
            value = kendalltau(x[index], y[index]).statistic
        if np.isfinite(value):
            estimates.append(float(value))
    if not estimates:
        return np.nan, np.nan, 0
    low, high = np.quantile(np.asarray(estimates), [0.025, 0.975])
    return float(low), float(high), len(estimates)


def correlation_table(sample_scores: pd.DataFrame) -> pd.DataFrame:
    rows = []
    scopes = {
        "all_25_samples": sample_scores,
        "hpsc_23_preparations": sample_scores.loc[sample_scores.source_class.eq("hPSC_derived")],
    }
    pair_order = [(target, control) for target in TARGETS for control in CONTROLS]
    pair_order += [("core12_score", "p7_top30_score")]
    for scope_index, (scope, frame) in enumerate(scopes.items()):
        for pair_index, (score_x, score_y) in enumerate(pair_order):
            x = frame[score_x].to_numpy(dtype=float)
            y = frame[score_y].to_numpy(dtype=float)
            for method_index, method in enumerate(["spearman", "kendall"]):
                point = spearmanr(x, y).statistic if method == "spearman" else kendalltau(x, y).statistic
                rng = np.random.default_rng(SEED + 10_000 * scope_index + 10 * pair_index + method_index)
                low, high, valid = bootstrap_correlation(x, y, method, rng)
                rows.append(
                    {
                        "scope": scope,
                        "n_sample_units": len(frame),
                        "score_x": score_x,
                        "score_y": score_y,
                        "method": method,
                        "estimate": float(point),
                        "bootstrap_ci_low": low,
                        "bootstrap_ci_high": high,
                        "bootstrap_replicates_requested": N_BOOT,
                        "bootstrap_replicates_valid": valid,
                        "inference_boundary": "descriptive sample/preparation bootstrap; not patient-level inference",
                    }
                )
    return pd.DataFrame(rows)


def null_adjudication(sample_scores: pd.DataFrame, nulls: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    target_lookup = {"Core12": "core12_score", "P7_top30": "p7_top30_score"}
    rows = []
    for (sample_accession, target_set), frame in nulls.groupby(["sample_accession", "target_set"], sort=True):
        if len(frame) != 1000 or frame.null_id.nunique() != 1000:
            raise RuntimeError(f"Incomplete matched-null distribution for {sample_accession} {target_set}")
        score_name = target_lookup[target_set]
        observed_row = sample_scores.loc[sample_scores.sample_accession.eq(sample_accession)]
        if len(observed_row) != 1:
            raise RuntimeError(f"Sample score lookup failed for {sample_accession}")
        observed = float(observed_row.iloc[0][score_name])
        null_values = frame.null_median_score.to_numpy(dtype=float)
        less = int(np.sum(null_values < observed))
        equal = int(np.sum(null_values == observed))
        upper_tail = (1 + int(np.sum(null_values >= observed))) / (len(null_values) + 1)
        rows.append(
            {
                "sample_accession": sample_accession,
                "source_class": observed_row.iloc[0].source_class,
                "protocol_arm": observed_row.iloc[0].protocol_arm,
                "state_or_week": observed_row.iloc[0].state_or_week,
                "target_set": target_set,
                "observed_sample_median": observed,
                "null_median": float(np.median(null_values)),
                "observed_minus_null_median": observed - float(np.median(null_values)),
                "midrank_null_percentile": (less + 0.5 * equal) / len(null_values),
                "empirical_upper_tail_probability": upper_tail,
                "n_matched_null_sets": len(null_values),
            }
        )
    adjudication = pd.DataFrame(rows)
    summary_rows = []
    scope_masks = {
        "all_25_samples": np.ones(len(adjudication), dtype=bool),
        "hpsc_23_preparations": adjudication.source_class.eq("hPSC_derived").to_numpy(),
        "fetal_2_compartments_descriptive": adjudication.source_class.eq("fetal_E59").to_numpy(),
    }
    for scope, scope_mask in scope_masks.items():
        for target_set in sorted(adjudication.target_set.unique()):
            frame = adjudication.loc[scope_mask & adjudication.target_set.eq(target_set).to_numpy()]
            summary_rows.append(
                {
                    "scope": scope,
                    "target_set": target_set,
                    "n_sample_units": len(frame),
                    "median_observed_minus_null_median": float(frame.observed_minus_null_median.median()),
                    "minimum_observed_minus_null_median": float(frame.observed_minus_null_median.min()),
                    "maximum_observed_minus_null_median": float(frame.observed_minus_null_median.max()),
                    "median_midrank_null_percentile": float(frame.midrank_null_percentile.median()),
                    "n_above_95th_null_percentile": int((frame.midrank_null_percentile >= 0.95).sum()),
                    "n_above_99th_null_percentile": int((frame.midrank_null_percentile >= 0.99).sum()),
                    "interpretation_boundary": "matched-gene-set calibration; not a patient-level P value",
                }
            )
    return adjudication, pd.DataFrame(summary_rows)


def main() -> None:
    status = json.loads((OUT / "wave31_gse267139_score_status.json").read_text())
    if status.get("status") != "FROZEN_SCORES_COMPLETE" or not status.get("evaluable"):
        raise RuntimeError("GSE267139 score status is not evaluable")
    adult_status = json.loads((OUT / "wave31_gse255460_score_status.json").read_text())
    if adult_status.get("status") != "TECHNICALLY_UNRESOLVED_COUNT_VERSION":
        raise RuntimeError("Adult-atlas technical failure status was not preserved")

    cells = pd.read_csv(OUT / "wave31_gse267139_cell_scores.tsv.gz", sep="\t")
    nulls = pd.read_csv(OUT / "wave31_gse267139_matched_null_summaries.tsv.gz", sep="\t")
    if len(cells) != 108_539 or cells.sample_accession.nunique() != 25:
        raise RuntimeError("Unexpected GSE267139 cell-score dimensions")

    metadata_columns = ["sample_accession", "source_class", "protocol_arm", "state_or_week", "replicate_label"]
    sample_scores = cells.groupby(metadata_columns, as_index=False, observed=True)[SCORES].median()
    sample_counts = cells.groupby(metadata_columns, as_index=False, observed=True).size().rename(columns={"size": "n_cells"})
    sample_scores = sample_scores.merge(sample_counts, on=metadata_columns, validate="one_to_one")
    sample_scores.to_csv(OUT / "wave31_gse267139_sample_score_summary.tsv", sep="\t", index=False)

    correlations = correlation_table(sample_scores)
    correlations.to_csv(OUT / "wave31_gse267139_score_correlations.tsv", sep="\t", index=False)

    null_by_sample, null_summary = null_adjudication(sample_scores, nulls)
    null_by_sample.to_csv(OUT / "wave31_gse267139_matched_null_adjudication.tsv", sep="\t", index=False)
    null_summary.to_csv(OUT / "wave31_gse267139_matched_null_scope_summary.tsv", sep="\t", index=False)

    hpsc_summary = (
        sample_scores.loc[sample_scores.source_class.eq("hPSC_derived")]
        .groupby(["protocol_arm", "state_or_week"], as_index=False, observed=True)
        .agg(
            n_preparations=("sample_accession", "size"),
            total_cells=("n_cells", "sum"),
            **{f"median_{score}": (score, "median") for score in SCORES},
            **{f"minimum_{score}": (score, "min") for score in SCORES},
            **{f"maximum_{score}": (score, "max") for score in SCORES},
        )
    )
    hpsc_summary.to_csv(OUT / "wave31_gse267139_hpsc_condition_summary.tsv", sep="\t", index=False)

    fetal = sample_scores.loc[sample_scores.source_class.eq("fetal_E59")].copy()
    fetal.insert(len(metadata_columns), "replication_boundary", "two compartments from one E59 fetal femur; descriptive only")
    fetal.to_csv(OUT / "wave31_gse267139_fetal_compartment_summary.tsv", sep="\t", index=False)

    completion = {
        "status": "DEVELOPMENTAL_REFERENCE_SUMMARY_COMPLETE",
        "adult_reference_status": adult_status["status"],
        "developmental_reference_status": status["status"],
        "n_cells": int(len(cells)),
        "n_samples": int(len(sample_scores)),
        "n_hpsc_preparations": int(sample_scores.source_class.eq("hPSC_derived").sum()),
        "n_fetal_compartments_one_fetus": int(sample_scores.source_class.eq("fetal_E59").sum()),
        "bootstrap_seed": SEED,
        "bootstrap_replicates": N_BOOT,
        "figures_rendered": 0,
    }
    (OUT / "wave31_reference_score_adjudication_status.json").write_text(json.dumps(completion, indent=2) + "\n")
    print("WAVE31_DEVELOPMENTAL_REFERENCE_SUMMARY_COMPLETE")


if __name__ == "__main__":
    main()
