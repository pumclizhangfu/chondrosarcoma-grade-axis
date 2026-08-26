#!/usr/bin/env python3
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, rankdata, spearmanr


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "wave31_reference_cartilage"
SCORER_PATH = ROOT / "scripts" / "wave31" / "05_run_reference_cartilage_scores.py"
SEED = 31_367_139
N_BOOT = 10_000
TARGETS = ["core12_score", "p7_top30_score", "model30_rank_score"]
CONTROLS = ["overlapfree_e2f_score", "overlapfree_g2m_score"]


def load_scorer():
    specification = importlib.util.spec_from_file_location("wave31_pseudobulk_score_engine", SCORER_PATH)
    if specification is None or specification.loader is None:
        raise RuntimeError("Could not load frozen score engine")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def score_rank_vector(
    counts: np.ndarray,
    universe: list[str],
    gene_sets: dict[str, list[str]],
    weights: pd.DataFrame,
) -> dict[str, float]:
    centered_rank = (rankdata(counts, method="average") - 0.5) / len(universe) - 0.5
    lookup = {gene: index for index, gene in enumerate(universe)}
    result = {}
    for name, genes in gene_sets.items():
        observed = [gene for gene in genes if gene in lookup]
        result[name] = float(np.mean(centered_rank[[lookup[gene] for gene in observed]]))
    model_rows = [lookup[gene] for gene in weights.gene_symbol]
    model_weights = weights.standardized_logit_weight.to_numpy(dtype=float)
    result["model30_rank_score"] = float(
        np.dot(model_weights, centered_rank[model_rows]) / np.abs(model_weights).sum()
    )
    return result | {"_centered_rank": centered_rank}


def bootstrap_correlation(x: np.ndarray, y: np.ndarray, method: str, rng: np.random.Generator) -> tuple[float, float, int]:
    estimates = []
    for _ in range(N_BOOT):
        index = rng.integers(0, len(x), size=len(x))
        value = (
            spearmanr(x[index], y[index]).statistic
            if method == "spearman"
            else kendalltau(x[index], y[index]).statistic
        )
        if np.isfinite(value):
            estimates.append(float(value))
    low, high = np.quantile(np.asarray(estimates), [0.025, 0.975])
    return float(low), float(high), len(estimates)


def correlation_table(scores: pd.DataFrame) -> pd.DataFrame:
    rows = []
    scopes = {
        "all_25_samples": scores,
        "hpsc_23_preparations": scores.loc[scores.source_class.eq("hPSC_derived")],
    }
    pairs = [(target, control) for target in TARGETS for control in CONTROLS]
    pairs.append(("core12_score", "p7_top30_score"))
    for scope_index, (scope, frame) in enumerate(scopes.items()):
        for pair_index, (score_x, score_y) in enumerate(pairs):
            x = frame[score_x].to_numpy(dtype=float)
            y = frame[score_y].to_numpy(dtype=float)
            for method_index, method in enumerate(["spearman", "kendall"]):
                estimate = (
                    spearmanr(x, y).statistic if method == "spearman" else kendalltau(x, y).statistic
                )
                rng = np.random.default_rng(SEED + 10_000 * scope_index + 10 * pair_index + method_index)
                low, high, valid = bootstrap_correlation(x, y, method, rng)
                rows.append(
                    {
                        "scope": scope,
                        "n_sample_units": len(frame),
                        "score_x": score_x,
                        "score_y": score_y,
                        "method": method,
                        "estimate": float(estimate),
                        "bootstrap_ci_low": low,
                        "bootstrap_ci_high": high,
                        "bootstrap_replicates_requested": N_BOOT,
                        "bootstrap_replicates_valid": valid,
                        "inference_boundary": "developmental sample/preparation pseudobulk; not patient-level inference",
                    }
                )
    return pd.DataFrame(rows)


def partial_spearman(x: np.ndarray, y: np.ndarray, depth: np.ndarray) -> float:
    design = np.column_stack([np.ones(len(depth)), rankdata(depth, method="average")])
    rank_x = rankdata(x, method="average")
    rank_y = rankdata(y, method="average")
    residual_x = rank_x - design @ np.linalg.lstsq(design, rank_x, rcond=None)[0]
    residual_y = rank_y - design @ np.linalg.lstsq(design, rank_y, rcond=None)[0]
    return float(np.corrcoef(residual_x, residual_y)[0, 1])


def main() -> None:
    scorer = load_scorer()
    samples = pd.read_csv(OUT / "wave31_gse267139_sample_audit.tsv", sep="\t")
    cell_medians = pd.read_csv(OUT / "wave31_gse267139_sample_score_summary.tsv", sep="\t")
    observability = pd.read_csv(OUT / "wave31_gse267139_module_observability_by_sample.tsv", sep="\t")
    membership = pd.read_csv(OUT / "wave31_gse267139_matched_null_membership.tsv.gz", sep="\t")
    gene_sets, weights = scorer.load_gene_sets()
    universe = scorer.common_universe("GSE267139", samples)
    lookup = {gene: index for index, gene in enumerate(universe)}

    score_rows = []
    rank_by_sample: dict[str, np.ndarray] = {}
    for _, sample in samples.iterrows():
        matrix, _ = scorer.load_matrix("GSE267139", sample, universe, None)
        counts = np.asarray(matrix.sum(axis=1)).ravel()
        scored = score_rank_vector(counts, universe, gene_sets, weights)
        rank_by_sample[sample.sample_accession] = scored.pop("_centered_rank")
        score_rows.append(
            {
                "sample_accession": sample.sample_accession,
                "source_class": sample.source_class,
                "protocol_arm": sample.protocol_arm,
                "state_or_week": sample.state_or_week,
                "replicate_label": sample.replicate_label,
                "n_cells": matrix.shape[1],
                "n_pseudobulk_detected_genes": int(np.sum(counts > 0)),
                **scored,
            }
        )
    pseudobulk = pd.DataFrame(score_rows)
    pseudobulk.to_csv(OUT / "wave31_gse267139_pseudobulk_rank_scores.tsv", sep="\t", index=False)

    correlations = correlation_table(pseudobulk)
    correlations.to_csv(OUT / "wave31_gse267139_pseudobulk_score_correlations.tsv", sep="\t", index=False)

    null_rows = []
    target_lookup = {"Core12": "core12_score", "P7_top30": "p7_top30_score"}
    grouped_membership = membership.groupby(["target_set", "null_id"], sort=True)
    null_genes = {
        key: frame.matched_gene.tolist() for key, frame in grouped_membership
    }
    for _, row in pseudobulk.iterrows():
        ranks = rank_by_sample[row.sample_accession]
        for target_set, score_name in target_lookup.items():
            observed = float(row[score_name])
            values = []
            for null_id in range(1, 1001):
                genes = null_genes[(target_set, null_id)]
                values.append(float(np.mean(ranks[[lookup[gene] for gene in genes]])))
            values_array = np.asarray(values)
            less = int(np.sum(values_array < observed))
            equal = int(np.sum(values_array == observed))
            null_rows.append(
                {
                    "sample_accession": row.sample_accession,
                    "source_class": row.source_class,
                    "protocol_arm": row.protocol_arm,
                    "state_or_week": row.state_or_week,
                    "target_set": target_set,
                    "observed_pseudobulk_score": observed,
                    "null_median": float(np.median(values_array)),
                    "observed_minus_null_median": observed - float(np.median(values_array)),
                    "midrank_null_percentile": (less + 0.5 * equal) / len(values_array),
                    "empirical_upper_tail_probability": (1 + int(np.sum(values_array >= observed))) / 1001,
                    "n_matched_null_sets": 1000,
                }
            )
    null_adjudication = pd.DataFrame(null_rows)
    null_adjudication.to_csv(
        OUT / "wave31_gse267139_pseudobulk_matched_null_adjudication.tsv", sep="\t", index=False
    )

    concordance_rows = []
    merged = cell_medians.merge(
        pseudobulk,
        on=["sample_accession", "source_class", "protocol_arm", "state_or_week", "replicate_label", "n_cells"],
        suffixes=("_cell_median", "_pseudobulk"),
        validate="one_to_one",
    )
    for scope, frame in {
        "all_25_samples": merged,
        "hpsc_23_preparations": merged.loc[merged.source_class.eq("hPSC_derived")],
    }.items():
        for score in TARGETS + CONTROLS + ["cartilage_context_score"]:
            concordance_rows.append(
                {
                    "scope": scope,
                    "score": score,
                    "n_sample_units": len(frame),
                    "spearman_cellmedian_vs_pseudobulk": float(
                        spearmanr(frame[f"{score}_cell_median"], frame[f"{score}_pseudobulk"]).statistic
                    ),
                    "kendall_cellmedian_vs_pseudobulk": float(
                        kendalltau(frame[f"{score}_cell_median"], frame[f"{score}_pseudobulk"]).statistic
                    ),
                }
            )
    pd.DataFrame(concordance_rows).to_csv(
        OUT / "wave31_gse267139_cellmedian_pseudobulk_concordance.tsv", sep="\t", index=False
    )

    depth_rows = []
    depth_frame = observability.loc[observability.module.eq("Core12"), [
        "sample_accession", "median_total_genes_detected_per_cell"
    ]].merge(cell_medians, on="sample_accession", validate="one_to_one")
    for scope, frame in {
        "all_25_samples": depth_frame,
        "hpsc_23_preparations": depth_frame.loc[depth_frame.source_class.eq("hPSC_derived")],
    }.items():
        for target in TARGETS:
            for control in CONTROLS:
                depth_rows.append(
                    {
                        "scope": scope,
                        "n_sample_units": len(frame),
                        "target_score": target,
                        "cycle_control": control,
                        "unadjusted_spearman": float(spearmanr(frame[target], frame[control]).statistic),
                        "depth_partial_spearman": partial_spearman(
                            frame[target].to_numpy(dtype=float),
                            frame[control].to_numpy(dtype=float),
                            frame.median_total_genes_detected_per_cell.to_numpy(dtype=float),
                        ),
                        "adjustment": "rank residualization on sample median total genes detected per cell",
                        "interpretation_boundary": "post-failure technical diagnostic; not primary biological inference",
                    }
                )
    pd.DataFrame(depth_rows).to_csv(
        OUT / "wave31_gse267139_cellmedian_depth_partial_correlations.tsv", sep="\t", index=False
    )

    def convergent(frame: pd.DataFrame) -> bool:
        required = frame.loc[
            frame.scope.eq("hpsc_23_preparations")
            & frame.method.eq("spearman")
            & frame.score_x.isin(["core12_score", "p7_top30_score"])
            & frame.score_y.isin(CONTROLS)
        ]
        return len(required) == 4 and bool((required.estimate > 0).all() and (required.bootstrap_ci_low > 0).all())

    cell_correlations = pd.read_csv(OUT / "wave31_gse267139_score_correlations.tsv", sep="\t")
    cell_convergent = convergent(cell_correlations)
    pseudobulk_convergent = convergent(correlations)
    if cell_convergent and pseudobulk_convergent:
        adjudication = "CONSISTENT_GENERIC_PROLIFERATION_MAPPING"
    elif pseudobulk_convergent:
        adjudication = "METHOD_DEPENDENT_INCONCLUSIVE"
    else:
        adjudication = "NONCONVERGENT_REFERENCE_MAPPING"
    status = {
        "status": "DEVELOPMENTAL_PSEUDOBULK_SENSITIVITY_COMPLETE",
        "cell_median_fourway_convergence": cell_convergent,
        "pseudobulk_fourway_convergence": pseudobulk_convergent,
        "adjudication": adjudication,
        "main_figure_eligible": adjudication == "CONSISTENT_GENERIC_PROLIFERATION_MAPPING",
        "bootstrap_seed": SEED,
        "bootstrap_replicates": N_BOOT,
    }
    (OUT / "wave31_gse267139_pseudobulk_status.json").write_text(json.dumps(status, indent=2) + "\n")
    print(f"WAVE31_DEVELOPMENTAL_PSEUDOBULK_SENSITIVITY_COMPLETE adjudication={adjudication}")


if __name__ == "__main__":
    main()
