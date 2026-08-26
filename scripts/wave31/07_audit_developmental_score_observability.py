#!/usr/bin/env python3
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "wave31_reference_cartilage"
SCORER_PATH = ROOT / "scripts" / "wave31" / "05_run_reference_cartilage_scores.py"


def load_scorer():
    specification = importlib.util.spec_from_file_location("wave31_reference_score_engine", SCORER_PATH)
    if specification is None or specification.loader is None:
        raise RuntimeError("Could not load frozen score engine")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    return module


def main() -> None:
    scorer = load_scorer()
    samples = pd.read_csv(OUT / "wave31_gse267139_sample_audit.tsv", sep="\t")
    sample_scores = pd.read_csv(OUT / "wave31_gse267139_sample_score_summary.tsv", sep="\t")
    gene_sets, weights = scorer.load_gene_sets()
    universe = scorer.common_universe("GSE267139", samples)
    universe_lookup = {gene: index for index, gene in enumerate(universe)}
    modules = {
        "Core12": gene_sets["core12_score"],
        "P7_top30": gene_sets["p7_top30_score"],
        "overlapfree_E2F": [gene for gene in gene_sets["overlapfree_e2f_score"] if gene in universe_lookup],
        "overlapfree_G2M": [gene for gene in gene_sets["overlapfree_g2m_score"] if gene in universe_lookup],
        "model30": weights.gene_symbol.tolist(),
    }
    score_lookup = {
        "Core12": "core12_score",
        "P7_top30": "p7_top30_score",
        "overlapfree_E2F": "overlapfree_e2f_score",
        "overlapfree_G2M": "overlapfree_g2m_score",
        "model30": "model30_rank_score",
    }

    sample_rows = []
    gene_rows = []
    for _, sample in samples.iterrows():
        matrix, cells = scorer.load_matrix("GSE267139", sample, universe, None)
        detected_all = matrix.getnnz(axis=0)
        for module_name, genes in modules.items():
            rows = [universe_lookup[gene] for gene in genes]
            module_matrix = matrix[rows, :]
            detected_module = module_matrix.getnnz(axis=0)
            at_least_20_percent = int(np.ceil(0.2 * len(rows)))
            score_value = float(
                sample_scores.loc[sample_scores.sample_accession.eq(sample.sample_accession), score_lookup[module_name]].iloc[0]
            )
            sample_rows.append(
                {
                    "sample_accession": sample.sample_accession,
                    "source_class": sample.source_class,
                    "protocol_arm": sample.protocol_arm,
                    "state_or_week": sample.state_or_week,
                    "module": module_name,
                    "n_module_genes": len(rows),
                    "n_cells": matrix.shape[1],
                    "median_total_genes_detected_per_cell": float(np.median(detected_all)),
                    "median_module_genes_detected_per_cell": float(np.median(detected_module)),
                    "q25_module_genes_detected_per_cell": float(np.quantile(detected_module, 0.25)),
                    "q75_module_genes_detected_per_cell": float(np.quantile(detected_module, 0.75)),
                    "fraction_cells_zero_module_genes_detected": float(np.mean(detected_module == 0)),
                    "fraction_cells_at_least_one_module_gene": float(np.mean(detected_module >= 1)),
                    "fraction_cells_at_least_20pct_module_genes": float(np.mean(detected_module >= at_least_20_percent)),
                    "observed_sample_median_score": score_value,
                }
            )
            detected_by_gene = module_matrix.getnnz(axis=1)
            for gene, detected in zip(genes, detected_by_gene):
                gene_rows.append(
                    {
                        "sample_accession": sample.sample_accession,
                        "source_class": sample.source_class,
                        "module": module_name,
                        "gene": gene,
                        "n_cells": matrix.shape[1],
                        "n_cells_detected": int(detected),
                        "fraction_cells_detected": float(detected / matrix.shape[1]),
                    }
                )

    observability = pd.DataFrame(sample_rows)
    gene_detection = pd.DataFrame(gene_rows)
    observability.to_csv(OUT / "wave31_gse267139_module_observability_by_sample.tsv", sep="\t", index=False)
    gene_detection.to_csv(OUT / "wave31_gse267139_module_gene_detection_by_sample.tsv", sep="\t", index=False)

    summary_rows = []
    for scope, scope_frame in {
        "all_25_samples": observability,
        "hpsc_23_preparations": observability.loc[observability.source_class.eq("hPSC_derived")],
        "fetal_2_compartments_descriptive": observability.loc[observability.source_class.eq("fetal_E59")],
    }.items():
        for module_name, frame in scope_frame.groupby("module", sort=True):
            summary_rows.append(
                {
                    "scope": scope,
                    "module": module_name,
                    "n_sample_units": len(frame),
                    "median_of_sample_median_detected_members": float(frame.median_module_genes_detected_per_cell.median()),
                    "minimum_sample_fraction_zero_members": float(frame.fraction_cells_zero_module_genes_detected.min()),
                    "median_sample_fraction_zero_members": float(frame.fraction_cells_zero_module_genes_detected.median()),
                    "maximum_sample_fraction_zero_members": float(frame.fraction_cells_zero_module_genes_detected.max()),
                    "n_samples_with_median_zero_detected_members": int(
                        (frame.median_module_genes_detected_per_cell == 0).sum()
                    ),
                    "median_sample_fraction_cells_at_least_20pct_members": float(
                        frame.fraction_cells_at_least_20pct_module_genes.median()
                    ),
                }
            )
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(OUT / "wave31_gse267139_module_observability_scope_summary.tsv", sep="\t", index=False)

    correlation_rows = []
    for scope, scope_frame in {
        "all_25_samples": observability,
        "hpsc_23_preparations": observability.loc[observability.source_class.eq("hPSC_derived")],
    }.items():
        for module_name, frame in scope_frame.groupby("module", sort=True):
            for technical_metric in [
                "median_total_genes_detected_per_cell",
                "median_module_genes_detected_per_cell",
                "fraction_cells_zero_module_genes_detected",
            ]:
                x = frame.observed_sample_median_score.to_numpy(dtype=float)
                y = frame[technical_metric].to_numpy(dtype=float)
                correlation_rows.append(
                    {
                        "scope": scope,
                        "module": module_name,
                        "n_sample_units": len(frame),
                        "technical_metric": technical_metric,
                        "spearman_rho": float(spearmanr(x, y).statistic),
                        "kendall_tau": float(kendalltau(x, y).statistic),
                        "interpretation_boundary": "technical observability diagnostic; no cell-level inference",
                    }
                )
    correlations = pd.DataFrame(correlation_rows)
    correlations.to_csv(OUT / "wave31_gse267139_score_observability_correlations.tsv", sep="\t", index=False)

    core_summary = summary.loc[
        (summary.scope == "hpsc_23_preparations") & (summary.module == "Core12")
    ].iloc[0]
    status = {
        "status": "DEVELOPMENTAL_SCORE_OBSERVABILITY_AUDIT_COMPLETE",
        "core12_hpsc_samples_with_median_zero_detected_members": int(
            core_summary.n_samples_with_median_zero_detected_members
        ),
        "core12_hpsc_n_samples": int(core_summary.n_sample_units),
        "result_role": "technical interpretability audit; does not alter frozen scores or exclude cells",
    }
    (OUT / "wave31_gse267139_observability_status.json").write_text(json.dumps(status, indent=2) + "\n")
    print("WAVE31_DEVELOPMENTAL_OBSERVABILITY_AUDIT_COMPLETE")


if __name__ == "__main__":
    main()
