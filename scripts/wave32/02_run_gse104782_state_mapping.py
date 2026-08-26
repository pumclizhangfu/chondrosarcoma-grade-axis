#!/usr/bin/env python3
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import rankdata


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "GSE104782"
OUT = ROOT / "results" / "wave32_gse104782"
COUNTS = RAW / "GSE104782_allcells_UMI_count.txt.gz"
SEED = 32_104_782
N_NULL = 1000
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
CARTILAGE = ["COL2A1", "ACAN", "SOX9", "COMP", "MATN3", "COL9A1", "COL9A2"]


def load_gene_sets() -> tuple[dict[str, list[str]], pd.DataFrame]:
    p7_table = pd.read_csv(ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv", sep="\t")
    p7 = p7_table.loc[(p7_table.program == "P7") & (p7_table["rank"] <= 30), "gene"].tolist()
    weights = pd.read_csv(ROOT / "results" / "gate20" / "gate20_frozen_rank_score_weights.tsv", sep="\t")
    model30 = weights.gene_symbol.tolist()
    hallmark: dict[str, list[str]] = {}
    with (ROOT / "config" / "msigdb_hallmark_v2026.1.Hs.symbols.gmt").open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            hallmark[fields[0]] = fields[2:]
    return (
        {
            "core12_score": CORE12,
            "p7_top30_score": p7,
            "overlapfree_e2f_score": [gene for gene in hallmark["HALLMARK_E2F_TARGETS"] if gene not in model30],
            "overlapfree_g2m_score": [gene for gene in hallmark["HALLMARK_G2M_CHECKPOINT"] if gene not in model30],
            "cartilage_context_score": CARTILAGE,
        },
        weights,
    )


def bh_adjust(p_values: np.ndarray) -> np.ndarray:
    order = np.argsort(p_values)
    ranked = p_values[order] * len(p_values) / np.arange(1, len(p_values) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.empty_like(ranked)
    adjusted[order] = np.minimum(ranked, 1.0)
    return adjusted


def exact_signflip_p(deltas: np.ndarray) -> float:
    observed = float(np.mean(deltas))
    permuted = []
    for signs in itertools.product([-1.0, 1.0], repeat=len(deltas)):
        permuted.append(float(np.mean(deltas * np.asarray(signs))))
    return float(np.mean(np.asarray(permuted) >= observed - 1e-15))


def matched_sets(
    genes: list[str],
    mean_counts: np.ndarray,
    detection_fraction: np.ndarray,
    targets: dict[str, list[str]],
    excluded: set[str],
) -> tuple[dict[str, list[list[str]]], pd.DataFrame]:
    stats = pd.DataFrame(
        {"gene": genes, "mean_count": mean_counts, "detection_fraction": detection_fraction}
    )
    for source, destination in [("mean_count", "mean_bin"), ("detection_fraction", "detection_bin")]:
        percentile = stats[source].rank(method="average", pct=True).to_numpy()
        stats[destination] = np.minimum((percentile * 10).astype(int), 9)
    by_bin: dict[tuple[int, int], list[str]] = {}
    for key, frame in stats.loc[~stats.gene.isin(excluded)].groupby(["mean_bin", "detection_bin"]):
        by_bin[(int(key[0]), int(key[1]))] = sorted(frame.gene.tolist())
    stat_lookup = stats.set_index("gene")
    rng = np.random.default_rng(SEED)
    generated: dict[str, list[list[str]]] = {}
    rows = []
    for target_name, target_genes in targets.items():
        target_sets = []
        for null_id in range(1, N_NULL + 1):
            chosen: list[str] = []
            for target_gene in target_genes:
                row = stat_lookup.loc[target_gene]
                key = (int(row.mean_bin), int(row.detection_bin))
                candidates = [gene for gene in by_bin.get(key, []) if gene not in chosen]
                if not candidates:
                    raise RuntimeError(f"No exact-bin null candidate for {target_name}:{target_gene}")
                matched = str(rng.choice(candidates))
                chosen.append(matched)
                rows.append(
                    {
                        "target_set": target_name,
                        "null_id": null_id,
                        "target_gene": target_gene,
                        "matched_gene": matched,
                        "mean_bin": key[0],
                        "detection_bin": key[1],
                    }
                )
            target_sets.append(chosen)
        generated[target_name] = target_sets
    stats.to_csv(OUT / "wave32_gene_expression_detection_stats.tsv.gz", sep="\t", index=False, compression="gzip")
    return generated, pd.DataFrame(rows)


def patient_deltas(scores: pd.DataFrame, score_column: str, eligible_patients: list[str]) -> pd.DataFrame:
    rows = []
    for patient in eligible_patients:
        frame = scores.loc[(scores.patient == patient) & (scores.n_cells >= 10)]
        proc = frame.loc[frame.author_cluster.eq("ProC"), score_column]
        other = frame.loc[frame.author_cluster.ne("ProC"), score_column]
        if len(proc) != 1 or len(other) < 2:
            raise RuntimeError(f"Frozen patient-state contrast is incomplete for {patient}")
        rows.append(
            {
                "patient": patient,
                "score": score_column,
                "n_other_evaluable_states": len(other),
                "proc_score": float(proc.iloc[0]),
                "median_other_state_score": float(other.median()),
                "proc_minus_median_other_delta": float(proc.iloc[0] - other.median()),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    gate = pd.read_csv(OUT / "wave32_asset_gate.tsv", sep="\t")
    if not gate["pass"].astype(bool).all():
        raise RuntimeError("Wave32 asset gate is not fully passed")
    cells = pd.read_csv(OUT / "wave32_cell_join_audit.tsv.gz", sep="\t")
    filtered = cells.loc[cells.author_filtered].copy().reset_index(drop=True)
    filtered_cell_names = filtered.matrix_cell.tolist()
    gene_sets, weights = load_gene_sets()
    coverage = pd.read_csv(OUT / "wave32_frozen_gene_coverage.tsv", sep="\t")
    if not coverage.coverage_pass.astype(bool).all():
        raise RuntimeError("Frozen gene coverage gate is not passed")

    group_frame = (
        filtered.groupby(["patient", "author_cluster"], as_index=False, observed=True)
        .size()
        .rename(columns={"size": "n_cells"})
        .sort_values(["patient", "author_cluster"])
        .reset_index(drop=True)
    )
    group_lookup = {
        (row.patient, row.author_cluster): index for index, row in group_frame.iterrows()
    }
    cell_group_index = np.array(
        [group_lookup[(row.patient, row.author_cluster)] for _, row in filtered.iterrows()], dtype=int
    )
    incidence = csr_matrix(
        (np.ones(len(filtered), dtype=np.int32), (np.arange(len(filtered)), cell_group_index)),
        shape=(len(filtered), len(group_frame)),
    )

    coverage_by_score = coverage.set_index("score")
    effective_sets = {
        name: [gene for gene in genes if gene not in set(str(coverage_by_score.loc[name, "missing_genes"]).split(";"))]
        for name, genes in gene_sets.items()
    }
    for name in effective_sets:
        effective_sets[name] = [gene for gene in effective_sets[name] if gene and gene != "nan"]
    effective_weights = weights.loc[~weights.gene_symbol.isin(str(coverage_by_score.loc["model30_rank_score", "missing_genes"]).split(";"))].copy()
    target_union = sorted(set().union(*effective_sets.values(), set(effective_weights.gene_symbol)))

    genes: list[str] = []
    pseudobulk_blocks = []
    sums: list[np.ndarray] = []
    detections: list[np.ndarray] = []
    target_cell_counts: dict[str, np.ndarray] = {}
    use_columns = ["gene"] + filtered_cell_names
    for chunk in pd.read_csv(COUNTS, sep="\t", usecols=use_columns, chunksize=500):
        chunk_genes = chunk.gene.astype(str).tolist()
        values = chunk.iloc[:, 1:].to_numpy(dtype=np.int32, copy=False)
        sparse_values = csr_matrix(values)
        group_sums = sparse_values.dot(incidence).toarray().astype(np.int64)
        genes.extend(chunk_genes)
        pseudobulk_blocks.append(group_sums)
        sums.append(np.asarray(values.sum(axis=1), dtype=np.float64))
        detections.append(np.asarray((values > 0).sum(axis=1), dtype=np.int64))
        for row_index, gene in enumerate(chunk_genes):
            if gene in target_union:
                target_cell_counts[gene] = values[row_index].copy()
    pseudobulk_counts = np.vstack(pseudobulk_blocks)
    mean_counts = np.concatenate(sums) / len(filtered)
    detection_fraction = np.concatenate(detections) / len(filtered)
    if len(genes) != 24153 or len(set(genes)) != len(genes):
        raise RuntimeError("Unexpected scoring gene universe")
    if set(target_union) != set(target_cell_counts):
        raise RuntimeError("Target-count extraction is incomplete")
    gene_lookup = {gene: index for index, gene in enumerate(genes)}

    centered_ranks = np.column_stack(
        [(rankdata(pseudobulk_counts[:, column], method="average") - 0.5) / len(genes) - 0.5 for column in range(len(group_frame))]
    )
    score_table = group_frame.copy()
    for name, module_genes in effective_sets.items():
        score_table[name] = centered_ranks[[gene_lookup[gene] for gene in module_genes], :].mean(axis=0)
    weight_rows = [gene_lookup[gene] for gene in effective_weights.gene_symbol]
    model_weights = effective_weights.standardized_logit_weight.to_numpy(dtype=float)
    score_table["model30_rank_score"] = (
        model_weights @ centered_ranks[weight_rows, :]
    ) / np.abs(model_weights).sum()
    score_table.to_csv(OUT / "wave32_patient_state_pseudobulk_scores.tsv", sep="\t", index=False)

    observability_rows = []
    for module_name, module_genes in {**effective_sets, "model30_rank_score": effective_weights.gene_symbol.tolist()}.items():
        detected = np.vstack([target_cell_counts[gene] > 0 for gene in module_genes]).sum(axis=0)
        for (patient, state), frame in filtered.assign(detected_members=detected).groupby(
            ["patient", "author_cluster"], observed=True, sort=True
        ):
            values = frame.detected_members.to_numpy(dtype=int)
            observability_rows.append(
                {
                    "patient": patient,
                    "author_cluster": state,
                    "module": module_name,
                    "n_module_genes_measured": len(module_genes),
                    "n_cells": len(frame),
                    "median_detected_members": float(np.median(values)),
                    "fraction_cells_zero_members": float(np.mean(values == 0)),
                    "fraction_cells_at_least_one_member": float(np.mean(values >= 1)),
                    "fraction_cells_at_least_20pct_members": float(np.mean(values >= int(np.ceil(0.2 * len(module_genes))))),
                }
            )
    pd.DataFrame(observability_rows).to_csv(
        OUT / "wave32_cell_module_observability.tsv", sep="\t", index=False
    )

    evaluability = pd.read_csv(OUT / "wave32_primary_patient_evaluability.tsv", sep="\t")
    eligible_patients = sorted(evaluability.loc[evaluability.primary_evaluable.astype(bool), "patient"].tolist())
    all_delta_frames = []
    for score in [
        "core12_score", "p7_top30_score", "overlapfree_e2f_score",
        "overlapfree_g2m_score", "cartilage_context_score", "model30_rank_score",
    ]:
        all_delta_frames.append(patient_deltas(score_table, score, eligible_patients))
    delta_table = pd.concat(all_delta_frames, ignore_index=True)
    delta_table.to_csv(OUT / "wave32_patient_state_localization_deltas.tsv", sep="\t", index=False)

    primary_rows = []
    for score in ["core12_score", "p7_top30_score"]:
        frame = delta_table.loc[delta_table.score.eq(score)]
        deltas = frame.proc_minus_median_other_delta.to_numpy(dtype=float)
        primary_rows.append(
            {
                "score": score,
                "n_evaluable_patients": len(deltas),
                "mean_patient_delta": float(np.mean(deltas)),
                "median_patient_delta": float(np.median(deltas)),
                "minimum_patient_delta": float(np.min(deltas)),
                "maximum_patient_delta": float(np.max(deltas)),
                "n_positive_patient_deltas": int(np.sum(deltas > 0)),
                "exact_one_sided_signflip_p": exact_signflip_p(deltas),
            }
        )
    primary = pd.DataFrame(primary_rows)
    primary["bh_q_two_targets"] = bh_adjust(primary.exact_one_sided_signflip_p.to_numpy(dtype=float))

    excluded = set(target_union)
    null_targets = {"Core12": effective_sets["core12_score"], "P7_top30": effective_sets["p7_top30_score"]}
    generated_sets, membership = matched_sets(
        genes, mean_counts, detection_fraction, null_targets, excluded
    )
    membership.to_csv(OUT / "wave32_matched_null_membership.tsv.gz", sep="\t", index=False, compression="gzip")
    null_localization_rows = []
    null_adjudication_rows = []
    target_score_lookup = {"Core12": "core12_score", "P7_top30": "p7_top30_score"}
    for target_name, sets in generated_sets.items():
        set_size = len(sets[0])
        row_indices = np.repeat(np.arange(N_NULL), set_size)
        column_indices = np.array([gene_lookup[gene] for module in sets for gene in module], dtype=int)
        null_incidence = csr_matrix(
            (np.full(len(column_indices), 1.0 / set_size), (row_indices, column_indices)),
            shape=(N_NULL, len(genes)),
        )
        null_scores = null_incidence.dot(centered_ranks)
        mean_deltas = []
        for null_index in range(N_NULL):
            patient_values = []
            for patient in eligible_patients:
                group_rows = group_frame.index[
                    group_frame.patient.eq(patient) & group_frame.n_cells.ge(10)
                ].to_numpy(dtype=int)
                proc_rows = group_frame.index[
                    group_frame.patient.eq(patient) & group_frame.author_cluster.eq("ProC") & group_frame.n_cells.ge(10)
                ].to_numpy(dtype=int)
                other_rows = np.setdiff1d(group_rows, proc_rows)
                patient_values.append(float(null_scores[null_index, proc_rows[0]] - np.median(null_scores[null_index, other_rows])))
            mean_delta = float(np.mean(patient_values))
            mean_deltas.append(mean_delta)
            null_localization_rows.append(
                {"target_set": target_name, "null_id": null_index + 1, "mean_patient_localization_delta": mean_delta}
            )
        observed = float(primary.loc[primary.score.eq(target_score_lookup[target_name]), "mean_patient_delta"].iloc[0])
        values = np.asarray(mean_deltas)
        less = int(np.sum(values < observed))
        equal = int(np.sum(values == observed))
        null_adjudication_rows.append(
            {
                "target_set": target_name,
                "observed_mean_patient_delta": observed,
                "null_median": float(np.median(values)),
                "observed_minus_null_median": observed - float(np.median(values)),
                "midrank_null_percentile": (less + 0.5 * equal) / N_NULL,
                "empirical_upper_tail_probability": (1 + int(np.sum(values >= observed))) / (N_NULL + 1),
                "null_95th_percentile": float(np.quantile(values, 0.95)),
                "above_null_95th_percentile": observed > float(np.quantile(values, 0.95)),
            }
        )
    pd.DataFrame(null_localization_rows).to_csv(
        OUT / "wave32_matched_null_localization.tsv.gz", sep="\t", index=False, compression="gzip"
    )
    null_adjudication = pd.DataFrame(null_adjudication_rows)
    null_adjudication.to_csv(OUT / "wave32_matched_null_adjudication.tsv", sep="\t", index=False)
    primary = primary.merge(
        null_adjudication[["target_set", "midrank_null_percentile", "above_null_95th_percentile"]].assign(
            score=lambda frame: frame.target_set.map(target_score_lookup)
        ).drop(columns="target_set"),
        on="score", validate="one_to_one"
    )
    primary.to_csv(OUT / "wave32_primary_state_mapping_tests.tsv", sep="\t", index=False)

    cycle_rows = []
    for score in ["overlapfree_e2f_score", "overlapfree_g2m_score"]:
        frame = delta_table.loc[delta_table.score.eq(score)]
        cycle_rows.append(
            {
                "score": score,
                "n_evaluable_patients": len(frame),
                "mean_patient_delta": float(frame.proc_minus_median_other_delta.mean()),
                "median_patient_delta": float(frame.proc_minus_median_other_delta.median()),
                "n_positive_patient_deltas": int((frame.proc_minus_median_other_delta > 0).sum()),
                "positive_direction": bool(frame.proc_minus_median_other_delta.mean() > 0),
            }
        )
    cycle = pd.DataFrame(cycle_rows)
    cycle.to_csv(OUT / "wave32_cycle_control_localization.tsv", sep="\t", index=False)

    residual_rows = []
    residual_summaries = []
    analysis_groups = score_table.loc[score_table.n_cells >= 10].copy()
    analysis_groups["cycle_mean"] = analysis_groups[["overlapfree_e2f_score", "overlapfree_g2m_score"]].mean(axis=1)
    patient_dummies = pd.get_dummies(analysis_groups.patient, drop_first=True, dtype=float)
    design = np.column_stack([np.ones(len(analysis_groups)), analysis_groups.cycle_mean, patient_dummies.to_numpy()])
    for target in ["core12_score", "p7_top30_score"]:
        outcome = analysis_groups[target].to_numpy(dtype=float)
        residual = outcome - design @ np.linalg.lstsq(design, outcome, rcond=None)[0]
        residual_frame = analysis_groups[["patient", "author_cluster", "n_cells"]].copy()
        residual_frame["residual"] = residual
        patient_values = []
        for patient in eligible_patients:
            frame = residual_frame.loc[residual_frame.patient.eq(patient)]
            proc = float(frame.loc[frame.author_cluster.eq("ProC"), "residual"].iloc[0])
            other = frame.loc[frame.author_cluster.ne("ProC"), "residual"]
            delta = proc - float(other.median())
            patient_values.append(delta)
            residual_rows.append(
                {"target_score": target, "patient": patient, "proc_minus_median_other_residual_delta": delta}
            )
        residual_summaries.append(
            {"target_score": target, "n_evaluable_patients": len(patient_values), "mean_residual_delta": float(np.mean(patient_values)), "median_residual_delta": float(np.median(patient_values))}
        )
    pd.DataFrame(residual_rows).to_csv(OUT / "wave32_cycle_residual_patient_deltas.tsv", sep="\t", index=False)
    pd.DataFrame(residual_summaries).to_csv(OUT / "wave32_cycle_residual_summary.tsv", sep="\t", index=False)

    success = bool(
        (primary.n_evaluable_patients >= 6).all()
        and (primary.bh_q_two_targets < 0.10).all()
        and primary.above_null_95th_percentile.astype(bool).all()
        and cycle.positive_direction.astype(bool).all()
    )
    status = {
        "status": "WAVE32_STATE_MAPPING_COMPLETE",
        "n_author_filtered_cells": len(filtered),
        "n_patients": int(filtered.patient.nunique()),
        "n_primary_evaluable_patients": len(eligible_patients),
        "success_criterion_pass": success,
        "main_figure_eligible": success,
        "null_seed": SEED,
        "n_matched_null_sets_per_target": N_NULL,
        "figures_rendered": 0,
    }
    (OUT / "wave32_state_mapping_status.json").write_text(json.dumps(status, indent=2) + "\n")
    print(f"WAVE32_STATE_MAPPING_COMPLETE success={success} evaluable_patients={len(eligible_patients)}")


if __name__ == "__main__":
    main()
