#!/usr/bin/env python3
"""Run the preregistered Gate-10 CellOracle OE/KO simulations and gates."""

from __future__ import annotations

import json
import math
import os
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import celloracle as co
import numpy as np
import pandas as pd
from scipy.stats import binomtest, hypergeom


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "results" / "gate10"
CACHE = RESULT / "scenario_cache"
ORACLE_FILE = ROOT / "data" / "processed" / "GSE184118" / "gate10_celloracle" / "gate10_patient_grn.celloracle.oracle"

CANDIDATES = ["FOXM1", "MYC"]
CORE = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
PATIENT_ORDER = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
TOP_NS = [100, 200, 500]
RANDOM_SEED = 20261020


@dataclass(frozen=True)
class Scenario:
    scenario_id: str
    candidate: str
    direction: str
    grn_unit: str
    randomized: bool
    n_propagation: int
    dose_policy: str
    perturb_value: float


def adjust_bh(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * len(values) / np.arange(1, len(values) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    output = np.empty_like(adjusted)
    output[order] = np.minimum(adjusted, 1.0)
    return output


def odds_ratio(a: int, n: int, K: int, M: int) -> float:
    b = n - a
    c = K - a
    d = M - a - b - c
    if b * c == 0:
        return math.inf if a * d > 0 else math.nan
    return (a * d) / (b * c)


def scenario_paths(scenario: Scenario) -> tuple[Path, Path, Path, Path]:
    stem = CACHE / scenario.scenario_id
    return (
        stem.with_suffix(".metadata.json"),
        Path(str(stem) + ".patient_gene_medians.tsv.gz"),
        Path(str(stem) + ".cell_core_delta.tsv.gz"),
        Path(str(stem) + ".safety.tsv"),
    )


def cache_matches(path: Path, scenario: Scenario) -> bool:
    if not path.exists():
        return False
    observed = json.loads(path.read_text())
    expected = asdict(scenario)
    return all(observed.get(key) == value for key, value in expected.items())


def summarize_and_cache(oracle: co.Oracle, scenario: Scenario) -> None:
    metadata_path, patient_gene_path, cell_core_path, safety_path = scenario_paths(scenario)
    if all(path.exists() for path in (metadata_path, patient_gene_path, cell_core_path, safety_path)) and cache_matches(metadata_path, scenario):
        print(f"[Gate10] CACHE {scenario.scenario_id}", flush=True)
        return

    started = time.time()
    print(f"[Gate10] RUN {scenario.scenario_id}", flush=True)
    oracle.simulate_shift(
        perturb_condition={scenario.candidate: scenario.perturb_value},
        GRN_unit=scenario.grn_unit,
        n_propagation=scenario.n_propagation,
        ignore_warning=False,
        use_randomized_GRN=scenario.randomized,
        clip_delta_X=True,
    )
    delta = np.asarray(oracle.adata.layers["delta_X"])
    imputed = np.asarray(oracle.adata.layers["imputed_count"])
    simulated = np.asarray(oracle.adata.layers["simulated_count"])
    genes = oracle.adata.var.index.astype(str).tolist()
    obs = oracle.adata.obs
    if delta.shape != (5624, 2000) or genes[:14] != CANDIDATES + CORE:
        raise RuntimeError(f"Unexpected delta_X layout for {scenario.scenario_id}: {delta.shape}, {genes[:14]}")
    if not np.isfinite(delta).all():
        raise RuntimeError(f"Non-finite delta_X in {scenario.scenario_id}")

    patient_gene = []
    patient_ids = obs["patient_id"].astype(str).to_numpy()
    for patient in PATIENT_ORDER:
        mask = patient_ids == patient
        if not mask.any():
            raise RuntimeError(f"Patient {patient} is absent")
        patient_gene.append(np.median(delta[mask], axis=0))
    patient_gene_frame = pd.DataFrame(patient_gene, index=PATIENT_ORDER, columns=genes)
    patient_gene_frame.index.name = "patient_id"
    patient_gene_frame.to_csv(patient_gene_path, sep="\t", compression="gzip")

    core_indices = [genes.index(gene) for gene in CORE]
    cell_core = delta[:, core_indices].mean(axis=1)
    cell_frame = pd.DataFrame(
        {
            "cell_id": obs.index.astype(str),
            "patient_id": patient_ids,
            "core_delta": cell_core,
        }
    )
    cell_frame.to_csv(cell_core_path, sep="\t", index=False, compression="gzip")

    lower = imputed.min(axis=0)
    upper = imputed.max(axis=0)
    below = simulated < (lower[None, :] - 1e-10)
    above = simulated > (upper[None, :] + 1e-10)
    safety = pd.DataFrame(
        [
            {
                "scenario_id": scenario.scenario_id,
                "finite_delta": bool(np.isfinite(delta).all()),
                "outside_reference_range_values_after_clip": int(below.sum() + above.sum()),
                "max_abs_delta": float(np.abs(delta).max()),
                "mean_abs_delta": float(np.abs(delta).mean()),
                "elapsed_seconds": time.time() - started,
            }
        ]
    )
    safety.to_csv(safety_path, sep="\t", index=False)
    metadata = asdict(scenario)
    metadata.update(
        {
            "celloracle_version": co.__version__,
            "cells": int(delta.shape[0]),
            "genes": int(delta.shape[1]),
            "random_seed": RANDOM_SEED if scenario.randomized else None,
            "clip_delta_X": True,
            "completed": True,
            "elapsed_seconds": time.time() - started,
        }
    )
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")


def load_patient_gene(scenario: Scenario) -> pd.DataFrame:
    _, path, _, _ = scenario_paths(scenario)
    return pd.read_csv(path, sep="\t", index_col=0)


def load_cell_core(scenario: Scenario) -> pd.DataFrame:
    _, _, path, _ = scenario_paths(scenario)
    return pd.read_csv(path, sep="\t")


def build_scenarios(doses: dict[str, dict[str, float]]) -> list[Scenario]:
    scenarios: list[Scenario] = []
    for candidate in CANDIDATES:
        for direction in ["OE", "KO"]:
            value = doses[candidate]["primary"] if direction == "OE" else 0.0
            base_id = f"{candidate}_{direction}"
            scenarios.append(Scenario(f"cluster_real_{base_id}_n3_primary", candidate, direction, "cluster", False, 3, "primary", value))
            scenarios.append(Scenario(f"cluster_random_{base_id}_n3_primary", candidate, direction, "cluster", True, 3, "primary", value))
            scenarios.append(Scenario(f"cluster_real_{base_id}_n2_primary", candidate, direction, "cluster", False, 2, "primary", value))
            scenarios.append(Scenario(f"cluster_real_{base_id}_n4_primary", candidate, direction, "cluster", False, 4, "primary", value))
            sensitivity_value = doses[candidate]["dose_1_5x"] if direction == "OE" else 0.0
            scenarios.append(Scenario(f"cluster_real_{base_id}_n3_dose1p5", candidate, direction, "cluster", False, 3, "dose_1_5x" if direction == "OE" else "primary_KO_repeated_for_dose_pair", sensitivity_value))
            scenarios.append(Scenario(f"whole_real_{base_id}_n3_primary", candidate, direction, "whole", False, 3, "primary", value))
    return scenarios


def aggregate_outputs(scenarios: list[Scenario]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    patient_rows = []
    core_gene_rows = []
    gene_rows = []
    cell_rows = []
    safety_rows = []
    for scenario in scenarios:
        patient_gene = load_patient_gene(scenario).reindex(PATIENT_ORDER)
        cell_core = load_cell_core(scenario)
        for patient in PATIENT_ORDER:
            patient_rows.append(
                {
                    **asdict(scenario),
                    "patient_id": patient,
                    "patient_core_delta": float(patient_gene.loc[patient, CORE].mean()),
                }
            )
            for gene in CORE:
                core_gene_rows.append(
                    {
                        **asdict(scenario),
                        "patient_id": patient,
                        "gene": gene,
                        "patient_gene_delta": float(patient_gene.loc[patient, gene]),
                    }
                )
        across = patient_gene.median(axis=0)
        for gene, value in across.items():
            gene_rows.append({**asdict(scenario), "gene": gene, "across_patient_median_delta": float(value)})
        cell_core.insert(0, "scenario_id", scenario.scenario_id)
        cell_core.insert(1, "candidate", scenario.candidate)
        cell_core.insert(2, "direction", scenario.direction)
        cell_rows.append(cell_core)
        safety_rows.append(pd.read_csv(scenario_paths(scenario)[3], sep="\t"))

    patient_frame = pd.DataFrame(patient_rows)
    core_gene_frame = pd.DataFrame(core_gene_rows)
    gene_frame = pd.DataFrame(gene_rows)
    patient_frame.to_csv(RESULT / "gate10_patient_core_effects_all_scenarios.tsv", sep="\t", index=False)
    core_gene_frame.to_csv(RESULT / "gate10_patient_core_gene_effects_all_scenarios.tsv.gz", sep="\t", index=False, compression="gzip")
    gene_frame.to_csv(RESULT / "gate10_gene_effects_all_scenarios.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.concat(cell_rows, ignore_index=True).to_csv(RESULT / "gate10_cell_core_effects_all_scenarios.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.concat(safety_rows, ignore_index=True).to_csv(RESULT / "gate10_simulation_safety_audit.tsv", sep="\t", index=False)
    return patient_frame, core_gene_frame, gene_frame


def evaluate_primary_gates(
    patient: pd.DataFrame, core_gene: pd.DataFrame, gene_effect: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    primary_patient = patient.loc[
        patient.grn_unit.eq("cluster")
        & ~patient.randomized
        & patient.n_propagation.eq(3)
        & patient.dose_policy.eq("primary")
    ].copy()
    primary_core = core_gene.loc[
        core_gene.grn_unit.eq("cluster")
        & ~core_gene.randomized
        & core_gene.n_propagation.eq(3)
        & core_gene.dose_policy.eq("primary")
    ].copy()
    primary_gene = gene_effect.loc[
        gene_effect.grn_unit.eq("cluster")
        & ~gene_effect.randomized
        & gene_effect.n_propagation.eq(3)
        & gene_effect.dose_policy.eq("primary")
    ].copy()
    random_patient = patient.loc[
        patient.grn_unit.eq("cluster")
        & patient.randomized
        & patient.n_propagation.eq(3)
        & patient.dose_policy.eq("primary")
    ].copy()

    direction_rows = []
    reciprocal_rows = []
    enrichment_rows = []
    for candidate in CANDIDATES:
        reciprocal_count = 0
        for gene in CORE:
            oe_values = primary_core.loc[
                primary_core.candidate.eq(candidate) & primary_core.direction.eq("OE") & primary_core.gene.eq(gene),
                "patient_gene_delta",
            ].to_numpy()
            ko_values = primary_core.loc[
                primary_core.candidate.eq(candidate) & primary_core.direction.eq("KO") & primary_core.gene.eq(gene),
                "patient_gene_delta",
            ].to_numpy()
            oe_median = float(np.median(oe_values))
            ko_median = float(np.median(ko_values))
            reciprocal = oe_median > 0 and ko_median < 0
            reciprocal_count += int(reciprocal)
            reciprocal_rows.append(
                {
                    "candidate": candidate,
                    "gene": gene,
                    "oe_across_patient_median_delta": oe_median,
                    "ko_across_patient_median_delta": ko_median,
                    "reciprocal_direction": reciprocal,
                }
            )

        for direction in ["OE", "KO"]:
            values = primary_patient.loc[
                primary_patient.candidate.eq(candidate) & primary_patient.direction.eq(direction),
                "patient_core_delta",
            ].to_numpy()
            expected_n = int((values > 0).sum()) if direction == "OE" else int((values < 0).sum())
            real_directional_magnitude = float(np.median(values)) if direction == "OE" else float(-np.median(values))
            random_values = random_patient.loc[
                random_patient.candidate.eq(candidate) & random_patient.direction.eq(direction),
                "patient_core_delta",
            ].to_numpy()
            random_directional_magnitude = float(np.median(random_values)) if direction == "OE" else float(-np.median(random_values))
            direction_rows.append(
                {
                    "candidate": candidate,
                    "direction": direction,
                    "expected_direction_patient_n": expected_n,
                    "patient_n": len(values),
                    "exact_two_sided_sign_test_p": float(binomtest(expected_n, len(values), 0.5).pvalue),
                    "median_patient_core_delta": float(np.median(values)),
                    "real_directional_magnitude": real_directional_magnitude,
                    "randomized_directional_magnitude": random_directional_magnitude,
                    "real_exceeds_randomized": real_directional_magnitude > random_directional_magnitude,
                    "reciprocal_core_gene_n_candidate": reciprocal_count,
                }
            )

            ranked = primary_gene.loc[
                primary_gene.candidate.eq(candidate) & primary_gene.direction.eq(direction),
                ["gene", "across_patient_median_delta"],
            ].copy()
            ranked = ranked.loc[~ranked.gene.eq(candidate)]
            ranked = ranked.sort_values(
                ["across_patient_median_delta", "gene"],
                ascending=[direction == "KO", True],
            )
            universe = set(ranked.gene)
            core_universe = set(CORE) & universe
            for top_n in TOP_NS:
                top_genes = ranked.head(top_n).gene.tolist()
                overlap = sorted(set(top_genes) & core_universe)
                M = len(universe)
                K = len(core_universe)
                n = min(top_n, M)
                a = len(overlap)
                enrichment_rows.append(
                    {
                        "candidate": candidate,
                        "direction": direction,
                        "top_n": top_n,
                        "universe_n": M,
                        "core_universe_n": K,
                        "overlap_n": a,
                        "overlap_genes": ",".join(overlap),
                        "odds_ratio": odds_ratio(a, n, K, M),
                        "p_value": float(hypergeom.sf(a - 1, M, K, n)),
                    }
                )

    direction_frame = pd.DataFrame(direction_rows)
    reciprocal_frame = pd.DataFrame(reciprocal_rows)
    enrichment_frame = pd.DataFrame(enrichment_rows)
    enrichment_frame["fdr_bh"] = adjust_bh(enrichment_frame.p_value.to_numpy())
    enrichment_frame["enrichment_support"] = (enrichment_frame.odds_ratio > 1) & (enrichment_frame.fdr_bh < 0.05)

    gate_rows = []
    for candidate in CANDIDATES:
        direction_sub = direction_frame.loc[direction_frame.candidate.eq(candidate)].set_index("direction")
        reciprocal_n = int(reciprocal_frame.loc[reciprocal_frame.candidate.eq(candidate), "reciprocal_direction"].sum())
        oe_enrichment = enrichment_frame.loc[
            enrichment_frame.candidate.eq(candidate) & enrichment_frame.direction.eq("OE"), "enrichment_support"
        ].any()
        ko_enrichment = enrichment_frame.loc[
            enrichment_frame.candidate.eq(candidate) & enrichment_frame.direction.eq("KO"), "enrichment_support"
        ].any()
        criteria = {
            "oe_patient_recurrence": int(direction_sub.loc["OE", "expected_direction_patient_n"]) >= 4,
            "ko_patient_recurrence": int(direction_sub.loc["KO", "expected_direction_patient_n"]) >= 4,
            "reciprocal_core_genes": reciprocal_n >= 8,
            "oe_locked_enrichment": bool(oe_enrichment),
            "ko_locked_enrichment": bool(ko_enrichment),
            "oe_real_exceeds_randomized": bool(direction_sub.loc["OE", "real_exceeds_randomized"]),
            "ko_real_exceeds_randomized": bool(direction_sub.loc["KO", "real_exceeds_randomized"]),
        }
        gate_rows.append(
            {
                "candidate": candidate,
                "role": "primary" if candidate == "FOXM1" else "secondary",
                "oe_expected_patient_n": int(direction_sub.loc["OE", "expected_direction_patient_n"]),
                "ko_expected_patient_n": int(direction_sub.loc["KO", "expected_direction_patient_n"]),
                "reciprocal_core_gene_n": reciprocal_n,
                "oe_enrichment_any_locked_cutoff": bool(oe_enrichment),
                "ko_enrichment_any_locked_cutoff": bool(ko_enrichment),
                "oe_real_exceeds_randomized": criteria["oe_real_exceeds_randomized"],
                "ko_real_exceeds_randomized": criteria["ko_real_exceeds_randomized"],
                "all_criteria_pass": all(criteria.values()),
                "failed_criteria": ",".join(key for key, passed in criteria.items() if not passed),
            }
        )
    gate_frame = pd.DataFrame(gate_rows)
    return direction_frame, reciprocal_frame, enrichment_frame, gate_frame


def main() -> None:
    started = time.time()
    RESULT.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    doses_frame = pd.read_csv(RESULT / "gate10_locked_oe_doses.tsv", sep="\t")
    doses = {
        row.candidate: {
            "primary": float(row.imputed_max_primary_oe),
            "dose_1_5x": float(row.imputed_1_5x_max_sensitivity),
        }
        for row in doses_frame.itertuples(index=False)
    }
    scenarios = build_scenarios(doses)

    print("[Gate10] Loading patient-specific Oracle checkpoint", flush=True)
    oracle = co.load_hdf5(str(ORACLE_FILE))
    if oracle is None:
        raise RuntimeError("CellOracle checkpoint failed to load")
    if oracle.adata.shape != (5624, 2000):
        raise RuntimeError(f"Oracle shape mismatch: {oracle.adata.shape}")
    oracle.calculate_randomized_coef_table(random_seed=RANDOM_SEED)

    cluster_scenarios = [scenario for scenario in scenarios if scenario.grn_unit == "cluster"]
    for scenario in cluster_scenarios:
        summarize_and_cache(oracle, scenario)

    print("[Gate10] Fitting preregistered whole-population sensitivity GRN", flush=True)
    oracle.fit_GRN_for_simulation(GRN_unit="whole", alpha=10, verbose_level=1)
    whole_active = set(oracle.extract_active_gene_lists(return_as="unified_list", verbose=False))
    pd.DataFrame(
        [{"candidate": candidate, "active_in_whole_grn": candidate in whole_active} for candidate in CANDIDATES]
    ).to_csv(RESULT / "gate10_whole_grn_candidate_active_audit.tsv", sep="\t", index=False)
    if not all(candidate in whole_active for candidate in CANDIDATES):
        raise RuntimeError("A locked candidate is inactive in the whole-GRN sensitivity")
    for scenario in [scenario for scenario in scenarios if scenario.grn_unit == "whole"]:
        summarize_and_cache(oracle, scenario)

    patient, core_gene, gene_effect = aggregate_outputs(scenarios)
    direction, reciprocal, enrichment, gates = evaluate_primary_gates(patient, core_gene, gene_effect)
    direction.to_csv(RESULT / "gate10_primary_direction_summary.tsv", sep="\t", index=False)
    reciprocal.to_csv(RESULT / "gate10_primary_reciprocal_core_genes.tsv", sep="\t", index=False)
    enrichment.to_csv(RESULT / "gate10_primary_core_enrichment.tsv", sep="\t", index=False)
    gates.to_csv(RESULT / "gate10_gate_summary.tsv", sep="\t", index=False)

    foxm1_pass = bool(gates.loc[gates.candidate.eq("FOXM1"), "all_criteria_pass"].iloc[0])
    myc_pass = bool(gates.loc[gates.candidate.eq("MYC"), "all_criteria_pass"].iloc[0])
    status = f"COMPLETE\t{'PASS' if foxm1_pass else 'FAIL'}\tFOXM1_primary={foxm1_pass}\tMYC_secondary={myc_pass}\n"
    (RESULT / "gate10_status.txt").write_text(status)
    run_meta = {
        "celloracle_version": co.__version__,
        "scenario_n": len(scenarios),
        "cluster_scenario_n": len(cluster_scenarios),
        "whole_scenario_n": len([scenario for scenario in scenarios if scenario.grn_unit == "whole"]),
        "randomized_seed": RANDOM_SEED,
        "foxm1_primary_pass": foxm1_pass,
        "myc_secondary_pass": myc_pass,
        "elapsed_seconds": time.time() - started,
    }
    (RESULT / "gate10_simulation_run_metadata.json").write_text(json.dumps(run_meta, indent=2) + "\n")
    print(gates.to_string(index=False), flush=True)
    print(status.strip(), flush=True)


if __name__ == "__main__":
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/gate10-mpl")
    main()
