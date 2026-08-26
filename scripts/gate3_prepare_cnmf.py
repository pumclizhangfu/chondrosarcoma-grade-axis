#!/usr/bin/env python3
"""Prepare the locked patient-balanced malignant-cell count matrix for Gate-3 cNMF."""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate2_malignancy_annotated.h5ad"
RECURRENCE = ROOT / "results" / "gate2" / "gse184118_malignant_state_patient_recurrence.tsv"
OUTPUT = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate3_cnmf_discovery_counts.h5ad"
RESULTS = ROOT / "results" / "gate3"
SELECTED_CELLS = RESULTS / "gse184118_cnmf_discovery_cells.tsv.gz"
BALANCE = RESULTS / "gse184118_cnmf_patient_state_balance.tsv"
GENE_AUDIT = RESULTS / "gse184118_cnmf_gene_aggregation.tsv.gz"
PREP_SUMMARY = RESULTS / "gse184118_cnmf_input_summary.tsv"
GATE = RESULTS / "gate3_cnmf_preparation_gate.tsv"

SEED = 20260818
PATIENT_CAP = 1000
MIN_CELLS_PER_GENE = 10
EXPECTED_ELIGIBLE = 9928
EXPECTED_SELECTED = 5445
EXPECTED_PATIENTS = 6


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def proportional_allocation(state_counts: pd.Series, cap: int) -> pd.Series:
    """Allocate a fixed sample cap using deterministic largest remainders."""
    state_counts = state_counts.sort_index().astype(int)
    if int(state_counts.sum()) <= cap:
        return state_counts.copy()
    ideal = state_counts / state_counts.sum() * cap
    allocation = np.floor(ideal).astype(int)
    remainder = cap - int(allocation.sum())
    order = pd.DataFrame(
        {
            "state": state_counts.index.astype(str),
            "fraction": (ideal - allocation).to_numpy(),
            "available": state_counts.to_numpy(),
        },
        index=state_counts.index,
    ).sort_values(["fraction", "available", "state"], ascending=[False, False, True])
    for state in order.index[:remainder]:
        allocation.loc[state] += 1
    if int(allocation.sum()) != cap or bool((allocation > state_counts).any()):
        raise RuntimeError("Invalid proportional allocation")
    return allocation


def choose_balanced_cells(
    obs: pd.DataFrame, eligible: pd.Series, seed: int = SEED
) -> tuple[list[str], pd.DataFrame]:
    rng = np.random.default_rng(seed)
    chosen: list[str] = []
    rows: list[dict[str, object]] = []
    eligible_obs = obs.loc[eligible].copy()
    eligible_obs["cell_state_preliminary"] = eligible_obs["cell_state_preliminary"].astype(str)
    eligible_obs["sample_id"] = eligible_obs["sample_id"].astype(str)

    for sample_id in sorted(eligible_obs["sample_id"].unique()):
        sample = eligible_obs.loc[eligible_obs["sample_id"] == sample_id]
        counts = sample["cell_state_preliminary"].value_counts().sort_index()
        allocation = proportional_allocation(counts, PATIENT_CAP)
        for state in counts.index:
            state_cells = sample.index[sample["cell_state_preliminary"] == state].to_numpy()
            n_take = int(allocation.loc[state])
            picked = rng.choice(state_cells, size=n_take, replace=False)
            chosen.extend(picked.tolist())
            rows.append(
                {
                    "sample_id": sample_id,
                    "sample_label": str(sample.loc[state_cells[0], "sample_label"]),
                    "patient_id": str(sample.loc[state_cells[0], "patient_id"]),
                    "cell_state_preliminary": state,
                    "eligible_cells": int(counts.loc[state]),
                    "selected_cells": n_take,
                    "selection_fraction": n_take / int(counts.loc[state]),
                }
            )
    if len(chosen) != len(set(chosen)):
        raise RuntimeError("Balanced-cell selection contains duplicates")
    return chosen, pd.DataFrame(rows)


def aggregate_gene_symbols(
    counts: sparse.csr_matrix, var: pd.DataFrame
) -> tuple[sparse.csr_matrix, pd.DataFrame, pd.DataFrame]:
    symbols = var["gene_symbol"].astype(str).str.strip()
    invalid = symbols.isin(["", "nan", "None", "NA"])
    if bool(invalid.any()):
        counts = counts[:, ~invalid.to_numpy()]
        var = var.loc[~invalid].copy()
        symbols = symbols.loc[~invalid]

    unique_symbols = pd.Index(pd.unique(symbols), name="gene_symbol")
    symbol_codes = pd.Categorical(symbols, categories=unique_symbols, ordered=True).codes
    projection = sparse.csr_matrix(
        (
            np.ones(len(symbol_codes), dtype=np.int8),
            (np.arange(len(symbol_codes)), symbol_codes),
        ),
        shape=(len(symbol_codes), len(unique_symbols)),
    )
    aggregated = (counts @ projection).tocsr().astype(np.int32)
    aggregated.sum_duplicates()
    aggregated.eliminate_zeros()

    upper = unique_symbols.str.upper()
    excluded_reason = np.full(len(unique_symbols), "", dtype=object)
    mt = upper.str.startswith("MT-")
    hb = upper.to_series(index=unique_symbols).str.match(r"^HB[ABDEGQZ][0-9].*").to_numpy()
    excluded_reason[mt] = "mitochondrial"
    excluded_reason[hb] = "hemoglobin"
    detected_cells = np.asarray((aggregated > 0).sum(axis=0)).ravel().astype(int)
    rare = detected_cells < MIN_CELLS_PER_GENE
    excluded_reason[(excluded_reason == "") & rare] = "detected_in_fewer_than_10_discovery_cells"
    keep = excluded_reason == ""

    symbol_var = pd.DataFrame(index=unique_symbols)
    symbol_var["gene_symbol"] = unique_symbols.astype(str)
    symbol_var["n_original_features"] = symbols.value_counts().reindex(unique_symbols).to_numpy(dtype=int)
    symbol_var["n_cells_discovery"] = detected_cells
    symbol_var["mt"] = mt
    symbol_var["hemoglobin"] = hb
    symbol_var["excluded_reason"] = excluded_reason
    symbol_var["gate3_cnmf_included"] = keep

    feature_audit = pd.DataFrame(
        {
            "feature_name": var.index.astype(str),
            "gene_id": var["gene_id"].astype(str).to_numpy(),
            "gene_symbol": symbols.astype(str).to_numpy(),
        }
    )
    feature_audit = feature_audit.merge(
        symbol_var.reset_index(drop=True)[
            ["gene_symbol", "n_original_features", "n_cells_discovery", "excluded_reason", "gate3_cnmf_included"]
        ],
        on="gene_symbol",
        how="left",
        validate="many_to_one",
    )
    return aggregated[:, keep].tocsr(), symbol_var.loc[keep].copy(), feature_audit


def write_gate(checks: list[tuple[str, object, object]]) -> None:
    rows = []
    for name, observed, expected in checks:
        rows.append(
            {
                "check": name,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if str(observed) == str(expected) else "FAIL",
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(GATE, sep="\t", index=False)
    failed = frame.loc[frame["status"] == "FAIL"]
    if not failed.empty:
        raise RuntimeError(f"Gate-3 cNMF preparation checks failed: {failed.to_dict('records')}")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    source = ad.read_h5ad(INPUT, backed="r")
    obs = source.obs.copy()
    var = source.var.copy()

    recurrence = pd.read_csv(RECURRENCE, sep="\t")
    recurrent_states = set(
        recurrence.loc[
            recurrence["passes_recurrence_3_patients"].astype(bool), "cell_state_preliminary"
        ].astype(str)
    )
    eligible = obs["primary_malignant"].astype(bool) & obs["cell_state_preliminary"].astype(str).isin(
        recurrent_states
    )
    selected_names, balance = choose_balanced_cells(obs, eligible)
    selected_positions = obs.index.get_indexer(selected_names)
    if bool((selected_positions < 0).any()):
        raise RuntimeError("Some selected cell identifiers were not found in the source object")
    order = np.argsort(selected_positions)
    selected_positions = selected_positions[order]
    selected_names = np.asarray(selected_names, dtype=object)[order].tolist()

    counts = source.layers["counts"][selected_positions, :]
    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)
    counts = counts.tocsr()
    if bool((counts.data < 0).any()) or bool((counts.data != np.floor(counts.data)).any()):
        raise RuntimeError("Gate-3 input is not nonnegative integer counts")
    aggregated, gene_var, feature_audit = aggregate_gene_symbols(counts, var)
    source.file.close()

    obs_columns = [
        "cell_barcode_original",
        "sample_id",
        "sample_label",
        "patient_id",
        "grade_raw",
        "grade_canonical",
        "cell_type_broad",
        "cell_state_preliminary",
        "SCEVAN_class",
        "malignancy_consensus",
        "primary_malignant",
    ]
    selected_obs = obs.loc[selected_names, obs_columns].copy()
    selected_obs["gate3_discovery_eligible"] = True
    selected_obs["gate3_balanced_selected"] = True
    selected_obs.index.name = "cell_id"
    selected_obs.to_csv(SELECTED_CELLS, sep="\t", compression="gzip")
    balance.sort_values(["sample_id", "cell_state_preliminary"]).to_csv(BALANCE, sep="\t", index=False)
    feature_audit.to_csv(GENE_AUDIT, sep="\t", index=False, compression="gzip")

    output = ad.AnnData(X=aggregated, obs=selected_obs, var=gene_var)
    output.layers["counts"] = aggregated.copy()
    output.strings_to_categoricals()
    output.uns["gate3_program_discovery"] = {
        "source_object": str(INPUT.relative_to(ROOT)),
        "source_sha256": sha256(INPUT),
        "primary_rule": "primary_malignant and preliminary state recurrent in at least 3 of 6 patients",
        "patient_cap": PATIENT_CAP,
        "sampling": "within-patient proportional state stratification using largest remainders",
        "random_seed": SEED,
        "gene_identity": "duplicate features aggregated by gene_symbol",
        "gene_exclusions": ["MT-*", "HB[ABDEGQZ][0-9]*"],
        "minimum_detected_cells": MIN_CELLS_PER_GENE,
        "matrix_semantics": "nonnegative integer raw counts",
        "grade_labels_used_for_discovery": False,
    }
    output.write_h5ad(OUTPUT, compression="gzip")

    sample_summary = (
        pd.DataFrame(
            {
                "eligible_cells": obs.loc[eligible].groupby("sample_id", observed=True).size(),
                "selected_cells": selected_obs.groupby("sample_id", observed=True).size(),
            }
        )
        .reset_index()
        .merge(
            selected_obs[["sample_id", "sample_label", "patient_id"]].drop_duplicates(),
            on="sample_id",
            how="left",
            validate="one_to_one",
        )
    )
    sample_summary["selection_fraction"] = sample_summary["selected_cells"] / sample_summary["eligible_cells"]
    sample_summary["retained_genes"] = output.n_vars
    sample_summary["source_sha256"] = output.uns["gate3_program_discovery"]["source_sha256"]
    sample_summary.to_csv(PREP_SUMMARY, sep="\t", index=False)

    write_gate(
        [
            ("eligible recurrent-state malignant cells", int(eligible.sum()), EXPECTED_ELIGIBLE),
            ("balanced discovery cells", output.n_obs, EXPECTED_SELECTED),
            ("patients represented", selected_obs["patient_id"].nunique(), EXPECTED_PATIENTS),
            ("maximum selected cells per patient", int(sample_summary["selected_cells"].max()), PATIENT_CAP),
            ("cell identifiers unique", output.obs_names.is_unique, True),
            ("gene symbols unique", output.var_names.is_unique, True),
            ("counts stored as sparse", sparse.issparse(output.X), True),
            ("counts nonnegative integer", bool((output.X.data >= 0).all() and (output.X.data == np.floor(output.X.data)).all()), True),
            ("zero-sum cells", int(np.asarray(output.X.sum(axis=1)).ravel().eq(0).sum()) if hasattr(np.asarray(output.X.sum(axis=1)).ravel(), "eq") else int((np.asarray(output.X.sum(axis=1)).ravel() == 0).sum()), 0),
            ("genes detected in at least 10 selected cells", int((output.var["n_cells_discovery"] >= MIN_CELLS_PER_GENE).sum()), output.n_vars),
        ]
    )
    print(
        f"PASS: prepared {output.n_obs} patient-balanced cells x {output.n_vars} unique filtered genes"
    )
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
