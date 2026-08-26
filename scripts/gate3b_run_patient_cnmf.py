#!/usr/bin/env python3
"""Run staged per-patient Gate-3b cNMF analyses."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
from cnmf import cNMF


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "results" / "gate3b" / "gse184118_gate3b_patient_input_manifest.tsv"
DECISIONS = ROOT / "results" / "gate3b" / "gse184118_gate3b_patient_k_decisions.tsv"
OUTPUT_DIR = ROOT / "results" / "gate3b" / "cnmf_patients"
COMPONENTS = list(range(3, 9))


def selected_rows(model_id: str | None) -> pd.DataFrame:
    manifest = pd.read_csv(MANIFEST, sep="\t")
    if model_id is None:
        return manifest
    rows = manifest.loc[manifest["patient_model_id"].astype(str) == model_id]
    if rows.empty:
        raise ValueError(f"Unknown patient model id: {model_id}")
    return rows


def model_for(row: pd.Series) -> cNMF:
    return cNMF(output_dir=str(OUTPUT_DIR), name=str(row["analysis_name"]))


def factorize_row(row: dict[str, object]) -> str:
    frame = pd.Series(row)
    model = model_for(frame)
    model.factorize(worker_i=0, total_workers=1, skip_completed_runs=False)
    return str(frame["patient_model_id"])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["prepare", "factorize", "combine", "kstats", "consensus"])
    parser.add_argument("--model-id", help="Patient model id such as P01; omit to process all serially")
    parser.add_argument("--k", type=int, help="Selected K for the consensus stage")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    selected_k_by_model: dict[str, int] = {}
    if args.stage == "consensus" and args.k is None:
        if not DECISIONS.exists():
            raise ValueError("Consensus without --k requires the frozen patient K decisions")
        decision_frame = pd.read_csv(DECISIONS, sep="\t")
        selected_k_by_model = decision_frame.set_index("patient_model_id")["selected_k"].astype(int).to_dict()

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = selected_rows(args.model_id)
    if args.stage == "factorize" and args.model_id is None:
        records = rows.to_dict("records")
        with ProcessPoolExecutor(max_workers=min(args.workers, len(records))) as pool:
            futures = [pool.submit(factorize_row, record) for record in records]
            for future in as_completed(futures):
                print(f"factorize complete: {future.result()}", flush=True)
        print(f"PASS: factorize complete for {len(rows)} patient model(s)")
        return

    for _, row in rows.iterrows():
        model_id = str(row["patient_model_id"])
        name = str(row["analysis_name"])
        model = model_for(row)
        print(f"{args.stage}: {model_id} {name}", flush=True)
        if args.stage == "prepare":
            model.prepare(
                counts_fn=str(ROOT / row["input_path"]),
                components=COMPONENTS,
                n_iter=int(row["nmf_replicates_per_k"]),
                genes_file=str(ROOT / row["hvg_file"]),
                seed=int(row["random_seed"]),
                beta_loss="frobenius",
                init="random",
                max_NMF_iter=1000,
            )
        elif args.stage == "factorize":
            model.factorize(worker_i=0, total_workers=1, skip_completed_runs=False)
        elif args.stage == "combine":
            model.combine(components=COMPONENTS)
        elif args.stage == "kstats":
            model.k_selection_plot(close_fig=True)
        else:
            selected_k = args.k if args.k is not None else selected_k_by_model[model_id]
            if selected_k not in COMPONENTS:
                raise ValueError(f"Consensus K must be in {COMPONENTS}")
            model.consensus(
                selected_k,
                density_threshold=0.5,
                local_neighborhood_size=0.30,
                show_clustering=False,
                build_ref=False,
                close_clustergram_fig=True,
                refit_usage=True,
            )
    print(f"PASS: {args.stage} complete for {len(rows)} patient model(s)")


if __name__ == "__main__":
    main()
