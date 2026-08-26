#!/usr/bin/env python3
"""Run the frozen primary Gate-3 cNMF analysis in auditable stages."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import matplotlib as mpl
from cnmf import cNMF


mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})


ROOT = Path(__file__).resolve().parents[1]
COUNTS = ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate3_cnmf_discovery_counts.h5ad"
OUTPUT_DIR = ROOT / "results" / "gate3" / "cnmf"
NAME = "GSE184118_balanced"
COMPONENTS = list(range(4, 13))
N_ITER = 100
SEED = 20260818


def factorize_worker(worker_i: int, total_workers: int) -> int:
    model = cNMF(output_dir=str(OUTPUT_DIR), name=NAME)
    model.factorize(
        worker_i=worker_i,
        total_workers=total_workers,
        skip_completed_runs=False,
    )
    return worker_i


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["prepare", "factorize", "combine", "kstats", "consensus"])
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    model = cNMF(output_dir=str(OUTPUT_DIR), name=NAME)

    if args.stage == "prepare":
        model.prepare(
            counts_fn=str(COUNTS),
            components=COMPONENTS,
            n_iter=N_ITER,
            num_highvar_genes=3000,
            seed=SEED,
            beta_loss="frobenius",
            init="random",
            max_NMF_iter=1000,
        )
    elif args.stage == "factorize":
        workers = max(1, args.workers)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = [pool.submit(factorize_worker, worker_i, workers) for worker_i in range(workers)]
            for future in as_completed(futures):
                print(f"Completed cNMF worker {future.result()}", flush=True)
    elif args.stage == "combine":
        model.combine(components=COMPONENTS)
    elif args.stage == "kstats":
        model.k_selection_plot(close_fig=True)
    else:
        for density in (0.3, 0.5, 0.7):
            print(f"Consensus K=7, density={density}", flush=True)
            model.consensus(
                7,
                density_threshold=density,
                local_neighborhood_size=0.30,
                show_clustering=False,
                build_ref=False,
                close_clustergram_fig=True,
                refit_usage=True,
            )
    print(f"PASS: primary Gate-3 cNMF stage {args.stage} complete")


if __name__ == "__main__":
    main()
