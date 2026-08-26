#!/usr/bin/env python3
"""Prepare, factorize, and finalize six Gate-3 LOPO cNMF fits."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
from cnmf import cNMF


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "results" / "gate3" / "gse184118_cnmf_lopo_manifest.tsv"
OUTPUT_DIR = ROOT / "results" / "gate3" / "cnmf_lopo"
K = 7
DENSITY = 0.5


def prepare_one(row: pd.Series) -> None:
    model = cNMF(output_dir=str(OUTPUT_DIR), name=str(row["analysis_name"]))
    model.prepare(
        counts_fn=str(ROOT / row["input_path"]),
        components=[K],
        n_iter=int(row["nmf_replicates"]),
        genes_file=str(ROOT / row["hvg_file"]),
        seed=int(row["random_seed"]),
        beta_loss="frobenius",
        init="random",
        max_NMF_iter=1000,
    )


def factorize_name(name: str) -> str:
    model = cNMF(output_dir=str(OUTPUT_DIR), name=name)
    model.factorize(worker_i=0, total_workers=1, skip_completed_runs=False)
    return name


def finalize_one(row: pd.Series) -> None:
    name = str(row["analysis_name"])
    model = cNMF(output_dir=str(OUTPUT_DIR), name=name)
    model.combine(components=[K])
    model.consensus(
        K,
        density_threshold=DENSITY,
        local_neighborhood_size=0.30,
        show_clustering=False,
        build_ref=False,
        close_clustergram_fig=True,
        refit_usage=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["prepare", "factorize", "finalize"])
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(MANIFEST, sep="\t")

    if args.stage == "prepare":
        for _, row in manifest.iterrows():
            print(f"Preparing {row['analysis_name']}", flush=True)
            prepare_one(row)
        print(f"PASS: prepared {len(manifest)} LOPO cNMF analyses")
    elif args.stage == "factorize":
        names = manifest["analysis_name"].astype(str).tolist()
        with ProcessPoolExecutor(max_workers=min(args.workers, len(names))) as pool:
            futures = {pool.submit(factorize_name, name): name for name in names}
            for future in as_completed(futures):
                name = future.result()
                print(f"Completed factorization: {name}", flush=True)
        print(f"PASS: factorized {len(names)} LOPO cNMF analyses")
    else:
        for _, row in manifest.iterrows():
            print(f"Finalizing {row['analysis_name']}", flush=True)
            finalize_one(row)
        print(f"PASS: finalized {len(manifest)} LOPO cNMF analyses")


if __name__ == "__main__":
    main()
