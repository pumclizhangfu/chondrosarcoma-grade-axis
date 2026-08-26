#!/usr/bin/env python3
"""Hash Gate-3 deliverables and audit all cNMF replicate files."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "gate3"
MANIFEST = RESULTS / "gate3_output_manifest.tsv"
RUN_AUDIT = RESULTS / "gate3_cnmf_run_audit.tsv"
GATE = RESULTS / "gate3_output_manifest_gate.tsv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def role(path: Path) -> str:
    if path.suffix == ".h5ad":
        return "AnnData object"
    if path.suffix in {".png", ".pdf"}:
        return "standard figure"
    if path.suffix == ".py":
        return "reproducible script"
    if path.name.endswith("lock.tsv"):
        return "prelocked analysis rules"
    if "freeze" in path.name or "requirements" in path.name:
        return "software environment"
    if path.suffix == ".md":
        return "report or project index"
    return "result table or cNMF output"


def main() -> None:
    main_tmp = RESULTS / "cnmf" / "GSE184118_balanced" / "cnmf_tmp"
    main_files = list(main_tmp.glob("GSE184118_balanced.spectra.k_*.iter_*.df.npz"))
    lopo_rows = []
    for directory in sorted((RESULTS / "cnmf_lopo").glob("GSE184118_LOPO_without_*")):
        files = list((directory / "cnmf_tmp").glob(f"{directory.name}.spectra.k_7.iter_*.df.npz"))
        lopo_rows.append((directory.name, len(files), all(path.stat().st_size > 0 for path in files)))
    alternate_rows = []
    for directory in sorted((RESULTS / "cnmf_alternate_draws").glob("GSE184118_balanced_seed_*")):
        files = list((directory / "cnmf_tmp").glob(f"{directory.name}.spectra.k_7.iter_*.df.npz"))
        alternate_rows.append((directory.name, len(files), all(path.stat().st_size > 0 for path in files)))
    run_rows = [
        {
            "analysis_group": "primary_K_grid",
            "analysis_name": "GSE184118_balanced_K4_to_K12",
            "expected_replicates": 900,
            "observed_replicates": len(main_files),
            "all_files_nonempty": all(path.stat().st_size > 0 for path in main_files),
        }
    ]
    run_rows.extend(
        {
            "analysis_group": "LOPO",
            "analysis_name": name,
            "expected_replicates": 50,
            "observed_replicates": count,
            "all_files_nonempty": nonempty,
        }
        for name, count, nonempty in lopo_rows
    )
    run_rows.extend(
        {
            "analysis_group": "alternate_balanced_draw",
            "analysis_name": name,
            "expected_replicates": 50,
            "observed_replicates": count,
            "all_files_nonempty": nonempty,
        }
        for name, count, nonempty in alternate_rows
    )
    run_audit = pd.DataFrame(run_rows)
    run_audit["status"] = (
        (run_audit["expected_replicates"] == run_audit["observed_replicates"])
        & run_audit["all_files_nonempty"]
    ).map({True: "PASS", False: "FAIL"})
    run_audit.to_csv(RUN_AUDIT, sep="\t", index=False)

    paths = [
        ROOT / "README.md",
        ROOT / "03_gate3_patient_aware_malignant_metaprogram_report.md",
        ROOT / "config" / "gate3_program_discovery_lock.tsv",
        ROOT / "environment" / "gate3-python-requirements.txt",
        ROOT / "environment" / "gate3-python-freeze.txt",
        ROOT / "data" / "interim" / "GSE184118" / "GSE184118_gate3_cnmf_discovery_counts.h5ad",
        ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate3_programs_final.h5ad",
    ]
    paths.extend(sorted((ROOT / "scripts").glob("gate3_*.py")))
    paths.extend(
        sorted(
            path
            for path in RESULTS.iterdir()
            if path.is_file() and path != MANIFEST and path.suffix in {".tsv", ".gz"}
        )
    )
    paths.extend(sorted((RESULTS / "figures").glob("*")))
    paths.extend(
        sorted(
            path
            for path in (RESULTS / "cnmf" / "GSE184118_balanced").iterdir()
            if path.is_file()
        )
    )
    for group in ["cnmf_lopo", "cnmf_alternate_draws"]:
        for directory in sorted((RESULTS / group).iterdir()):
            if directory.is_dir():
                paths.extend(sorted(path for path in directory.iterdir() if path.is_file()))
    unique_paths = sorted(set(path.resolve() for path in paths if path.exists()))
    rows = []
    for path in unique_paths:
        rows.append(
            {
                "path": str(path.relative_to(ROOT)),
                "role": role(path),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
                "status": "PASS",
            }
        )
    pd.DataFrame(rows).to_csv(MANIFEST, sep="\t", index=False)

    checks = [
        ("primary NMF replicates", int(run_audit.loc[run_audit["analysis_group"] == "primary_K_grid", "observed_replicates"].sum()), 900),
        ("LOPO NMF replicates", int(run_audit.loc[run_audit["analysis_group"] == "LOPO", "observed_replicates"].sum()), 300),
        ("alternate-draw NMF replicates", int(run_audit.loc[run_audit["analysis_group"] == "alternate_balanced_draw", "observed_replicates"].sum()), 250),
        ("all cNMF run groups pass", bool((run_audit["status"] == "PASS").all()), True),
        ("final H5AD in manifest", "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad" in set(pd.DataFrame(rows)["path"]), True),
        ("Gate-3 report in manifest", "03_gate3_patient_aware_malignant_metaprogram_report.md" in set(pd.DataFrame(rows)["path"]), True),
        ("all manifested files nonempty", all(row["bytes"] > 0 for row in rows), True),
    ]
    gate = pd.DataFrame(
        [
            {
                "check": name,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if str(observed) == str(expected) else "FAIL",
            }
            for name, observed, expected in checks
        ]
    )
    gate.to_csv(GATE, sep="\t", index=False)
    if bool((gate["status"] != "PASS").any()):
        raise RuntimeError(f"Gate-3 output manifest checks failed: {gate.to_dict('records')}")
    print(f"PASS: hashed {len(rows)} Gate-3 deliverables; 1450/1450 cNMF runs present")


if __name__ == "__main__":
    main()
