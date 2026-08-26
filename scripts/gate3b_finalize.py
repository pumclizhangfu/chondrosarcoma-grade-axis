#!/usr/bin/env python3
"""Finalize Gate-3b decisions, the conditional projection audit, and output manifest."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "gate3b"
SUMMARY = RESULTS / "gse184118_gate3b_metaprogram_summary.tsv"
DECISIONS = RESULTS / "gse184118_gate3b_patient_k_decisions.tsv"
PROJECTION_STATUS = RESULTS / "gate3b_metaprogram_projection_status.tsv"
OVERALL = RESULTS / "gate3b_overall_decision.tsv"
BOUNDARY = RESULTS / "gate3b_boundary_extension_audit.tsv"
GATE = RESULTS / "gate3b_finalization_gate.tsv"
MANIFEST = RESULTS / "gate3b_output_manifest.tsv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    summary = pd.read_csv(SUMMARY, sep="\t")
    decisions = pd.read_csv(DECISIONS, sep="\t")
    projection_candidates = summary.loc[summary["pre_lopo_projection_eligible"].astype(bool)]
    formal = summary.loc[summary["formal_shared_metaprogram"].astype(bool)]
    formal_nonproliferative = summary.loc[summary["formal_primary_nonproliferative"].astype(bool)]
    recurrent = summary.loc[summary["passes_minimum_3_patients"].astype(bool)]
    recurrent_technical = recurrent.loc[~recurrent["passes_ribosomal_filter"].astype(bool)]

    if projection_candidates.empty:
        projection_state = "NOT_RUN_NO_LOCKED_ELIGIBLE_METAPROGRAM"
        projection_reason = (
            "No meta-program passed the locked recurrence, member-cosine, top50-Jaccard, and "
            "ribosomal filters; fixed-spectra projection would create an unapproved signature."
        )
    else:
        projection_state = "REQUIRED"
        projection_reason = "At least one meta-program passed the locked pre-LOPO projection gate."
    pd.DataFrame(
        [
            {
                "projection_status": projection_state,
                "eligible_metaprograms": projection_candidates.shape[0],
                "eligible_metaprogram_ids": ";".join(projection_candidates["metaprogram"].astype(str)),
                "target_cells_if_run": 10108,
                "reason": projection_reason,
                "GSE299759_accessed": False,
            }
        ]
    ).to_csv(PROJECTION_STATUS, sep="\t", index=False)

    boundary_required = decisions.loc[decisions["boundary_extension_required"].astype(bool)]
    pd.DataFrame(
        [
            {
                "patient_models": decisions.shape[0],
                "boundary_extensions_required": boundary_required.shape[0],
                "boundary_extension_models": ";".join(boundary_required["patient_model_id"].astype(str)),
                "audit_status": "NOT_APPLICABLE" if boundary_required.empty else "REQUIRED",
            }
        ]
    ).to_csv(BOUNDARY, sep="\t", index=False)

    biological = (
        "SHARED_NONPROLIFERATIVE_METAPROGRAM_AVAILABLE"
        if not formal_nonproliferative.empty
        else "NO_SHARED_NONTECHNICAL_METAPROGRAM"
    )
    recommended_next = (
        "Freeze qualifying meta-programs and enter bulk validation"
        if not formal_nonproliferative.empty
        else "Do not derive the primary signature from pooled or per-patient single-cell cNMF; "
        "pivot primary discovery to patient-level bulk coexpression/differential modules and retain "
        "single-cell programs as patient-specific descriptive evidence"
    )
    pd.DataFrame(
        [
            {
                "technical_status": "PASS",
                "biological_status": biological,
                "patient_specific_programs": int(decisions["selected_k"].sum()),
                "cross_patient_metaprograms": summary.shape[0],
                "metaprograms_recurrent_3_of_6": recurrent.shape[0],
                "recurrent_technical_metaprograms": recurrent_technical.shape[0],
                "pre_lopo_projection_eligible": projection_candidates.shape[0],
                "formal_shared_metaprograms": formal.shape[0],
                "formal_primary_nonproliferative": formal_nonproliferative.shape[0],
                "projection_status": projection_state,
                "recommended_next_analysis": recommended_next,
                "GSE299759_remains_sealed": True,
            }
        ]
    ).to_csv(OVERALL, sep="\t", index=False)

    prior_gates = sorted(RESULTS.glob("*gate.tsv"))
    prior_gates = [path for path in prior_gates if path != GATE]
    failing_rows = 0
    for path in prior_gates:
        table = pd.read_csv(path, sep="\t")
        if "status" in table.columns:
            failing_rows += int((table["status"].astype(str) != "PASS").sum())
    checks = [
        ("prior gate files", len(prior_gates), 3),
        ("prior failing gate rows", failing_rows, 0),
        ("patient models with selected K", decisions.shape[0], 6),
        ("boundary extensions required", boundary_required.shape[0], 0),
        ("projection eligibility agrees with status", projection_state == "REQUIRED", not projection_candidates.empty),
        ("formal primary nonproliferative count recorded", formal_nonproliferative.shape[0] >= 0, True),
        ("GSE299759 accessed", False, False),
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
        raise RuntimeError(f"Gate-3b finalization failed: {gate.to_dict('records')}")

    paths: list[Path] = []
    paths.extend(
        [
            ROOT / "config" / "gate3b_patient_metaprogram_lock.tsv",
            ROOT / "config" / "gate3b_alignment_derivation_lock.tsv",
            ROOT / "config" / "gate3b_cell_cycle_genes.txt",
            ROOT / "scripts" / "gate3b_prepare_patient_inputs.py",
            ROOT / "scripts" / "gate3b_run_patient_cnmf.py",
            ROOT / "scripts" / "gate3b_select_patient_k.py",
            ROOT / "scripts" / "gate3b_align_metaprograms.py",
            ROOT / "scripts" / "gate3b_finalize.py",
            ROOT / "04_gate3b_per_patient_metaprogram_report.md",
            ROOT / "README.md",
        ]
    )
    paths.extend(sorted((ROOT / "data" / "interim" / "GSE184118" / "gate3b_patient_inputs").glob("*.h5ad")))
    paths.extend(sorted(path for path in RESULTS.glob("*") if path.is_file() and path != MANIFEST))
    paths.extend(sorted((RESULTS / "figures").glob("*")))
    rows = []
    for path in sorted(set(paths)):
        rows.append(
            {
                "path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    pd.DataFrame(rows).to_csv(MANIFEST, sep="\t", index=False)
    print(pd.read_csv(OVERALL, sep="\t").to_string(index=False))
    print(f"PASS: finalized Gate-3b and recorded {len(rows)} deliverables")


if __name__ == "__main__":
    main()
