#!/usr/bin/env python3
"""Adjudicate Gate-3 programs and write the frozen final AnnData object."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate3_programs.h5ad"
OUTPUT = ROOT / "data" / "processed" / "GSE184118" / "GSE184118_gate3_programs_final.h5ad"
RESULTS = ROOT / "results" / "gate3"
PROGRAM_SUMMARY = RESULTS / "gse184118_cnmf_program_summary.tsv"
LOPO = RESULTS / "gse184118_cnmf_lopo_program_stability.tsv"
ALTERNATE = RESULTS / "gse184118_cnmf_alternate_draw_stability.tsv"
ADJUDICATION = RESULTS / "gse184118_cnmf_program_adjudication.tsv"
OVERALL = RESULTS / "gate3_overall_decision.tsv"
GATE = RESULTS / "gate3_final_object_gate.tsv"


def classify(row: pd.Series) -> tuple[str, str, bool]:
    if bool(row["anchor_patient_robust_diagnostic"]):
        if bool(row["passes_recurrence_3_of_6"]):
            return (
                "anchor-robust recurrent program",
                "Eligible for external validation as a shared program.",
                True,
            )
        return (
            "anchor-robust spectrum with limited prevalence",
            "Retain as a state-specific positive control; validate prevalence externally; not sufficient as the sole novelty axis.",
            False,
        )
    if bool(row["stable_in_at_least_5_of_6_folds"]):
        return (
            "formal 5-of-6 LOPO pass but anchor-patient dependent",
            "Descriptive patient-enriched candidate only; require independent cohort support before signature or mechanism claims.",
            False,
        )
    return (
        "formal LOPO unstable",
        "Do not use as a primary shared malignant program; retain only for heterogeneity description.",
        False,
    )


def main() -> None:
    program = pd.read_csv(PROGRAM_SUMMARY, sep="\t")
    lopo = pd.read_csv(LOPO, sep="\t")
    alternate = pd.read_csv(ALTERNATE, sep="\t").rename(columns={"full_program": "program"})
    adjudication = program.merge(lopo, on=["program", "program_label"], validate="one_to_one")
    adjudication = adjudication.merge(
        alternate,
        on=["program", "program_label"],
        how="left",
        validate="one_to_one",
        suffixes=("_lopo", "_alternate_draw"),
    )
    classes = adjudication.apply(classify, axis=1, result_type="expand")
    classes.columns = ["primary_evidence_class", "recommended_role", "eligible_shared_signature"]
    adjudication = pd.concat([adjudication, classes], axis=1)
    adjudication["eligible_primary_nonproliferative_shared_signature"] = (
        adjudication["eligible_shared_signature"]
        & adjudication["program"].ne("P7")
    )
    adjudication.to_csv(ADJUDICATION, sep="\t", index=False)

    nonproliferative_eligible = int(
        adjudication["eligible_primary_nonproliferative_shared_signature"].sum()
    )
    pd.DataFrame(
        [
            {
                "gate": "Gate 3 malignant meta-program discovery",
                "technical_status": "PASS",
                "biological_status": "PASS_WITH_MAJOR_CONDITION",
                "selected_k": 7,
                "programs": 7,
                "formal_5_of_6_LOPO_pass": int(
                    adjudication["stable_in_at_least_5_of_6_folds"].sum()
                ),
                "anchor_patient_robust": int(
                    adjudication["anchor_patient_robust_diagnostic"].sum()
                ),
                "eligible_nonproliferative_shared_programs": nonproliferative_eligible,
                "primary_conclusion": "Pooled patient-balanced cNMF is reproducible across cell subsamples but mostly captures patient-anchored programs; only the proliferation spectrum survives deletion of its anchor patient, and it has limited patient prevalence.",
                "next_required_analysis": "Patient-resolved program discovery followed by cross-patient meta-program alignment; keep GSE299759 sealed.",
            }
        ]
    ).to_csv(OVERALL, sep="\t", index=False)

    adata = ad.read_h5ad(INPUT)
    evidence_class = adjudication.set_index("program")["primary_evidence_class"].to_dict()
    recommended_role = adjudication.set_index("program")["recommended_role"].to_dict()
    formal_stable = adjudication.set_index("program")["stable_in_at_least_5_of_6_folds"].astype(bool).to_dict()
    anchor_robust = adjudication.set_index("program")["anchor_patient_robust_diagnostic"].astype(bool).to_dict()
    alternate_stable = adjudication.set_index("program")["stable_in_all_5_alternate_draws"].astype(bool).to_dict()
    adata.uns["gate3_cnmf"]["formal_lopo_stable"] = formal_stable
    adata.uns["gate3_cnmf"]["anchor_patient_robust_diagnostic"] = anchor_robust
    adata.uns["gate3_cnmf"]["alternate_draw_stable"] = alternate_stable
    adata.uns["gate3_cnmf"]["program_evidence_class"] = evidence_class
    adata.uns["gate3_cnmf"]["program_recommended_role"] = recommended_role
    adata.uns["gate3_cnmf"]["overall_biological_status"] = "PASS_WITH_MAJOR_CONDITION"
    adata.uns["gate3_cnmf"]["next_required_analysis"] = (
        "patient-resolved program discovery and cross-patient meta-program alignment"
    )
    adata.obs["cnmf_anchor_robust_dominant"] = (
        adata.obs["cnmf_dominant_program"].astype(str) == "P7"
    )
    adata.obs["cnmf_P7_high_usage"] = adata.obs["cnmf_P7_usage"].fillna(0) >= 0.10
    adata.write_h5ad(OUTPUT, compression="gzip")

    check = ad.read_h5ad(OUTPUT, backed="r")
    counts = check.layers["counts"]
    sampled = counts[: min(1000, check.n_obs), :]
    if sparse.issparse(sampled):
        sampled_values = sampled.data
    else:
        sampled_values = np.asarray(sampled).ravel()
    checks = [
        ("final observations", check.n_obs, 43467),
        ("final variables", check.n_vars, 25164),
        ("cNMF usage shape", str(check.obsm["X_cnmf_usage"].shape), str((43467, 7))),
        ("program adjudication rows", adjudication.shape[0], 7),
        ("alternate-draw stable programs", int(adjudication["stable_in_all_5_alternate_draws"].sum()), 7),
        ("formal LOPO stable programs", int(adjudication["stable_in_at_least_5_of_6_folds"].sum()), 5),
        ("anchor-patient robust programs", int(adjudication["anchor_patient_robust_diagnostic"].sum()), 1),
        ("eligible nonproliferative shared programs", nonproliferative_eligible, 0),
        ("sampled counts nonnegative integer", bool((sampled_values >= 0).all() and (sampled_values == np.floor(sampled_values)).all()), True),
        ("program metadata present", "program_evidence_class" in check.uns["gate3_cnmf"], True),
    ]
    check.file.close()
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
        raise RuntimeError(f"Gate-3 final object checks failed: {gate.to_dict('records')}")
    print(
        "PASS: final Gate-3 object frozen; technical PASS, biological PASS WITH MAJOR CONDITION"
    )


if __name__ == "__main__":
    main()
