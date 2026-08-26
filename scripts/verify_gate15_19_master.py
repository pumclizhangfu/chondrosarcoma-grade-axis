#!/usr/bin/env python3
"""Cross-gate audit and evidence ledger for Gates 15 through 19."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AUDIT_DIR = ROOT / "results/audit"
AUDIT_DIR.mkdir(parents=True, exist_ok=True)
checks: list[dict[str, str]] = []


def add(name: str, observed, expected, passed: bool | None = None) -> None:
    if passed is None:
        passed = observed == expected
    checks.append({"check": name, "observed": str(observed), "expected": str(expected), "status": "PASS" if passed else "FAIL"})


gate_audits = {
    15: ROOT / "results/gate15/gate15_independent_replay_audit.tsv",
    16: ROOT / "results/gate16/gate16_independent_replay_audit.tsv",
    17: ROOT / "results/gate17/gate17_independent_replay_audit.tsv",
    18: ROOT / "results/gate18/gate18_independent_replay_audit.tsv",
    19: ROOT / "results/gate19/gate19_independent_replay_audit.tsv",
}
expected_counts = {15: 18, 16: 22, 17: 22, 18: 33, 19: 36}
total = 0
for gate, path in gate_audits.items():
    frame = pd.read_csv(path, sep="\t")
    total += len(frame)
    add(f"gate{gate}_audit_count", len(frame), expected_counts[gate])
    passed = frame.status.eq("PASS") if "status" in frame.columns else frame["pass"].astype(bool)
    add(f"gate{gate}_audit_all_pass", int(passed.sum()), len(frame))
add("gate15_19_total_independent_checks", total, 131)

manifest_paths = [
    ROOT / "results/gate15/gate15_figure_provenance_manifest.tsv",
    ROOT / "results/gate16/gate16_figure_provenance_manifest.tsv",
    ROOT / "results/gate17/gate17_figure_provenance_manifest.tsv",
    ROOT / "results/gate18/gate18_figure_provenance_manifest.tsv",
    ROOT / "results/gate19/gate19_bulk_figure_provenance_manifest.tsv",
    ROOT / "results/gate19/gate19_singlecell_figure_provenance_manifest.tsv",
]
manifests = []
for path in manifest_paths:
    gate = path.parent.name
    frame = pd.read_csv(path, sep="\t")
    frame["gate"] = gate
    manifests.append(frame)
manifest = pd.concat(manifests, ignore_index=True)
add("published_figure_manifest_rows", len(manifest), 34)
add("published_figure_unique_ids", manifest.figure_id.nunique(), 17)
add("all_manifest_rows_have_published_source", bool(manifest.published_source.notna().all() and (manifest.published_source.str.len() > 10).all()), True)
add("all_manifest_rows_have_palette", bool(manifest.palette_file.notna().all() and manifest.palette_file.str.contains("published_palette").all()), True)
files_ok = True
for row in manifest.itertuples(index=False):
    path = ROOT / "figures" / row.gate / row.file
    files_ok &= path.exists() and path.stat().st_size > 1000
add("all_34_figure_files_exist", bool(files_ok), True)

status_paths = {
    15: ROOT / "results/gate15/gate15_status.txt",
    16: ROOT / "results/gate16/gate16_status.txt",
    17: ROOT / "results/gate17/gate17_status.txt",
    18: ROOT / "results/gate18/gate18_status.txt",
    19: ROOT / "results/gate19/gate19_status.txt",
}
add("all_five_status_files_exist", sum(p.exists() for p in status_paths.values()), 5)

ledger = pd.DataFrame(
    [
        {
            "gate": 15,
            "module": "survival_clinical",
            "result_class": "EXPLORATORY_POSITIVE",
            "headline": "core12 associated with poorer OS: HR per SD 2.076, 95% CI 1.193-3.612, P=0.00972",
            "replication_level": "single cohort; 49 patients and 12 deaths",
            "claim_boundary": "not an independent prognostic factor or external survival validation",
        },
        {
            "gate": 16,
            "module": "methylation_expression_cnv",
            "result_class": "NEGATIVE_CORE_WITH_POSITIVE_CONTROL",
            "headline": "0/12 core genes met methylation-expression convergence; IDH CpG-island control P=0.000122",
            "replication_level": "55 matched methylation-expression samples",
            "claim_boundary": "does not exclude other epigenetic mechanisms; gene-level CNV unavailable",
        },
        {
            "gate": 17,
            "module": "two_bulk_meta",
            "result_class": "COHORT_REPLICATION_META_UNSUPPORTED",
            "headline": "both cohorts positive; REML effect 1.100 but Hartung-Knapp CI -3.120 to 5.321",
            "replication_level": "two independent bulk cohorts",
            "claim_boundary": "fixed-effect sensitivity cannot replace the prespecified k=2 HK inference",
        },
        {
            "gate": 18,
            "module": "cell_cycle_residualization",
            "result_class": "MECHANISTIC_QUALIFICATION",
            "headline": "grade effect attenuated 65-67% and became nonsignificant after E2F/G2M residualization",
            "replication_level": "same conclusion in both bulk cohorts",
            "claim_boundary": "core12 is mainly a proliferation marker, not a demonstrated cycle-independent mechanism",
        },
        {
            "gate": 19,
            "module": "bulk_TME_and_patient_LIANA",
            "result_class": "DIRECTIONAL_EXPLORATORY_POSITIVE",
            "headline": "6/7 grade TME populations directionally replicated; 287 LIANA interactions concordant in >=3 patients",
            "replication_level": "three bulk methods/two cohorts plus six patient-specific single-cell runs",
            "claim_boundary": "no bulk FDR support in the external cohort and no cell-level inferential P values",
        },
    ]
)
ledger.to_csv(AUDIT_DIR / "gate15_19_evidence_ledger.tsv", sep="\t", index=False)
add("evidence_ledger_five_modules", len(ledger), 5)
add("evidence_ledger_all_boundaries_present", bool((ledger.claim_boundary.str.len() > 20).all()), True)

audit = pd.DataFrame(checks)
audit.to_csv(AUDIT_DIR / "gate15_19_cross_gate_audit.tsv", sep="\t", index=False)
summary = {
    "status": "PASS" if (audit.status == "PASS").all() else "FAIL",
    "gates": [15, 16, 17, 18, 19],
    "independent_checks": total,
    "figure_files": len(manifest),
    "unique_figure_ids": int(manifest.figure_id.nunique()),
    "evidence_ledger_rows": len(ledger),
}
(AUDIT_DIR / "gate15_19_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
if (audit.status != "PASS").any():
    print(audit[audit.status != "PASS"].to_string(index=False))
    raise SystemExit("Gate 15-19 cross-gate audit failed")
print(f"PASS {len(audit)} of {len(audit)} cross-gate checks; {total} independent checks inherited")
