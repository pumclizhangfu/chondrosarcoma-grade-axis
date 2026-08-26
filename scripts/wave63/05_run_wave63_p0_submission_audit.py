#!/usr/bin/env python3
"""Audit Wave63 P0 scientific consistency and isolate external admin blockers."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/wave63_p0_submission_audit"
REPORT = ROOT / "reports/171_wave63_p0_submission_audit.md"
TEXT_FILES = [
    ROOT / "manuscript/main_manuscript_v1.md",
    ROOT / "manuscript/bilingual_abstract_v1.md",
    ROOT / "manuscript/main_tables_v1.md",
    ROOT / "manuscript/figure_legends_v1.md",
    ROOT / "manuscript/supplementary_methods_v1.md",
    ROOT / "manuscript/supplementary_tables_v1.md",
    ROOT / "manuscript/supplementary_figure_legends_v2.md",
    ROOT / "manuscript/supplementary_figure_legends_gate21_23.md",
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    texts = {path.name: path.read_text(encoding="utf-8") for path in TEXT_FILES}
    combined = "\n".join(texts.values())
    main_text = texts["main_manuscript_v1.md"]
    abstract = texts["bilingual_abstract_v1.md"]
    legends = texts["figure_legends_v1.md"]
    rows: list[dict] = []

    def check(check_id: str, domain: str, passed: bool, detail: str, severity: str = "P0") -> None:
        rows.append({
            "check_id": check_id,
            "domain": domain,
            "severity": severity,
            "status": "PASS" if passed else "FAIL",
            "detail": detail,
        })

    check("P0-01", "framing", "transportability and evidence ceiling" in main_text.lower(),
          "Title/main text centers transportability and evidence ceiling.")
    check("P0-02", "third_cohort", not re.search(r"29[- ]patient|29 patients", combined, flags=re.I),
          "No active manuscript file describes the third series as a 29-patient validation cohort.")
    required_denominator = "29-sample third series (22 grade-evaluable primary tumors; two grade 3)"
    check("P0-03", "third_cohort", required_denominator in main_text and required_denominator in abstract,
          "Both main and bilingual English abstracts state 29 samples, 22 grade-evaluable primary tumors and two G3 tumors.")
    check("P0-04", "third_cohort", "29-sample third series (22 grade-evaluable primary tumors; two G3)" in legends,
          "Figure 3 legend carries the exact third-series denominator and evidence boundary.")
    check("P0-05", "external_preprocessing", "label free but transductive" in main_text.lower() and "label-free but transductive" in abstract.lower(),
          "External preprocessing is named as label-free transductive cohort-level evaluation in main text and abstract.")
    check("P0-06", "deployability", "isolated future specimen" in main_text.lower() and "single-sample deployability" in abstract.lower(),
          "Cohort-level transfer is not represented as an isolated-specimen deployment rule.")
    check("P0-07", "ml_uncertainty", "conditional on the fitted repeated-nested procedure" in main_text and "entire nested procedure was not refitted" in main_text,
          "The OOF-prediction bootstrap is explicitly conditional and excludes full pipeline-refitting uncertainty.")
    check("P0-08", "ml_superiority", "prespecified superiority criterion was therefore not met" in main_text and "did not outperform PCA5+Ridge" in abstract,
          "The 113-workflow selected process is not claimed superior to PCA5+Ridge.")
    check("P0-09", "external_performance", all(term in abstract for term in ["0.6954", "0.2778"]),
          "Locked external AUROC and low frozen-threshold sensitivity are foregrounded.")
    check("P0-10", "post_external_core", combined.lower().count("post-external exploratory") >= 4,
          "core12 is repeatedly labelled post-external exploratory rather than independently validated.")
    check("P0-11", "temporal_boundary", "define neither a temporal trajectory nor progression" in main_text.lower(),
          "Cross-sectional grade contrast is not represented as temporal progression.")
    check("P0-12", "forbidden_markers", not re.search(r"\bprovisional\b", combined, flags=re.I),
          "No active manuscript or legend contains a provisional marker.")

    scevan_status = (ROOT / "results/wave63_scevan_only_sensitivity/wave63_scevan_status.txt").read_text().strip()
    scevan_verify = (ROOT / "results/wave63_scevan_only_sensitivity/wave63_scevan_verification_status.txt").read_text().strip()
    check("P0-13", "malignancy_sensitivity", scevan_status == "ROBUST_DIRECTIONALLY" and scevan_verify == "PASS",
          f"SCEVAN-only sensitivity and independent replay: {scevan_status}; {scevan_verify}.")

    scevan = pd.read_csv(ROOT / "results/wave63_scevan_only_sensitivity/wave63_scevan_definition_effect_comparison.tsv", sep="\t")
    ratios = scevan["scevan_to_primary_effect_ratio"].dropna()
    check("P0-14", "malignancy_sensitivity", len(ratios) >= 3 and ratios.min() >= 0.88,
          f"Directional retention spans {ratios.min():.3f}–{ratios.max():.3f} across registered score effects.")

    qc = pd.read_csv(ROOT / "results/wave63_figure_hierarchy/wave63_main_figure_qc.tsv", sep="\t")
    figure_pass = bool(
        qc["single_page"].all() and qc["panel_letters_present"].all()
        and qc["out_of_bounds_text_count"].eq(0).all()
        and qc["minimum_text_pass"].all() and qc["forbidden_marker_count"].eq(0).all()
        and qc["unembedded_fonts"].fillna("").eq("").all()
    )
    check("P0-15", "figures", figure_pass,
          "Figures 2–6 pass single-page, panel-letter, bounds, font, minimum-text and forbidden-marker audits.")
    metadata = json.loads((ROOT / "results/wave63_figure_hierarchy/wave63_main_figure_build_metadata.json").read_text())
    check("P0-16", "figures", metadata["statistics_refit"] is False and metadata["plot_grammar_changed"] is False,
          "Wave63C changed evidence hierarchy only; statistics and locked plot grammars were not changed.")

    registry = pd.read_csv(ROOT / "config/gate5_113_workflow_registry.tsv", sep="\t")
    figure2 = fitz.open(ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_2_170x225mm_JTM_wave63c_evidence_hierarchy_v1.pdf")
    figure2_text = "\n".join(page.get_text() for page in figure2); figure2.close()
    check("P0-17", "machine_learning", len(registry) == 113 and all(token in figure2_text for token in ["Ranks 1-57", "Ranks 58-113"]),
          f"The frozen registry has {len(registry)} workflows and Figure 2A retains both complete rank blocks.")

    release_root = ROOT / "release"
    release_candidates = sorted(
        path for path in release_root.glob("jtm_wave63_repository_ready_v*") if path.is_dir()
    ) if release_root.exists() else []
    release = release_candidates[-1] if release_candidates else ROOT
    manifest_path = release / "MANIFEST_SHA256.tsv"
    manifest = pd.read_csv(manifest_path, sep="\t")
    manifest_ok = True
    for row in manifest.itertuples(index=False):
        target = release / row.relative_path
        if not target.exists() or target.stat().st_size != row.bytes or sha256(target) != row.sha256:
            manifest_ok = False
            break
    check("P0-18", "reproducibility", manifest_ok and len(manifest) >= 3000,
          f"Local repository-ready release `{release.name}` replayed {len(manifest):,} SHA-256 entries without mismatch.")

    repo_placeholders = len(re.findall(r"REPOSITORY URL/DOI TO BE COMPLETED|Public repository: \[TO BE COMPLETED\]", main_text))
    check("P0-19", "external_identifiers", repo_placeholders == 2,
          "Two deliberate repository/DOI placeholders remain and require real external identifiers before submission.", severity="EXTERNAL_BLOCKER")
    release_zip = release.with_suffix(".zip")
    check("P0-20", "external_identifiers", release == ROOT or release_zip.exists(),
          "A locally audited upload-ready ZIP exists in the source workspace; public upload and DOI minting remain author-controlled.", severity="EXTERNAL_BLOCKER")

    tracking = pd.read_csv(ROOT / "results/wave63_revision_adjudication/wave63_revision_tracking.tsv", sep="\t")
    unresolved_nonconditional = tracking.loc[
        tracking["implementation_status"].isin(["IN_PROGRESS", "PENDING"])
        & ~tracking["item_id"].isin(["W63-023", "W63-024"])
    ]
    check("P0-21", "review_adjudication", unresolved_nonconditional.empty,
          f"Nonconditional unresolved Wave63 items: {', '.join(unresolved_nonconditional['item_id']) or 'none'}.")

    author_admin = len(re.findall(r"TO BE COMPLETED", main_text)) - repo_placeholders
    check("P0-22", "author_metadata", author_admin >= 1,
          f"Author/funding/acknowledgment fields remain intentionally open ({author_admin} markers).", severity="AUTHOR_ACTION")

    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "wave63_p0_submission_checks.tsv", sep="\t", index=False)
    scientific_failures = audit.loc[(audit["severity"] == "P0") & (audit["status"] == "FAIL")]
    external_open = audit.loc[audit["severity"].isin(["EXTERNAL_BLOCKER", "AUTHOR_ACTION"])]
    overall = "CONDITIONAL_PASS_EXTERNAL_IDENTIFIERS_AND_AUTHOR_METADATA" if scientific_failures.empty else "FAIL"
    summary = {
        "status": overall,
        "checks_total": int(len(audit)),
        "scientific_p0_failures": scientific_failures["check_id"].tolist(),
        "external_or_author_actions": external_open["check_id"].tolist(),
        "conditional_dataset_paths_released": scientific_failures.empty,
        "full_pipeline_bootstrap_run": False,
    }
    (OUT / "wave63_p0_submission_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    report_lines = [
        "# Wave63 P0 submission audit",
        "",
        f"**Overall status:** `{overall}`",
        "",
        "The scientific and display-related P0 checks are separated from actions that require real external identifiers or author-supplied metadata. No public URL, DOI, license, author or funding field was fabricated.",
        "",
        "| Check | Domain | Severity | Status | Detail |",
        "|---|---|---|---|---|",
    ]
    for row in audit.itertuples(index=False):
        report_lines.append(f"| {row.check_id} | {row.domain} | {row.severity} | {row.status} | {row.detail} |")
    report_lines += [
        "",
        "## Release decision",
        "",
        "If all scientific P0 checks pass, the approved conditional feasibility audits for CHROME/GSE280135 and GSE320217 may begin. They remain feasibility/identity audits until sample overlap, histology and non-duplication are verified from primary sources.",
    ]
    REPORT.write_text("\n".join(report_lines) + "\n")
    print(json.dumps(summary, indent=2))
    if not scientific_failures.empty:
        raise RuntimeError(scientific_failures.to_dict(orient="records"))


if __name__ == "__main__":
    main()
