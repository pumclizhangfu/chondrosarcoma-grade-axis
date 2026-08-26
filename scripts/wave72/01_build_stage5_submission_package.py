#!/usr/bin/env python3
"""Build the Wave72 journal-neutral Stage-5 package from the verified Wave71 draft.

The established Wave65 formatter is executed in memory after a small, asserted
set of version/count/path substitutions.  This preserves the previously tested
DOCX and figure-export behaviour.  Wave72 then adds the restricted GSE320217
machine-readable table and the current integrity evidence, rebuilds all hashes,
and reruns package-level quality control.  Scientific prose and figures are not
edited here.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from docx import Document


ROOT = Path(__file__).resolve().parents[2]
BASE_SCRIPT = ROOT / "scripts/wave65/05_build_stage5_submission_package.py"
RELEASE = ROOT / "release/wave72_stage5_journal_neutral_v2"
RESULTS = ROOT / "results/wave72_stage5_finalize"
REPORT = ROOT / "reports/188_wave72_stage5_journal_neutral_submission_package.md"
ZIP_PATH = RELEASE.with_suffix(".zip")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def replace_once(source: str, old: str, new: str) -> str:
    count = source.count(old)
    if count != 1:
        raise RuntimeError(f"Expected one formatter template match, found {count}: {old[:100]!r}")
    return source.replace(old, new, 1)


def load_wave72_formatter() -> dict:
    source = BASE_SCRIPT.read_text(encoding="utf-8")
    replacements = [
        ('"""Build the Wave65 Stage-5 journal-neutral submission package.', '"""Build the Wave72 Stage-5 journal-neutral submission package.'),
        ('RELEASE = ROOT / "release" / "wave65_stage5_journal_neutral_v1"', 'RELEASE = ROOT / "release" / "wave72_stage5_journal_neutral_v2"'),
        ('RESULTS = ROOT / "results" / "wave65_stage5_finalize"', 'RESULTS = ROOT / "results" / "wave72_stage5_finalize"'),
        ('INTEGRITY_REPORT = REPORTS / "178_wave65_stage45_final_integrity_verification.md"', 'INTEGRITY_REPORT = REPORTS / "187_wave71_stage45_final_integrity_verification.md"'),
        ('/ "manuscript_final_integrity_wave65"\n    / "wave65_stage_4_5_final_summary.json"', '/ "manuscript_final_integrity_wave71"\n    / "wave71_stage_4_5_final_summary.json"'),
        ('# Wave65 Stage 5 journal-neutral submission package', '# Wave72 Stage 5 journal-neutral submission package'),
        ('Scientific integrity checkpoint: PASS (`reports/178_wave65_stage45_final_integrity_verification.md`)', 'Scientific integrity checkpoint: PASS (`reports/187_wave71_stage45_final_integrity_verification.md`)'),
        ('qc("reference_count", count_references(main_clean) == 50, count_references(main_clean), 50)', 'qc("reference_count", count_references(main_clean) == 51, count_references(main_clean), 51)'),
        ('qc("citation_context_count", count_citations(main_clean) == 61, count_citations(main_clean), 61)', 'qc("citation_context_count", count_citations(main_clean) == 62, count_citations(main_clean), 62)'),
        ('qc("blind_copy_science_preserved", main_blinded.count("## References") == 1 and count_references(main_blinded) == 50, count_references(main_blinded), 50)', 'qc("blind_copy_science_preserved", main_blinded.count("## References") == 1 and count_references(main_blinded) == 51, count_references(main_blinded), 51)'),
        ('qc_path = RESULTS / "wave65_stage5_qc.tsv"', 'qc_path = RESULTS / "wave72_stage5_qc.tsv"'),
        ('write_text(RESULTS / "wave65_stage5_final_summary.json"', 'write_text(RESULTS / "wave72_stage5_final_summary.json"'),
        ('# Wave65 Stage 5 journal-neutral submission-package report', '# Wave72 Stage 5 journal-neutral submission-package report'),
        ("- References retained: {metadata['references']}/50", "- References retained: {metadata['references']}/51"),
        ("- In-text citation contexts retained: {metadata['citation_contexts']}/61", "- In-text citation contexts retained: {metadata['citation_contexts']}/62"),
        ('- Final summary: `results/wave65_stage5_finalize/wave65_stage5_final_summary.json`', '- Final summary: `results/wave72_stage5_finalize/wave72_stage5_final_summary.json`'),
        ('write_text(REPORTS / "179_wave65_stage5_journal_neutral_submission_package.md", report)', 'write_text(REPORTS / "188_wave72_stage5_journal_neutral_submission_package.md", report)'),
    ]
    for old, new in replacements:
        source = replace_once(source, old, new)
    namespace = {"__name__": "wave72_formatter_base", "__file__": str(BASE_SCRIPT)}
    exec(compile(source, str(BASE_SCRIPT), "exec"), namespace)
    return namespace


def rebuild_manifest_and_zip() -> tuple[list[dict], dict]:
    rows = []
    for path in sorted(p for p in RELEASE.rglob("*") if p.is_file() and p.name != "MANIFEST_SHA256.tsv"):
        rows.append({"sha256": sha256(path), "bytes": path.stat().st_size, "path": path.relative_to(RELEASE).as_posix()})
    table = ["sha256\tbytes\tpath"] + [f"{x['sha256']}\t{x['bytes']}\t{x['path']}" for x in rows]
    write_text(RELEASE / "MANIFEST_SHA256.tsv", "\n".join(table))
    if ZIP_PATH.exists():
        ZIP_PATH.unlink()
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in sorted(p for p in RELEASE.rglob("*") if p.is_file()):
            archive.write(path, arcname=f"{RELEASE.name}/{path.relative_to(RELEASE).as_posix()}")
    return rows, {
        "zip_path": str(ZIP_PATH),
        "zip_sha256": sha256(ZIP_PATH),
        "zip_bytes": ZIP_PATH.stat().st_size,
        "files": len(rows) + 1,
    }


def add_wave72_evidence_and_qc(formatter: dict) -> dict:
    copy_asset = formatter["copy_asset"]
    read_text = formatter["read_text"]

    additions = {
        ROOT / "manuscript/Supplementary_Table_S17_GSE320217_CNV.tsv": RELEASE / "data/Supplementary_Table_S17_GSE320217_CNV.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_reference_audit_trail.tsv": RELEASE / "audit/Reference_Audit_Trail.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_citation_context_registry.tsv": RELEASE / "audit/Citation_Context_Registry.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_claim_verification_registry.tsv": RELEASE / "audit/Claim_Verification_Registry.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_primary_source_numeric_replay.tsv": RELEASE / "audit/Primary_Source_Numeric_Replay.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_cross_file_numeric_contracts.tsv": RELEASE / "audit/Cross_File_Numeric_Contracts.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_originality_websearch_audit.tsv": RELEASE / "audit/Originality_Websearch_Audit.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_seven_mode_failure_audit.tsv": RELEASE / "audit/Seven_Mode_Failure_Audit.tsv",
        ROOT / "results/manuscript_final_integrity_wave71/wave71_raise_compliance.tsv": RELEASE / "audit/RAISE_Compliance.tsv",
        ROOT / "results/wave70_manuscript_integration/wave70_integration_audit.tsv": RELEASE / "audit/GSE320217_Integration_Audit.tsv",
        ROOT / "results/wave69_gse320217_cnv_reconstruction/wave69_grade_comparisons.tsv": RELEASE / "audit/GSE320217_Grade_Comparisons.tsv",
        ROOT / "results/wave69_gse320217_cnv_reconstruction/wave69_secondary_endpoint_comparisons.tsv": RELEASE / "audit/GSE320217_Secondary_Endpoints.tsv",
        ROOT / "results/wave69_gse320217_cnv_reconstruction/wave69_leave_one_out_direction.tsv": RELEASE / "audit/GSE320217_Leave_One_Out.tsv",
        ROOT / "results/wave69_gse320217_cnv_reconstruction/wave69_independent_verification.tsv": RELEASE / "audit/GSE320217_Independent_Replay.tsv",
    }
    for source, destination in additions.items():
        copy_asset(source, destination)

    readme_path = RELEASE / "README.md"
    write_text(readme_path, read_text(readme_path) + "\n## Wave72 additions\n\n- `data/Supplementary_Table_S17_GSE320217_CNV.tsv`: machine-readable specimen-level restricted CNV reconstruction.\n- `audit/`: Wave71 integrity records and Wave69/Wave70 CNV provenance.\n\nThe GSE320217 layer remains supplementary, nonconfirmatory and not an independent validation cohort.\n")
    provenance_path = RELEASE / "PROVENANCE_SUMMARY.md"
    write_text(provenance_path, read_text(provenance_path) + "\n- Wave72 evidence addition: GSE320217 specimen table plus Wave69–Wave71 replay, integration and integrity records\n- GSE320217 claim ceiling: supplementary directional context only; no new figure, added patient count or independent-validation claim\n")

    clean_md = RELEASE / "manuscript/Main_Manuscript_Clean.md"
    clean_text = read_text(clean_md)
    stage45 = json.loads((ROOT / "results/manuscript_final_integrity_wave71/wave71_stage_4_5_final_summary.json").read_text())
    s17 = pd.read_csv(RELEASE / "data/Supplementary_Table_S17_GSE320217_CNV.tsv", sep="\t")
    replay = pd.read_csv(RELEASE / "audit/GSE320217_Independent_Replay.tsv", sep="\t")
    qcp = RESULTS / "wave72_stage5_qc.tsv"
    base_qc = pd.read_csv(qcp, sep="\t").to_dict("records")
    extra = [
        {"check": "stage45_current_pass", "status": "PASS" if stage45["stage_4_5_pass"] else "FAIL", "observed": stage45["stage_4_5_pass"], "expected": True},
        {"check": "stage45_source_hash_match", "status": "PASS" if stage45["manuscript_sha256"] == sha256(ROOT / "manuscript/main_manuscript_v1.md") else "FAIL", "observed": stage45["manuscript_sha256"], "expected": sha256(ROOT / "manuscript/main_manuscript_v1.md")},
        {"check": "gse320217_specimen_table", "status": "PASS" if len(s17) == 13 and s17.gsm.nunique() == 13 else "FAIL", "observed": f"{len(s17)} rows/{s17.gsm.nunique()} unique GSM", "expected": "13 rows/13 unique GSM"},
        {"check": "gse320217_replay", "status": "PASS" if len(replay) == 12 and replay["pass"].astype(str).str.upper().eq("TRUE").all() else "FAIL", "observed": f"{replay['pass'].astype(str).str.upper().eq('TRUE').sum()}/{len(replay)}", "expected": "12/12"},
        {"check": "gse320217_boundary_retained", "status": "PASS" if "P=0.516" in clean_text and "did not constitute independent genomic validation" in clean_text else "FAIL", "observed": int("P=0.516" in clean_text and "did not constitute independent genomic validation" in clean_text), "expected": 1},
        {"check": "formatter_high_warn_gate", "status": "PASS" if not any(token in clean_text for token in ("[HIGH-WARN", "[MED-WARN", "[NO ORIGINAL", "[UNVERIFIED", "[GENERATOR-PHASE-ABORTED")) else "FAIL", "observed": 0 if not any(token in clean_text for token in ("[HIGH-WARN", "[MED-WARN", "[NO ORIGINAL", "[UNVERIFIED", "[GENERATOR-PHASE-ABORTED")) else 1, "expected": 0},
    ]
    qc_rows = base_qc + extra
    pd.DataFrame(qc_rows).to_csv(qcp, sep="\t", index=False)
    copy_asset(qcp, RELEASE / "audit/Stage_5_QC.tsv")

    final_quality = "# Final quality checklist\n\n" + "\n".join(
        f"- [{'x' if row['status'] == 'PASS' else ' '}] {row['check']}: observed `{row['observed']}`; expected `{row['expected']}`."
        for row in qc_rows
    )
    final_quality += """

## Author-dependent checks not yet closable

- [ ] Target journal and article type selected.
- [ ] All author, affiliation, contribution, funding, ethics and competing-interest placeholders completed.
- [ ] Author bibliography supplied for self-overlap screening.
- [ ] Public repository/DOI inserted and independently opened.
- [ ] Target-journal LaTeX or portal PDF inspected line by line.
- [ ] Final declarations and cover letter approved by the corresponding author.
"""
    write_text(RELEASE / "FINAL_QUALITY_CHECKLIST.md", final_quality)

    metadata_path = RELEASE / "RELEASE_METADATA.json"
    metadata = json.loads(metadata_path.read_text())
    metadata.update({
        "release": RELEASE.name,
        "stage": "5",
        "source_integrity_stage": "Wave71 Stage 4.5 PASS",
        "qc_status": "PASS" if all(row["status"] == "PASS" for row in qc_rows) else "FAIL",
        "qc_checks": len(qc_rows),
        "references": 51,
        "citation_contexts": 62,
        "gse320217_specimens": 13,
        "gse320217_role": "supplementary nonconfirmatory orthogonal context; not independent validation",
        "created_utc": datetime.now(timezone.utc).isoformat(),
    })
    write_text(metadata_path, json.dumps(metadata, indent=2, ensure_ascii=False))

    # Persist the final entry count inside the release metadata, then rebuild
    # the manifest/ZIP because that metadata file is itself checksummed.
    manifest_rows, _ = rebuild_manifest_and_zip()
    metadata["manifest_entries"] = len(manifest_rows)
    write_text(metadata_path, json.dumps(metadata, indent=2, ensure_ascii=False))
    manifest_rows, zip_qc = rebuild_manifest_and_zip()
    metadata["manifest_entries"] = len(manifest_rows)
    metadata.update(zip_qc)
    metadata["qc_status"] = "PASS" if all(row["status"] == "PASS" for row in qc_rows) else "FAIL"
    write_text(RESULTS / "wave72_stage5_final_summary.json", json.dumps(metadata, indent=2, ensure_ascii=False))

    report = f"""# Wave72 Stage 5 journal-neutral submission-package report

## Executive result

**Status: {metadata['qc_status']}.** The Wave71-verified manuscript was assembled into a journal-neutral editable package without changing scientific prose, statistics or figures. The release contains clean and double-blind manuscripts, title page, main tables, legends, bilingual abstract, combined supplementary material, nine DOCX outputs, six main-figure PDF/TIFF pairs, the S1–S24 supplementary figure PDF, the machine-readable GSE320217 Supplementary Table S17, integrity records and checksums.

## Quality-control summary

- Checks passed: {sum(row['status'] == 'PASS' for row in qc_rows)}/{len(qc_rows)}
- References retained: 51/51
- In-text citation contexts retained: 62/62
- Stage 4.5 source hash: exact match
- GSE320217 specimen table: 13/13 unique GSM records
- GSE320217 independent replay: 12/12 checks
- Main figures: 6 figures and 30 panels; 6 PDF and 6 TIFF upload files
- Supplementary figures: S1–S24 combined PDF
- Hidden audit comments and internal draft banner: removed from clean presentation copies
- Formatter unresolved-marker hard gate: clear
- Manuscript PDF: intentionally deferred; only a selected-journal LaTeX build or portal PDF is acceptable

## Primary handoff files

- Release directory: `{RELEASE.relative_to(ROOT)}`
- ZIP archive: `{ZIP_PATH.relative_to(ROOT)}`
- ZIP SHA256: `{zip_qc['zip_sha256']}`
- QC table: `{qcp.relative_to(ROOT)}`
- Final summary: `results/wave72_stage5_finalize/wave72_stage5_final_summary.json`

## Scientific boundary

The GSE320217 result remains a small, potentially non-independent, nonconfirmatory reconstruction (primary exact P=0.516). It appears only as supplementary genomic context and was not used to alter any figure, patient total, model claim or independent-validation count.

## Mandatory author checkpoint

Before target-specific formatting or upload, authors must select the journal, complete administrative placeholders, provide author names for self-overlap screening, create the public repository/DOI, approve the cover letter and inspect the final LaTeX- or portal-generated PDF line by line.
"""
    write_text(REPORT, report)
    if metadata["qc_status"] != "PASS":
        raise RuntimeError([row["check"] for row in qc_rows if row["status"] != "PASS"])
    return metadata


def main() -> None:
    if RELEASE.exists() or ZIP_PATH.exists():
        raise RuntimeError(f"Refusing to overwrite existing Wave72 release: {RELEASE}")
    formatter = load_wave72_formatter()
    formatter["main"]()
    metadata = add_wave72_evidence_and_qc(formatter)
    print(json.dumps(metadata, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
