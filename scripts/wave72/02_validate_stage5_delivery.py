#!/usr/bin/env python3
"""Perform delivery-level validation and seal the existing Wave72 release."""

from __future__ import annotations

import hashlib
import json
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from docx import Document


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release/wave72_stage5_journal_neutral_v2"
RESULTS = ROOT / "results/wave72_stage5_finalize"
ZIP_PATH = RELEASE.with_suffix(".zip")
REPORT = ROOT / "reports/188_wave72_stage5_journal_neutral_submission_package.md"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def row(name: str, passed: bool, observed: object, expected: object) -> dict:
    return {"check": name, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected}


def rebuild_manifest_zip() -> tuple[int, str, int]:
    files = sorted(p for p in RELEASE.rglob("*") if p.is_file() and p.name != "MANIFEST_SHA256.tsv")
    rows = [{"sha256": sha256(path), "bytes": path.stat().st_size, "path": path.relative_to(RELEASE).as_posix()} for path in files]
    pd.DataFrame(rows).to_csv(RELEASE / "MANIFEST_SHA256.tsv", sep="\t", index=False)
    if ZIP_PATH.exists():
        ZIP_PATH.unlink()
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in sorted(p for p in RELEASE.rglob("*") if p.is_file()):
            archive.write(path, arcname=f"{RELEASE.name}/{path.relative_to(RELEASE).as_posix()}")
    return len(rows), sha256(ZIP_PATH), ZIP_PATH.stat().st_size


def main() -> None:
    if not RELEASE.exists():
        raise FileNotFoundError(RELEASE)

    validations = []
    docx_files = sorted((RELEASE / "manuscript").glob("*.docx"))
    docx_details = {}
    for path in docx_files:
        document = Document(path)
        docx_details[path.name] = {"paragraphs": len(document.paragraphs), "tables": len(document.tables)}
    validations.append(row("delivery_docx_reopen", len(docx_files) == 9 and all(x["paragraphs"] > 0 for x in docx_details.values()), len(docx_files), 9))

    figure_pairs = []
    for index in range(1, 7):
        for extension in ("pdf", "tiff"):
            delivered = RELEASE / f"figures/Figure_{index}.{extension}"
            source = ROOT / f"figures/jtm_main_figures_wave65_positive_core_candidate/Figure_{index}_170x225mm_JTM_wave65_positive_core_v2.{extension}"
            figure_pairs.append(delivered.exists() and source.exists() and sha256(delivered) == sha256(source))
    validations.append(row("delivery_main_figure_byte_identity", all(figure_pairs), f"{sum(figure_pairs)}/{len(figure_pairs)}", "12/12"))

    delivered_supp = RELEASE / "figures/Supplementary_Figures_S1_to_S24.pdf"
    source_supp = ROOT / "results/jtm_supplementary_wave65/final/Supplementary_Figures_S1-S24_wave65_positive_core.pdf"
    validations.append(row("delivery_supplementary_figure_identity", sha256(delivered_supp) == sha256(source_supp), sha256(delivered_supp), sha256(source_supp)))

    clean = (RELEASE / "manuscript/Main_Manuscript_Clean.md").read_text()
    ref_count = len(re.findall(r"^\d+\.\s", clean.split("## References", 1)[1], flags=re.MULTILINE))
    citation_count = len(re.findall(r"\[(?:\d+(?:\s*[–-]\s*\d+)?(?:\s*,\s*\d+)*)\]", clean.split("## References", 1)[0]))
    validations.append(row("delivery_clean_master_counts", ref_count == 51 and citation_count == 62, f"{ref_count} refs/{citation_count} contexts", "51 refs/62 contexts"))
    forbidden = [x for x in ("<!--ref:", "<!--anchor:", "[HIGH-WARN", "[MED-WARN", "[GENERATOR-PHASE-ABORTED", "Draft status") if x in clean]
    validations.append(row("delivery_clean_master_marker_gate", not forbidden, "|".join(forbidden), "none"))

    supplementary = (RELEASE / "manuscript/Supplementary_Material.md").read_text()
    validations.append(row("delivery_s17_in_supplement", "Supplementary Table S17" in supplementary and "+15.569" in supplementary, int("Supplementary Table S17" in supplementary and "+15.569" in supplementary), 1))
    s17 = pd.read_csv(RELEASE / "data/Supplementary_Table_S17_GSE320217_CNV.tsv", sep="\t")
    validations.append(row("delivery_s17_machine_readable", len(s17) == 13 and s17.gsm.nunique() == 13, f"{len(s17)} rows/{s17.gsm.nunique()} GSM", "13 rows/13 GSM"))

    integrity = json.loads((RELEASE / "audit/Stage_4_5_Final_Summary.json").read_text())
    source_hash = sha256(ROOT / "manuscript/main_manuscript_v1.md")
    validations.append(row("delivery_integrity_handoff", integrity["stage_4_5_pass"] and integrity["manuscript_sha256"] == source_hash, f"PASS={integrity['stage_4_5_pass']}; hash={integrity['manuscript_sha256']}", f"PASS=True; hash={source_hash}"))

    validation_path = RESULTS / "wave72_stage5_release_validation.tsv"
    pd.DataFrame(validations).to_csv(validation_path, sep="\t", index=False)
    (RELEASE / "audit/Release_Validation.tsv").write_bytes(validation_path.read_bytes())

    qc_path = RESULTS / "wave72_stage5_qc.tsv"
    existing = pd.read_csv(qc_path, sep="\t")
    existing = existing.loc[~existing.check.isin([x["check"] for x in validations])]
    complete_qc = pd.concat([existing, pd.DataFrame(validations)], ignore_index=True)
    complete_qc.to_csv(qc_path, sep="\t", index=False)
    (RELEASE / "audit/Stage_5_QC.tsv").write_bytes(qc_path.read_bytes())

    quality = "# Final quality checklist\n\n" + "\n".join(
        f"- [{'x' if x.status == 'PASS' else ' '}] {x.check}: observed `{x.observed}`; expected `{x.expected}`."
        for x in complete_qc.itertuples(index=False)
    )
    quality += """

## Author-dependent checks not yet closable

- [ ] Target journal and article type selected.
- [ ] All author, affiliation, contribution, funding, ethics and competing-interest placeholders completed.
- [ ] Author bibliography supplied for self-overlap screening.
- [ ] Public repository/DOI inserted and independently opened.
- [ ] Target-journal LaTeX or portal PDF inspected line by line.
- [ ] Final declarations and cover letter approved by the corresponding author.
"""
    write_text(RELEASE / "FINAL_QUALITY_CHECKLIST.md", quality)

    metadata_path = RELEASE / "RELEASE_METADATA.json"
    metadata = json.loads(metadata_path.read_text())
    metadata["qc_checks"] = int(len(complete_qc))
    metadata["qc_status"] = "PASS" if complete_qc.status.eq("PASS").all() else "FAIL"
    metadata["delivery_validation"] = "PASS" if all(x["status"] == "PASS" for x in validations) else "FAIL"
    metadata["docx_outputs"] = docx_details
    metadata["manifest_entries"] = len([p for p in RELEASE.rglob("*") if p.is_file() and p.name != "MANIFEST_SHA256.tsv"])
    metadata["sealed_utc"] = datetime.now(timezone.utc).isoformat()
    write_text(metadata_path, json.dumps(metadata, indent=2, ensure_ascii=False))

    manifest_entries, zip_hash, zip_bytes = rebuild_manifest_zip()

    manifest = pd.read_csv(RELEASE / "MANIFEST_SHA256.tsv", sep="\t")
    actual = [(p.relative_to(RELEASE).as_posix(), sha256(p), p.stat().st_size) for p in sorted(x for x in RELEASE.rglob("*") if x.is_file() and x.name != "MANIFEST_SHA256.tsv")]
    manifest_exact = [(x.path, x.sha256, int(x.bytes)) for x in manifest.itertuples(index=False)] == actual
    with zipfile.ZipFile(ZIP_PATH) as archive:
        names = archive.namelist()
        expected_names = [f"{RELEASE.name}/{p.relative_to(RELEASE).as_posix()}" for p in sorted(x for x in RELEASE.rglob("*") if x.is_file())]
        zip_names_exact = names == expected_names
        zip_content_exact = all(hashlib.sha256(archive.read(f"{RELEASE.name}/{p.relative_to(RELEASE).as_posix()}")).hexdigest() == sha256(p) for p in sorted(x for x in RELEASE.rglob("*") if x.is_file()))

    delivery = {
        "status": "PASS" if metadata["qc_status"] == "PASS" and manifest_exact and zip_names_exact and zip_content_exact else "FAIL",
        "qc_checks": len(complete_qc),
        "qc_passed": int(complete_qc.status.eq("PASS").sum()),
        "manifest_entries": manifest_entries,
        "manifest_exact": manifest_exact,
        "zip_files": len(names),
        "zip_names_exact": zip_names_exact,
        "zip_content_exact": zip_content_exact,
        "zip_sha256": zip_hash,
        "zip_bytes": zip_bytes,
        "source_main_sha256": source_hash,
        "clean_main_sha256": sha256(RELEASE / "manuscript/Main_Manuscript_Clean.md"),
        "sealed_utc": metadata["sealed_utc"],
    }
    write_text(RESULTS / "wave72_stage5_delivery_validation.json", json.dumps(delivery, indent=2, ensure_ascii=False))

    final_summary_path = RESULTS / "wave72_stage5_final_summary.json"
    final_summary = json.loads(final_summary_path.read_text())
    final_summary.update(metadata)
    final_summary.update({"zip_path": str(ZIP_PATH), "zip_sha256": zip_hash, "zip_bytes": zip_bytes, "files": len(names), "manifest_entries": manifest_entries, "delivery_validation": delivery})
    write_text(final_summary_path, json.dumps(final_summary, indent=2, ensure_ascii=False))

    pipeline_state = {
        "topic": "Conventional central chondrosarcoma grade ecosystem",
        "current_stage": "5",
        "pipeline_state": "awaiting_author_checkpoint",
        "updated_utc": metadata["sealed_utc"],
        "stages": {
            "4.5": {
                "name": "FINAL INTEGRITY",
                "status": "completed",
                "verdict": "PASS",
                "checkpoint_confirmed": True,
                "outputs": [
                    "reports/187_wave71_stage45_final_integrity_verification.md",
                    "results/manuscript_final_integrity_wave71/wave71_stage_4_5_final_summary.json",
                ],
            },
            "5": {
                "name": "FINALIZE",
                "status": "completed",
                "mode": "journal-neutral format-convert",
                "checkpoint_confirmed": False,
                "checkpoint_type": "MANDATORY",
                "outputs": [
                    str(RELEASE.relative_to(ROOT)),
                    str(ZIP_PATH.relative_to(ROOT)),
                    "reports/188_wave72_stage5_journal_neutral_submission_package.md",
                ],
                "qc": f"{delivery['qc_passed']}/{delivery['qc_checks']} PASS",
            },
            "6": {"name": "PROCESS SUMMARY", "status": "pending"},
        },
        "materials": {
            "verified_final_draft": True,
            "journal_neutral_editable_package": True,
            "target_journal_selected": False,
            "administrative_placeholders_completed": False,
            "target_specific_latex_or_portal_pdf": False,
        },
        "next_checkpoint": "Authors review the Wave72 package and either select a target journal for target-specific formatting or confirm progression to Stage 6.",
    }
    write_text(RESULTS / "wave72_pipeline_state.json", json.dumps(pipeline_state, indent=2, ensure_ascii=False))

    report = f"""# Wave72 Stage 5 journal-neutral submission-package report

## Executive result

**Status: {delivery['status']}.** The Wave71-verified manuscript was assembled into a journal-neutral editable package without changing scientific prose, statistics or figures. The release contains clean and double-blind manuscripts, title page, main tables, legends, bilingual abstract, combined supplementary material, nine DOCX outputs, six main-figure PDF/TIFF pairs, the S1–S24 supplementary figure PDF, machine-readable GSE320217 Supplementary Table S17, integrity records and checksums.

## Quality-control summary

- Package checks: {delivery['qc_passed']}/{delivery['qc_checks']} PASS
- References retained: 51/51; in-text citation contexts: 62/62
- DOCX files reopened: 9/9
- Main-figure byte identity: 12/12 PDF/TIFF files
- Supplementary-figure bundle: exact source hash
- GSE320217 specimen table: 13/13 unique GSM records; independent replay: 12/12
- Manifest: {delivery['manifest_entries']} entries, exact
- ZIP: {delivery['zip_files']} files, exact names and byte content
- Hidden audit comments, draft banner and formatter warning markers: absent from clean copy
- Manuscript PDF: intentionally deferred; only a selected-journal LaTeX build or portal PDF is acceptable

## Primary handoff files

- Release directory: `{RELEASE.relative_to(ROOT)}`
- ZIP archive: `{ZIP_PATH.relative_to(ROOT)}`
- ZIP SHA256: `{zip_hash}`
- QC table: `{qc_path.relative_to(ROOT)}`
- Delivery validation: `results/wave72_stage5_finalize/wave72_stage5_delivery_validation.json`
- Final summary: `results/wave72_stage5_finalize/wave72_stage5_final_summary.json`

## Scientific boundary

The GSE320217 result remains a small, potentially non-independent, nonconfirmatory reconstruction (primary exact P=0.516). It appears only as supplementary genomic context and was not used to alter any figure, patient total, model claim or independent-validation count.

## Mandatory author checkpoint

Before target-specific formatting or upload, authors must select the journal, complete administrative placeholders, provide author names for self-overlap screening, create the public repository/DOI, approve the cover letter and inspect the final LaTeX- or portal-generated PDF line by line.
"""
    write_text(REPORT, report)
    print(json.dumps(delivery, indent=2, ensure_ascii=False))
    if delivery["status"] != "PASS":
        raise RuntimeError(delivery)


if __name__ == "__main__":
    main()
