#!/usr/bin/env python3
"""Build the evidence-convergence journal-neutral manuscript release.

The script regenerates submission-facing Markdown and DOCX files from the active
manuscript sources, reuses the frozen Wave75 figure assets byte-for-byte, and
adds the published-signature/transcriptome-wide/cell-cycle specificity evidence.
It refuses to overwrite an existing release.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import shutil
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from docx import Document


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release" / "wave81_stage5_journal_neutral_v4"
ZIP_PATH = RELEASE.with_suffix(".zip")
PREVIOUS = ROOT / "release" / "wave75_stage5_journal_neutral_v3"
RESULTS = ROOT / "results" / "wave81_proliferation_evidence_convergence"

SRC_MAIN = ROOT / "manuscript" / "main_manuscript_v1.md"
SRC_TABLES = ROOT / "manuscript" / "main_tables_v1.md"
SRC_LEGENDS = ROOT / "manuscript" / "figure_legends_v1.md"
SRC_SUPP_METHODS = ROOT / "manuscript" / "supplementary_methods_v1.md"
SRC_SUPP_TABLES = ROOT / "manuscript" / "supplementary_tables_v1.md"
SRC_SUPP_LEGENDS = ROOT / "manuscript" / "supplementary_figure_legends_v2.md"
SRC_ABSTRACT = ROOT / "manuscript" / "bilingual_abstract_v1.md"
CLAIM_MATRIX = RESULTS / "wave81_claim_evidence_limitation_matrix.tsv"
REVISION_REPORT = ROOT / "reports" / "198_wave81_proliferation_evidence_convergence.md"


def load_builder():
    path = ROOT / "scripts" / "wave65" / "05_build_stage5_submission_package.py"
    spec = importlib.util.spec_from_file_location("wave65_builder", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


B = load_builder()


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content.rstrip() + "\n", encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def count_references(text: str) -> int:
    return len(re.findall(r"^\d+\.\s", text.split("## References", 1)[1], flags=re.MULTILINE))


def count_citation_contexts(text: str) -> int:
    body = text.split("## References", 1)[0]
    return len(re.findall(r"\[(?:\d+(?:\s*[–-]\s*\d+)?(?:\s*,\s*\d+)*)\]", body))


def make_tsv(rows: list[dict[str, object]], columns: list[str]) -> str:
    out = ["\t".join(columns)]
    for row in rows:
        out.append("\t".join(str(row.get(column, "")) for column in columns))
    return "\n".join(out) + "\n"


def copy(source: Path, destination: Path) -> None:
    if not source.exists():
        raise FileNotFoundError(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def main() -> None:
    if RELEASE.exists() or ZIP_PATH.exists():
        raise FileExistsError(f"Refusing to overwrite existing release: {RELEASE}")
    RELEASE.mkdir(parents=True)

    raw_main = read(SRC_MAIN)
    main_clean = B.clean_main_markdown(raw_main)
    main_blinded = B.blinded_main_markdown(main_clean)
    tables_clean = B.clean_support_markdown(read(SRC_TABLES))
    legends_clean = B.clean_support_markdown(read(SRC_LEGENDS))
    supp_methods = B.clean_support_markdown(read(SRC_SUPP_METHODS))
    supp_tables = B.clean_support_markdown(read(SRC_SUPP_TABLES))
    supp_legends = B.clean_support_markdown(read(SRC_SUPP_LEGENDS))
    supplementary = B.make_supplement(supp_methods, supp_tables, supp_legends)
    title_page = B.make_title_page(main_clean)
    combined_clean = B.make_combined(main_clean, tables_clean, legends_clean)
    combined_blinded = B.make_combined(main_blinded, tables_clean, legends_clean)
    bilingual = B.clean_support_markdown(read(SRC_ABSTRACT))

    markdowns = {
        "Main_Manuscript_Clean.md": main_clean,
        "Main_Manuscript_Blinded.md": main_blinded,
        "Title_Page.md": title_page,
        "Main_Tables.md": tables_clean,
        "Figure_Legends.md": legends_clean,
        "Supplementary_Material.md": supplementary,
        "Submission_Combined_Clean.md": combined_clean,
        "Submission_Combined_Blinded.md": combined_blinded,
        "Bilingual_Abstract.md": bilingual,
    }
    for name, content in markdowns.items():
        write(RELEASE / "manuscript" / name, content)

    docx_qc: dict[str, dict[str, int]] = {}
    for md_name, content in markdowns.items():
        docx_name = md_name.replace(".md", ".docx")
        destination = RELEASE / "manuscript" / docx_name
        docx_qc[docx_name] = B.markdown_to_docx(content, destination)
        Document(destination)

    cover_letter = """# Generic cover-letter template — requires author completion

[DATE]

Dear Editor of [TARGET JOURNAL],

Please consider our original research manuscript, “Cross-platform and single-cell dissection identifies a proliferation-dominant grade axis in conventional central chondrosarcoma,” for publication as a [ARTICLE TYPE].

The study combines patient-aware single-cell analysis, a nested 113-workflow benchmark, one-time external RNA evaluation, same-patient RNA–methylation comparison and orthogonal explanatory analyses. Published-signature comparisons, transcriptome-wide concordance and broad cell-cycle ablation converge on a deliberately bounded conclusion: the transported grade signal is largely a shared proliferation/mitotic program rather than a unique classifier. Moderate external discrimination and unsupported spatial, perturbational, pharmacologic and genetic extensions preclude clinical-deployment or causal-target claims.

[ADD 2–3 SENTENCES EXPLAINING FIT WITH THE SELECTED JOURNAL'S SCOPE AND READERSHIP.]

[AUTHOR CONFIRMATION REQUIRED: State that the manuscript is original, is not under consideration elsewhere, has been approved by all authors, and complies with the journal's ethics and disclosure policies only after every author has confirmed these statements.]

The authors declare: [INSERT VERIFIED COMPETING-INTEREST STATEMENT]. Funding: [INSERT VERIFIED FUNDING]. Data and code availability: [INSERT STABLE PUBLIC REPOSITORY/DOI].

Suggested reviewers, opposed reviewers and any presubmission correspondence: [TO BE COMPLETED ACCORDING TO JOURNAL POLICY].

Sincerely,

[CORRESPONDING AUTHOR NAME, DEGREE]
[INSTITUTION]
[POSTAL ADDRESS]
[EMAIL]
[TELEPHONE, IF REQUIRED]
"""
    write(RELEASE / "COVER_LETTER_TEMPLATE.md", cover_letter)
    B.markdown_to_docx(cover_letter, RELEASE / "COVER_LETTER_TEMPLATE.docx")

    checklist = """# Author action checklist

The scientific results and six main figures in this package are frozen. Complete these author-controlled items before journal upload.

- [ ] Select the target journal and article type; verify current word, abstract, figure, table and supplementary limits.
- [ ] Replace all author, affiliation, corresponding-author and equal-contribution placeholders.
- [ ] Confirm title, running title, author order and institutional names with every author.
- [ ] Replace the contribution placeholders with the authors' verified CRediT roles.
- [ ] Insert funding agency names, grant numbers and recipients exactly as awarded.
- [ ] Obtain competing-interest declarations from every author.
- [ ] Complete acknowledgements and obtain permission for any named individual.
- [ ] Verify dataset-specific ethics and consent wording against source publications and institutional requirements.
- [ ] Create the public code/data repository and insert its stable URL or DOI.
- [ ] Adapt the artificial-intelligence disclosure to the selected journal's current policy.
- [ ] Choose clean or double-blind files according to the journal's review model.
- [ ] Run the required reporting checklists, including TRIPOD+AI/PROBAST+AI where applicable.
- [ ] Verify every DOI, accession and URL on the submission date.
- [ ] Approve the cover letter and all statements about novelty, exclusivity and author consent.
- [ ] Inspect the final portal-generated PDF line by line.
"""
    write(RELEASE / "AUTHOR_ACTION_CHECKLIST.md", checklist)

    # Frozen visual assets are copied byte-for-byte from the preceding release.
    figure_rows: list[dict[str, object]] = []
    figure_names = [
        *(f"Figure_{idx}.{extension}" for idx in range(1, 7) for extension in ("pdf", "tiff")),
        "Main_Figures_1_to_6_Review.pdf",
        "Supplementary_Figures_S1_to_S24.pdf",
    ]
    for name in figure_names:
        source = PREVIOUS / "figures" / name
        destination = RELEASE / "figures" / name
        copy(source, destination)
        figure_rows.append(
            {
                "file": name,
                "source_sha256": sha256(source),
                "release_sha256": sha256(destination),
                "byte_identical": sha256(source) == sha256(destination),
            }
        )
    write(
        RELEASE / "audit" / "Frozen_Figure_Hash_Comparison.tsv",
        make_tsv(figure_rows, ["file", "source_sha256", "release_sha256", "byte_identical"]),
    )

    # Compact current evidence package; historical analysis logs are not submission files.
    copy(CLAIM_MATRIX, RELEASE / "audit" / "Claim_Evidence_Limitation_Matrix.tsv")
    copy(REVISION_REPORT, RELEASE / "audit" / "Evidence_Convergence_Revision_Report.md")
    copy(
        PREVIOUS / "data" / "Supplementary_Table_S17_GSE320217_CNV.tsv",
        RELEASE / "data" / "Supplementary_Table_S17_GSE320217_CNV.tsv",
    )
    evidence_files = {
        ROOT / "results" / "wave77_published_signature_benchmark" / "wave77_binary_signature_metrics.tsv": "Published_Signature_Metrics.tsv",
        ROOT / "results" / "wave77_published_signature_benchmark" / "wave77_paired_AUROC_differences.tsv": "Published_Signature_Paired_AUROC.tsv",
        ROOT / "results" / "wave78_cross_cohort_transcriptome_concordance" / "wave78_effect_concordance_metrics.tsv": "Transcriptome_Concordance_Metrics.tsv",
        ROOT / "results" / "wave80_extended_cell_cycle_ablation" / "wave80_gene_universe_audit.tsv": "Extended_Cell_Cycle_Gene_Universe.tsv",
        ROOT / "results" / "wave80_extended_cell_cycle_ablation" / "wave80_external_model_metrics.tsv": "Extended_Cell_Cycle_External_Metrics.tsv",
        ROOT / "results" / "wave80_extended_cell_cycle_ablation" / "wave80_external_paired_differences.tsv": "Extended_Cell_Cycle_Paired_Differences.tsv",
    }
    for source, name in evidence_files.items():
        copy(source, RELEASE / "data" / name)

    process_pattern = re.compile(r"\b(?:wave\d*|gate|gates|audit|audited|auditing|provisional)\b", re.IGNORECASE)
    submission_texts = [main_clean, main_blinded, tables_clean, legends_clean, supplementary, bilingual]
    process_hits = sum(len(process_pattern.findall(text)) for text in submission_texts)
    qc_rows: list[dict[str, object]] = []

    def qc(check: str, passed: bool, observed: object, expected: object) -> None:
        qc_rows.append(
            {"check": check, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected}
        )

    refs = count_references(main_clean)
    citation_contexts = count_citation_contexts(main_clean)
    cited_numbers = {int(value) for value in re.findall(r"\[(\d+)\]", main_clean.split("## References", 1)[0])}
    qc("reference_count", refs == 54, refs, 54)
    qc("citation_context_count", citation_contexts == 65, citation_contexts, 65)
    qc("all_references_cited", cited_numbers == set(range(1, 55)), len(cited_numbers), 54)
    qc("submission_process_terms", process_hits == 0, process_hits, 0)
    qc("hidden_markers_removed", "<!--ref:" not in combined_clean and "<!--anchor:" not in combined_clean, 0, 0)
    qc("draft_banner_removed", "Draft status" not in combined_clean, int("Draft status" in combined_clean), 0)
    qc("new_methods_integrated", "Published-signature, transcriptome-wide and extended cell-cycle specificity analyses" in main_clean, 1, 1)
    qc("new_results_integrated", "Published signatures and extended cell-cycle ablation bounded score specificity" in main_clean, 1, 1)
    qc("supplementary_table_s18_present", "Supplementary Table S18" in supplementary, 1, 1)
    qc("claim_matrix_present", (RELEASE / "audit" / "Claim_Evidence_Limitation_Matrix.tsv").exists(), 1, 1)
    qc("docx_reopen_count", len(docx_qc) == 9 and all(v["paragraphs"] > 0 for v in docx_qc.values()), len(docx_qc), 9)
    qc("main_figure_pdf_count", len(list((RELEASE / "figures").glob("Figure_*.pdf"))) == 6, len(list((RELEASE / "figures").glob("Figure_*.pdf"))), 6)
    qc("main_figure_tiff_count", len(list((RELEASE / "figures").glob("Figure_*.tiff"))) == 6, len(list((RELEASE / "figures").glob("Figure_*.tiff"))), 6)
    qc("all_figures_byte_identical", all(row["byte_identical"] for row in figure_rows), sum(bool(row["byte_identical"]) for row in figure_rows), len(figure_rows))
    qc("author_placeholders_retained", "[AUTHOR 1]" in main_clean and "[INSERT VERIFIED FUNDING]" in cover_letter, 1, 1)

    write(RELEASE / "audit" / "Release_Validation.tsv", make_tsv(qc_rows, ["check", "status", "observed", "expected"]))
    all_pass = all(row["status"] == "PASS" for row in qc_rows)
    final_quality = "# Final quality checklist\n\n" + "\n".join(
        f"- [{'x' if row['status'] == 'PASS' else ' '}] {row['check']}: observed `{row['observed']}`; expected `{row['expected']}`."
        for row in qc_rows
    )
    write(RELEASE / "FINAL_QUALITY_CHECKLIST.md", final_quality)

    provenance = f"""# Provenance summary

- Release type: evidence-convergence, journal-neutral manuscript package
- Supersedes: `wave75_stage5_journal_neutral_v3`
- Active scientific source: `manuscript/main_manuscript_v1.md`
- Source SHA256: `{sha256(SRC_MAIN)}`
- Scientific changes: published-signature comparison, transcriptome-wide concordance and extended cell-cycle ablation integrated into Methods, Results, Discussion, tables and supplement
- Main figures: six frozen figures copied byte-for-byte from the preceding release
- Supplementary figures: frozen S1–S24 combined PDF
- Submission-facing cleanup: hidden citation markers, draft banner and process-management language removed
- Target-journal policy: journal neutral until author selection
"""
    write(RELEASE / "PROVENANCE_SUMMARY.md", provenance)

    readme = """# Evidence-convergence journal-neutral manuscript package

This is the current editable manuscript handoff. It integrates the published-signature, transcriptome-wide concordance and extended cell-cycle specificity analyses without adding or changing a main figure. It does not commit the manuscript to a specific journal.

## Primary files

- `manuscript/Submission_Combined_Clean.docx`: author-visible main text, tables and figure legends.
- `manuscript/Submission_Combined_Blinded.docx`: double-blind equivalent.
- `manuscript/Title_Page.docx`: separate title page.
- `manuscript/Supplementary_Material.docx`: supplementary methods, tables S1–S18 and figure legends.
- `figures/Figure_1.tiff` through `Figure_6.tiff`: frozen upload-quality figures.
- `figures/Main_Figures_1_to_6_Review.pdf`: combined review copy.
- `audit/Claim_Evidence_Limitation_Matrix.tsv`: current claim boundary.
- `AUTHOR_ACTION_CHECKLIST.md`: items requiring author confirmation.

The principal interpretive change is that Model30 is presented as a research-grade readout of a shared proliferation/mitotic grade axis, not as a unique or superior chondrosarcoma classifier. Historical analysis records are intentionally excluded from the submission-facing manuscript files.
"""
    write(RELEASE / "README.md", readme)

    metadata = {
        "release": RELEASE.name,
        "format_scope": "journal-neutral",
        "scientific_content_changed": True,
        "change_scope": [
            "published-signature benchmark",
            "transcriptome-wide concordance",
            "extended cell-cycle ablation",
            "claim-boundary revision",
        ],
        "qc_status": "PASS" if all_pass else "FAIL",
        "qc_checks": len(qc_rows),
        "references": refs,
        "citation_contexts": citation_contexts,
        "main_figures": 6,
        "main_figures_changed": False,
        "supplementary_tables": 18,
        "docx_outputs": docx_qc,
        "source_main_sha256": sha256(SRC_MAIN),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "supersedes_release": PREVIOUS.name,
        "pending": [
            "author and affiliation completion",
            "funding, competing-interest, ethics and consent confirmation",
            "public repository URL/DOI",
            "target journal selection and target-specific formatting",
            "final author and portal-PDF review",
        ],
    }
    write(RELEASE / "RELEASE_METADATA.json", json.dumps(metadata, indent=2, ensure_ascii=False))

    manifest_rows = []
    for path in sorted(p for p in RELEASE.rglob("*") if p.is_file() and p.name != "MANIFEST_SHA256.tsv"):
        manifest_rows.append(
            {"sha256": sha256(path), "bytes": path.stat().st_size, "path": path.relative_to(RELEASE).as_posix()}
        )
    write(RELEASE / "MANIFEST_SHA256.tsv", make_tsv(manifest_rows, ["sha256", "bytes", "path"]))

    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in sorted(p for p in RELEASE.rglob("*") if p.is_file()):
            archive.write(path, arcname=f"{RELEASE.name}/{path.relative_to(RELEASE).as_posix()}")

    summary = {
        **metadata,
        "release_path": str(RELEASE),
        "zip_path": str(ZIP_PATH),
        "zip_sha256": sha256(ZIP_PATH),
        "zip_bytes": ZIP_PATH.stat().st_size,
        "manifest_entries": len(manifest_rows),
    }
    write(RESULTS / "wave81_release_summary.json", json.dumps(summary, indent=2, ensure_ascii=False))
    if not all_pass:
        failed = [row["check"] for row in qc_rows if row["status"] == "FAIL"]
        raise SystemExit(f"Release QC failed: {failed}")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
