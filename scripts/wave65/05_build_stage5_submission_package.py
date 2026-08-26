#!/usr/bin/env python3
"""Build the Wave65 Stage-5 journal-neutral submission package.

This script is deliberately format-only. It removes internal audit markers and the
draft-status banner, creates clean and blinded presentation copies, converts the
Markdown files to editable DOCX, copies the frozen figure assets, and writes a
checksum-backed quality-control record. It does not alter scientific prose,
statistics, figures, thresholds, cohorts, or reference content.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release" / "wave65_stage5_journal_neutral_v1"
RESULTS = ROOT / "results" / "wave65_stage5_finalize"
REPORTS = ROOT / "reports"

SRC_MAIN = ROOT / "manuscript" / "main_manuscript_v1.md"
SRC_TABLES = ROOT / "manuscript" / "main_tables_v1.md"
SRC_LEGENDS = ROOT / "manuscript" / "figure_legends_v1.md"
SRC_SUPP_METHODS = ROOT / "manuscript" / "supplementary_methods_v1.md"
SRC_SUPP_TABLES = ROOT / "manuscript" / "supplementary_tables_v1.md"
SRC_SUPP_LEGENDS = ROOT / "manuscript" / "supplementary_figure_legends_v2.md"
SRC_ABSTRACT = ROOT / "manuscript" / "bilingual_abstract_v1.md"

MAIN_FIG_DIR = ROOT / "figures" / "jtm_main_figures_wave65_positive_core_candidate"
MAIN_REVIEW = MAIN_FIG_DIR / "JTM_Main_Figures_1_to_6_wave65_positive_core_v2_review_copy.pdf"
SUPP_REVIEW = (
    ROOT
    / "results"
    / "jtm_supplementary_wave65"
    / "final"
    / "Supplementary_Figures_S1-S24_wave65_positive_core.pdf"
)

INTEGRITY_REPORT = REPORTS / "178_wave65_stage45_final_integrity_verification.md"
INTEGRITY_SUMMARY = (
    ROOT
    / "results"
    / "manuscript_final_integrity_wave65"
    / "wave65_stage_4_5_final_summary.json"
)
CLAIM_MAP = ROOT / "results" / "manuscript" / "claim_evidence_map.tsv"
LITERATURE_MATRIX = ROOT / "results" / "manuscript" / "literature_evidence_matrix.tsv"
MAIN_META = ROOT / "results" / "wave65_positive_core_figures" / "wave65_positive_core_metadata.json"
SUPP_META = ROOT / "results" / "jtm_supplementary_wave65" / "wave65_supplementary_metadata.json"


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def clean_main_markdown(text: str) -> str:
    """Apply only the registered presentation-layer transformations."""
    text = re.sub(r"<!--(?:ref|anchor):[^>]+-->", "", text)
    text = re.sub(
        r"\n> \*\*Draft status:\*\*.*?(?=\n\n## Abstract)",
        "",
        text,
        flags=re.DOTALL,
    )
    return text.strip() + "\n"


def clean_support_markdown(text: str) -> str:
    text = re.sub(r"<!--(?:ref|anchor):[^>]+-->", "", text)
    # Version/purpose/scope lines are internal assembly metadata, not science.
    text = re.sub(r"^\*\*(?:Version|Purpose|Scope):\*\*.*\n", "", text, flags=re.MULTILINE)
    return text.strip() + "\n"


def blinded_main_markdown(clean: str) -> str:
    out = clean
    replacements = {
        r"^\*\*Authors:\*\*.*$": "**Authors:** Blinded for peer review  ",
        r"^\*\*Affiliations:\*\*.*$": "**Affiliations:** Blinded for peer review  ",
        r"^\*\*Corresponding author:\*\*.*$": "**Corresponding author:** Blinded for peer review  ",
        r"^\*\*Equal contribution:\*\*.*$": "**Equal contribution:** Blinded for peer review",
    }
    for pattern, replacement in replacements.items():
        out = re.sub(pattern, replacement, out, flags=re.MULTILINE)

    def replace_section(section: str, next_section: str, replacement: str) -> None:
        nonlocal out
        pattern = rf"(### {re.escape(section)}\n\n).*?(?=\n### {re.escape(next_section)}\n)"
        out = re.sub(pattern, rf"\1{replacement}\n", out, flags=re.DOTALL)

    replace_section("Authors' contributions", "Funding", "Withheld for double-blind peer review.")
    replace_section("Funding", "Competing interests", "Withheld for double-blind peer review.")
    replace_section("Competing interests", "Acknowledgements", "Withheld for double-blind peer review.")
    replace_section("Acknowledgements", "Use of artificial intelligence", "Withheld for double-blind peer review.")
    return out.strip() + "\n"


def make_title_page(clean_main: str) -> str:
    title = re.search(r"^# (.+)$", clean_main, flags=re.MULTILINE).group(1)
    fields = []
    for label in ("Running title", "Authors", "Affiliations", "Corresponding author", "Equal contribution"):
        match = re.search(rf"^\*\*{re.escape(label)}:\*\*\s*(.+?)\s*$", clean_main, flags=re.MULTILINE)
        fields.append(f"**{label}:** {match.group(1).strip()}" if match else f"**{label}:** [TO BE COMPLETED]")
    return (
        f"# {title}\n\n"
        + "\n\n".join(fields)
        + "\n\n## Submission notes\n\n"
        + "Target journal: [TO BE SELECTED]\n\n"
        + "Article type: Original research article [AUTHOR/JOURNAL CONFIRMATION REQUIRED]\n\n"
        + "Word count, table count and figure count will be updated after the target journal is selected.\n"
    )


def make_supplement(methods: str, tables: str, legends: str) -> str:
    def remove_first_title(text: str) -> str:
        return re.sub(r"^# .+?\n+", "", text, count=1).strip()

    return (
        "# Supplementary Material\n\n"
        "## Supplementary Methods\n\n"
        + remove_first_title(methods)
        + "\n\n---\n\n## Supplementary Tables\n\n"
        + remove_first_title(tables)
        + "\n\n---\n\n## Supplementary Figure Legends\n\n"
        + remove_first_title(legends)
        + "\n"
    )


def make_combined(main: str, tables: str, legends: str) -> str:
    return (
        main.rstrip()
        + "\n\n---\n\n"
        + tables.strip()
        + "\n\n---\n\n"
        + legends.strip()
        + "\n"
    )


def set_cell_shading(cell, fill: str) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_repeat_table_header(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def add_page_number(paragraph) -> None:
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = paragraph.add_run()
    fld_char1 = OxmlElement("w:fldChar")
    fld_char1.set(qn("w:fldCharType"), "begin")
    instr_text = OxmlElement("w:instrText")
    instr_text.set(qn("xml:space"), "preserve")
    instr_text.text = " PAGE "
    fld_char2 = OxmlElement("w:fldChar")
    fld_char2.set(qn("w:fldCharType"), "end")
    run._r.extend([fld_char1, instr_text, fld_char2])


def set_run_font(run, size: float | None = None, bold: bool | None = None, italic: bool | None = None) -> None:
    run.font.name = "Times New Roman"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    if size is not None:
        run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold
    if italic is not None:
        run.italic = italic


INLINE_TOKEN = re.compile(r"(\*\*.+?\*\*|(?<!\*)\*[^*]+?\*(?!\*)|`[^`]+`)")


def add_inline(paragraph, text: str, size: float | None = None) -> None:
    text = text.replace("  ", " ")
    cursor = 0
    for match in INLINE_TOKEN.finditer(text):
        if match.start() > cursor:
            set_run_font(paragraph.add_run(text[cursor : match.start()]), size=size)
        token = match.group(0)
        if token.startswith("**"):
            set_run_font(paragraph.add_run(token[2:-2]), size=size, bold=True)
        elif token.startswith("*"):
            set_run_font(paragraph.add_run(token[1:-1]), size=size, italic=True)
        else:
            run = paragraph.add_run(token[1:-1])
            set_run_font(run, size=size)
            run.font.name = "Courier New"
        cursor = match.end()
    if cursor < len(text):
        set_run_font(paragraph.add_run(text[cursor:]), size=size)


def configure_document(doc: Document) -> None:
    section = doc.sections[0]
    section.top_margin = Inches(1)
    section.bottom_margin = Inches(1)
    section.left_margin = Inches(1)
    section.right_margin = Inches(1)
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    add_page_number(section.footer.paragraphs[0])

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    normal.font.size = Pt(12)
    normal.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    normal.paragraph_format.space_after = Pt(0)

    for style_name, size in (("Title", 16), ("Heading 1", 14), ("Heading 2", 12), ("Heading 3", 12), ("Heading 4", 12)):
        style = doc.styles[style_name]
        style.font.name = "Times New Roman"
        style._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.paragraph_format.keep_with_next = True
        style.paragraph_format.space_before = Pt(12)
        style.paragraph_format.space_after = Pt(6)


def parse_table_row(line: str) -> list[str]:
    return [part.strip() for part in line.strip().strip("|").split("|")]


def is_separator_row(line: str) -> bool:
    cells = parse_table_row(line)
    return bool(cells) and all(re.fullmatch(r":?-{3,}:?", cell.replace(" ", "")) for cell in cells)


def markdown_to_docx(markdown: str, output: Path) -> dict[str, int]:
    doc = Document()
    configure_document(doc)
    lines = markdown.splitlines()
    i = 0
    table_count = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip():
            i += 1
            continue
        if line.strip() == "---":
            doc.add_page_break()
            i += 1
            continue
        if line.startswith("|") and i + 1 < len(lines) and is_separator_row(lines[i + 1]):
            raw_rows = [parse_table_row(line)]
            i += 2
            while i < len(lines) and lines[i].startswith("|"):
                raw_rows.append(parse_table_row(lines[i]))
                i += 1
            cols = max(len(row) for row in raw_rows)
            table = doc.add_table(rows=len(raw_rows), cols=cols)
            table.alignment = WD_TABLE_ALIGNMENT.CENTER
            table.style = "Table Grid"
            table.autofit = True
            set_repeat_table_header(table.rows[0])
            for r_idx, row_data in enumerate(raw_rows):
                for c_idx in range(cols):
                    cell = table.cell(r_idx, c_idx)
                    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                    cell.text = ""
                    p = cell.paragraphs[0]
                    p.paragraph_format.line_spacing = 1.0
                    p.paragraph_format.space_after = Pt(0)
                    add_inline(p, row_data[c_idx] if c_idx < len(row_data) else "", size=8.5)
                    if r_idx == 0:
                        set_cell_shading(cell, "E7E6E6")
                        for run in p.runs:
                            run.bold = True
            table_count += 1
            continue
        heading = re.match(r"^(#{1,4})\s+(.+)$", line)
        if heading:
            level = len(heading.group(1))
            text = heading.group(2)
            if level == 1 and len(doc.paragraphs) == 0:
                p = doc.add_paragraph(style="Title")
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                add_inline(p, text, size=16)
            else:
                p = doc.add_heading(level=min(level, 4))
                add_inline(p, text)
            i += 1
            continue
        if re.match(r"^[-*+]\s+", line):
            p = doc.add_paragraph(style="List Bullet")
            add_inline(p, re.sub(r"^[-*+]\s+", "", line))
            i += 1
            continue
        if re.match(r"^\d+\.\s+", line):
            p = doc.add_paragraph(style="List Number")
            add_inline(p, re.sub(r"^\d+\.\s+", "", line))
            i += 1
            continue
        if line.startswith("> "):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.35)
            add_inline(p, line[2:])
            i += 1
            continue

        # Consecutive non-special lines form one paragraph. This preserves wrapped Markdown.
        parts = [line.strip()]
        i += 1
        while i < len(lines):
            candidate = lines[i].rstrip()
            if not candidate.strip():
                break
            if (
                candidate.startswith("#")
                or candidate.startswith("|")
                or candidate.strip() == "---"
                or re.match(r"^[-*+]\s+", candidate)
                or re.match(r"^\d+\.\s+", candidate)
                or candidate.startswith("> ")
            ):
                break
            parts.append(candidate.strip())
            i += 1
        p = doc.add_paragraph()
        add_inline(p, " ".join(parts))

    output.parent.mkdir(parents=True, exist_ok=True)
    doc.save(output)
    check = Document(output)
    return {"paragraphs": len(check.paragraphs), "tables": len(check.tables)}


def copy_asset(source: Path, destination: Path) -> None:
    if not source.exists():
        raise FileNotFoundError(source)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def tsv(rows: list[dict[str, object]], columns: list[str]) -> str:
    values = ["\t".join(columns)]
    for row in rows:
        values.append("\t".join(str(row.get(column, "")) for column in columns))
    return "\n".join(values) + "\n"


def count_citations(text: str) -> int:
    body = text.split("## References", 1)[0]
    return len(re.findall(r"\[(?:\d+(?:\s*[–-]\s*\d+)?(?:\s*,\s*\d+)*)\]", body))


def count_references(text: str) -> int:
    refs = text.split("## References", 1)[1]
    return len(re.findall(r"^\d+\.\s", refs, flags=re.MULTILINE))


def main() -> None:
    if RELEASE.exists():
        shutil.rmtree(RELEASE)
    RELEASE.mkdir(parents=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    raw_main = read_text(SRC_MAIN)
    main_clean = clean_main_markdown(raw_main)
    main_blinded = blinded_main_markdown(main_clean)
    tables_clean = clean_support_markdown(read_text(SRC_TABLES))
    legends_clean = clean_support_markdown(read_text(SRC_LEGENDS))
    supp_methods = clean_support_markdown(read_text(SRC_SUPP_METHODS))
    supp_tables = clean_support_markdown(read_text(SRC_SUPP_TABLES))
    supp_legends = clean_support_markdown(read_text(SRC_SUPP_LEGENDS))
    supplementary = make_supplement(supp_methods, supp_tables, supp_legends)
    title_page = make_title_page(main_clean)
    combined_clean = make_combined(main_clean, tables_clean, legends_clean)
    combined_blinded = make_combined(main_blinded, tables_clean, legends_clean)

    md_files = {
        "manuscript/Main_Manuscript_Clean.md": main_clean,
        "manuscript/Main_Manuscript_Blinded.md": main_blinded,
        "manuscript/Title_Page.md": title_page,
        "manuscript/Main_Tables.md": tables_clean,
        "manuscript/Figure_Legends.md": legends_clean,
        "manuscript/Supplementary_Material.md": supplementary,
        "manuscript/Submission_Combined_Clean.md": combined_clean,
        "manuscript/Submission_Combined_Blinded.md": combined_blinded,
        "manuscript/Bilingual_Abstract.md": clean_support_markdown(read_text(SRC_ABSTRACT)),
    }
    for rel, content in md_files.items():
        write_text(RELEASE / rel, content)

    docx_qc: dict[str, dict[str, int]] = {}
    docx_sources = {
        "Main_Manuscript_Clean.docx": main_clean,
        "Main_Manuscript_Blinded.docx": main_blinded,
        "Title_Page.docx": title_page,
        "Main_Tables.docx": tables_clean,
        "Figure_Legends.docx": legends_clean,
        "Supplementary_Material.docx": supplementary,
        "Submission_Combined_Clean.docx": combined_clean,
        "Submission_Combined_Blinded.docx": combined_blinded,
        "Bilingual_Abstract.docx": clean_support_markdown(read_text(SRC_ABSTRACT)),
    }
    for name, content in docx_sources.items():
        destination = RELEASE / "manuscript" / name
        docx_qc[name] = markdown_to_docx(content, destination)

    # Copy only the active frozen v2 figure set.
    copy_asset(MAIN_REVIEW, RELEASE / "figures" / "Main_Figures_1_to_6_Review.pdf")
    for idx in range(1, 7):
        stem = f"Figure_{idx}_170x225mm_JTM_wave65_positive_core_v2"
        for extension in ("pdf", "tiff"):
            copy_asset(
                MAIN_FIG_DIR / f"{stem}.{extension}",
                RELEASE / "figures" / f"Figure_{idx}.{extension}",
            )
    copy_asset(SUPP_REVIEW, RELEASE / "figures" / "Supplementary_Figures_S1_to_S24.pdf")

    audit_files = {
        INTEGRITY_REPORT: "Stage_4_5_Integrity_Report.md",
        INTEGRITY_SUMMARY: "Stage_4_5_Final_Summary.json",
        CLAIM_MAP: "Claim_Evidence_Map.tsv",
        LITERATURE_MATRIX: "Literature_Evidence_Matrix.tsv",
        MAIN_META: "Main_Figure_Metadata.json",
        SUPP_META: "Supplementary_Figure_Metadata.json",
    }
    for source, name in audit_files.items():
        copy_asset(source, RELEASE / "audit" / name)

    author_checklist = """# Author action checklist

The scientific results and figures in this package are frozen. Complete the following author-controlled items before journal upload.

- [ ] Select the target journal and article type; verify word, abstract, figure, table and supplementary limits.
- [ ] Replace all author, affiliation, corresponding-author and equal-contribution placeholders.
- [ ] Confirm the title, running title, author order and institutional names with every author.
- [ ] Replace provisional CRediT roles with the authors' actual contributions.
- [ ] Insert funding agency names, grant numbers and recipients exactly as awarded.
- [ ] Obtain competing-interest declarations from every author.
- [ ] Complete acknowledgements and obtain permission for any named individual.
- [ ] Verify dataset-specific ethics wording against the source publications and institutional requirements.
- [ ] Confirm the consent-for-publication wording.
- [ ] Create the public code/data repository, archive a release and insert the stable URL/DOI.
- [ ] Select an open-source license and remove any private paths or credentials from the public repository.
- [ ] Adapt the artificial-intelligence disclosure to the selected journal's current policy; retain disclosure unless the journal instructs otherwise.
- [ ] Update manuscript word count, table count and figure count after target-journal formatting.
- [ ] Choose the clean or double-blind file set according to the journal's review model.
- [ ] Run the journal's required reporting checklists (at minimum TRIPOD+AI/PROBAST+AI as applicable) and upload them if requested.
- [ ] Conduct the final author-controlled similarity/originality check; do not delete accurate citations or negative evidence to change a score.
- [ ] Verify every DOI, accession, URL and repository release on the actual submission date.
- [ ] Approve the cover letter and all statements about novelty, exclusivity, prior publication and author consent.
- [ ] Review the final portal-generated PDF line by line before submission.
"""
    write_text(RELEASE / "AUTHOR_ACTION_CHECKLIST.md", author_checklist)

    cover_letter = """# Generic cover-letter template — requires author completion

[DATE]

Dear Editor of [TARGET JOURNAL],

Please consider our original research manuscript, “Cross-platform and single-cell dissection identifies a proliferation-dominant grade axis in conventional central chondrosarcoma,” for publication as a [ARTICLE TYPE].

The study integrates patient-aware single-cell analysis, a nested 113-workflow benchmark, one-time external RNA evaluation, same-patient RNA–methylation comparison and orthogonal explanatory analyses. Its central conclusion is deliberately bounded: a proliferation-dominant grade-associated axis recurs across major data layers, while modest external discrimination and negative spatial, perturbational and genetic upgrades preclude clinical-deployment or causal-target claims.

[ADD 2–3 SENTENCES EXPLAINING FIT WITH THE SELECTED JOURNAL'S SCOPE AND READERSHIP.]

[AUTHOR CONFIRMATION REQUIRED: State that the manuscript is original, is not under consideration elsewhere, has been approved by all authors, and complies with the journal's ethics and disclosure policies only after every author has confirmed these statements.]

The authors declare: [INSERT VERIFIED COMPETING-INTEREST STATEMENT]. Funding: [INSERT VERIFIED FUNDING]. Data and code availability: [INSERT STABLE PUBLIC REPOSITORY/DOI].

Suggested reviewers, opposed reviewers and any presubmission correspondence: [TO BE COMPLETED ACCORDING TO JOURNAL POLICY].

Sincerely,

[CORRESPONDING AUTHOR NAME, DEGREE]\n[INSTITUTION]\n[POSTAL ADDRESS]\n[EMAIL]\n[TELEPHONE, IF REQUIRED]
"""
    write_text(RELEASE / "COVER_LETTER_TEMPLATE.md", cover_letter)
    markdown_to_docx(cover_letter, RELEASE / "COVER_LETTER_TEMPLATE.docx")

    provenance = f"""# Provenance summary

- Release type: Stage 5 journal-neutral submission package
- Scientific source manuscript: `{SRC_MAIN.relative_to(ROOT)}`
- Source manuscript SHA256: `{sha256(SRC_MAIN)}`
- Scientific integrity checkpoint: PASS (`reports/178_wave65_stage45_final_integrity_verification.md`)
- Main figures: frozen Wave65 positive-core v2 set, six figures and 30 panels
- Supplementary figures: frozen S1–S24 combined PDF
- Presentation transformations: hidden citation/audit comments removed; internal draft/version banners removed; blinded administrative fields withheld in the double-blind copy
- Scientific transformations: none
- PDF policy: no manuscript PDF was generated because a LaTeX compiler was not available; figure PDFs are frozen analysis outputs
- Target-journal policy: journal-neutral until the authors select a journal
"""
    write_text(RELEASE / "PROVENANCE_SUMMARY.md", provenance)

    readme = """# Wave65 Stage 5 journal-neutral submission package

This package is the editable, journal-neutral handoff prepared after the Stage 4.5 integrity PASS. It does not commit the manuscript to Journal of Translational Medicine or any other journal.

## Which files to use

- `manuscript/Submission_Combined_Clean.docx`: complete author-visible submission copy with main text, tables and legends.
- `manuscript/Submission_Combined_Blinded.docx`: double-blind equivalent with administrative identity sections withheld.
- `manuscript/Title_Page.docx`: separate non-blinded title page.
- `manuscript/Supplementary_Material.docx`: combined supplementary methods, tables and legends.
- `figures/Figure_1.tiff` through `Figure_6.tiff`: high-resolution main-figure upload files.
- `figures/Main_Figures_1_to_6_Review.pdf`: review-only combined main-figure file.
- `figures/Supplementary_Figures_S1_to_S24.pdf`: combined supplementary-figure file.
- `AUTHOR_ACTION_CHECKLIST.md`: mandatory unresolved author actions.

Markdown copies are the transparent text masters. DOCX files use generic A4, Times New Roman, double-spaced formatting and page numbers; target-journal styling should be applied only after the journal is selected.

No manuscript PDF is included. A submission PDF should be produced by the selected journal portal or a later LaTeX build, then inspected by the authors before upload.
"""
    write_text(RELEASE / "README.md", readme)

    qc_rows: list[dict[str, object]] = []

    def qc(name: str, passed: bool, observed: object, expected: object) -> None:
        qc_rows.append(
            {
                "check": name,
                "status": "PASS" if passed else "FAIL",
                "observed": observed,
                "expected": expected,
            }
        )

    qc("clean_transform_exact", read_text(RELEASE / "manuscript/Main_Manuscript_Clean.md") == main_clean, "exact", "exact")
    qc("hidden_ref_markers_removed", "<!--ref:" not in main_clean and "<!--anchor:" not in main_clean, 0, 0)
    qc("draft_banner_removed", "Draft status" not in main_clean, int("Draft status" in main_clean), 0)
    qc("reference_count", count_references(main_clean) == 50, count_references(main_clean), 50)
    qc("citation_context_count", count_citations(main_clean) == 61, count_citations(main_clean), 61)
    qc("ai_disclosure_retained", "### Use of artificial intelligence" in main_clean, int("### Use of artificial intelligence" in main_clean), 1)
    qc("negative_evidence_retained", "negative and non-evaluable" in main_clean.lower(), int("negative and non-evaluable" in main_clean.lower()), 1)
    qc("blind_copy_identity_removed", "[AUTHOR 1]" not in main_blinded and "[AFFILIATION 1]" not in main_blinded, "removed", "removed")
    qc("blind_copy_science_preserved", main_blinded.count("## References") == 1 and count_references(main_blinded) == 50, count_references(main_blinded), 50)
    qc("main_figure_count", len(list((RELEASE / "figures").glob("Figure_*.pdf"))) == 6, len(list((RELEASE / "figures").glob("Figure_*.pdf"))), 6)
    qc("main_tiff_count", len(list((RELEASE / "figures").glob("Figure_*.tiff"))) == 6, len(list((RELEASE / "figures").glob("Figure_*.tiff"))), 6)
    qc("supplementary_figure_present", (RELEASE / "figures/Supplementary_Figures_S1_to_S24.pdf").exists(), 1, 1)
    qc("docx_reopen_count", len(docx_qc) == 9 and all(v["paragraphs"] > 0 for v in docx_qc.values()), len(docx_qc), 9)
    qc("forbidden_provisional_marker", "provisional" not in combined_clean.lower(), int("provisional" in combined_clean.lower()), 0)
    qc("forbidden_targeted_spatial_banner", "Targeted spatial audit descriptive n=" not in combined_clean, int("Targeted spatial audit descriptive n=" in combined_clean), 0)

    qc_path = RESULTS / "wave65_stage5_qc.tsv"
    write_text(qc_path, tsv(qc_rows, ["check", "status", "observed", "expected"]))
    copy_asset(qc_path, RELEASE / "audit" / "Stage_5_QC.tsv")

    final_quality = "# Final quality checklist\n\n" + "\n".join(
        f"- [{'x' if row['status'] == 'PASS' else ' '}] {row['check']}: "
        f"observed `{row['observed']}`; expected `{row['expected']}`."
        for row in qc_rows
    )
    final_quality += (
        "\n\n## Author-dependent checks not yet closable\n\n"
        "- [ ] Target journal and article type selected.\n"
        "- [ ] All administrative placeholders completed and approved by every author.\n"
        "- [ ] Public repository/DOI inserted and independently opened.\n"
        "- [ ] Target-journal portal or LaTeX PDF inspected line by line.\n"
        "- [ ] Final submission declarations and cover letter approved by the corresponding author.\n"
    )
    write_text(RELEASE / "FINAL_QUALITY_CHECKLIST.md", final_quality)

    # Hash all deliverables after QC, excluding the manifest itself.
    manifest_rows = []
    for path in sorted(p for p in RELEASE.rglob("*") if p.is_file() and p.name != "MANIFEST_SHA256.tsv"):
        manifest_rows.append(
            {
                "sha256": sha256(path),
                "bytes": path.stat().st_size,
                "path": path.relative_to(RELEASE).as_posix(),
            }
        )
    manifest = tsv(manifest_rows, ["sha256", "bytes", "path"])
    write_text(RELEASE / "MANIFEST_SHA256.tsv", manifest)

    all_pass = all(row["status"] == "PASS" for row in qc_rows)
    metadata = {
        "release": RELEASE.name,
        "stage": "5",
        "format_scope": "journal-neutral",
        "scientific_content_changed": False,
        "qc_status": "PASS" if all_pass else "FAIL",
        "qc_checks": len(qc_rows),
        "main_figures": 6,
        "main_panels": 30,
        "supplementary_figures": 24,
        "references": count_references(main_clean),
        "citation_contexts": count_citations(main_clean),
        "docx_outputs": docx_qc,
        "source_main_sha256": sha256(SRC_MAIN),
        "clean_main_sha256": sha256(RELEASE / "manuscript/Main_Manuscript_Clean.md"),
        # RELEASE_METADATA.json is added immediately below and is included when
        # the final manifest is rebuilt; MANIFEST_SHA256.tsv excludes itself.
        "manifest_entries": len(manifest_rows) + 1,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "pending": [
            "author and affiliation completion",
            "funding, competing interest, ethics and consent confirmation",
            "public repository URL/DOI",
            "target journal selection and target-specific formatting",
            "author-controlled cover-letter approval",
            "final portal-generated PDF inspection",
        ],
    }
    write_text(RELEASE / "RELEASE_METADATA.json", json.dumps(metadata, indent=2, ensure_ascii=False))

    # Rebuild manifest so it includes release metadata; manifest deliberately excludes itself.
    manifest_rows = []
    for path in sorted(p for p in RELEASE.rglob("*") if p.is_file() and p.name != "MANIFEST_SHA256.tsv"):
        manifest_rows.append(
            {"sha256": sha256(path), "bytes": path.stat().st_size, "path": path.relative_to(RELEASE).as_posix()}
        )
    write_text(RELEASE / "MANIFEST_SHA256.tsv", tsv(manifest_rows, ["sha256", "bytes", "path"]))

    zip_path = RELEASE.with_suffix(".zip")
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for path in sorted(p for p in RELEASE.rglob("*") if p.is_file()):
            archive.write(path, arcname=f"{RELEASE.name}/{path.relative_to(RELEASE).as_posix()}")

    zip_qc = {
        "zip_path": str(zip_path),
        "zip_sha256": sha256(zip_path),
        "zip_bytes": zip_path.stat().st_size,
        "files": len(manifest_rows) + 1,
        "qc_status": metadata["qc_status"],
    }
    write_text(RESULTS / "wave65_stage5_final_summary.json", json.dumps({**metadata, **zip_qc}, indent=2, ensure_ascii=False))

    report = f"""# Wave65 Stage 5 journal-neutral submission-package report

## Executive result

**Status: {metadata['qc_status']}.** A journal-neutral editable submission package was produced without changing frozen scientific content, statistics or figures. The package includes clean and double-blind manuscript copies, title page, tables, legends, combined supplementary material, nine DOCX outputs, six main-figure PDFs/TIFFs, the S1–S24 supplementary figure PDF, author actions, provenance records and checksums.

## Quality-control summary

- Checks passed: {sum(row['status'] == 'PASS' for row in qc_rows)}/{len(qc_rows)}
- References retained: {metadata['references']}/50
- In-text citation contexts retained: {metadata['citation_contexts']}/61
- Main figures: 6; main panels: 30; TIFF upload files: 6
- Supplementary figures: S1–S24 combined PDF
- AI-use disclosure: retained
- Negative/non-evaluable evidence boundary: retained
- Hidden audit markers and internal draft banner: removed from clean copies
- Manuscript PDF: not generated; LaTeX-only/portal PDF policy retained

## Primary handoff files

- Release directory: `{RELEASE.relative_to(ROOT)}`
- ZIP archive: `{zip_path.relative_to(ROOT)}`
- Release SHA256: `{sha256(zip_path)}`
- QC table: `{qc_path.relative_to(ROOT)}`
- Final summary: `results/wave65_stage5_finalize/wave65_stage5_final_summary.json`

## Mandatory author checkpoint

Before target-specific formatting, the authors must select a journal, complete the administrative placeholders, decide whether the journal requires clean or double-blind files, create the public repository/DOI and approve the cover-letter assertions. A manuscript PDF should then be generated by the selected journal portal or a LaTeX toolchain and inspected line by line.
"""
    write_text(REPORTS / "179_wave65_stage5_journal_neutral_submission_package.md", report)

    if not all_pass:
        failed = [row["check"] for row in qc_rows if row["status"] != "PASS"]
        raise SystemExit(f"Stage 5 QC failed: {failed}")

    print(json.dumps({**metadata, **zip_qc}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
