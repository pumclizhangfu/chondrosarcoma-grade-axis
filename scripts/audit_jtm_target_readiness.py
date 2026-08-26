#!/usr/bin/env python3
"""Audit the frozen manuscript package against current JTM submission rules.

This script is deliberately read-only with respect to manuscript and figure
sources. It writes a traceable audit under results/jtm_target_audit/.
"""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "manuscript" / "main_manuscript_v1.md"
LEGENDS = ROOT / "manuscript" / "figure_legends_v1.md"
FIGURE_DIR = ROOT / "figures" / "jbo_final"
OUT_DIR = ROOT / "results" / "jtm_target_audit"
FIGURE_OVERRIDES = {
    3: ROOT / "figures" / "jtm_main_figure3_wave4" / "Figure_3_170mm_JTM_positive_focused_submission.pdf",
    5: ROOT / "figures" / "jtm_main_figure5_wave6" / "Figure_5_170mm_JTM_six_panel_submission.pdf",
}


def words(text: str) -> list[str]:
    return re.findall(r"[A-Za-z0-9]+(?:[–—-][A-Za-z0-9]+)*", text)


def add(rows: list[dict[str, str]], check_id: str, category: str, status: str,
        requirement: str, observed: str, action: str) -> None:
    rows.append({
        "check_id": check_id,
        "category": category,
        "status": status,
        "requirement": requirement,
        "observed": observed,
        "required_action": action,
    })


def extract_abstract(text: str) -> str:
    match = re.search(r"^## Abstract\s*$\n(.*?)(?=^## )", text, flags=re.M | re.S)
    return match.group(1).strip() if match else ""


def extract_figure_legends(text: str) -> list[tuple[int, str, str]]:
    matches = list(re.finditer(r"^## Figure (\d+)\. (.+)$", text, flags=re.M))
    parsed: list[tuple[int, str, str]] = []
    for index, match in enumerate(matches):
        end = matches[index + 1].start() if index + 1 < len(matches) else len(text)
        block = text[match.end():end]
        block = re.split(r"^## Assembly rule\s*$", block, flags=re.M)[0].strip()
        parsed.append((int(match.group(1)), match.group(2).strip(), block))
    return parsed


def pdf_size_mm(path: Path) -> tuple[float, float]:
    proc = subprocess.run(["pdfinfo", str(path)], check=True, capture_output=True, text=True)
    match = re.search(r"Page size:\s+([0-9.]+) x ([0-9.]+) pts", proc.stdout)
    if not match:
        raise RuntimeError(f"Could not parse PDF dimensions: {path}")
    return tuple(float(v) * 25.4 / 72.0 for v in match.groups())  # type: ignore[return-value]


def main() -> None:
    manuscript = MANUSCRIPT.read_text(encoding="utf-8")
    legends_text = LEGENDS.read_text(encoding="utf-8")
    rows: list[dict[str, str]] = []

    add(rows, "JTM-F01", "targeting", "FAIL" if "JBO" in manuscript else "PASS",
        "Manuscript front matter must target Journal of Translational Medicine.",
        "Draft-status line still identifies a JBO submission-engineering draft." if "JBO" in manuscript else "No JBO targeting text detected.",
        "Replace journal identity and remove JBO-specific production wording.")

    abstract = extract_abstract(manuscript)
    abstract_heads = re.findall(r"\*\*(Background|Objective|Methods|Results|Conclusions):\*\*", abstract)
    required_heads = ["Background", "Methods", "Results", "Conclusions"]
    add(rows, "JTM-F02", "abstract", "PASS" if abstract_heads == required_heads else "FAIL",
        "Structured abstract must use Background, Methods, Results and Conclusions.",
        f"Detected headings: {', '.join(abstract_heads) or 'none'}.",
        "Merge Objective into Background and retain exactly the four required headings.")
    abstract_body = re.split(r"\*\*Keywords:\*\*", abstract)[0]
    abstract_body = re.sub(r"\*\*[^*]+:\*\*", "", abstract_body)
    abstract_wc = len(words(abstract_body))
    add(rows, "JTM-F03", "abstract", "PASS" if abstract_wc <= 350 else "FAIL",
        "Abstract must not exceed 350 words.", f"Abstract word count: {abstract_wc}.",
        "Shorten the abstract to 350 words or fewer." if abstract_wc > 350 else "None.")
    kw_match = re.search(r"\*\*Keywords:\*\*\s*(.+)", abstract)
    keywords = [x.strip() for x in kw_match.group(1).split(";")] if kw_match else []
    add(rows, "JTM-F04", "abstract", "PASS" if 3 <= len(keywords) <= 10 else "FAIL",
        "Provide 3–10 keywords.", f"Keyword count: {len(keywords)}.",
        "Revise keyword count to the permitted range." if not 3 <= len(keywords) <= 10 else "None.")

    top_sections = re.findall(r"^## (.+)$", manuscript, flags=re.M)
    for cid, heading in [
        ("JTM-F05", "Background"), ("JTM-F06", "Methods"), ("JTM-F07", "Results"),
        ("JTM-F08", "Discussion"), ("JTM-F09", "Conclusions"),
        ("JTM-F10", "List of abbreviations"), ("JTM-F11", "Declarations")]:
        present = heading in top_sections
        observed = f"Present top-level sections: {', '.join(top_sections)}."
        action = "None." if present else f"Add or rename a top-level section to exactly '{heading}'."
        add(rows, cid, "manuscript_structure", "PASS" if present else "FAIL",
            f"Required top-level section: {heading}.", observed, action)

    required_declarations = [
        "Ethics approval and consent to participate", "Consent for publication",
        "Availability of data and materials", "Competing interests", "Funding",
        "Authors' contributions", "Acknowledgements",
    ]
    declaration_block = manuscript.split("## Declarations", 1)[1] if "## Declarations" in manuscript else ""
    declaration_heads = re.findall(r"^### (.+)$", declaration_block, flags=re.M)
    for i, heading in enumerate(required_declarations, start=12):
        present = heading in declaration_heads
        add(rows, f"JTM-F{i:02d}", "declarations", "PASS" if present else "FAIL",
            f"Required declaration subheading: {heading}.",
            f"Detected declaration headings: {', '.join(declaration_heads)}.",
            "None." if present else f"Rename/add the exact heading '{heading}' and use 'Not applicable' if irrelevant.")

    methods_block = manuscript.split("## Methods", 1)[1].split("## Results", 1)[0] if "## Methods" in manuscript else ""
    ai_in_methods = bool(re.search(r"large language|\bLLMs?\b|artificial intelligence|OpenAI|Codex", methods_block, flags=re.I))
    add(rows, "JTM-F19", "reporting", "PASS" if ai_in_methods else "FAIL",
        "LLM use must be documented in Methods or a suitable alternative section.",
        "AI disclosure appears only in Declarations." if not ai_in_methods else "AI/LLM disclosure detected in Methods.",
        "Add a concise AI-use statement to Methods while retaining author accountability.")

    repo_ready = "[REPOSITORY URL/DOI TO BE COMPLETED]" not in manuscript and bool(re.search(r"https?://", declaration_block))
    add(rows, "JTM-F20", "reproducibility", "PASS" if repo_ready else "FAIL",
        "Minimal analysis data and code must be publicly locatable; archived persistent identifiers are strongly expected.",
        "Repository URL/DOI remains a placeholder." if not repo_ready else "Repository link detected.",
        "Publish the code, machine-readable result tables and environment lock; archive a release with a DOI.")

    cover_exists = any((ROOT / "submission").glob("*JTM*cover*"))
    add(rows, "JTM-F21", "submission_files", "PASS" if cover_exists else "FAIL",
        "A JTM-specific cover letter is required.", "No JTM cover letter found." if not cover_exists else "JTM cover letter found.",
        "Prepare a cover letter explaining JTM fit, policy issues, competing interests, author approval and exclusivity.")
    editable_exists = any((ROOT / "submission").glob("*JTM*.docx")) or any((ROOT / "manuscript").glob("*JTM*.docx"))
    add(rows, "JTM-F22", "submission_files", "PASS" if editable_exists else "FAIL",
        "Submit an editable DOC/DOCX/RTF/TeX manuscript with double spacing and line/page numbers.",
        "No JTM editable manuscript file found." if not editable_exists else "JTM editable manuscript found.",
        "Generate a double-spaced editable manuscript with continuous line and page numbering.")

    parsed_legends = extract_figure_legends(legends_text)
    for number, title, legend in parsed_legends:
        twc, lwc = len(words(title)), len(words(legend))
        add(rows, f"JTM-FIG{number}-TITLE", "figures", "PASS" if twc <= 15 else "FAIL",
            "Figure title must contain no more than 15 words.", f"Figure {number}: {twc} title words.",
            "None." if twc <= 15 else "Shorten the figure title without changing its claim.")
        add(rows, f"JTM-FIG{number}-LEGEND", "figures", "PASS" if lwc <= 300 else "FAIL",
            "Figure legend must contain no more than 300 words.", f"Figure {number}: {lwc} legend words.",
            "None." if lwc <= 300 else "Move procedural/provenance detail to Methods or supplement and keep the scientific legend within 300 words.")
        pdf = FIGURE_OVERRIDES.get(number, FIGURE_DIR / f"Figure_{number}_175mm.pdf")
        if pdf.exists():
            width, height = pdf_size_mm(pdf)
            size_mb = pdf.stat().st_size / 1024 / 1024
            status = "PASS" if abs(width - 170.0) <= 0.5 and height <= 225 and size_mb < 10 else "FAIL"
            add(rows, f"JTM-FIG{number}-FILE", "figures", status,
                "Full-width figure: 170 mm wide, at most 225 mm high including legend, under 10 MB.",
                f"Figure {number}: {width:.1f} × {height:.1f} mm; {size_mb:.2f} MB.",
                "Re-export on a 170-mm canvas at legible final-size type; retain registered plot grammar and palettes." if status == "FAIL" else "None.")
        else:
            add(rows, f"JTM-FIG{number}-FILE", "figures", "FAIL",
                "Each multi-panel figure must be submitted as one composite file.", f"Missing {pdf.name}.",
                "Create the composite figure file.")

    counts = {status: sum(row["status"] == status for row in rows) for status in ["PASS", "FAIL"]}
    release = "NOT_READY_FOR_JTM_SUBMISSION" if counts["FAIL"] else "FORMAT_READY_PENDING_AUTHOR_APPROVAL"
    payload = {
        "target_journal": "Journal of Translational Medicine",
        "audit_scope": "formal submission readiness; scientific competitiveness is adjudicated separately",
        "release_status": release,
        "counts": counts,
        "checks": rows,
    }

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "jtm_format_audit.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    columns = ["check_id", "category", "status", "requirement", "observed", "required_action"]
    with (OUT_DIR / "jtm_format_audit.tsv").open("w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(row[col].replace("\t", " ").replace("\n", " ") for col in columns) + "\n")
    summary = [
        "# JTM formal-readiness audit",
        "",
        f"- Release status: **{release}**",
        f"- PASS: **{counts['PASS']}**",
        f"- FAIL: **{counts['FAIL']}**",
        "- Scope: formal JTM submission requirements only; scientific/translational competitiveness is reviewed separately.",
        "",
        "## Failed checks",
        "",
    ]
    for row in rows:
        if row["status"] == "FAIL":
            summary.append(f"- **{row['check_id']}** ({row['category']}): {row['observed']} Action: {row['required_action']}")
    (OUT_DIR / "jtm_format_audit_summary.md").write_text("\n".join(summary) + "\n", encoding="utf-8")
    print(json.dumps({"release_status": release, **counts}, ensure_ascii=False))


if __name__ == "__main__":
    main()
