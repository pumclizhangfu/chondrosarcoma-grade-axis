#!/usr/bin/env python3
"""Wave34 scientific-content and six-figure consistency audit."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "wave34_submission_integrity"
MAIN = ROOT / "manuscript" / "main_manuscript_v1.md"
ABSTRACT = ROOT / "manuscript" / "bilingual_abstract_v1.md"
LEGENDS = ROOT / "manuscript" / "figure_legends_v1.md"
TABLES = ROOT / "manuscript" / "main_tables_v1.md"
SUPP_METHODS = ROOT / "manuscript" / "supplementary_methods_v1.md"
SUPP_TABLES = ROOT / "manuscript" / "supplementary_tables_v1.md"
FIGURES = ROOT / "results" / "wave34_six_figure_release" / "wave34_main_figure_manifest.tsv"

TITLE = "A proliferation-dominant grade-associated program in conventional central chondrosarcoma shows limited cross-cohort transportability"


def words(text: str) -> int:
    return len(re.findall(r"[A-Za-z0-9]+(?:[–—-][A-Za-z0-9]+)*", text))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(rows: list[dict], check: str, status: str, observed: str, expected: str) -> None:
    rows.append({"check": check, "status": status, "observed": observed, "expected": expected})


def parse_legends(text: str) -> list[tuple[int, str, str]]:
    matches = list(re.finditer(r"(?m)^## Figure (\d+)\. (.+)$", text))
    output = []
    for index, match in enumerate(matches):
        end = matches[index + 1].start() if index + 1 < len(matches) else text.find("\n## Assembly rule", match.end())
        if end < 0:
            end = len(text)
        output.append((int(match.group(1)), match.group(2).strip(), text[match.end():end].strip()))
    return output


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    paths = [MAIN, ABSTRACT, LEGENDS, TABLES, SUPP_METHODS, SUPP_TABLES, FIGURES]
    texts = {path.name: path.read_text() for path in paths if path.suffix == ".md"}
    manuscript = texts[MAIN.name]
    rows: list[dict] = []

    add(rows, "required manuscript files", "PASS" if all(path.exists() for path in paths) else "FAIL",
        f"{sum(path.exists() for path in paths)}/{len(paths)} present", f"{len(paths)}/{len(paths)} present")
    add(rows, "main title", "PASS" if manuscript.startswith(f"# {TITLE}\n") else "FAIL",
        manuscript.splitlines()[0], f"# {TITLE}")
    for path in (SUPP_METHODS, SUPP_TABLES):
        add(rows, f"companion title: {path.name}", "PASS" if TITLE in path.read_text() else "FAIL",
            "matched" if TITLE in path.read_text() else "not matched", "matched")

    abstract_match = re.search(r"(?ms)^## Abstract\s*$\n(.*?)(?=^## )", manuscript)
    abstract = abstract_match.group(1) if abstract_match else ""
    headings = re.findall(r"\*\*(Background|Objective|Methods|Results|Conclusions):\*\*", abstract)
    abstract_body = re.split(r"\*\*Keywords:\*\*", abstract)[0]
    abstract_body = re.sub(r"\*\*[^*]+:\*\*", "", abstract_body)
    add(rows, "JTM abstract headings", "PASS" if headings == ["Background", "Methods", "Results", "Conclusions"] else "FAIL",
        ",".join(headings), "Background,Methods,Results,Conclusions")
    add(rows, "JTM abstract word count", "PASS" if words(abstract_body) <= 350 else "FAIL",
        str(words(abstract_body)), "<=350")
    keyword_match = re.search(r"\*\*Keywords:\*\*\s*(.+)", abstract)
    keyword_count = len(keyword_match.group(1).split(";")) if keyword_match else 0
    add(rows, "JTM keyword count", "PASS" if 3 <= keyword_count <= 10 else "FAIL", str(keyword_count), "3-10")

    sections = re.findall(r"(?m)^## (.+)$", manuscript)
    required_sections = ["Background", "Methods", "Results", "Discussion", "Conclusions", "Declarations", "References"]
    add(rows, "JTM section structure", "PASS" if all(item in sections for item in required_sections) else "FAIL",
        ", ".join(sections), ", ".join(required_sections))
    declaration_block = manuscript.split("## Declarations", 1)[1].split("## References", 1)[0]
    declaration_heads = re.findall(r"(?m)^### (.+)$", declaration_block)
    required_declarations = ["Ethics approval and consent to participate", "Consent for publication",
                             "Availability of data and materials", "Competing interests", "Funding",
                             "Authors' contributions", "Acknowledgements"]
    add(rows, "JTM declaration headings", "PASS" if all(item in declaration_heads for item in required_declarations) else "FAIL",
        ", ".join(declaration_heads), ", ".join(required_declarations))

    legends = parse_legends(texts[LEGENDS.name])
    add(rows, "six main legends", "PASS" if [item[0] for item in legends] == list(range(1, 7)) else "FAIL",
        str([item[0] for item in legends]), "[1, 2, 3, 4, 5, 6]")
    for number, title, legend in legends:
        add(rows, f"Figure {number} title length", "PASS" if words(title) <= 15 else "FAIL", str(words(title)), "<=15 words")
        add(rows, f"Figure {number} legend length", "PASS" if words(legend) <= 300 else "FAIL", str(words(legend)), "<=300 words")

    figure_manifest = pd.read_csv(FIGURES, sep="\t")
    figure_ok = len(figure_manifest) == 6 and figure_manifest["overall"].eq("PASS").all() and int(figure_manifest["panels"].sum()) == 32
    add(rows, "six-figure technical release", "PASS" if figure_ok else "FAIL",
        f"figures={len(figure_manifest)}; panels={figure_manifest['panels'].sum()}; pass={figure_manifest['overall'].eq('PASS').sum()}",
        "figures=6; panels=32; pass=6")

    current_documents = "\n".join(texts.values())
    stale_patterns = ["Figure 7", "seven main figures", "seven figures", "Wave 32", "Cross-scale public-data analysis identifies"]
    stale_found = [pattern for pattern in stale_patterns if pattern in current_documents]
    add(rows, "no stale Wave32/seven-figure language", "PASS" if not stale_found else "FAIL",
        ", ".join(stale_found) if stale_found else "none", "none")

    contracts = [
        ("external AUROC", "0.6954", [MAIN, LEGENDS, TABLES]),
        ("external sensitivity", "0.2778", [MAIN, LEGENDS, TABLES]),
        ("bulk attenuation lower", "63.0%", [MAIN, LEGENDS, TABLES]),
        ("bulk attenuation upper", "65.5%", [MAIN, LEGENDS, TABLES]),
        ("model30 state attenuation", "87.4%", [MAIN, LEGENDS, TABLES, SUPP_TABLES]),
        ("core12 state attenuation", "96.1%", [MAIN, LEGENDS, TABLES, SUPP_TABLES]),
        ("model30 draw attenuation", "87.7%", [MAIN, LEGENDS, TABLES, SUPP_TABLES]),
        ("core12 draw attenuation", "96.3%", [MAIN, LEGENDS, TABLES, SUPP_TABLES]),
        ("GeoMx gene count", "120-gene", [MAIN, LEGENDS, SUPP_TABLES]),
        ("GeoMx median", "−0.735", [MAIN, LEGENDS, TABLES, SUPP_TABLES]),
        ("real perturbation", "0/7", [MAIN, LEGENDS, TABLES]),
        ("activity closure", "0/4", [MAIN, LEGENDS, TABLES]),
    ]
    for name, token, files in contracts:
        missing = [path.name for path in files if token not in path.read_text()]
        add(rows, f"contract: {name}", "PASS" if not missing else "FAIL",
            "all required files" if not missing else "missing in " + ",".join(missing), token)

    replay_files = [
        ROOT / "results/wave34_geomx_proliferation/wave34_geomx_independent_replay_audit.tsv",
        ROOT / "results/wave34_state_decomposition/wave34_state_independent_replay_audit.tsv",
    ]
    replay_pass = []
    for path in replay_files:
        frame = pd.read_csv(path, sep="\t")
        replay_pass.append((path.name, int(frame["status"].eq("PASS").sum()), len(frame), bool(frame["status"].eq("PASS").all())))
    add(rows, "Wave34 independent replays", "PASS" if all(item[3] for item in replay_pass) else "FAIL",
        "; ".join(f"{name}:{passed}/{total}" for name, passed, total, _ in replay_pass), "14/14; 24/24")

    copy_pairs = [
        ("results/wave34_state_decomposition/wave34_state_patient_counts.tsv", "manuscript/Supplementary_Table_S12A_Wave34_state_patient_counts.tsv"),
        ("results/wave34_state_decomposition/wave34_state_grade_effects.tsv", "manuscript/Supplementary_Table_S12B_Wave34_state_grade_effects.tsv"),
        ("results/wave34_state_decomposition/wave34_state_decision_metrics.tsv", "manuscript/Supplementary_Table_S12C_Wave34_state_decision_metrics.tsv"),
        ("results/wave34_geomx_proliferation/wave34_geomx_gene_coverage.tsv", "manuscript/Supplementary_Table_S13A_Wave34_GeoMx_coverage.tsv"),
        ("results/wave34_geomx_proliferation/wave34_geomx_case_effects.tsv", "manuscript/Supplementary_Table_S13B_Wave34_GeoMx_case_effects.tsv"),
        ("results/wave34_geomx_proliferation/wave34_geomx_gate_summary.tsv", "manuscript/Supplementary_Table_S13C_Wave34_GeoMx_gate_summary.tsv"),
    ]
    copy_ok = all(sha256(ROOT / source) == sha256(ROOT / target) for source, target in copy_pairs)
    add(rows, "supplementary source-table identity", "PASS" if copy_ok else "FAIL",
        f"{sum(sha256(ROOT / source) == sha256(ROOT / target) for source, target in copy_pairs)}/{len(copy_pairs)} identical",
        f"{len(copy_pairs)}/{len(copy_pairs)} identical")

    hra = ROOT / "results/wave34_hra009334_audit/hra009334_gate_decision.tsv"
    hra_text = hra.read_text() if hra.exists() else ""
    add(rows, "HRA009334 conditional path", "PASS" if "STOP_HISTOLOGY_MISMATCH" in hra_text else "FAIL",
        "STOP_HISTOLOGY_MISMATCH" if "STOP_HISTOLOGY_MISMATCH" in hra_text else "missing", "STOP_HISTOLOGY_MISMATCH")

    reference_numbers = [int(item) for item in re.findall(r"(?m)^(\d+)\. ", manuscript.split("\n## References\n", 1)[1])]
    citation_numbers = [int(item) for item in re.findall(r"\[(\d+)\]<!--ref:", manuscript.split("\n## References\n", 1)[0])]
    first_appearance = []
    for number in citation_numbers:
        if number not in first_appearance:
            first_appearance.append(number)
    reference_ok = (
        reference_numbers == list(range(1, len(reference_numbers) + 1))
        and set(citation_numbers).issubset(set(reference_numbers))
        and first_appearance == list(range(1, len(first_appearance) + 1))
    )
    add(rows, "Vancouver order, numbering and citation targets", "PASS" if reference_ok else "FAIL",
        f"references=1-{len(reference_numbers)}; citations={len(citation_numbers)}; first-appearance sequential={first_appearance == list(range(1, len(first_appearance) + 1))}",
        "continuous references; sequential first appearance; all citation targets valid")

    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "wave34_manuscript_consistency_audit.tsv", sep="\t", index=False)
    scientific_pass = bool(audit["status"].eq("PASS").all())
    placeholders = re.findall(r"\[[A-Z][A-Z0-9 _/.,:-]+(?:TO BE COMPLETED|REQUIRED)?[^\]]*\]", manuscript)
    release = "SCIENTIFIC_CONTENT_COMPLETE_PENDING_ADMINISTRATIVE_FIELDS" if scientific_pass else "SCIENTIFIC_CONTENT_AUDIT_FAILED"
    payload = {
        "release_status": release,
        "checks_passed": int(audit["status"].eq("PASS").sum()),
        "checks_total": len(audit),
        "administrative_placeholders_detected": len(placeholders),
        "administrative_placeholder_policy": "Allowed by user for authors and funding; repository/ethics/journal-upload fields still require completion.",
    }
    (OUT / "wave34_release_summary.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    (OUT / "wave34_release_status.txt").write_text(release + "\n")
    print(audit[["check", "status"]].to_string(index=False))
    print(json.dumps(payload, ensure_ascii=False))
    if not scientific_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
