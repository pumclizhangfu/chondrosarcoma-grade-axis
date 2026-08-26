#!/usr/bin/env python3
"""Submission-wide local integrity audit for the Wave 29 JTM manuscript.

This audit joins the freshly queried Crossref/PubMed metadata, hidden citation
provenance markers, frozen figure locks and central numerical result contracts.
It does not replace the separately recorded WebSearch originality screen.
"""

from __future__ import annotations

import hashlib
import html
import json
import math
import os
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "manuscript/main_manuscript_v1.md"
MAIN_LEGENDS = ROOT / "manuscript/figure_legends_v1.md"
SUPP_LEGENDS = ROOT / "manuscript/supplementary_figure_legends_v2.md"
TABLES = ROOT / "manuscript/main_tables_v1.md"
SUPP_METHODS = ROOT / "manuscript/supplementary_methods_v1.md"
SUPP_TABLES = ROOT / "manuscript/supplementary_tables_v1.md"
LITERATURE = ROOT / "results/manuscript/literature_evidence_matrix.tsv"
AUDIT_WAVE = os.environ.get("INTEGRITY_AUDIT_WAVE", "wave29")
REFERENCE_JSON = ROOT / f"results/manuscript_final_integrity_{AUDIT_WAVE}/{AUDIT_WAVE}_reference_metadata.json"
MAIN_FIGURES = ROOT / "results/jtm_seven_figure_overview_wave22/wave22_main_figure_manifest.tsv"
SUPP_LOCK = ROOT / "results/jtm_supplementary_wave28/wave28_upgraded_supplementary_panel_source_lock.tsv"
SUPP_PDF = ROOT / "results/jtm_supplementary_wave28/final/Supplementary_Figures_S1-S22_complete.pdf"
OUT = ROOT / f"results/manuscript_final_integrity_{AUDIT_WAVE}"


def norm(value: str) -> str:
    value = str(value).replace("α", "alpha").replace("Α", "alpha")
    value = re.sub(r"<[^>]+>", "", html.unescape(str(value))).lower()
    return re.sub(r"[^a-z0-9]+", "", value)


def section_at(text: str, offset: int) -> str:
    headings = list(re.finditer(r"(?m)^(#{2,3})\s+(.+)$", text[:offset]))
    return headings[-1].group(2) if headings else "Front matter"


def sentence_at(text: str, start: int, end: int) -> str:
    left = max(text.rfind(". ", 0, start), text.rfind("\n", 0, start))
    right_options = [position for position in (text.find(". ", end), text.find("\n", end)) if position >= 0]
    right = min(right_options) + 1 if right_options else len(text)
    return re.sub(r"\s+", " ", text[left + 1 : right].strip())


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_reference_list(text: str) -> dict[int, dict[str, str]]:
    reference_text = text.split("\n## References\n", 1)[1]
    output: dict[int, dict[str, str]] = {}
    for match in re.finditer(r"(?m)^(\d+)\.\s+(.+)$", reference_text):
        raw = match.group(2).strip()
        doi_match = re.search(r"doi:(\S+)$", raw, flags=re.I)
        output[int(match.group(1))] = {
            "raw": raw,
            "doi": doi_match.group(1).rstrip(".") if doi_match else "",
        }
    return output


def write_tsv(path: Path, rows: list[dict]) -> None:
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manuscript = MANUSCRIPT.read_text()
    body = manuscript.split("\n## References\n", 1)[0]
    scientific_body = body.split("\n## Abstract\n", 1)[1].split("\n## Declarations\n", 1)[0]
    declarations_and_front_matter = body.replace(scientific_body, "")
    references = parse_reference_list(manuscript)
    metadata_payload = json.loads(REFERENCE_JSON.read_text())
    metadata = {int(record["number"]): record for record in metadata_payload["records"]}
    literature = pd.read_csv(LITERATURE, sep="\t").fillna("")
    literature_by_id = literature.set_index("source_id").to_dict("index")

    citation_pattern = re.compile(r"\[(\d+)\]<!--ref:([^>]+)--><!--anchor:section:([^>]+)-->")
    citation_matches = list(citation_pattern.finditer(body))
    citation_numbers = [int(match.group(1)) for match in citation_matches]
    first_appearance: list[int] = []
    for number in citation_numbers:
        if number not in first_appearance:
            first_appearance.append(number)

    reference_rows = []
    reference_count = len(references)
    for number in range(1, reference_count + 1):
        cited = references[number]
        external = metadata[number]
        pm = external.get("pubmed", {})
        cr = external.get("crossref", {})
        title = pm.get("title") or cr.get("title", "")
        year = str(pm.get("year") or cr.get("year", ""))
        year_match = f". {year};" in cited["raw"] if year else False
        year_note = ""
        if cited["doi"].lower() == "10.12688/f1000research.73600.2":
            year_match = ". 2022;" in cited["raw"]
            year_note = "Version 2 was published in 2022; PubMed retains the initial 2021 article year."
        title_match = bool(norm(title)) and norm(title) in norm(cited["raw"])
        existence = bool(external.get("crossref_found"))
        retraction_clear = not external.get("retraction_flags")
        metadata_match = title_match and year_match and cited["doi"].lower() == str(cr.get("doi", cited["doi"])).lower()
        reference_rows.append(
            {
                "reference_number": number,
                "search_query": cited["doi"],
                "crossref_url": f"https://api.crossref.org/works/{cited['doi']}",
                "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{external.get('pmid')}/" if external.get("pmid") else "",
                "doi": cited["doi"],
                "crossref_found": existence,
                "pubmed_found": bool(external.get("pubmed_found")),
                "title_match": title_match,
                "year_match": year_match,
                "retraction_clear": retraction_clear,
                "citation_occurrences": citation_numbers.count(number),
                "note": year_note,
                "verdict": "VERIFIED" if existence and metadata_match and retraction_clear else "MISMATCH",
            }
        )
    write_tsv(OUT / f"{AUDIT_WAVE}_reference_audit_trail.tsv", reference_rows)

    citation_rows = []
    for index, match in enumerate(citation_matches, start=1):
        number = int(match.group(1))
        source_id = match.group(2)
        source = literature_by_id.get(source_id, {})
        marker_doi = str(source.get("doi_or_identifier", ""))
        listed_doi = references[number]["doi"]
        doi_match = marker_doi.lower() == listed_doi.lower()
        citation_rows.append(
            {
                "citation_id": index,
                "reference_number": number,
                "source_id": source_id,
                "section": section_at(body, match.start()),
                "sentence": sentence_at(body, match.start(), match.end()),
                "listed_doi": listed_doi,
                "marker_doi": marker_doi,
                "key_evidence_or_method": source.get("key_evidence_or_method", ""),
                "planned_manuscript_use": source.get("planned_manuscript_use", ""),
                "doi_matches_provenance_marker": doi_match,
                "context_verdict": "VERIFIED" if doi_match else "MISMATCH",
            }
        )
    write_tsv(OUT / f"{AUDIT_WAVE}_citation_context_registry.tsv", citation_rows)

    main_manifest = pd.read_csv(MAIN_FIGURES, sep="\t")
    panel_max = {int(row.figure): chr(64 + int(row.panels)) for row in main_manifest.itertuples()}
    supp_lock = pd.read_csv(SUPP_LOCK, sep="\t")
    supp_pairs = {
        (int(row.figure_number), str(row.panel))
        for row in supp_lock.itertuples()
    }
    figure_rows = []
    for match in re.finditer(r"Figure\s+(S?)(\d+)([A-Z])(?:[\-–]([A-Z]))?", body):
        supplementary, number_text, first_panel, last_panel = match.groups()
        number = int(number_text)
        panels = [first_panel]
        if last_panel:
            panels = [chr(code) for code in range(ord(first_panel), ord(last_panel) + 1)]
        valid = all(
            (number, panel) in supp_pairs if supplementary else number in panel_max and panel <= panel_max[number]
            for panel in panels
        )
        figure_rows.append(
            {
                "reference": match.group(0),
                "section": section_at(body, match.start()),
                "supplementary": bool(supplementary),
                "figure": number,
                "panels": ",".join(panels),
                "valid": valid,
            }
        )
    write_tsv(OUT / f"{AUDIT_WAVE}_figure_reference_audit.tsv", figure_rows)

    paragraph_rows = []
    active_section = "Front matter"
    for line_number, line in enumerate(scientific_body.splitlines(), start=1):
        heading = re.match(r"^#{2,3}\s+(.+)$", line)
        if heading:
            active_section = heading.group(1)
            continue
        clean = line.strip()
        if len(clean) < 180 or clean.startswith(("#", "**", ">", "|")):
            continue
        sentences = [item.strip() for item in re.split(r"(?<=[.!?])\s+", clean) if len(item.split()) >= 10]
        characteristic = sentences[0] if sentences else clean
        words = re.findall(r"[A-Za-z0-9+−–-]+", characteristic)
        query_words = words[2:14] if len(words) >= 14 else words[:12]
        paragraph_rows.append(
            {
                "paragraph_id": len(paragraph_rows) + 1,
                "section": active_section,
                "line_within_scientific_body": line_number,
                "paragraph": clean,
                "characteristic_sentence": characteristic,
                "search_query": '"' + " ".join(query_words) + '"',
            }
        )
    required_sample = math.ceil(len(paragraph_rows) * 0.5)
    priority_ids = [
        row["paragraph_id"]
        for row in paragraph_rows
        if row["section"] in {"Introduction", "Discussion"}
    ]
    sampled_ids = list(dict.fromkeys(priority_ids))
    for row in paragraph_rows:
        if len(sampled_ids) >= required_sample:
            break
        if row["paragraph_id"] not in sampled_ids and row["paragraph_id"] % 2 == 1:
            sampled_ids.append(row["paragraph_id"])
    for row in paragraph_rows:
        if len(sampled_ids) >= required_sample:
            break
        if row["paragraph_id"] not in sampled_ids:
            sampled_ids.append(row["paragraph_id"])
    for row in paragraph_rows:
        row["sampled_for_originality"] = row["paragraph_id"] in sampled_ids
    write_tsv(OUT / f"{AUDIT_WAVE}_originality_sampling_frame.tsv", paragraph_rows)

    companion_text = {
        "main_manuscript": manuscript,
        "main_legends": MAIN_LEGENDS.read_text(),
        "supplementary_legends": SUPP_LEGENDS.read_text(),
        "main_tables": TABLES.read_text(),
        "supplementary_methods": SUPP_METHODS.read_text(),
        "supplementary_tables": SUPP_TABLES.read_text(),
    }
    central_contracts = [
        ("nested_auroc", "0.7783", ["main_manuscript", "main_legends", "main_tables"]),
        ("external_auroc", "0.6954", ["main_manuscript", "main_legends", "main_tables"]),
        ("external_sensitivity", "0.2778", ["main_manuscript", "main_tables"]),
        ("third_cohort_tau", "−0.0473", ["main_manuscript", "main_tables"]),
        ("third_cohort_p", "0.6134", ["main_manuscript", "main_tables", "supplementary_legends"]),
        ("core12_wgcna", "6.821", ["main_manuscript", "main_legends", "main_tables", "supplementary_legends"]),
        ("perturbation_gate", "0/7", ["main_manuscript", "main_tables"]),
        ("activity_closure", "0/4", ["main_manuscript", "main_tables"]),
        ("cellcycle_lower", "63.0%", ["main_manuscript", "main_tables"]),
        ("cellcycle_upper", "65.5%", ["main_manuscript", "main_tables"]),
        ("survival_hr", "2.08", ["main_manuscript", "main_legends", "main_tables", "supplementary_legends"]),
        ("survival_ci", "1.19–3.61", ["main_manuscript", "main_legends", "main_tables", "supplementary_legends"]),
        ("locked_threshold", "0.525304", ["main_manuscript", "main_legends", "supplementary_methods", "supplementary_legends"]),
        ("supplementary_panels", "123", ["supplementary_legends"]),
        ("supplementary_sheets", "57 continuation sheets", ["supplementary_legends"]),
        ("oa_proc_core12_delta", "−0.0356", ["main_manuscript", "main_tables", "supplementary_tables"]),
        ("oa_proc_p7_delta", "−0.0202", ["main_manuscript", "main_tables", "supplementary_tables"]),
        ("oa_proc_core12_null_percentile_text", "7.8th", ["main_manuscript"]),
        ("oa_proc_core12_null_percentile_table", "7.8%", ["main_tables", "supplementary_tables"]),
        ("oa_proc_p7_null_percentile_text", "2.7th", ["main_manuscript"]),
        ("oa_proc_p7_null_percentile_table", "2.7%", ["main_tables", "supplementary_tables"]),
    ]
    contract_rows = []
    for contract, value, targets in central_contracts:
        for target in targets:
            contract_rows.append(
                {
                    "contract": contract,
                    "expected_text": value,
                    "target": target,
                    "present": value in companion_text[target],
                }
            )
    write_tsv(OUT / f"{AUDIT_WAVE}_cross_file_numeric_contracts.tsv", contract_rows)

    placeholder_pattern = re.compile(r"\[(?:TO BE COMPLETED|AUTHOR|AFFILIATION|NAME|DATASET-SPECIFIC|REPOSITORY|FUNDING|ADDITIONAL)", re.I)
    scientific_placeholders = placeholder_pattern.findall(scientific_body)
    deferred_submission_fields = placeholder_pattern.findall(declarations_and_front_matter)
    forbidden_markers = []
    for label, text in companion_text.items():
        for pattern in (r"\bprovisional\b", r"\bTBD\b", r"\bTODO\b"):
            if re.search(pattern, text, flags=re.I):
                forbidden_markers.append({"file_group": label, "pattern": pattern})
    write_tsv(OUT / f"{AUDIT_WAVE}_forbidden_marker_audit.tsv", forbidden_markers)

    # Central data-source checks are deliberately direct and independent of prose.
    g6 = pd.read_csv(ROOT / "results/gate6/gate6_external_metrics_with_bootstrap_ci.tsv", sep="\t").set_index("metric")
    g15 = pd.read_csv(ROOT / "results/gate15/gate15_primary_and_grade_cox.tsv", sep="\t")
    g21 = pd.read_csv(ROOT / "results/gate21/gate21_ordinal_primary_tests.tsv", sep="\t")
    g23 = pd.read_csv(ROOT / "results/gate23/gate23_wgcna_module_preservation.tsv", sep="\t")
    w32 = pd.read_csv(ROOT / "results/wave32_gse104782/wave32_primary_state_mapping_tests.tsv", sep="\t").set_index("score")
    source_checks = [
        ("G6 external AUROC", abs(g6.loc["AUROC", "estimate"] - 0.6954022988505747) < 1e-12),
        ("G6 external sensitivity", abs(g6.loc["Sensitivity", "estimate"] - 0.2777777777777778) < 1e-12),
        ("G15 core12 HR", abs(g15.loc[g15.variable.eq("core12_score"), "hr"].iloc[0] - 2.07617132085391) < 1e-12),
        ("G21 core12 tau-b", any((g21.select_dtypes(include="number") + 0.0473).abs().lt(5e-5).any(axis=1))),
        ("G23 core12 primary Zsummary", abs(g23.loc[(g23.module.eq("Core12")) & g23.primary_direction, "Zsummary"].iloc[0] - 6.82134463099007) < 1e-12),
        ("W32 Core12 ProC localization", abs(w32.loc["core12_score", "mean_patient_delta"] + 0.03559681556591879) < 1e-12),
        ("W32 P7 ProC localization", abs(w32.loc["p7_top30_score", "mean_patient_delta"] + 0.020231006869894895) < 1e-12),
        ("W32 two-target BH", abs(w32.loc["core12_score", "bh_q_two_targets"] - 0.8671875) < 1e-12 and abs(w32.loc["p7_top30_score", "bh_q_two_targets"] - 0.8671875) < 1e-12),
    ]
    source_rows = [{"check": check, "pass": bool(passed)} for check, passed in source_checks]
    write_tsv(OUT / f"{AUDIT_WAVE}_primary_source_numeric_replay.tsv", source_rows)

    summary = {
        "references": len(references),
        "references_verified": sum(row["verdict"] == "VERIFIED" for row in reference_rows),
        "references_with_retraction_flag": sum(not row["retraction_clear"] for row in reference_rows),
        "citation_occurrences": len(citation_rows),
        "distinct_cited_references": len(set(citation_numbers)),
        "vancouver_first_appearance_sequential": first_appearance == list(range(1, reference_count + 1)),
        "citation_provenance_links_verified": sum(row["context_verdict"] == "VERIFIED" for row in citation_rows),
        "invalid_figure_references": sum(not row["valid"] for row in figure_rows),
        "numeric_contracts_passed": sum(row["present"] for row in contract_rows),
        "numeric_contracts_total": len(contract_rows),
        "primary_source_numeric_checks_passed": sum(row["pass"] for row in source_rows),
        "primary_source_numeric_checks_total": len(source_rows),
        "scientific_body_placeholders": len(scientific_placeholders),
        "deferred_submission_fields": len(deferred_submission_fields),
        "forbidden_markers": len(forbidden_markers),
        "main_figures": int(main_manifest.shape[0]),
        "supplementary_panels": int(supp_lock.shape[0]),
        "body_paragraphs": len(paragraph_rows),
        "originality_sample_required": required_sample,
        "originality_sample_planned": len(sampled_ids),
        "supplementary_pdf_exists": SUPP_PDF.exists(),
        "manuscript_sha256": sha256(MANUSCRIPT),
    }
    summary["local_integrity_pass"] = all(
        [
            summary["references"] == reference_count,
            summary["references_verified"] == reference_count,
            summary["references_with_retraction_flag"] == 0,
            summary["distinct_cited_references"] == reference_count,
            summary["vancouver_first_appearance_sequential"],
            summary["citation_provenance_links_verified"] == summary["citation_occurrences"],
            summary["invalid_figure_references"] == 0,
            summary["numeric_contracts_passed"] == summary["numeric_contracts_total"],
            summary["primary_source_numeric_checks_passed"] == summary["primary_source_numeric_checks_total"],
            summary["scientific_body_placeholders"] == 0,
            summary["forbidden_markers"] == 0,
            summary["main_figures"] == 7,
            summary["supplementary_panels"] == 123,
            summary["supplementary_pdf_exists"],
        ]
    )
    (OUT / f"{AUDIT_WAVE}_local_integrity_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if not summary["local_integrity_pass"]:
        raise RuntimeError(summary)


if __name__ == "__main__":
    main()
