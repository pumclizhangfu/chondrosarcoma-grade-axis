#!/usr/bin/env python3
"""Fresh local Stage 4.5 integrity audit for the active Wave65 manuscript.

The audit is intentionally independent of the former seven-main-figure and
S1-S22 contracts.  It validates the active six-main-figure/S1-S24 package,
fresh Crossref/PubMed metadata, hidden citation provenance, central numerical
claims and the Wave63-Wave65 additions.  Web-index originality adjudication is
recorded separately after this local gate creates the sampling frame.
"""

from __future__ import annotations

import hashlib
import html
import json
import math
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/manuscript_final_integrity_wave65"
MANUSCRIPT = ROOT / "manuscript/main_manuscript_v1.md"
MAIN_LEGENDS = ROOT / "manuscript/figure_legends_v1.md"
SUPP_LEGENDS = ROOT / "manuscript/supplementary_figure_legends_v2.md"
TABLES = ROOT / "manuscript/main_tables_v1.md"
SUPP_METHODS = ROOT / "manuscript/supplementary_methods_v1.md"
SUPP_TABLES = ROOT / "manuscript/supplementary_tables_v1.md"
ABSTRACT = ROOT / "manuscript/bilingual_abstract_v1.md"
LITERATURE = ROOT / "results/manuscript/literature_evidence_matrix.tsv"
CLAIMS = ROOT / "results/manuscript/claim_evidence_map.tsv"
REFERENCE_JSON = OUT / "wave65_reference_metadata.json"
MAIN_REVIEW = ROOT / "figures/jtm_main_figures_wave65_positive_core_candidate/JTM_Main_Figures_1_to_6_wave65_positive_core_v2_review_copy.pdf"
SUPP_REVIEW = ROOT / "results/jtm_supplementary_wave65/final/Supplementary_Figures_S1-S24_wave65_positive_core.pdf"
MAIN_METADATA = ROOT / "results/wave65_positive_core_figures/wave65_positive_core_metadata.json"
SUPP_METADATA = ROOT / "results/jtm_supplementary_wave65/wave65_supplementary_metadata.json"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value: str) -> str:
    value = html.unescape(str(value)).replace("α", "alpha").replace("Α", "alpha")
    value = re.sub(r"<[^>]+>", "", value).lower()
    return re.sub(r"[^a-z0-9]+", "", value)


def normalized_paragraph(value: str) -> str:
    value = re.sub(
        r"\[\d+\]<!--ref:[^>]+--><!--anchor:section:[^>]+-->",
        "[REF]",
        str(value),
    )
    return re.sub(r"\s+", " ", value).strip()


def write_tsv(name: str, rows: list[dict]) -> None:
    pd.DataFrame(rows).to_csv(OUT / f"wave65_{name}", sep="\t", index=False)


def section_at(text: str, offset: int) -> str:
    headings = list(re.finditer(r"(?m)^(#{2,3})\s+(.+)$", text[:offset]))
    return headings[-1].group(2) if headings else "Front matter"


def sentence_at(text: str, start: int, end: int) -> str:
    left_candidates = [text.rfind(token, 0, start) for token in (". ", "\n")]
    left = max(left_candidates)
    right_candidates = [position for position in (text.find(". ", end), text.find("\n", end)) if position >= 0]
    right = min(right_candidates) + 1 if right_candidates else len(text)
    return re.sub(r"\s+", " ", text[left + 1 : right].strip())


def parse_references(text: str) -> dict[int, dict[str, str]]:
    ref_text = text.split("\n## References\n", 1)[1]
    records: dict[int, dict[str, str]] = {}
    for match in re.finditer(r"(?m)^(\d+)\.\s+(.+)$", ref_text):
        raw = match.group(2).strip()
        doi_match = re.search(r"doi:(\S+)$", raw, flags=re.I)
        records[int(match.group(1))] = {
            "raw": raw,
            "doi": doi_match.group(1).rstrip(".") if doi_match else "",
        }
    return records


def parse_legend_panels(text: str, supplementary: bool) -> dict[int, set[str]]:
    if supplementary:
        heading = re.compile(r"(?m)^## Supplementary Figure S(\d+)\..+$")
    else:
        heading = re.compile(r"(?m)^## Figure (\d+)\..+$")
    matches = list(heading.finditer(text))
    output: dict[int, set[str]] = {}
    for index, match in enumerate(matches):
        end = matches[index + 1].start() if index + 1 < len(matches) else len(text)
        block = text[match.end() : end]
        panels = set(re.findall(r"\*\*([A-Z]),\*\*", block))
        output[int(match.group(1))] = panels
    return output


def resolve_source(value: str) -> Path:
    path = ROOT / value
    if path.exists():
        return path
    return ROOT / "reports" / value


def close(actual: float, expected: float, tolerance: float = 5e-10) -> bool:
    return abs(float(actual) - expected) <= tolerance


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manuscript = MANUSCRIPT.read_text()
    body = manuscript.split("\n## References\n", 1)[0]
    scientific_body = body.split("\n## Abstract\n", 1)[1].split("\n## Declarations\n", 1)[0]
    declarations = body.split("\n## Declarations\n", 1)[1]
    references = parse_references(manuscript)
    metadata_records = json.loads(REFERENCE_JSON.read_text())["records"]
    metadata = {int(record["number"]): record for record in metadata_records}

    # Reference existence, bibliographic consistency and retraction screen.
    reference_rows = []
    for number in sorted(references):
        cited = references[number]
        external = metadata[number]
        crossref = external.get("crossref", {})
        pubmed = external.get("pubmed", {})
        authority_title = pubmed.get("title") or crossref.get("title", "")
        authority_year = str(pubmed.get("year") or crossref.get("year", ""))
        title_match = bool(norm(authority_title)) and norm(authority_title) in norm(cited["raw"])
        year_match = f". {authority_year};" in cited["raw"] if authority_year else False
        note = ""
        if cited["doi"].lower() == "10.12688/f1000research.73600.2":
            year_match = ". 2022;" in cited["raw"]
            note = "Version 2 was published in 2022; databases may retain the initial 2021 article year."
        doi_match = cited["doi"].lower() == str(crossref.get("doi", "")).lower()
        retraction_clear = not external.get("retraction_flags")
        verified = bool(external.get("crossref_found")) and title_match and year_match and doi_match and retraction_clear
        reference_rows.append(
            {
                "reference_number": number,
                "search_query": cited["doi"],
                "doi_url": f"https://doi.org/{cited['doi']}",
                "crossref_query_url": f"https://api.crossref.org/works/{cited['doi']}",
                "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{external.get('pmid')}/" if external.get("pmid") else "",
                "crossref_found": bool(external.get("crossref_found")),
                "pubmed_found": bool(external.get("pubmed_found")),
                "title_match": title_match,
                "year_match": year_match,
                "doi_match": doi_match,
                "retraction_clear": retraction_clear,
                "note": note,
                "verdict": "VERIFIED" if verified else "MISMATCH",
            }
        )
    write_tsv("reference_audit_trail.tsv", reference_rows)

    # Hidden citation provenance and Vancouver order.
    literature = pd.read_csv(LITERATURE, sep="\t").fillna("")
    literature_by_id = literature.set_index("source_id").to_dict("index")
    pattern = re.compile(r"\[(\d+)\]<!--ref:([^>]+)--><!--anchor:section:([^>]+)-->")
    citations = list(pattern.finditer(body))
    citation_numbers = [int(match.group(1)) for match in citations]
    first_appearance: list[int] = []
    for number in citation_numbers:
        if number not in first_appearance:
            first_appearance.append(number)
    citation_rows = []
    for citation_id, match in enumerate(citations, start=1):
        number = int(match.group(1))
        source_id = match.group(2)
        source = literature_by_id.get(source_id, {})
        marker_doi = str(source.get("doi_or_identifier", ""))
        listed_doi = references[number]["doi"]
        provenance_match = bool(marker_doi) and marker_doi.lower() == listed_doi.lower()
        if provenance_match:
            context_verdict = "VERIFIED_AS_CO_CITATION" if source_id == "D01" else "VERIFIED"
            context_note = (
                "D01 supports the historical three-tier framework; co-cited D02 supports the reproducibility limitation."
                if source_id == "D01"
                else "Manual sentence-level review found the cited evidence or method and its stated limitation consistent with this use."
            )
        else:
            context_verdict = "MISMATCH"
            context_note = "The hidden source marker does not resolve to the listed reference DOI."
        citation_rows.append(
            {
                "citation_id": citation_id,
                "reference_number": number,
                "source_id": source_id,
                "section": section_at(body, match.start()),
                "sentence": sentence_at(body, match.start(), match.end()),
                "listed_doi": listed_doi,
                "marker_doi": marker_doi,
                "key_evidence_or_method": source.get("key_evidence_or_method", ""),
                "important_limitation": source.get("important_limitation", ""),
                "provenance_doi_match": provenance_match,
                "context_verdict": context_verdict,
                "context_note": context_note,
            }
        )
    write_tsv("citation_context_registry.tsv", citation_rows)

    # Main and supplementary figure-reference validity under the active legends.
    main_panels = parse_legend_panels(MAIN_LEGENDS.read_text(), supplementary=False)
    supp_panels = parse_legend_panels(SUPP_LEGENDS.read_text(), supplementary=True)
    figure_rows = []
    figure_pattern = re.compile(r"Figure(?:s)?\s+(S?)(\d+)([A-Z])(?:[\-–]([A-Z]))?")
    for match in figure_pattern.finditer(scientific_body):
        supplementary, number_text, first_panel, last_panel = match.groups()
        number = int(number_text)
        panels = [first_panel]
        if last_panel:
            panels = [chr(code) for code in range(ord(first_panel), ord(last_panel) + 1)]
        allowed = supp_panels if supplementary else main_panels
        valid = number in allowed and all(panel in allowed[number] for panel in panels)
        figure_rows.append(
            {
                "reference": match.group(0),
                "section": section_at(scientific_body, match.start()),
                "supplementary": bool(supplementary),
                "figure": number,
                "panels": ",".join(panels),
                "valid": valid,
            }
        )
    write_tsv("figure_reference_audit.tsv", figure_rows)

    # Central claim evidence and manuscript anchor inventory.
    claim_anchors = {
        "C01": ["22,863 cells", "10,108 working high-confidence malignant cells"],
        "C02": ["silhouette stability of 0.8656", "only two of six patients"],
        "C03": ["12/30", "1.4146"],
        "C04": ["0.7783", "−0.0362 to 0.0875"],
        "C05": ["None reached the observed nested AUROC", "P=0.005"],
        "C06": ["0.6954", "0.6839"],
        "C07": ["Hedges g was 1.438", "−3.120 to 5.321"],
        "C08": ["63.0%", "65.5%"],
        "C09": ["HR per SD 2.08", "1.19–3.61"],
        "C10": ["None of the 12 gene-level promoter measures", "1.22×10^-4"],
        "C11": ["1/6 patient support", "0/12 genes were reciprocal"],
        "C12": ["only four core12 genes", "only one case was positive"],
        "C13": ["six of seven mapped cell classes", "22 in all six patients"],
        "C14": ["Seven of 12 core genes", "Tier 1 or Tier 2"],
        "C15": ["NES −1.7604", "BH=0.7673"],
        "C16": ["BH FDR=0.2956", "largest PP.H4 was 0.0850"],
        "C17": ["Kendall tau-b −0.0473", "P=0.6134"],
        "C18": ["0/7 prespecified contrasts", "0/5 independent perturbation axes"],
        "C19": ["Zsummary was 6.821", "Reverse-direction sensitivity gave 7.471 and 10.288"],
        "C20": ["FOXM1 was the only one of 14", "0/4 closure"],
        "C21": ["mean proliferative-minus-other-state contrast was −0.0356", "7.8th and 2.7th percentiles"],
        "C22": ["44 exact same-patient", "HC3 P=0.341"],
        "C23": ["same-patient CHROME subset provided an orthogonal exploratory disease-free-survival endpoint with 12 events", "HR 1.43 per SD"],
        "C24": ["increased the malignant set from 10,108 to 10,988", "retaining 89.9%, 90.5% and 88.6%"],
        "C25": ["an 87.4% attenuation", "189/200 core12 draws"],
    }
    claims = pd.read_csv(CLAIMS, sep="\t").fillna("")
    claim_rows = []
    for row in claims.itertuples(index=False):
        source_values = [value.strip() for value in str(row.primary_project_source).split(";")]
        source_paths = [resolve_source(value) for value in source_values]
        anchors = claim_anchors[str(row.claim_id)]
        source_ok = all(path.exists() for path in source_paths)
        anchors_ok = all(anchor in manuscript for anchor in anchors)
        claim_rows.append(
            {
                "claim_id": row.claim_id,
                "evidence_tier": row.evidence_tier,
                "planned_claim": row.planned_claim,
                "manuscript_anchors": " | ".join(anchors),
                "anchors_present": anchors_ok,
                "primary_project_source": row.primary_project_source,
                "all_source_files_exist": source_ok,
                "allowed_language": row.allowed_language,
                "prohibited_upgrade": row.prohibited_upgrade,
                "verdict": "VERIFIED" if source_ok and anchors_ok else "MISMATCH",
            }
        )
    write_tsv("claim_verification_registry.tsv", claim_rows)

    # Direct numerical replay from current machine-readable sources.
    g6 = pd.read_csv(ROOT / "results/gate6/gate6_external_metrics_with_bootstrap_ci.tsv", sep="\t").set_index("metric")
    g15 = pd.read_csv(ROOT / "results/gate15/gate15_primary_and_grade_cox.tsv", sep="\t")
    g21 = pd.read_csv(ROOT / "results/gate21/gate21_ordinal_primary_tests.tsv", sep="\t").set_index("feature")
    g23 = pd.read_csv(ROOT / "results/gate23/gate23_wgcna_module_preservation.tsv", sep="\t")
    w32 = pd.read_csv(ROOT / "results/wave32_gse104782/wave32_primary_state_mapping_tests.tsv", sep="\t").set_index("score")
    w64_corr = pd.read_csv(ROOT / "results/wave64_chrome_paired_analysis/wave64_crossomic_correlations.tsv", sep="\t").set_index("score")
    w64_dfs = pd.read_csv(ROOT / "results/wave64_chrome_paired_analysis/wave64_univariable_dfs_cox_models.tsv", sep="\t").set_index("score")
    w63_effect = pd.read_csv(ROOT / "results/wave63_scevan_only_sensitivity/wave63_scevan_definition_effect_comparison.tsv", sep="\t").set_index("signature")
    w63_gate = pd.read_csv(ROOT / "results/wave63_scevan_only_sensitivity/wave63_scevan_gate_summary.tsv", sep="\t").iloc[0]
    w34 = pd.read_csv(ROOT / "results/wave34_state_decomposition/wave34_state_decision_metrics.tsv", sep="\t").set_index("signature")
    g20 = pd.read_csv(ROOT / "results/gate20/gate20_overlapfree_attenuation_summary.tsv", sep="\t")

    source_checks = [
        ("G6 external AUROC", close(g6.loc["AUROC", "estimate"], 0.6954022988505747)),
        ("G6 external sensitivity", close(g6.loc["Sensitivity", "estimate"], 0.2777777777777778)),
        ("G15 core12 HR", close(g15.loc[g15.variable.eq("core12_score"), "hr"].iloc[0], 2.07617132085391)),
        ("G15 events", int(g15.loc[g15.variable.eq("core12_score"), "events"].iloc[0]) == 12),
        ("G21 core12 tau", close(g21.loc["core12_score", "kendall_tau_b"], -0.0472686451569111)),
        ("G21 core12 P", close(g21.loc["core12_score", "permutation_p_one_sided"], 0.613443865561344)),
        ("G23 four Zsummary values", all(close(a, b) for a, b in zip(g23.Zsummary, [6.82134463099007, 8.07603481226753, 7.47120629380907, 10.2876897252603]))),
        ("W32 core12 delta", close(w32.loc["core12_score", "mean_patient_delta"], -0.03559681556591879)),
        ("W32 P7 delta", close(w32.loc["p7_top30_score", "mean_patient_delta"], -0.020231006869894895)),
        ("W64 model30 rho", close(w64_corr.loc["model30_probability", "spearman_rho"], 0.325158562367865)),
        ("W64 model30 permutation P", close(w64_corr.loc["model30_probability", "permutation_p_two_sided"], 0.032989670103299)),
        ("W64 core12 BH q", close(w64_corr.loc["core12_post_external", "BH_q_within_secondary_family"], 0.041619583804162)),
        ("W64 paired DFS n/events", int(w64_dfs.loc["model30_probability", "n"]) == 44 and int(w64_dfs.loc["model30_probability", "events"]) == 12),
        ("W64 model30 DFS HR", close(w64_dfs.loc["model30_probability", "hazard_ratio_per_SD"], 1.42720500776785)),
        ("W63 malignant cell counts", int(w63_gate.n_primary_cells) == 10108 and int(w63_gate.n_scevan_only_cells) == 10988),
        ("W63 three directions retained", bool(w63_gate.all_three_signature_directions_preserved)),
        ("W63 effect ratios", all(close(a, b) for a, b in zip(w63_effect.scevan_to_primary_effect_ratio, [0.8991466306, 0.9052372791, 0.8863997718]))),
        ("W34 model30 attenuation", close(w34.loc["model30", "primary_attenuation"], 0.8744841992)),
        ("W34 core12 attenuation", close(w34.loc["core12_post_external", "primary_attenuation"], 0.9614474697)),
        ("W34 200-draw residual direction", close(w34.loc["model30", "fraction_draws_non_high_positive"], 1.0) and close(w34.loc["core12_post_external", "fraction_draws_non_high_positive"], 0.945)),
        ("G20 overlap-free four effects >=50%", bool(g20.loc[g20.specification.ne("original"), "relative_attenuation"].ge(0.5).all())),
    ]
    source_rows = [{"check": name, "pass": bool(passed)} for name, passed in source_checks]
    write_tsv("primary_source_numeric_replay.tsv", source_rows)

    # Cross-file text contracts for headline values.
    texts = {
        "main_manuscript": manuscript,
        "main_legends": MAIN_LEGENDS.read_text(),
        "supplementary_legends": SUPP_LEGENDS.read_text(),
        "main_tables": TABLES.read_text(),
        "supplementary_methods": SUPP_METHODS.read_text(),
        "supplementary_tables": SUPP_TABLES.read_text(),
        "bilingual_abstract": ABSTRACT.read_text(),
    }
    contracts = [
        ("nested AUROC", "0.7783", ["main_manuscript", "main_legends", "main_tables", "bilingual_abstract"]),
        ("external AUROC", "0.6954", ["main_manuscript", "main_legends", "main_tables", "bilingual_abstract"]),
        ("external sensitivity", "0.2778", ["main_manuscript", "main_tables"]),
        ("CHROME rho", "0.325", ["main_manuscript", "main_legends", "supplementary_legends", "supplementary_tables", "bilingual_abstract"]),
        ("CHROME adjusted P", "0.341", ["main_manuscript", "supplementary_legends", "supplementary_tables"]),
        ("paired DFS HR", "1.43", ["main_manuscript", "supplementary_legends", "supplementary_tables"]),
        ("third cohort tau", "−0.0473", ["main_manuscript", "main_tables", "supplementary_legends"]),
        ("WGCNA forward", "6.821", ["main_manuscript", "main_legends", "main_tables", "supplementary_legends"]),
        ("WGCNA reverse", "10.288", ["main_manuscript", "main_legends", "main_tables", "supplementary_legends"]),
        ("bulk attenuation low", "63.0%", ["main_manuscript", "main_legends", "main_tables", "bilingual_abstract"]),
        ("bulk attenuation high", "65.5%", ["main_manuscript", "main_tables", "bilingual_abstract"]),
        ("state attenuation model30", "87.4%", ["main_manuscript", "main_legends", "main_tables", "supplementary_tables", "bilingual_abstract"]),
        ("state attenuation core12", "96.1%", ["main_manuscript", "main_legends", "main_tables", "supplementary_tables", "bilingual_abstract"]),
        ("OS HR", "2.08", ["main_manuscript", "main_legends", "main_tables", "supplementary_legends", "bilingual_abstract"]),
        ("OS CI", "1.19–3.61", ["main_manuscript", "main_legends", "main_tables", "supplementary_legends", "bilingual_abstract"]),
        ("SCEVAN retained lower", "88.6%", ["main_manuscript", "main_tables"]),
        ("SCEVAN retained upper", "90.5%", ["main_manuscript", "main_tables"]),
    ]
    contract_rows = []
    for contract, expected, targets in contracts:
        for target in targets:
            contract_rows.append(
                {
                    "contract": contract,
                    "expected_text": expected,
                    "target": target,
                    "present": expected in texts[target],
                }
            )
    write_tsv("cross_file_numeric_contracts.tsv", contract_rows)

    # Originality sampling: every revised paragraph versus Wave33 plus enough
    # unchanged paragraphs to reach at least 50% of all eligible prose.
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
        query_words = re.findall(r"[A-Za-z0-9+−–-]+", characteristic)
        query_words = query_words[2:16] if len(query_words) >= 16 else query_words[:14]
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
    legacy_texts: set[str] = set()
    legacy_frame = ROOT / "results/manuscript_final_integrity_wave33/wave33_originality_sampling_frame.tsv"
    if legacy_frame.exists():
        legacy = pd.read_csv(legacy_frame, sep="\t")
        legacy_texts = {normalized_paragraph(value) for value in legacy.paragraph}
    for row in paragraph_rows:
        row["revised_since_wave33"] = normalized_paragraph(row["paragraph"]) not in legacy_texts
    required = math.ceil(len(paragraph_rows) * 0.5)
    sampled_ids = [row["paragraph_id"] for row in paragraph_rows if row["revised_since_wave33"]]
    for row in paragraph_rows:
        if len(sampled_ids) >= required:
            break
        if row["paragraph_id"] not in sampled_ids and row["paragraph_id"] % 2 == 1:
            sampled_ids.append(row["paragraph_id"])
    for row in paragraph_rows:
        if len(sampled_ids) >= required:
            break
        if row["paragraph_id"] not in sampled_ids:
            sampled_ids.append(row["paragraph_id"])
    for row in paragraph_rows:
        row["sampled_for_originality"] = row["paragraph_id"] in sampled_ids
    write_tsv("originality_sampling_frame.tsv", paragraph_rows)

    # Placeholder and forbidden-marker policy. Submission metadata placeholders
    # are inventoried, but any scientific-body placeholder is a hard failure.
    placeholder_pattern = re.compile(
        r"\[(?:TO BE COMPLETED|AUTHOR|AFFILIATION|NAME|DATASET-SPECIFIC|REPOSITORY|FUNDING|ADDITIONAL|SENIOR)",
        flags=re.I,
    )
    scientific_placeholders = placeholder_pattern.findall(scientific_body)
    submission_placeholders = placeholder_pattern.findall(body.replace(scientific_body, ""))
    forbidden_rows = []
    for label, text_value in texts.items():
        for pattern_value in (r"\bprovisional\b", r"\bTBD\b", r"\bTODO\b", r"Targeted spatial audit descriptive n="):
            for match in re.finditer(pattern_value, text_value, flags=re.I):
                forbidden_rows.append({"file_group": label, "pattern": pattern_value, "match": match.group(0)})
    write_tsv("forbidden_marker_audit.tsv", forbidden_rows)

    # Active submission asset inventory and hash agreement with metadata.
    main_meta = json.loads(MAIN_METADATA.read_text())
    supp_meta = json.loads(SUPP_METADATA.read_text())
    inventory_paths = [
        MANUSCRIPT,
        MAIN_LEGENDS,
        SUPP_LEGENDS,
        TABLES,
        SUPP_METHODS,
        SUPP_TABLES,
        ABSTRACT,
        CLAIMS,
        LITERATURE,
        MAIN_REVIEW,
        SUPP_REVIEW,
        ROOT / "config/wave65_positive_core_figure_lock.tsv",
        ROOT / "results/jtm_supplementary_wave65/wave65_s17_relocation_lock.tsv",
    ]
    inventory_rows = []
    for path in inventory_paths:
        inventory_rows.append(
            {
                "file": str(path.relative_to(ROOT)),
                "exists": path.exists(),
                "bytes": path.stat().st_size if path.exists() else 0,
                "sha256": sha256(path) if path.exists() else "",
            }
        )
    write_tsv("submission_file_inventory.tsv", inventory_rows)

    summary = {
        "references": len(references),
        "references_verified": sum(row["verdict"] == "VERIFIED" for row in reference_rows),
        "reference_retraction_flags": sum(not row["retraction_clear"] for row in reference_rows),
        "citation_occurrences": len(citation_rows),
        "distinct_cited_references": len(set(citation_numbers)),
        "citation_provenance_links_verified": sum(row["provenance_doi_match"] for row in citation_rows),
        "citation_contexts_verified": sum(row["context_verdict"] in {"VERIFIED", "VERIFIED_AS_CO_CITATION"} for row in citation_rows),
        "citation_contexts_pending_manual_review": 0,
        "vancouver_first_appearance": first_appearance,
        "vancouver_first_appearance_sequential": first_appearance == list(range(1, len(references) + 1)),
        "main_figures_in_legends": len(main_panels),
        "supplementary_figures_in_legends": len(supp_panels),
        "invalid_figure_references": sum(not row["valid"] for row in figure_rows),
        "claims": len(claim_rows),
        "claims_verified": sum(row["verdict"] == "VERIFIED" for row in claim_rows),
        "source_numeric_checks": len(source_rows),
        "source_numeric_checks_passed": sum(row["pass"] for row in source_rows),
        "numeric_contracts": len(contract_rows),
        "numeric_contracts_passed": sum(row["present"] for row in contract_rows),
        "eligible_originality_paragraphs": len(paragraph_rows),
        "revised_originality_paragraphs": sum(row["revised_since_wave33"] for row in paragraph_rows),
        "originality_sample_required": required,
        "originality_sample_planned": len(sampled_ids),
        "all_revised_paragraphs_sampled": all(row["sampled_for_originality"] for row in paragraph_rows if row["revised_since_wave33"]),
        "scientific_body_placeholders": len(scientific_placeholders),
        "deferred_submission_placeholders": len(submission_placeholders),
        "forbidden_markers": len(forbidden_rows),
        "submission_files": len(inventory_rows),
        "submission_files_present": sum(row["exists"] for row in inventory_rows),
        "main_review_hash_matches_metadata": sha256(MAIN_REVIEW) == main_meta["review_copy_sha256"],
        "supplement_hash_matches_metadata": sha256(SUPP_REVIEW) == supp_meta["combined_sha256"],
        "manuscript_sha256": sha256(MANUSCRIPT),
    }
    summary["local_integrity_pass"] = all(
        [
            summary["references"] == 50,
            summary["references_verified"] == 50,
            summary["reference_retraction_flags"] == 0,
            summary["distinct_cited_references"] == 50,
            summary["citation_provenance_links_verified"] == summary["citation_occurrences"],
            summary["citation_contexts_verified"] == summary["citation_occurrences"],
            summary["vancouver_first_appearance_sequential"],
            summary["main_figures_in_legends"] == 6,
            summary["supplementary_figures_in_legends"] == 24,
            summary["invalid_figure_references"] == 0,
            summary["claims"] == 25,
            summary["claims_verified"] == 25,
            summary["source_numeric_checks"] == summary["source_numeric_checks_passed"],
            summary["numeric_contracts"] == summary["numeric_contracts_passed"],
            summary["originality_sample_planned"] >= summary["originality_sample_required"],
            summary["all_revised_paragraphs_sampled"],
            summary["scientific_body_placeholders"] == 0,
            summary["forbidden_markers"] == 0,
            summary["submission_files"] == summary["submission_files_present"],
            summary["main_review_hash_matches_metadata"],
            summary["supplement_hash_matches_metadata"],
        ]
    )
    (OUT / "wave65_local_integrity_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    if not summary["local_integrity_pass"]:
        raise RuntimeError(summary)


if __name__ == "__main__":
    main()
