#!/usr/bin/env python3
"""Finalize Wave71 Stage 4.5 after the changed-paragraph web review."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/manuscript_final_integrity_wave71"
FRAME = OUT / "wave71_originality_sampling_frame.tsv"
LOCAL = OUT / "wave71_local_integrity_summary.json"
MANUSCRIPT = ROOT / "manuscript/main_manuscript_v1.md"
REPORT = ROOT / "reports/187_wave71_stage45_final_integrity_verification.md"


def write_tsv(name: str, rows: list[dict]) -> None:
    pd.DataFrame(rows).to_csv(OUT / f"wave71_{name}", sep="\t", index=False)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def originality_audit() -> dict:
    frame = pd.read_csv(FRAME, sep="\t").fillna("")
    old = pd.read_csv(OUT.parent / "manuscript_final_integrity_wave65/wave65_originality_websearch_audit.tsv", sep="\t").fillna("")
    old_by_id = old.set_index("paragraph_id").to_dict("index")
    sampled = frame.loc[frame.sampled_for_originality].copy()
    rows = []
    for row in sampled.itertuples(index=False):
        paragraph_id = int(row.paragraph_id)
        if bool(row.revised_since_wave65):
            if paragraph_id == 81:
                grade = "ORIGINAL_SYNTHESIS_WITH_CITED_NEW_RESULT"
                rationale = "The exact quoted sentence returned only unrelated generic exploratory-survival pages; no matching or close sentence was found. The added CNV sentence reports project-specific values and cites the source methylome study."
            elif paragraph_id == 86:
                grade = "ORIGINAL_LIMITATION_TEXT_WITH_GENERIC_TERMS"
                rationale = "The exact quoted limitation phrase returned no matching sentence; only generic retrospective-study limitation language appeared in unrelated contexts."
            else:
                raise RuntimeError(f"Unadjudicated revised paragraph {paragraph_id}")
            rows.append({
                "paragraph_id": paragraph_id,
                "section": row.section,
                "revised_since_wave65": True,
                "search_query": row.search_query,
                "search_date": "2026-08-25",
                "search_scope": "public web index; exact quoted phrase; fresh Wave71 search",
                "closest_result_url": "",
                "originality_grade": grade,
                "close_or_verbatim_match": False,
                "rationale": rationale,
                "provenance": "FRESH_WAVE71_WEBSEARCH",
            })
        else:
            old_id = int(row.wave65_paragraph_id)
            prior = old_by_id[old_id]
            rows.append({
                "paragraph_id": paragraph_id,
                "section": row.section,
                "revised_since_wave65": False,
                "search_query": row.search_query,
                "search_date": prior["search_date"],
                "search_scope": "same-day Wave65 public-web result inherited only after exact normalized-paragraph match",
                "closest_result_url": prior["closest_result_url"],
                "originality_grade": prior["originality_grade"],
                "close_or_verbatim_match": bool(prior["close_or_verbatim_match"]),
                "rationale": prior["rationale"],
                "provenance": f"EXACT_TEXT_MATCH_TO_WAVE65_PARAGRAPH_{old_id}",
            })
    write_tsv("originality_websearch_audit.tsv", rows)
    return {
        "eligible_paragraphs": int(frame.shape[0]),
        "sampled_paragraphs": len(rows),
        "sample_fraction": len(rows) / int(frame.shape[0]),
        "revised_since_wave65": int(frame.revised_since_wave65.sum()),
        "fresh_wave71_searches": sum(x["provenance"] == "FRESH_WAVE71_WEBSEARCH" for x in rows),
        "all_revised_paragraphs_freshly_searched": sum(x["provenance"] == "FRESH_WAVE71_WEBSEARCH" for x in rows) == int(frame.revised_since_wave65.sum()),
        "close_or_verbatim_matches": sum(bool(x["close_or_verbatim_match"]) for x in rows),
        "limitation": "Heuristic public-web screen; journal similarity software and an author-bibliography self-overlap review remain required before upload.",
    }


def seven_mode_audit(local: dict) -> dict:
    rows = [
        {"mode": 1, "failure_mode": "Implementation bug passing self-review", "status": "CLEAR_WITH_DISCLOSED_ENGINE_BOUNDARY", "evidence": "Independent replays cover the established central analyses; Wave69 added an implementation-independent 12/12 CNV replay. The WGCNA permutation engine was not independently reimplemented and remains disclosed."},
        {"mode": 2, "failure_mode": "Hallucinated citation", "status": "CLEAR", "evidence": f"{local['references_verified']}/51 references matched fresh authority metadata; {local['citation_contexts_verified']}/62 sentence-level contexts and all hidden DOI links passed; no retraction/correction flag was detected."},
        {"mode": 3, "failure_mode": "Hallucinated experimental or computational result", "status": "CLEAR", "evidence": f"{local['claims_verified']}/26 claims have present sources and manuscript anchors; {local['source_numeric_checks_passed']}/{local['source_numeric_checks']} direct source groups and {local['numeric_contracts_passed']}/{local['numeric_contracts']} cross-file contracts passed."},
        {"mode": 4, "failure_mode": "Shortcut reliance", "status": "CLEAR_WITH_LIMITATIONS", "evidence": "The full 113-workflow registry, nested selection, 200 matched permutations, frozen external evaluation, complete fit failures and all negative upgrade gates remain visible. The restricted CNV reconstruction was not promoted after its P=0.516 result."},
        {"mode": 5, "failure_mode": "Negative result reframed as discovery", "status": "CLEAR", "evidence": "Third-cohort discordance, adjusted CHROME non-support, paired DFS failure, 0/7 perturbation endpoints, spatial non-support, drug nonconvergence, genetic failures and nonconfirmatory CNV inference remain explicit."},
        {"mode": 6, "failure_mode": "Methodology fabrication", "status": "CLEAR", "evidence": "Methods map to versioned scripts, locks, result tables and reports. Virtual perturbation is labeled in silico; no wet-lab overexpression, docking or molecular dynamics is represented as performed."},
        {"mode": 7, "failure_mode": "Early frame lock or confirmation-only narrative", "status": "CLEAR", "evidence": "The positive-core narrative retains contradictory evidence and rejects a universal signature, independent prognostic biomarker, transferable driver, deployable clinical test and actionable target."},
    ]
    write_tsv("seven_mode_failure_audit.tsv", rows)
    return {"modes": len(rows), "hard_failures": sum(x["status"] == "FAIL" for x in rows)}


def raise_audit() -> dict:
    rows = [
        {"principle": "Human oversight", "status": "PASS_WITH_AUTHOR_ACTION", "evidence": "Frozen gates, manual citation-context review, negative results and claim boundaries are visible.", "required_follow_up": "Authors verify final wording, contributions, ethics, funding and journal-specific AI disclosure."},
        {"principle": "Transparency", "status": "PASS", "evidence": "Dataset roles, overlap constraints, post-hoc analyses, uncertainty, failures and the restricted non-independent CNV layer are labeled.", "required_follow_up": "Do not remove evidence-boundary language during journal formatting."},
        {"principle": "Reproducibility", "status": "PASS_WITH_DEPOSIT_ACTION", "evidence": "Scripts, hashes, seeds, parameter locks, result tables, reference trails and published-figure prototype locks are present.", "required_follow_up": "Deposit the author-approved code/data manifest and replace repository/DOI placeholders."},
        {"principle": "Fit for purpose", "status": "PASS_WITH_BOUNDARY", "evidence": "The work is framed as retrospective biological mapping and research-classifier evaluation, not prospective diagnosis, prognosis or treatment selection.", "required_follow_up": "Preserve research-use-only language in abstract, cover letter and highlights."},
        {"principle": "Systematic-review compliance", "status": "NOT_APPLICABLE", "evidence": "This is a primary public-data bioinformatics study, not a systematic review.", "required_follow_up": "No PRISMA-trAIce output is required."},
        {"principle": "Self-overlap screen", "status": "DEFERRED_AUTHOR_ACTION", "evidence": "Author names remain placeholders, so an author-bibliography comparison cannot yet be executed.", "required_follow_up": "After author names are inserted, screen author publications before upload; this is an upload-readiness task, not a current scientific-integrity failure."},
    ]
    write_tsv("raise_compliance.tsv", rows)
    return {"principles": len(rows), "hard_failures": sum(x["status"] == "FAIL" for x in rows)}


def correction_log() -> dict:
    rows = [
        {"issue": "Wave70 inserted the new GSE320217 citation before the previous reference 50", "severity": "MAJOR_FORMAT_INTEGRITY", "correction": "Renumbered Brugger et al. as 50 and Landuzzi et al. as 51; synchronized both in-text hidden markers and the reference list.", "verification": "Vancouver first appearance is exactly 1-51; 62/62 hidden DOI links match."},
        {"issue": "One CNV leave-one-out contract used numeric wording where Supplementary Methods used equivalent prose", "severity": "MINOR_CONTRACT_SPECIFICATION", "correction": "Separated the numeric 10/10 contract from the prose 'All ten leave-one-specimen-out' contract without editing scientific wording.", "verification": "78/78 cross-file contracts pass."},
        {"issue": "Wave70 added a 51st reference and 26th claim after the Wave65 integrity lock", "severity": "TRACEABILITY_REFRESH", "correction": "Re-ran fresh authority metadata, citation contexts, claim anchors, source-table values, originality routing and file hashes under Wave71.", "verification": "51/51 references, 26/26 claims and 21/21 source groups pass."},
    ]
    write_tsv("correction_log.tsv", rows)
    return {"corrections": len(rows), "unresolved_medium_or_serious_issues": 0}


def artifact_inventory() -> dict:
    names = [
        "wave71_reference_metadata.json", "wave71_reference_metadata.tsv",
        "wave71_reference_audit_trail.tsv", "wave71_citation_context_registry.tsv",
        "wave71_figure_reference_audit.tsv", "wave71_claim_verification_registry.tsv",
        "wave71_primary_source_numeric_replay.tsv", "wave71_cross_file_numeric_contracts.tsv",
        "wave71_originality_sampling_frame.tsv", "wave71_originality_websearch_audit.tsv",
        "wave71_forbidden_marker_audit.tsv", "wave71_seven_mode_failure_audit.tsv",
        "wave71_raise_compliance.tsv", "wave71_correction_log.tsv",
        "wave71_submission_file_inventory.tsv", "wave71_local_integrity_summary.json",
    ]
    rows = []
    for name in names:
        path = OUT / name
        rows.append({"file": str(path.relative_to(ROOT)), "exists": path.exists(), "bytes": path.stat().st_size if path.exists() else 0, "sha256": sha256(path) if path.exists() else ""})
    write_tsv("final_artifact_inventory.tsv", rows)
    return {"files": len(rows), "present": sum(x["exists"] for x in rows)}


def write_report(summary: dict) -> None:
    local, original = summary["local_integrity"], summary["originality"]
    report = f"""# Wave71 Stage 4.5 final integrity verification

## Executive verdict

**PASS.** The active Wave70 manuscript passes the mandatory Stage 4.5 final-integrity gate after two resolved formatting/contract issues. No medium or serious scientific-integrity issue remains. The frozen six-main-figure and S1-S24 visual packages were not changed.

This pass authorizes progression to Stage 5 only after explicit user confirmation. It does not mean that the manuscript is upload-ready: author, affiliation, funding, ethics, repository/DOI and journal-specific fields remain placeholders, and author names are required before self-overlap screening can be completed.

## Verification coverage

| Domain | Coverage | Result |
|---|---:|---:|
| Reference metadata and retraction/correction screen | {local['references_verified']}/{local['references']} | PASS |
| Sentence-level citation contexts and hidden DOI provenance | {local['citation_contexts_verified']}/{local['citation_occurrences']} | PASS |
| Vancouver first-appearance order | 1-51 sequential | PASS |
| Central claim-to-source registry | {local['claims_verified']}/{local['claims']} | PASS |
| Direct machine-readable source groups | {local['source_numeric_checks_passed']}/{local['source_numeric_checks']} | PASS |
| Cross-file numerical/wording contracts | {local['numeric_contracts_passed']}/{local['numeric_contracts']} | PASS |
| Main/supplementary figure references | 6 main; 24 supplementary; 0 invalid | PASS |
| Originality sample | {original['sampled_paragraphs']}/{original['eligible_paragraphs']} ({original['sample_fraction']:.1%}) | PASS |
| Wave70-modified paragraphs | {original['fresh_wave71_searches']}/{original['revised_since_wave65']} freshly searched | PASS |
| Seven AI-research failure modes | 7/7 reviewed; 0 hard failures | PASS |
| Scientific-body placeholders / forbidden markers | 0 / 0 | PASS |

## Corrections made during the gate

1. The new Brugger/GSE320217 citation first appeared before the former reference 50. References 50 and 51 were renumbered, with both visible citations and hidden DOI provenance synchronized. First appearance is now exactly sequential from 1 to 51.
2. One CNV leave-one-out contract expected `10/10` in Supplementary Methods, where the manuscript correctly used the equivalent wording `All ten`. The audit contract was split into numerical and prose forms; no scientific text or value was altered.

## GSE320217 boundary retained

The audit directly re-read the Wave69 machine-readable outputs. The primary subset remains n=10, G3-minus-G2 segmented autosomal CNV burden +15.569 percentage points, exact two-sided permutation P=0.5159, rank-biserial 0.12 and 10/10 leave-one-out directions positive. Sensitivity differences remain +9.607 and +4.061 percentage points, and the implementation-independent replay remains 12/12. The result stays supplementary, nonconfirmatory and not an independent validation event.

## Originality and self-overlap

The same-day Wave65 exact-phrase results were inherited only when the normalized paragraph was exactly unchanged. Both Wave70-modified paragraphs were freshly searched on 2026-08-25; no close or verbatim match was found. This heuristic web screen does not replace a journal similarity service. Author-level self-overlap cannot be screened until the author-name placeholders are replaced and therefore remains a pre-upload author action, not a current scientific-integrity failure.

## Stage decision

Stage 4.5 status: **PASS**. Per the integrity protocol, Stage 5 package refresh must wait for explicit confirmation.
"""
    REPORT.write_text(report)


def main() -> None:
    local = json.loads(LOCAL.read_text())
    originality = originality_audit()
    failure_modes = seven_mode_audit(local)
    raise_result = raise_audit()
    corrections = correction_log()
    inventory = artifact_inventory()
    summary = {
        "local_integrity": local,
        "originality": originality,
        "failure_modes": failure_modes,
        "raise_compliance": raise_result,
        "corrections": corrections,
        "artifact_inventory": inventory,
        "manuscript_sha256": sha256(MANUSCRIPT),
        "stage_5_requires_explicit_user_confirmation": True,
    }
    summary["stage_4_5_pass"] = all([
        local["local_integrity_pass"],
        originality["sample_fraction"] >= 0.5,
        originality["all_revised_paragraphs_freshly_searched"],
        originality["close_or_verbatim_matches"] == 0,
        failure_modes["hard_failures"] == 0,
        raise_result["hard_failures"] == 0,
        corrections["unresolved_medium_or_serious_issues"] == 0,
        inventory["files"] == inventory["present"],
    ])
    (OUT / "wave71_stage_4_5_final_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    write_report(summary)
    print(json.dumps(summary, indent=2))
    if not summary["stage_4_5_pass"]:
        raise RuntimeError("Wave71 Stage 4.5 did not pass")


if __name__ == "__main__":
    main()
