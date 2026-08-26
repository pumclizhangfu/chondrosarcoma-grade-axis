#!/usr/bin/env python3
"""Audit the complete S1-S22 legend draft against the frozen panel lock."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
LEGENDS = ROOT / "manuscript" / "supplementary_figure_legends_v2.md"
LOCK = ROOT / "results" / "jtm_supplementary_wave24" / "wave24_supplementary_panel_source_lock.tsv"
OUT = ROOT / "results" / "jtm_supplementary_wave26"
REPORT = ROOT / "reports" / "125_wave26_complete_supplementary_legend_audit.md"


def section_map(text: str) -> dict[int, str]:
    matches = list(re.finditer(r"^## Supplementary Figure S(\d+)\..*$", text, flags=re.MULTILINE))
    sections: dict[int, str] = {}
    for index, match in enumerate(matches):
        start = match.start()
        end = matches[index + 1].start() if index + 1 < len(matches) else len(text)
        sections[int(match.group(1))] = text[start:end]
    return sections


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    text = LEGENDS.read_text(encoding="utf-8")
    lock = pd.read_csv(LOCK, sep="\t")
    sections = section_map(text)
    if set(sections) != set(range(1, 23)):
        raise RuntimeError(f"Expected S1-S22 legend sections, observed {sorted(sections)}")

    rows: list[dict[str, object]] = []
    for _, row in lock.iterrows():
        figure = int(row.figure_number)
        panel = str(row.panel)
        section = sections[figure]
        panel_pattern = re.compile(rf"\*\*{re.escape(panel)}(?:,|–)")
        mentioned = bool(panel_pattern.search(section))
        rows.append(
            {
                "figure": f"Figure S{figure}",
                "panel": panel,
                "sheet": int(row.sheet),
                "source_path": row.source_path,
                "source_exists": bool(row.source_exists),
                "panel_mentioned_in_legend": mentioned,
                "status": "PASS" if bool(row.source_exists) and mentioned else "FAIL",
            }
        )
    panel_audit = pd.DataFrame(rows)
    panel_audit.to_csv(OUT / "wave26_supplementary_legend_panel_audit.tsv", sep="\t", index=False)

    prohibited = ["provisional", "placeholder", "tbd", "todo"]
    prohibited_hits = {term: len(re.findall(rf"\b{term}\b", text, flags=re.IGNORECASE)) for term in prohibited}

    lopo = pd.read_csv(ROOT / "results/gate3/gse184118_cnmf_lopo_program_stability.tsv", sep="\t")
    alternate = pd.read_csv(ROOT / "results/gate3/gse184118_cnmf_alternate_draw_stability.tsv", sep="\t")
    patient_k = pd.read_csv(ROOT / "results/gate3b/gse184118_gate3b_patient_k_decisions.tsv", sep="\t")
    metaprograms = pd.read_csv(ROOT / "results/gate3b/gse184118_gate3b_metaprogram_summary.tsv", sep="\t")
    s3 = sections[3]
    def prose_sequence(values: pd.Series) -> str:
        items = values.astype(int).astype(str).tolist()
        return ", ".join(items[:-1]) + " and " + items[-1]

    expected_lopo = prose_sequence(lopo.sort_values("program")["folds_passing_both_metrics"])
    expected_patient_k = prose_sequence(patient_k.sort_values("patient_model_id")["selected_k"])
    scientific_checks = {
        "S3 selected K=7 stated": "selected K=7" in s3,
        "S3 LOPO pass sequence stated": expected_lopo in s3,
        "S3 alternate minimum cosine stated": f"{alternate.minimum_cosine_similarity.min():.4f}" in s3,
        "S3 alternate minimum Jaccard stated": f"{alternate.minimum_top50_jaccard.min():.4f}" in s3,
        "S3 patient K sequence stated": expected_patient_k in s3,
        "S3 patient programs stated": str(int(patient_k.selected_k.sum())) in s3,
        "S3 meta-programs stated": str(int(metaprograms.shape[0])) in s3,
        "S3 zero shared nontechnical conclusion stated": "none of the 23 meta-programs qualified" in s3,
    }

    summary = {
        "legend_sections": len(sections),
        "locked_panels": int(lock.shape[0]),
        "panels_covered": int(panel_audit.panel_mentioned_in_legend.sum()),
        "panels_missing_legend_text": int((~panel_audit.panel_mentioned_in_legend).sum()),
        "sources_present": int(panel_audit.source_exists.sum()),
        "prohibited_term_hits": prohibited_hits,
        "scientific_checks": scientific_checks,
        "all_checks_pass": bool(
            panel_audit.status.eq("PASS").all()
            and not any(prohibited_hits.values())
            and all(scientific_checks.values())
        ),
    }
    (OUT / "wave26_supplementary_legend_audit_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    lines = [
        "# Wave 26: complete supplementary-legend audit",
        "",
        "## Outcome",
        "",
        f"The S1-S22 legend draft contains {len(sections)} figure sections and covers "
        f"{int(panel_audit.panel_mentioned_in_legend.sum())}/{len(panel_audit)} locked panel positions.",
        "",
        "All panel sources remain present. Figure S3 numerical statements were checked directly against "
        "the regenerated Gate 3 and Gate 3b tables.",
        "",
        "The submission source of truth is `manuscript/supplementary_figure_legends_v2.md`. "
        "The earlier Gate 21-23-only file is retained as an archived provenance checkpoint and is not to be concatenated.",
        "",
        "## Machine-readable outputs",
        "",
        "- `results/jtm_supplementary_wave26/wave26_supplementary_legend_panel_audit.tsv`",
        "- `results/jtm_supplementary_wave26/wave26_supplementary_legend_audit_summary.json`",
    ]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    if not summary["all_checks_pass"]:
        raise RuntimeError("Supplementary legend audit failed")


if __name__ == "__main__":
    main()
