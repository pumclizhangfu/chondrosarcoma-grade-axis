#!/usr/bin/env python3
"""Verify that the approved display-only Figure 2 revision preserves Wave71 science."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results/wave74_postfigure_integrity"
REPORT = ROOT / "reports/191_wave74_postfigure_integrity.md"
W71 = ROOT / "results/manuscript_final_integrity_wave71/wave71_stage_4_5_final_summary.json"
W71_INVENTORY = ROOT / "results/manuscript_final_integrity_wave71/wave71_submission_file_inventory.tsv"
W74_META = ROOT / "results/wave74_main_figure_release/wave74_main_figure_metadata.json"
W74_HASHES = ROOT / "results/wave74_main_figure_release/wave74_main_figure_hashes.tsv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def row(check: str, passed: bool, observed: object, expected: object) -> dict:
    return {"check": check, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected}


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    stage45 = json.loads(W71.read_text())
    w74 = json.loads(W74_META.read_text())
    inventory = pd.read_csv(W71_INVENTORY, sep="\t")
    hashes = pd.read_csv(W74_HASHES, sep="\t")
    manuscript = ROOT / "manuscript/main_manuscript_v1.md"
    legends = ROOT / "manuscript/figure_legends_v1.md"
    old_legend_hash = inventory.loc[inventory.file.eq("manuscript/figure_legends_v1.md"), "sha256"].iloc[0]
    checks = [
        row("wave71_stage45_pass", bool(stage45["stage_4_5_pass"]), stage45["stage_4_5_pass"], True),
        row("manuscript_hash_unchanged", sha256(manuscript) == stage45["manuscript_sha256"], sha256(manuscript), stage45["manuscript_sha256"]),
        row("figure_legend_hash_unchanged", sha256(legends) == old_legend_hash, sha256(legends), old_legend_hash),
        row("wave74_figure_release_pass", w74["status"] == "PASS", w74["status"], "PASS"),
        row("all_promoted_assets_byte_identical", hashes.byte_identical.all(), f"{int(hashes.byte_identical.sum())}/{len(hashes)}", f"{len(hashes)}/{len(hashes)}"),
        row("figure2_is_wave73_approved_candidate", hashes.loc[hashes.figure.eq(2), "source"].str.contains("wave73_clean_candidate").all(), hashes.loc[hashes.figure.eq(2), "source"].str.cat(sep=";"), "all four assets from Wave73 clean candidate"),
        row("no_statistics_changed", not w74["statistics_changed"], w74["statistics_changed"], False),
        row("no_palette_changed", not w74["palette_changed"], w74["palette_changed"], False),
        row("no_scientific_panels_changed", not w74["scientific_panels_changed"], w74["scientific_panels_changed"], False),
        row("no_panel_grammar_changed", not w74["panel_grammar_changed"], w74["panel_grammar_changed"], False),
        row("no_legend_changed", not w74["legend_changed"], w74["legend_changed"], False),
    ]
    table = pd.DataFrame(checks)
    table.to_csv(RESULTS / "wave74_postfigure_integrity_checks.tsv", sep="\t", index=False)
    status = "PASS" if table.status.eq("PASS").all() else "FAIL"
    summary = {
        "status": status,
        "checks": len(table),
        "checks_passed": int(table.status.eq("PASS").sum()),
        "wave71_stage45_status_inherited": "PASS",
        "wave71_manuscript_sha256": stage45["manuscript_sha256"],
        "current_manuscript_sha256": sha256(manuscript),
        "wave71_figure_legend_sha256": old_legend_hash,
        "current_figure_legend_sha256": sha256(legends),
        "figure_change_class": "display-only composition revision",
        "full_reference_reaudit_required": False,
        "reason": "The manuscript and figure-legend hashes are exact Wave71 matches; no prose, citation, claim, number, legend or scientific panel changed.",
    }
    write_text(RESULTS / "wave74_postfigure_integrity_summary.json", json.dumps(summary, indent=2, ensure_ascii=False))
    report = f"""# Wave74 post-figure integrity handoff

## Result

**Status: {status} ({summary['checks_passed']}/{summary['checks']} checks).** The Figure 2 revision is display-only. The manuscript and main-figure legends remain exact SHA256 matches to the Wave71 Stage 4.5 audited sources.

Accordingly, the Wave71 reference, citation-context, claim and numeric-contract verification remains applicable. A new 51-reference internet reaudit was not triggered because no textual or scientific content changed.

## Evidence

- Manuscript SHA256: `{summary['current_manuscript_sha256']}`.
- Figure-legend SHA256: `{summary['current_figure_legend_sha256']}`.
- Figure release: Wave74 PASS; all promoted PDF/PNG/TIFF/grayscale assets passed byte-identity checks.
- Detailed checks: `results/wave74_postfigure_integrity/wave74_postfigure_integrity_checks.tsv`.
"""
    write_text(REPORT, report)
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    if status != "PASS":
        raise RuntimeError(summary)


if __name__ == "__main__":
    main()
