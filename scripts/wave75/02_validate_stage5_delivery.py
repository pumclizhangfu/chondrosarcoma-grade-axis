#!/usr/bin/env python3
"""Run Wave75 delivery validation using the proven Wave72 validator grammar."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
W72_VALIDATOR = ROOT / "scripts/wave72/02_validate_stage5_delivery.py"
PIPELINE = ROOT / "results/wave75_stage5_finalize/wave75_pipeline_state.json"
REPORT = ROOT / "reports/192_wave75_stage5_journal_neutral_submission_package.md"
RELEASE = ROOT / "release/wave75_stage5_journal_neutral_v3"


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def main() -> None:
    source = W72_VALIDATOR.read_text(encoding="utf-8")
    source = source.replace("wave72", "wave75").replace("Wave72", "Wave75")
    source = source.replace("wave75_stage5_journal_neutral_v2", "wave75_stage5_journal_neutral_v3")
    source = source.replace("188_wave75_stage5_journal_neutral_submission_package.md", "192_wave75_stage5_journal_neutral_submission_package.md")
    source = source.replace(
        "figures/jtm_main_figures_wave65_positive_core_candidate/Figure_{index}_170x225mm_JTM_wave65_positive_core_v2.{extension}",
        "figures/jtm_main_figures_wave74_clean_candidate/Figure_{index}_170x225mm_wave74_clean_v1.{extension}",
    )
    namespace = {"__name__": "wave75_stage5_validator", "__file__": str(W72_VALIDATOR)}
    exec(compile(source, str(W72_VALIDATOR), "exec"), namespace)

    # An archive cannot carry its own final hash without changing that hash.
    # Keep the authoritative ZIP checksum only in the external delivery summary.
    metadata_path = RELEASE / "RELEASE_METADATA.json"
    release_metadata = json.loads(metadata_path.read_text())
    for key in ("zip_path", "zip_sha256", "zip_bytes", "files"):
        release_metadata.pop(key, None)
    release_metadata["archive_checksum_location"] = "results/wave75_stage5_finalize/wave75_stage5_delivery_validation.json"
    release_metadata["supersedes_release"] = "wave72_stage5_journal_neutral_v2"
    write_text(metadata_path, json.dumps(release_metadata, indent=2, ensure_ascii=False))
    namespace["main"]()

    state = json.loads(PIPELINE.read_text())
    state["stages"]["4.5"]["outputs"] = [
        "reports/187_wave71_stage45_final_integrity_verification.md",
        "results/manuscript_final_integrity_wave71/wave71_stage_4_5_final_summary.json",
        "reports/191_wave74_postfigure_integrity.md",
        "results/wave74_postfigure_integrity/wave74_postfigure_integrity_summary.json",
    ]
    state["stages"]["5"]["outputs"] = [
        "release/wave75_stage5_journal_neutral_v3",
        "release/wave75_stage5_journal_neutral_v3.zip",
        "reports/192_wave75_stage5_journal_neutral_submission_package.md",
    ]
    state["materials"]["main_figure_freeze_wave74"] = True
    state["superseded_releases"] = {
        "wave72_stage5_journal_neutral_v2": "Superseded by Wave75 because Figure 2 was replaced by the approved clean display-only composition. Retained as historical provenance; do not submit."
    }
    state["next_checkpoint"] = "Authors review the Wave75 package and either select a target journal for target-specific formatting or confirm progression to Stage 6."
    write_text(PIPELINE, json.dumps(state, indent=2, ensure_ascii=False))

    report = REPORT.read_text(encoding="utf-8")
    report = report.replace(
        "without changing scientific prose, statistics or figures",
        "without changing scientific prose, statistics, palettes, legends or scientific figure content; Figure 2 uses the approved display-only clean composition",
    )
    report = report.replace(
        "Main-figure byte identity: 12/12 PDF/TIFF files",
        "Main-figure byte identity to the approved Wave74 freeze: 12/12 PDF/TIFF files",
    )
    write_text(REPORT, report)


if __name__ == "__main__":
    main()
