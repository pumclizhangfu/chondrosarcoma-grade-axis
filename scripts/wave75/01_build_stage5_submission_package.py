#!/usr/bin/env python3
"""Build the Wave75 journal-neutral Stage-5 package with the Wave74 figure freeze.

The proven Wave72 formatter is version-transformed in memory. The manuscript
source remains the exact Wave71 Stage-4.5 text. Only the approved Wave74 figure
assets replace the prior main-figure files before the package is sealed.
"""

from __future__ import annotations

import json
import shutil
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
W72_SCRIPT = ROOT / "scripts/wave72/01_build_stage5_submission_package.py"
RELEASE = ROOT / "release/wave75_stage5_journal_neutral_v3"
RESULTS = ROOT / "results/wave75_stage5_finalize"
REPORT = ROOT / "reports/192_wave75_stage5_journal_neutral_submission_package.md"
ZIP_PATH = RELEASE.with_suffix(".zip")
W74_FIGURES = ROOT / "figures/jtm_main_figures_wave74_clean_candidate"
W74_RESULTS = ROOT / "results/wave74_main_figure_release"
W74_INTEGRITY = ROOT / "results/wave74_postfigure_integrity"


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def load_transformed_wave75() -> dict:
    source = W72_SCRIPT.read_text(encoding="utf-8")
    source = source.replace("wave72", "wave75").replace("Wave72", "Wave75")
    source = source.replace("wave75_stage5_journal_neutral_v2", "wave75_stage5_journal_neutral_v3")
    source = source.replace("188_wave75_stage5_journal_neutral_submission_package.md", "192_wave75_stage5_journal_neutral_submission_package.md")
    namespace = {"__name__": "wave75_stage5_builder", "__file__": str(W72_SCRIPT)}
    exec(compile(source, str(W72_SCRIPT), "exec"), namespace)
    return namespace


def promote_wave74_figures(formatter: dict) -> None:
    copy_asset = formatter["copy_asset"]
    copy_asset(W74_FIGURES / "Main_Figures_1_to_6_wave74_clean_v1_review.pdf", RELEASE / "figures/Main_Figures_1_to_6_Review.pdf")
    for figure in range(1, 7):
        stem = f"Figure_{figure}_170x225mm_wave74_clean_v1"
        for extension in ("pdf", "tiff"):
            copy_asset(W74_FIGURES / f"{stem}.{extension}", RELEASE / f"figures/Figure_{figure}.{extension}")
    additions = {
        W74_RESULTS / "wave74_main_figure_metadata.json": RELEASE / "audit/Main_Figure_Metadata.json",
        W74_RESULTS / "wave74_main_figure_qc.tsv": RELEASE / "audit/Main_Figure_QC.tsv",
        W74_RESULTS / "wave74_main_figure_hashes.tsv": RELEASE / "audit/Main_Figure_Hashes.tsv",
        W74_INTEGRITY / "wave74_postfigure_integrity_summary.json": RELEASE / "audit/Post_Figure_Integrity_Summary.json",
        W74_INTEGRITY / "wave74_postfigure_integrity_checks.tsv": RELEASE / "audit/Post_Figure_Integrity_Checks.tsv",
        ROOT / "reports/190_wave74_main_figure_release.md": RELEASE / "audit/Main_Figure_Release_Report.md",
        ROOT / "reports/191_wave74_postfigure_integrity.md": RELEASE / "audit/Post_Figure_Integrity_Report.md",
        ROOT / "config/wave74_main_figure_release_lock.tsv": RELEASE / "audit/Main_Figure_Release_Lock.tsv",
    }
    for source, destination in additions.items():
        copy_asset(source, destination)


def add_wave75_figure_qc(namespace: dict, metadata: dict) -> dict:
    qc_path = RESULTS / "wave75_stage5_qc.tsv"
    qc = pd.read_csv(qc_path, sep="\t")
    figure_meta = json.loads((W74_RESULTS / "wave74_main_figure_metadata.json").read_text())
    postfigure = json.loads((W74_INTEGRITY / "wave74_postfigure_integrity_summary.json").read_text())
    figure_qc = pd.read_csv(W74_RESULTS / "wave74_main_figure_qc.tsv", sep="\t")
    extra = pd.DataFrame([
        {
            "check": "wave74_main_figure_release_pass",
            "status": "PASS" if figure_meta["status"] == "PASS" else "FAIL",
            "observed": figure_meta["status"],
            "expected": "PASS",
        },
        {
            "check": "wave74_postfigure_integrity_pass",
            "status": "PASS" if postfigure["status"] == "PASS" else "FAIL",
            "observed": f"{postfigure['checks_passed']}/{postfigure['checks']}",
            "expected": f"{postfigure['checks']}/{postfigure['checks']}",
        },
        {
            "check": "figure2_canvas_narrative_removed",
            "status": "PASS" if int(figure_qc.loc[figure_qc.figure.eq(2), "figure2_removed_narrative_token_count"].iloc[0]) == 0 else "FAIL",
            "observed": int(figure_qc.loc[figure_qc.figure.eq(2), "figure2_removed_narrative_token_count"].iloc[0]),
            "expected": 0,
        },
    ])
    qc = qc.loc[~qc.check.isin(extra.check)]
    qc = pd.concat([qc, extra], ignore_index=True)
    qc.to_csv(qc_path, sep="\t", index=False)
    shutil.copy2(qc_path, RELEASE / "audit/Stage_5_QC.tsv")

    checklist = "# Final quality checklist\n\n" + "\n".join(
        f"- [{'x' if row.status == 'PASS' else ' '}] {row.check}: observed `{row.observed}`; expected `{row.expected}`."
        for row in qc.itertuples(index=False)
    )
    checklist += """

## Author-dependent checks not yet closable

- [ ] Target journal and article type selected.
- [ ] All author, affiliation, contribution, funding, ethics and competing-interest placeholders completed.
- [ ] Author bibliography supplied for self-overlap screening.
- [ ] Public repository/DOI inserted and independently opened.
- [ ] Target-journal LaTeX or portal PDF inspected line by line.
- [ ] Final declarations and cover letter approved by the corresponding author.
"""
    write_text(RELEASE / "FINAL_QUALITY_CHECKLIST.md", checklist)

    metadata_path = RELEASE / "RELEASE_METADATA.json"
    release_meta = json.loads(metadata_path.read_text())
    release_meta.update({
        "release": RELEASE.name,
        "main_figure_freeze": "Wave74 clean candidate PASS",
        "figure2_change": "display-only removal of redundant canvas narrative; scientific panels/statistics/palette/legend unchanged",
        "postfigure_integrity": "PASS",
        "qc_checks": int(len(qc)),
        "qc_status": "PASS" if qc.status.eq("PASS").all() else "FAIL",
        "created_utc": datetime.now(timezone.utc).isoformat(),
    })
    write_text(metadata_path, json.dumps(release_meta, indent=2, ensure_ascii=False))
    rows, zip_qc = namespace["rebuild_manifest_and_zip"]()
    release_meta["manifest_entries"] = len(rows)
    release_meta.update(zip_qc)
    write_text(metadata_path, json.dumps(release_meta, indent=2, ensure_ascii=False))
    rows, zip_qc = namespace["rebuild_manifest_and_zip"]()
    release_meta["manifest_entries"] = len(rows)
    release_meta.update(zip_qc)
    write_text(RESULTS / "wave75_stage5_final_summary.json", json.dumps(release_meta, indent=2, ensure_ascii=False))
    return release_meta


def main() -> None:
    if RELEASE.exists() or ZIP_PATH.exists():
        raise RuntimeError(f"Refusing to overwrite existing Wave75 release: {RELEASE}")
    namespace = load_transformed_wave75()
    formatter = namespace["load_wave75_formatter"]()
    formatter["RELEASE"] = RELEASE
    formatter["RESULTS"] = RESULTS
    formatter["main"]()
    promote_wave74_figures(formatter)
    metadata = namespace["add_wave75_evidence_and_qc"](formatter)
    metadata = add_wave75_figure_qc(namespace, metadata)
    print(json.dumps(metadata, indent=2, ensure_ascii=False))
    if metadata["qc_status"] != "PASS":
        raise RuntimeError(metadata)


if __name__ == "__main__":
    main()
