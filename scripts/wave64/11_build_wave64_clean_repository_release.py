#!/usr/bin/env python3
"""Build the non-overwriting Wave64 clean-v2 repository-ready release."""

from __future__ import annotations

import importlib.util
import json
from datetime import date
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release/jtm_wave64_clean_repository_ready_v2"
ZIP_PATH = ROOT / "release/jtm_wave64_clean_repository_ready_v2.zip"


def load_base_module():
    path = ROOT / "scripts/wave64/09_build_wave64_repository_release.py"
    spec = importlib.util.spec_from_file_location("wave64_release_base", path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Cannot load Wave64 release builder")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.RELEASE = RELEASE
    module.ZIP_PATH = ZIP_PATH
    return module


BASE = load_base_module()


def copy_figure_assets() -> int:
    count = 0
    required_dirs = [
        "figures/jtm_main_figure1_wave52",
        "figures/jtm_main_figures_wave63c_candidate",
        "figures/jtm_main_figure3_wave64_chrome_candidate",
        "figures/jtm_main_figures_wave64_clean_candidate",
        "figures/jtm_supplement_wave64_chrome_candidate",
        "figures/jtm_supplementary_wave64_final",
    ]
    for relative in required_dirs:
        count += BASE.copy_tree(relative)

    lock = pd.read_csv(ROOT / "config/wave63_main_figure_hierarchy_prototype_lock.tsv", sep="\t")
    for relative in sorted(set(lock["source_asset"].astype(str))):
        BASE.copy_file(ROOT / relative)
        count += 1

    supplement = ROOT / "results/jtm_supplementary_wave64/final/Supplementary_Figures_S1-S24_complete.pdf"
    BASE.copy_file(supplement, Path("figures/supplementary/Supplementary_Figures_S1-S24_complete.pdf"))
    count += 1
    return count


def write_release_notes(structured_count: int, figure_count: int) -> None:
    notes = f"""# Wave64 clean-v2 local repository-ready release

Built on {date.today().isoformat()} without overwriting Wave63 or Wave64 v1.

Current display release:

- six main figures and 31 panels in `figures/jtm_main_figures_wave64_clean_candidate/`;
- Figures 1–3 are byte-identical to approved Wave64 v1;
- Figures 4–6 reuse the locked vector data panels after removal of canvas-level audit banners, evidence badges and duplicate subtitles;
- no statistic, threshold, palette mapping or published panel grammar was changed;
- complete 59-page Supplementary Figures S1–S24 PDF and standalone S24 files;
- {structured_count} compact structured result/audit files and {figure_count} figure/replay assets;
- SHA-256 and byte-size manifest for every packaged file.

Not included are raw CEL/IDAT/H5AD or large expression objects, controlled-access data, fabricated author/funding/public-repository fields, or the explicitly deferred full-pipeline bootstrap.
"""
    (RELEASE / "RELEASE_NOTES.md").write_text(notes, encoding="utf-8")
    metadata = {
        "release": RELEASE.name,
        "built_on": date.today().isoformat(),
        "display_version": "Wave64 clean-v2",
        "main_figures": 6,
        "main_figure_panels": 31,
        "figures_1_to_3_byte_identical_to_wave64_v1": True,
        "figures_4_to_6_audit_strips_removed": True,
        "statistics_changed_in_clean_reassembly": False,
        "palette_changed_in_clean_reassembly": False,
        "panel_grammar_changed_in_clean_reassembly": False,
        "supplementary_figures": 24,
        "supplementary_pdf_pages": 59,
        "paired_chrome_patients": 44,
        "new_patients_added_by_chrome": 0,
        "full_pipeline_bootstrap_run": False,
        "raw_or_expression_matrices_included": False,
        "public_repository_url_assigned": False,
        "archival_doi_assigned": False,
        "compact_result_files": structured_count,
        "figure_assets": figure_count,
    }
    (RELEASE / "RELEASE_METADATA.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def audit(manifest: pd.DataFrame) -> None:
    forbidden_suffixes = {".h5ad", ".h5", ".loom", ".cel", ".idat"}
    forbidden = [path for path in manifest["relative_path"] if Path(path).suffix.lower() in forbidden_suffixes]
    required = [
        "manuscript/main_manuscript_v1.md",
        "figures/jtm_main_figures_wave64_clean_candidate/JTM_Main_Figures_1_to_6_wave64_clean_v2_review_copy.pdf",
        "figures/supplementary/Supplementary_Figures_S1-S24_complete.pdf",
        "results/wave64_clean_main_figures/wave64_clean_main_figure_metadata.json",
        "results/wave64_submission_audit/wave64_submission_summary.json",
        "config/wave64_clean_figure_annotation_lock.tsv",
        "config/wave64_clean_six_figure_release_lock.tsv",
    ]
    missing = [relative for relative in required if not (RELEASE / relative).exists()]
    mismatches = []
    for row in manifest.itertuples(index=False):
        target = RELEASE / row.relative_path
        if not target.exists() or target.stat().st_size != row.bytes or BASE.sha256(target) != row.sha256:
            mismatches.append(row.relative_path)
    if forbidden or missing or mismatches:
        raise RuntimeError({
            "forbidden_data_files": forbidden,
            "required_files_missing": missing,
            "manifest_mismatches": mismatches,
        })


def main() -> None:
    if RELEASE.exists() or ZIP_PATH.exists():
        raise FileExistsError("Wave64 clean-v2 release already exists; audited releases are never overwritten.")
    RELEASE.mkdir(parents=True)
    BASE.copy_file(ROOT / "README.md")
    for relative in ["scripts", "config", "manuscript", "reproducibility", "reports"]:
        BASE.copy_tree(relative)
    structured_count = BASE.copy_compact_results()
    figure_count = copy_figure_assets()
    write_release_notes(structured_count, figure_count)
    manifest = BASE.write_manifest()
    audit(manifest)
    BASE.build_zip()
    print(json.dumps({
        "status": "PASS",
        "release_directory": str(RELEASE),
        "zip": str(ZIP_PATH),
        "manifest_entries": int(len(manifest)),
        "release_bytes": int(sum(path.stat().st_size for path in RELEASE.rglob("*") if path.is_file())),
        "zip_bytes": ZIP_PATH.stat().st_size,
        "zip_sha256": BASE.sha256(ZIP_PATH),
    }, indent=2))


if __name__ == "__main__":
    main()
