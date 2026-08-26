#!/usr/bin/env python3
"""Build the non-overwriting Wave64 local repository-ready release."""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from datetime import date
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release/jtm_wave64_repository_ready_v1"
ZIP_PATH = ROOT / "release/jtm_wave64_repository_ready_v1.zip"
STRUCTURED_SUFFIXES = {".tsv", ".csv", ".json", ".txt", ".md", ".yml", ".yaml"}
STRUCTURED_LIMIT = 250_000
EXCLUDED_PARTS = {"__pycache__", ".DS_Store", ".git"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def copy_file(source: Path, relative: Path | None = None) -> None:
    target = RELEASE / (relative or source.relative_to(ROOT))
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)


def copy_tree(relative: str) -> int:
    count = 0
    source_root = ROOT / relative
    for source in sorted(source_root.rglob("*")):
        if not source.is_file() or any(part in EXCLUDED_PARTS for part in source.parts):
            continue
        copy_file(source)
        count += 1
    return count


def copy_compact_results() -> int:
    count = 0
    for source in sorted((ROOT / "results").rglob("*")):
        if not source.is_file() or source.suffix.lower() not in STRUCTURED_SUFFIXES:
            continue
        is_wave64 = "wave64" in str(source).lower()
        if source.stat().st_size > STRUCTURED_LIMIT and not is_wave64:
            continue
        copy_file(source)
        count += 1
    return count


def copy_figure_assets() -> int:
    count = 0
    required_dirs = [
        "figures/jtm_main_figure1_wave52",
        "figures/jtm_main_figures_wave63c_candidate",
        "figures/jtm_main_figure3_wave64_chrome_candidate",
        "figures/jtm_main_figures_wave64_candidate",
        "figures/jtm_supplement_wave64_chrome_candidate",
        "figures/jtm_supplementary_wave64_final",
    ]
    for relative in required_dirs:
        count += copy_tree(relative)

    # Panels addressed directly by the Wave63/Wave64 source locks.
    lock = pd.read_csv(ROOT / "config/wave63_main_figure_hierarchy_prototype_lock.tsv", sep="\t")
    for relative in sorted(set(lock["source_asset"].astype(str))):
        copy_file(ROOT / relative)
        count += 1

    supplement = ROOT / "results/jtm_supplementary_wave64/final/Supplementary_Figures_S1-S24_complete.pdf"
    copy_file(supplement, Path("figures/supplementary/Supplementary_Figures_S1-S24_complete.pdf"))
    count += 1
    return count


def write_release_notes(structured_count: int, figure_count: int) -> None:
    notes = f"""# Wave64 local repository-ready release

Built on {date.today().isoformat()} from the audited JTM workspace without overwriting any Wave63 release.

Included:

- synchronized main manuscript, bilingual abstract, tables, legends and supplementary methods;
- registered GSE299759–GSE280135 same-patient CHROME analysis and 28-check independent replay;
- six 170×225-mm main figures, their six-page review PDF and published-prototype source locks;
- complete 59-page Supplementary Figures S1–S24 PDF and standalone S24 production files;
- all scripts, configuration locks, reports and reproducibility entry points;
- {structured_count} compact structured result/audit files and {figure_count} figure/replay assets;
- a byte-size and SHA-256 manifest for every packaged file.

Not included:

- H5AD, raw CEL/IDAT archives, large expression matrices or controlled-access data;
- a fabricated public repository URL, archival DOI, author list, funding statement or license;
- a full-pipeline bootstrap, which remains explicitly not run.

Evidence boundary:

The 44 CHROME pairs are already counted in GSE299759. They provide same-patient cross-omic convergence, not an independent cohort, added patients, independent prognostic validation or incremental clinical utility.
"""
    (RELEASE / "RELEASE_NOTES.md").write_text(notes, encoding="utf-8")
    metadata = {
        "release": RELEASE.name,
        "built_on": date.today().isoformat(),
        "main_figures": 6,
        "main_figure_panels": 31,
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


def write_manifest() -> pd.DataFrame:
    rows = []
    for path in sorted(RELEASE.rglob("*")):
        if path.is_file() and path.name != "MANIFEST_SHA256.tsv":
            rows.append({
                "relative_path": str(path.relative_to(RELEASE)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            })
    manifest = pd.DataFrame(rows)
    manifest.to_csv(RELEASE / "MANIFEST_SHA256.tsv", sep="\t", index=False)
    return manifest


def audit(manifest: pd.DataFrame) -> None:
    forbidden_suffixes = {".h5ad", ".h5", ".loom", ".cel", ".idat"}
    forbidden = [path for path in manifest["relative_path"] if Path(path).suffix.lower() in forbidden_suffixes]
    too_large = manifest.loc[manifest["bytes"] >= 100_000_000, "relative_path"].tolist()
    required = [
        "manuscript/main_manuscript_v1.md",
        "figures/jtm_main_figures_wave64_candidate/JTM_Main_Figures_1_to_6_wave64_candidate_review_copy.pdf",
        "figures/supplementary/Supplementary_Figures_S1-S24_complete.pdf",
        "results/wave64_submission_audit/wave64_submission_summary.json",
        "config/wave64_chrome_paired_analysis_lock.tsv",
        "config/wave64_six_figure_release_lock.tsv",
    ]
    missing = [relative for relative in required if not (RELEASE / relative).exists()]
    mismatches = []
    for row in manifest.itertuples(index=False):
        target = RELEASE / row.relative_path
        if not target.exists() or target.stat().st_size != row.bytes or sha256(target) != row.sha256:
            mismatches.append(row.relative_path)
    if forbidden or too_large or missing or mismatches:
        raise RuntimeError({
            "forbidden_data_files": forbidden,
            "files_at_least_100MB": too_large,
            "required_files_missing": missing,
            "manifest_mismatches": mismatches,
        })


def build_zip() -> None:
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for source in sorted(RELEASE.rglob("*")):
            if source.is_file():
                archive.write(source, Path(RELEASE.name) / source.relative_to(RELEASE))


def main() -> None:
    if RELEASE.exists() or ZIP_PATH.exists():
        raise FileExistsError("Wave64 release v1 already exists; audited releases are never overwritten.")
    RELEASE.mkdir(parents=True)
    copy_file(ROOT / "README.md")
    for relative in ["scripts", "config", "manuscript", "reproducibility", "reports"]:
        copy_tree(relative)
    structured_count = copy_compact_results()
    figure_count = copy_figure_assets()
    write_release_notes(structured_count, figure_count)
    manifest = write_manifest()
    audit(manifest)
    build_zip()
    print(json.dumps({
        "status": "PASS",
        "release_directory": str(RELEASE),
        "zip": str(ZIP_PATH),
        "manifest_entries": int(len(manifest)),
        "release_bytes": int(sum(path.stat().st_size for path in RELEASE.rglob("*") if path.is_file())),
        "zip_bytes": ZIP_PATH.stat().st_size,
        "zip_sha256": sha256(ZIP_PATH),
    }, indent=2))


if __name__ == "__main__":
    main()
