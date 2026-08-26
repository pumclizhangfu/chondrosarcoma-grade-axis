#!/usr/bin/env python3
"""Build a compact, upload-ready Wave63 code release without raw matrices.

The release preserves source-relative paths for code, configuration, compact
audit tables and the vector panels needed to replay Wave63C. Large expression
objects and controlled data are deliberately excluded and documented.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from datetime import date
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release" / "jtm_wave63_repository_ready_v4"
ZIP_PATH = ROOT / "release" / "jtm_wave63_repository_ready_v4.zip"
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


def copy_tree(relative: str) -> None:
    source_root = ROOT / relative
    for source in sorted(source_root.rglob("*")):
        if not source.is_file() or any(part in EXCLUDED_PARTS for part in source.parts):
            continue
        copy_file(source)


def copy_compact_results() -> int:
    copied = 0
    for source in sorted((ROOT / "results").rglob("*")):
        if not source.is_file() or source.suffix.lower() not in STRUCTURED_SUFFIXES:
            continue
        if source.stat().st_size > STRUCTURED_LIMIT and "wave63_" not in str(source):
            continue
        copy_file(source)
        copied += 1
    return copied


def copy_figure_assets() -> int:
    copied: set[Path] = set()
    figure1 = ROOT / "figures/jtm_main_figure1_wave52/Figure_1_170x225mm_JTM_wave52_five_panel_v1.pdf"
    copy_file(figure1, Path("figures/main/Figure_1.pdf")); copied.add(figure1)

    candidate = ROOT / "figures/jtm_main_figures_wave63c_candidate"
    for source in sorted(candidate.iterdir()):
        if source.is_file() and source.suffix.lower() in {".pdf", ".png"}:
            copy_file(source, Path("figures/main") / source.name)
            copy_file(source)
            copied.add(source)

    lock = pd.read_csv(ROOT / "config/wave63_main_figure_hierarchy_prototype_lock.tsv", sep="\t")
    for relative in sorted(set(lock["source_asset"].astype(str))):
        source = ROOT / relative
        copy_file(source)
        copied.add(source)

    supplementary = ROOT / "results/jtm_supplementary_wave62/final/Supplementary_Figures_S1-S23_complete.pdf"
    copy_file(supplementary, Path("figures/supplementary/Supplementary_Figures_S1-S23_complete.pdf"))
    copied.add(supplementary)
    return len(copied)


def write_release_notes(compact_count: int, figure_count: int) -> None:
    content = f"""# Wave63 local repository-ready release

Built on {date.today().isoformat()} from the audited project workspace.

Included:

- all scripts, configuration locks, manuscript files and reports;
- {compact_count} compact structured result/audit files (maximum 250 kB, with all Wave63 tables retained);
- {figure_count} main/supplementary or locked-prototype figure assets;
- a SHA-256 manifest for every packaged file.

Not included:

- H5AD, raw CEL/IDAT archives, expression matrices and large intermediate objects;
- controlled-access data;
- a fabricated public URL, DOI or author-selected software license.

Use `config/data_manifest.tsv` to retrieve public source data and `reproducibility/analysis_entrypoints.tsv` to identify the corresponding reconstruction stage. Before public upload, complete the unchecked items in `reproducibility/PUBLIC_RELEASE_CHECKLIST.md`.
"""
    (RELEASE / "RELEASE_NOTES.md").write_text(content, encoding="utf-8")
    metadata = {
        "release": "jtm_wave63_repository_ready_v4",
        "built_on": date.today().isoformat(),
        "raw_or_expression_matrices_included": False,
        "public_repository_url_assigned": False,
        "archival_doi_assigned": False,
        "compact_result_files": compact_count,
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
    if forbidden or too_large:
        raise RuntimeError({"forbidden_data_files": forbidden, "files_at_least_100MB": too_large})
    for row in manifest.itertuples(index=False):
        target = RELEASE / row.relative_path
        if target.stat().st_size != row.bytes or sha256(target) != row.sha256:
            raise RuntimeError(f"Manifest replay failed: {row.relative_path}")


def build_zip() -> None:
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for source in sorted(RELEASE.rglob("*")):
            if source.is_file():
                archive.write(source, Path(RELEASE.name) / source.relative_to(RELEASE))


def main() -> None:
    if RELEASE.exists() or ZIP_PATH.exists():
        raise FileExistsError("Release v4 already exists; do not overwrite an auditable release.")
    RELEASE.mkdir(parents=True)
    copy_file(ROOT / "README.md")
    for relative in ["scripts", "config", "manuscript", "reproducibility", "reports"]:
        copy_tree(relative)
    compact_count = copy_compact_results()
    figure_count = copy_figure_assets()
    write_release_notes(compact_count, figure_count)
    manifest = write_manifest()
    audit(manifest)
    build_zip()
    print(json.dumps({
        "status": "PASS",
        "release_directory": str(RELEASE),
        "zip": str(ZIP_PATH),
        "files": int(len(manifest) + 1),
        "release_bytes": int(sum(path.stat().st_size for path in RELEASE.rglob("*") if path.is_file())),
        "zip_bytes": ZIP_PATH.stat().st_size,
        "zip_sha256": sha256(ZIP_PATH),
    }, indent=2))


if __name__ == "__main__":
    main()
