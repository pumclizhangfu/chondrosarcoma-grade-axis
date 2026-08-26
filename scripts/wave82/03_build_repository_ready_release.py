#!/usr/bin/env python3
"""Build the non-overwriting Wave82 local public-repository candidate."""

from __future__ import annotations

import importlib.util
import json
import shutil
import subprocess
from datetime import date
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release/wave82_repository_ready_v1"
ZIP_PATH = RELEASE.with_suffix(".zip")


def load_base():
    path = ROOT / "scripts/wave64/09_build_wave64_repository_release.py"
    spec = importlib.util.spec_from_file_location("wave82_repository_base", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.RELEASE = RELEASE
    module.ZIP_PATH = ZIP_PATH
    return module


BASE = load_base()


def copy_submission_figures() -> int:
    count = 0
    previous = ROOT / "release/wave81_stage5_journal_neutral_v4/figures"
    wave82 = ROOT / "figures/wave82_presubmission_readability"
    for figure in range(1, 7):
        for suffix in ["pdf", "tiff"]:
            source = (
                wave82 / f"Figure_{figure}_170x225mm_wave82_presubmission_v1.{suffix}"
                if figure in {2, 5, 6}
                else previous / f"Figure_{figure}.{suffix}"
            )
            BASE.copy_file(source, Path(f"figures/submission/Figure_{figure}.{suffix}"))
            count += 1
    BASE.copy_file(
        previous / "Supplementary_Figures_S1_to_S24.pdf",
        Path("figures/submission/Supplementary_Figures_S1_to_S24.pdf"),
    )
    count += 1
    for path in sorted((ROOT / "figures/wave82_presubmission_readability/panels").glob("*.pdf")):
        BASE.copy_file(path)
        count += 1
    BASE.copy_file(
        wave82 / "Figures_2_5_6_wave82_readability_review.pdf",
        Path("figures/review/Figures_2_5_6_wave82_readability_review.pdf"),
    )
    return count + 1


def write_notes(structured_count: int, figure_count: int) -> None:
    readme = """# Conventional central chondrosarcoma multi-omic study — repository candidate

This local package is the code-and-audit candidate for public archival upload. It contains the synchronized manuscript sources, analysis scripts, preregistered configuration locks, compact result tables, frozen model object, exact external-model replay inputs, production figures and SHA-256 manifest.

## Minimum replay

From the package root:

```bash
python3 reproducibility/replay_frozen_external_model.py
python3 scripts/wave82/01_build_presubmission_readability_figures.py
python3 scripts/wave82/02_run_final_numeric_consistency_audit.py
```

The first command reproduces every frozen external probability from the serialized PCA5+Ridge object. The second rebuilds Figures 2, 5 and 6 without refitting statistics or changing their published visual prototypes. The third runs the 37-check manuscript consistency audit.

## Data boundary

Raw CEL, IDAT and H5AD objects, large expression matrices and controlled-access data are not redistributed. Public accession identifiers and reconstruction entry points are provided in `config/data_manifest.tsv` and `reproducibility/analysis_entrypoints.tsv`. The included 47-sample, 30-gene standardized matrix is a compact replay object, not a substitute for the source dataset.

This local build intentionally has no fabricated repository URL, DOI or license. Those are assigned only after the authors select and upload to a public archival host.
"""
    (RELEASE / "README.md").write_text(readme, encoding="utf-8")
    notes = f"""# Wave82 repository-candidate release notes

Built on {date.today().isoformat()} without overwriting earlier audited packages.

- 55 sequential references and 71 citation contexts.
- Six main figures and 24 supplementary figures.
- Figures 2, 5 and 6 passed the submission-readability rebuild with minimum text sizes of at least 4.8 pt.
- Complete 113-workflow detail retained in Supplementary Figure S5 and Supplementary Table S4; the main Figure 2A shows all 12 classifier families.
- Frozen external-model NPZ, 30-gene replay matrix, prediction vector, seed/configuration records and environment snapshot included.
- {structured_count} compact structured result files and {figure_count} production/review figure assets included.
- No model refit, threshold change, palette change or new analysis was performed in this final revision.
"""
    (RELEASE / "RELEASE_NOTES.md").write_text(notes, encoding="utf-8")
    metadata = {
        "release": RELEASE.name,
        "built_on": date.today().isoformat(),
        "status": "local_repository_candidate",
        "main_figures": 6,
        "supplementary_figures": 24,
        "references": 55,
        "citation_contexts": 71,
        "numeric_consistency_checks": 37,
        "frozen_model_object_included": True,
        "external_probability_replay_included": True,
        "statistics_refit_in_final_revision": False,
        "raw_or_controlled_data_included": False,
        "public_repository_url_assigned": False,
        "archival_doi_assigned": False,
        "license_author_confirmation_required": True,
        "compact_result_files": structured_count,
        "figure_assets": figure_count,
    }
    (RELEASE / "RELEASE_METADATA.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def audit(manifest: pd.DataFrame) -> None:
    required = [
        "manuscript/main_manuscript_v1.md",
        "manuscript/figure_legends_v1.md",
        "reproducibility/analysis_entrypoints.tsv",
        "reproducibility/environment_wave82.md",
        "reproducibility/replay_frozen_external_model.py",
        "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_parameters.npz",
        "results/gate6/gate6_external_30gene_zscore.tsv.gz",
        "results/gate6/gate6_label_blind_predictions.tsv",
        "results/wave82_presubmission_minor_revision/final_numeric_consistency_report.tsv",
        "results/wave82_presubmission_readability/wave82_figure_readability_qc.tsv",
        "figures/submission/Figure_2.pdf",
        "figures/submission/Figure_5.pdf",
        "figures/submission/Figure_6.pdf",
        "figures/submission/Supplementary_Figures_S1_to_S24.pdf",
    ]
    missing = [path for path in required if not (RELEASE / path).exists()]
    forbidden_suffixes = {".h5ad", ".h5", ".loom", ".cel", ".idat"}
    forbidden = [path for path in manifest.relative_path if Path(path).suffix.lower() in forbidden_suffixes]
    mismatch = []
    for row in manifest.itertuples(index=False):
        path = RELEASE / row.relative_path
        if not path.exists() or path.stat().st_size != row.bytes or BASE.sha256(path) != row.sha256:
            mismatch.append(row.relative_path)
    if missing or forbidden or mismatch:
        raise RuntimeError({"missing": missing, "forbidden": forbidden, "manifest_mismatch": mismatch})


def main() -> None:
    if RELEASE.exists() or ZIP_PATH.exists():
        raise FileExistsError(f"Refusing to overwrite {RELEASE}")
    subprocess.run(["python3", str(ROOT / "reproducibility/replay_frozen_external_model.py")], check=True, cwd=ROOT)
    subprocess.run(["python3", str(ROOT / "scripts/wave82/02_run_final_numeric_consistency_audit.py")], check=True, cwd=ROOT)
    RELEASE.mkdir(parents=True)
    for relative in ["scripts", "config", "manuscript", "reproducibility", "reports"]:
        BASE.copy_tree(relative)
    structured_count = BASE.copy_compact_results()
    explicit = [
        ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_parameters.npz",
        ROOT / "results/gate6/gate6_external_30gene_zscore.tsv.gz",
        ROOT / "results/gate6/gate6_label_blind_predictions.tsv",
    ]
    for path in explicit:
        BASE.copy_file(path)
    figure_count = copy_submission_figures()
    write_notes(structured_count, figure_count)
    manifest = BASE.write_manifest()
    audit(manifest)
    BASE.build_zip()
    summary = {
        "status": "PASS",
        "release": str(RELEASE),
        "zip": str(ZIP_PATH),
        "manifest_entries": len(manifest),
        "release_bytes": sum(path.stat().st_size for path in RELEASE.rglob("*") if path.is_file()),
        "zip_bytes": ZIP_PATH.stat().st_size,
        "zip_sha256": BASE.sha256(ZIP_PATH),
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
