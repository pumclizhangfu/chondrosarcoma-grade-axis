#!/usr/bin/env python3
"""Independently validate the Wave81 journal-neutral release."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import zipfile
from pathlib import Path

from docx import Document


ROOT = Path(__file__).resolve().parents[2]
RELEASE = ROOT / "release" / "wave81_stage5_journal_neutral_v4"
ZIP_PATH = RELEASE.with_suffix(".zip")
PREVIOUS = ROOT / "release" / "wave75_stage5_journal_neutral_v3"
OUT = ROOT / "results" / "wave81_proliferation_evidence_convergence"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    checks: list[dict[str, object]] = []

    def check(name: str, passed: bool, observed: object, expected: object) -> None:
        checks.append(
            {"check": name, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected}
        )

    main_text = (RELEASE / "manuscript" / "Main_Manuscript_Clean.md").read_text(encoding="utf-8")
    supp_text = (RELEASE / "manuscript" / "Supplementary_Material.md").read_text(encoding="utf-8")
    refs = len(re.findall(r"^\d+\.\s", main_text.split("## References", 1)[1], flags=re.MULTILINE))
    citations = len(
        re.findall(
            r"\[(?:\d+(?:\s*[–-]\s*\d+)?(?:\s*,\s*\d+)*)\]",
            main_text.split("## References", 1)[0],
        )
    )
    check("reference_count", refs == 54, refs, 54)
    check("citation_contexts", citations == 65, citations, 65)

    process_pattern = re.compile(r"\b(?:wave\d*|gate|gates|audit|audited|auditing|provisional)\b", re.IGNORECASE)
    submission_md = list((RELEASE / "manuscript").glob("*.md"))
    process_hits = sum(len(process_pattern.findall(path.read_text(encoding="utf-8"))) for path in submission_md)
    check("submission_process_terms", process_hits == 0, process_hits, 0)
    check("supplementary_s18", "Supplementary Table S18" in supp_text, int("Supplementary Table S18" in supp_text), 1)

    # Numeric contracts against the primary tabular results.
    concordance = rows(
        ROOT
        / "results"
        / "wave78_cross_cohort_transcriptome_concordance"
        / "wave78_effect_concordance_metrics.tsv"
    )
    global_row = next(row for row in concordance if row["stratum"] == "all_genes")
    cycle_row = next(row for row in concordance if row["stratum"] == "E2F_G2M_union")
    check("global_rho_contract", round(float(global_row["spearman_rho"]), 3) == 0.178, round(float(global_row["spearman_rho"]), 3), 0.178)
    check("global_direction_contract", round(100 * float(global_row["same_direction_fraction"]), 1) == 57.1, round(100 * float(global_row["same_direction_fraction"]), 1), 57.1)
    check("cycle_direction_n_contract", int(cycle_row["same_direction_n"]) == 242, int(cycle_row["same_direction_n"]), 242)
    check("cycle_direction_q_contract", round(float(cycle_row["same_direction_permutation_p_BH"]), 3) == 0.016, round(float(cycle_row["same_direction_permutation_p_BH"]), 3), 0.016)

    universe = {row["item"]: row["value"] for row in rows(ROOT / "results" / "wave80_extended_cell_cycle_ablation" / "wave80_gene_universe_audit.tsv")}
    check("extended_union_contract", int(universe["extended_union_unique_genes"]) == 2196, universe["extended_union_unique_genes"], 2196)
    check("measurable_union_contract", int(universe["extended_cycle_measurable_genes"]) == 2070, universe["extended_cycle_measurable_genes"], 2070)
    check("model30_overlap_contract", int(universe["original_Model30_inside_extended_union"]) == 23, universe["original_Model30_inside_extended_union"], 23)

    metrics = rows(ROOT / "results" / "wave80_extended_cell_cycle_ablation" / "wave80_external_model_metrics.tsv")
    by_model = {row["model"]: row for row in metrics}
    check("cycle_only_auroc_contract", round(float(by_model["ExtendedCycleOnly_PCA5_Ridge"]["AUROC"]), 3) == 0.684, round(float(by_model["ExtendedCycleOnly_PCA5_Ridge"]["AUROC"]), 3), 0.684)
    check("cycle_excluded_auroc_contract", round(float(by_model["ExtendedCycleExcluded_PCA5_Ridge"]["AUROC"]), 3) == 0.607, round(float(by_model["ExtendedCycleExcluded_PCA5_Ridge"]["AUROC"]), 3), 0.607)

    paired = rows(ROOT / "results" / "wave80_extended_cell_cycle_ablation" / "wave80_external_paired_differences.tsv")
    paired_row = next(
        row
        for row in paired
        if row["reference"] == "Original_Model30" and row["comparator"] == "ExtendedCycleOnly_PCA5_Ridge"
    )
    check("paired_delta_contract", round(float(paired_row["delta_AUROC"]), 3) == 0.011, round(float(paired_row["delta_AUROC"]), 3), 0.011)
    check("paired_interval_crosses_zero", float(paired_row["delta_AUROC_ci_low"]) < 0 < float(paired_row["delta_AUROC_ci_high"]), f"{paired_row['delta_AUROC_ci_low']} to {paired_row['delta_AUROC_ci_high']}", "crosses zero")

    # Every DOCX must reopen.
    docx_files = sorted((RELEASE / "manuscript").glob("*.docx"))
    docx_ok = 0
    for path in docx_files:
        document = Document(path)
        if len(document.paragraphs) + len(document.tables) > 0:
            docx_ok += 1
    check("docx_reopen", docx_ok == 9, docx_ok, 9)

    figure_names = [
        *(f"Figure_{idx}.{extension}" for idx in range(1, 7) for extension in ("pdf", "tiff")),
        "Main_Figures_1_to_6_Review.pdf",
        "Supplementary_Figures_S1_to_S24.pdf",
    ]
    identical = sum(
        sha256(RELEASE / "figures" / name) == sha256(PREVIOUS / "figures" / name) for name in figure_names
    )
    check("frozen_figure_identity", identical == len(figure_names), identical, len(figure_names))

    manifest = rows(RELEASE / "MANIFEST_SHA256.tsv")
    manifest_ok = 0
    for row in manifest:
        path = RELEASE / row["path"]
        if path.exists() and path.stat().st_size == int(row["bytes"]) and sha256(path) == row["sha256"]:
            manifest_ok += 1
    check("manifest_hashes", manifest_ok == len(manifest), manifest_ok, len(manifest))

    directory_files = sorted(path.relative_to(RELEASE).as_posix() for path in RELEASE.rglob("*") if path.is_file())
    with zipfile.ZipFile(ZIP_PATH) as archive:
        bad_zip = archive.testzip()
        prefix = RELEASE.name + "/"
        zip_files = sorted(name[len(prefix):] for name in archive.namelist() if name.startswith(prefix) and not name.endswith("/"))
        zip_payload_ok = 0
        for relative in zip_files:
            if archive.read(prefix + relative) == (RELEASE / relative).read_bytes():
                zip_payload_ok += 1
    check("zip_crc", bad_zip is None, bad_zip or "none", "none")
    check("zip_file_set", zip_files == directory_files, len(zip_files), len(directory_files))
    check("zip_payload_identity", zip_payload_ok == len(directory_files), zip_payload_ok, len(directory_files))

    OUT.mkdir(parents=True, exist_ok=True)
    output_tsv = OUT / "wave81_delivery_validation.tsv"
    with output_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["check", "status", "observed", "expected"], delimiter="\t")
        writer.writeheader()
        writer.writerows(checks)
    summary = {
        "status": "PASS" if all(row["status"] == "PASS" for row in checks) else "FAIL",
        "checks_passed": sum(row["status"] == "PASS" for row in checks),
        "checks_total": len(checks),
        "release": str(RELEASE),
        "zip": str(ZIP_PATH),
        "zip_sha256": sha256(ZIP_PATH),
    }
    (OUT / "wave81_delivery_validation.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    if summary["status"] != "PASS":
        raise SystemExit("Validation failed")


if __name__ == "__main__":
    main()
