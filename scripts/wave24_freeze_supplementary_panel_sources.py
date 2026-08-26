#!/usr/bin/env python3
"""Freeze panel-level source assignments for Supplementary Figures S1-S22."""

from __future__ import annotations

import hashlib
import json
import re
import string
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
ASSIGNMENT = ROOT / "results/manuscript/figure_assignment.tsv"
ENGINEERING = ROOT / "results/jtm_supplementary_wave23/wave23_supplementary_pdf_engineering.tsv"
OUT = ROOT / "results/jtm_supplementary_wave24"
REPORT = ROOT / "reports/123_wave24_supplementary_panel_source_lock.md"
OUT.mkdir(parents=True, exist_ok=True)


def rel(path: Path) -> str:
    return str(path.relative_to(ROOT))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def humanize(path: str) -> str:
    stem = Path(path).stem
    stem = re.sub(r"^(?:G\d+_F\d+[A-Z]?_|figure_gate\d+_\d+_)", "", stem)
    return stem.replace("_", " ").strip()


OVERRIDES: dict[int, list[dict[str, object]]] = {
    1: [
        {"source_path": "results/gate1/figures/GSE184118_prefilter_QC_violin.pdf", "source_page": 1, "panel_title": "Pre-filter single-cell QC distributions", "sheet": 1},
        {"source_path": "results/gate2/figures/GSE184118_QC_cell_retention.pdf", "source_page": 1, "panel_title": "Cell retention through quality-control stages", "sheet": 1},
        {"source_path": "results/gate2/figures/GSE184118_postQC_QC_violin.pdf", "source_page": 1, "panel_title": "Post-QC singlet distributions", "sheet": 1},
    ],
    2: [
        {"source_path": "results/gate2/figures/GSE184118_atlas_UMAP.pdf", "source_page": 1, "panel_title": "Atlas UMAP by sample, histology and Leiden cluster", "sheet": 1},
        {"source_path": "results/gate2/figures/GSE184118_annotated_UMAP.pdf", "source_page": 1, "panel_title": "Broad-cell-type and preliminary-state annotations", "sheet": 1},
        {"source_path": "results/gate2/figures/GSE184118_broad_celltype_marker_dotplot.pdf", "source_page": 1, "panel_title": "Broad-cell-type marker expression", "sheet": 2},
        {"source_path": "results/gate2/figures/GSE184118_leiden06_marker_dotplot.pdf", "source_page": 1, "panel_title": "Leiden-cluster marker expression", "sheet": 2},
        {"source_path": "results/gate2/figures/GSE184118_broad_celltype_composition.pdf", "source_page": 1, "panel_title": "Patient-level broad-cell-type composition", "sheet": 3},
        {"source_path": "results/gate2/figures/GSE184118_malignancy_consensus_UMAP.pdf", "source_page": 1, "panel_title": "SCEVAN and lineage-plus-CNV malignant consensus", "sheet": 3},
        {"source_path": "results/gate2/figures/GSE184118_malignancy_consensus_composition.pdf", "source_page": 1, "panel_title": "Patient-level malignant-consensus composition", "sheet": 3},
    ],
    3: [
        {"source_path": "results/gate3/cnmf/GSE184118_balanced/GSE184118_balanced.k_selection.png", "source_page": 1, "panel_title": "Patient-balanced cNMF K selection", "sheet": 1},
        {"source_path": "results/gate3/figures/GSE184118_cnmf_top_gene_heatmap.pdf", "source_page": 1, "panel_title": "Original top-10-per-program heatmap", "sheet": 1},
        {"source_path": "results/gate3/figures/GSE184118_cnmf_patient_mean_usage_heatmap.pdf", "source_page": 1, "panel_title": "Patient-by-program mean usage", "sheet": 1},
        {"source_path": "results/gate3/figures/GSE184118_cnmf_patient_recurrence_barplot.pdf", "source_page": 1, "panel_title": "Program patient recurrence", "sheet": 2},
        {"source_path": "results/gate3/figures/GSE184118_cnmf_LOPO_stability_heatmap.pdf", "source_page": 1, "panel_title": "Leave-one-patient-out program stability", "sheet": 2},
        {"source_path": "results/gate3/figures/GSE184118_cnmf_alternate_draw_stability_heatmap.pdf", "source_page": 1, "panel_title": "Alternate patient-balanced draw stability", "sheet": 2},
        {"source_path": "results/gate3b/figures/GSE184118_gate3b_per_patient_K_selection.pdf", "source_page": 1, "panel_title": "Per-patient cNMF K selection", "sheet": 3},
        {"source_path": "results/gate3b/figures/GSE184118_gate3b_program_cosine_clustermap.pdf", "source_page": 1, "panel_title": "Cross-patient program cosine clustering", "sheet": 3},
        {"source_path": "results/gate3b/figures/GSE184118_gate3b_metaprogram_top_gene_heatmap.pdf", "source_page": 1, "panel_title": "Meta-program top-gene heatmap", "sheet": 4},
        {"source_path": "results/gate3b/figures/GSE184118_gate3b_metaprogram_patient_recurrence.pdf", "source_page": 1, "panel_title": "Meta-program patient recurrence", "sheet": 4},
        {"source_path": "results/gate3b/figures/GSE184118_gate3b_metaprogram_LOPO_heatmap.pdf", "source_page": 1, "panel_title": "Meta-program leave-one-patient-out stability", "sheet": 4},
    ],
    4: [
        {"source_path": f"figures/gate4/figure_gate4_{index:02d}_{suffix}.pdf", "source_page": 1, "panel_title": title, "sheet": sheet}
        for index, suffix, title, sheet in [
            (1, "raw_intensity_boxplot", "Raw-intensity distributions", 1),
            (2, "post_rma_boxplot", "Post-RMA distributions", 1),
            (3, "post_rma_density", "Post-RMA density", 1),
            (4, "pca_histology_grade", "PCA by histology and grade", 1),
            (5, "pca_center", "PCA by center", 2),
            (6, "sample_correlation_heatmap", "Sample correlation heatmap", 2),
            (7, "qc_metric_heatmap", "Sample QC-metric heatmap", 2),
            (8, "pca_development_G2_G3", "Development G2/G3 PCA", 2),
        ]
    ],
    16: [
        {"source_path": "figures/gate19/G19_F01_bulk_tme_grade_boxplots.pdf", "source_page": 1, "panel_title": "Complete deconvolution grade comparisons", "sheet": 1},
        {"source_path": "figures/gate19/G19_F02_bulk_tme_consensus_heatmap.pdf", "source_page": 1, "panel_title": "Complete method-by-cohort TME consensus", "sheet": 1},
        {"source_path": "figures/gate19/G19_F03_liana_recurrent_dotplot.pdf", "source_page": 1, "panel_title": "Complete patient-recurrent LIANA contrasts", "sheet": 2},
        {"source_path": "figures/gate19/G19_F04_cellchat_standard_circle.pdf", "source_page": 1, "panel_title": "CellChat aggregate interaction circle", "sheet": 2},
    ],
}


def s19_override() -> list[dict[str, object]]:
    panels: list[dict[str, object]] = [{
        "source_path": "figures/gate14/G14_F01_MR_forest.pdf",
        "source_page": 1,
        "panel_title": "Complete 13-gene MR table-forest",
        "sheet": 1,
    }]
    source = "figures/gate14/G14_F05_coloc_regional_scatter.pdf"
    path = ROOT / source
    page_count = fitz.open(path).page_count if path.exists() else 20
    for page in range(1, page_count + 1):
        panels.append({
            "source_path": source,
            "source_page": page,
            "panel_title": f"Regional MR-colocalization panel {page}",
            "sheet": 2 + (page - 1) // 4,
        })
    return panels


OVERRIDES[19] = s19_override()

AUTO_SHEET_PLANS: dict[int, list[int]] = {
    5: [1, 2, 2, 3, 3, 3, 4, 4],
    6: [1, 1, 2, 2],
    7: [1, 1, 2, 2, 2],
    8: [1, 1, 2, 2, 3, 3],
    9: [1, 1, 2, 2, 3, 3, 4, 4],
    10: [1, 1],
    11: [1, 1, 2, 2, 3, 3],
    12: [1, 1, 2, 2, 3, 3, 4, 4],
    13: [1, 1, 2, 2],
    14: [1, 2, 2],
    15: [1, 1],
    17: [1],
    18: [1, 1, 2, 2],
    20: [1, 1, 2, 2],
    21: [1, 2],
    22: [1, 1],
}


def assignment_rows() -> dict[int, pd.Series]:
    frame = pd.read_csv(ASSIGNMENT, sep="\t")
    frame = frame.loc[frame.location.eq("Supplement")]
    result = {}
    for _, row in frame.iterrows():
        match = re.fullmatch(r"Figure S(\d+)", str(row["item"]))
        if match:
            result[int(match.group(1))] = row
    return result


def default_panels(row: pd.Series) -> list[dict[str, object]]:
    panels = []
    for raw in str(row.source_path).split(";"):
        source = raw.strip().rstrip("/")
        if not source:
            continue
        path = ROOT / source
        if path.is_dir():
            raise RuntimeError(f"Unfrozen directory-level source remains: {source}")
        page_count = 1
        if path.exists() and path.suffix.lower() == ".pdf":
            with fitz.open(path) as document:
                page_count = document.page_count
        for page in range(1, page_count + 1):
            panels.append({
                "source_path": source,
                "source_page": page,
                "panel_title": humanize(source) + (f" — page {page}" if page_count > 1 else ""),
                "sheet": 1,
            })
    return panels


def engineering_lookup() -> dict[str, dict[str, object]]:
    if not ENGINEERING.exists():
        return {}
    frame = pd.read_csv(ENGINEERING, sep="\t")
    return frame.set_index("path").to_dict("index")


def main() -> None:
    assignments = assignment_rows()
    if set(assignments) != set(range(1, 23)):
        raise RuntimeError(f"Expected S1-S22 assignments, observed {sorted(assignments)}")
    engineering = engineering_lookup()
    rows: list[dict[str, object]] = []

    for number in range(1, 23):
        assignment = assignments[number]
        # Avoid eagerly evaluating ``default_panels`` for figures with an
        # explicit panel-level override.  Several legacy assignment rows point
        # to directories; their overrides are the frozen file-level sources.
        panels = OVERRIDES[number] if number in OVERRIDES else default_panels(assignment)
        if number in AUTO_SHEET_PLANS:
            plan = AUTO_SHEET_PLANS[number]
            if len(plan) != len(panels):
                raise RuntimeError(
                    f"Figure S{number} sheet plan has {len(plan)} positions for {len(panels)} panels"
                )
            for panel, sheet in zip(panels, plan):
                panel["sheet"] = sheet
        if len(panels) > len(string.ascii_uppercase):
            raise RuntimeError(f"Figure S{number} exceeds A-Z panel labels")
        for index, panel in enumerate(panels):
            path = ROOT / str(panel["source_path"])
            exists = path.is_file()
            source_pages = None
            page_valid = False
            file_hash = ""
            if exists:
                file_hash = sha256(path)
                if path.suffix.lower() == ".pdf":
                    with fitz.open(path) as document:
                        source_pages = document.page_count
                else:
                    source_pages = 1
                page_valid = int(panel["source_page"]) <= int(source_pages)
            tech = engineering.get(str(panel["source_path"]), {})
            warnings = []
            if tech:
                if not bool(tech.get("all_fonts_embedded", True)):
                    warnings.append("unembedded_fonts")
                min_text = tech.get("min_text_pt")
                if pd.notna(min_text) and float(min_text) < 6:
                    warnings.append("source_text_below_6pt")
                overflow = tech.get("text_spans_outside")
                if pd.notna(overflow) and float(overflow) > 0:
                    warnings.append("source_text_overflow")

            if not exists:
                source_status = "MISSING_SOURCE"
            elif not page_valid:
                source_status = "INVALID_PAGE"
            elif warnings:
                source_status = "READY_REEXPORT_REQUIRED"
            else:
                source_status = "READY"
            rows.append({
                "figure": f"Figure S{number}",
                "figure_number": number,
                "panel": string.ascii_uppercase[index],
                "sheet": int(panel["sheet"]),
                "source_path": panel["source_path"],
                "source_page": int(panel["source_page"]),
                "source_page_count": source_pages,
                "panel_title": panel["panel_title"],
                "source_exists": exists,
                "page_valid": page_valid,
                "source_sha256": file_hash,
                "technical_warnings": ";".join(warnings),
                "source_status": source_status,
                "scientific_role": assignment.manuscript_message,
                "evidence_status": assignment.evidence_status,
                "published_visual_prototype": assignment.published_visual_prototype,
                "palette_rule": assignment.palette_rule,
            })

    lock = pd.DataFrame(rows)
    lock.to_csv(OUT / "wave24_supplementary_panel_source_lock.tsv", sep="\t", index=False)

    source_summary = (
        lock.groupby(["figure_number", "figure"], as_index=False)
        .agg(
            panels=("panel", "size"),
            sheets=("sheet", "max"),
            ready=("source_exists", "sum"),
            missing=("source_exists", lambda values: int((~values).sum())),
            reexport_required=("source_status", lambda values: int((values == "READY_REEXPORT_REQUIRED").sum())),
        )
    )
    source_summary.to_csv(OUT / "wave24_supplementary_figure_source_summary.tsv", sep="\t", index=False)

    missing = lock.loc[~lock.source_exists]
    unresolved_directory_rows = int(
        sum(
            (ROOT / part.strip().rstrip("/")).is_dir()
            for row in assignments.values()
            for part in str(row.source_path).split(";")
            if part.strip()
        )
    )
    summary = {
        "figures_locked": int(source_summary.shape[0]),
        "panels_locked": int(lock.shape[0]),
        "panels_present": int(lock.source_exists.sum()),
        "panels_missing": int((~lock.source_exists).sum()),
        "figures_with_missing_sources": sorted(lock.loc[~lock.source_exists, "figure_number"].unique().astype(int).tolist()),
        "directory_level_assignments_remaining": unresolved_directory_rows,
        "panels_requiring_source_reexport": int((lock.source_status == "READY_REEXPORT_REQUIRED").sum()),
        "s19_regional_pages": int((lock.figure_number.eq(19) & lock.source_path.str.contains("G14_F05_coloc")).sum()),
        "planned_continuation_sheets": int(source_summary.sheets.sum()),
    }
    (OUT / "wave24_supplementary_panel_source_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    if missing.empty:
        resolution_text = (
            "All 123 panel positions now have concrete source files. Figure S3 was restored by "
            "rebuilding the original GSE184118 count object, recovering the frozen strict-cohort "
            "cell annotations by exact cell ID, and rerunning the locked Gate 3/Gate 3b pipelines."
        )
        s3_heading = "## Figure S3 recovery complete"
        s3_body = (
            "All 11 Gate 3/Gate 3b panels are present across four continuation sheets. "
            "No panel was reconstructed from prose or rounded report values."
        )
        next_action = (
            "Assemble the four Figure S3 continuation sheets and draft the complete S1-S22 legends "
            "from the fully resolved lock."
        )
    else:
        unresolved_figures = ", ".join(
            f"S{x}" for x in sorted(missing["figure_number"].unique().astype(int))
        )
        resolution_text = (
            f"Unresolved source files remain in {unresolved_figures} ({len(missing)} panel positions). "
            "All directory-level selections for S1, S2, S4, S16 and S19 are explicit files and page ranges."
        )
        s3_heading = "## Figure S3 recovery boundary"
        s3_body = (
            "Missing Gate 3/Gate 3b panels must be restored from an archive or regenerated from the "
            "locked raw-count pipeline. No panel may be reconstructed from prose or rounded report values."
        )
        next_action = "Complete source recovery before assembling the affected supplementary sheets."

    lines = [
        "# Wave 24: supplementary panel-source lock",
        "",
        "## Outcome",
        "",
        f"Panel-level source order is now frozen for all 22 supplementary figures ({len(lock)} panel positions). "
        f"Sources are present for {int(lock.source_exists.sum())}/{len(lock)} positions.",
        "",
        resolution_text,
        "",
        "## Newly frozen groups",
        "",
        "| Figure | Panels | Planned sheets | Frozen content |",
        "|---|---:|---:|---|",
        "| S1 | 3 | 1 | pre-filter QC, retention, post-QC singlets |",
        "| S2 | 7 | 3 | atlas/annotation UMAPs, marker dot plots, composition, malignant consensus |",
        "| S4 | 8 | 2 | raw/RMA distributions, PCA, correlation and QC heatmaps |",
        "| S16 | 4 | 2 | full deconvolution, full consensus, full LIANA and CellChat |",
        "| S19 | 21 | 6 | one complete MR forest plus all 20 vector regional panels |",
        "",
        "Using continuation sheets prevents unreadable compression. Panel letters remain continuous within each figure, and existing plot grammars and palettes remain unchanged.",
        "",
        s3_heading,
        "",
        s3_body,
        "",
        "## Engineering consequence",
        "",
        f"{summary['panels_requiring_source_reexport']} present panel positions inherit at least one source-PDF warning (font embedding, <6-pt source text or overflow). "
        "They remain scientifically valid sources, but final supplementary composites must be re-exported or rebuilt rather than concatenated unchanged.",
        "",
        "## Machine-readable lock",
        "",
        "- `results/jtm_supplementary_wave24/wave24_supplementary_panel_source_lock.tsv`",
        "- `results/jtm_supplementary_wave24/wave24_supplementary_figure_source_summary.tsv`",
        "- `results/jtm_supplementary_wave24/wave24_supplementary_panel_source_summary.json`",
        "",
        "## Next action",
        "",
        next_action,
    ]
    REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(source_summary.to_string(index=False))
    print(json.dumps(summary, indent=2))
    print(rel(REPORT))


if __name__ == "__main__":
    main()
