#!/usr/bin/env python3
"""Audit Wave 28 final-size re-exports and build the upgraded source lock."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
BASE_LOCK = ROOT / "results" / "jtm_supplementary_wave24" / "wave24_supplementary_panel_source_lock.tsv"
OUT = ROOT / "results" / "jtm_supplementary_wave28"
REEXPORT = OUT / "reexports"
PREVIEW = REEXPORT / "rendered_previews_300dpi"
LOCK_OUT = OUT / "wave28_upgraded_supplementary_panel_source_lock.tsv"
AUDIT_OUT = OUT / "wave28_reexport_engineering_audit.tsv"
INPUT_OUT = OUT / "wave28_reexport_input_fingerprints.tsv"
SUMMARY_OUT = OUT / "wave28_reexport_and_source_lock_summary.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def font_audit(document: fitz.Document, page_index: int) -> tuple[int, int]:
    fonts = document.get_page_fonts(page_index, full=True)
    unembedded = 0
    for font in fonts:
        xref = int(font[0])
        if xref <= 0:
            unembedded += 1
            continue
        try:
            if not document.extract_font(xref)[3]:
                unembedded += 1
        except RuntimeError:
            unembedded += 1
    return len(fonts), unembedded


def inspect_page(path: Path, page_number: int, panel_key: str) -> dict[str, object]:
    with fitz.open(path) as document:
        page = document[page_number - 1]
        sizes: list[float] = []
        outside = 0
        for block in page.get_text("dict").get("blocks", []):
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    if not span.get("text", "").strip():
                        continue
                    sizes.append(float(span["size"]))
                    if not page.rect.contains(fitz.Rect(span["bbox"])):
                        outside += 1
        resources, unembedded = font_audit(document, page_number - 1)
        pixmap = page.get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
        preview_path = PREVIEW / f"{panel_key}_300dpi.png"
        pixmap.save(preview_path)
        return {
            "panel_key": panel_key,
            "source_path": str(path.relative_to(ROOT)),
            "source_page": page_number,
            "source_page_count": document.page_count,
            "source_sha256": sha256(path),
            "width_mm": page.rect.width * 25.4 / 72,
            "height_mm": page.rect.height * 25.4 / 72,
            "min_text_pt": min(sizes) if sizes else None,
            "text_spans_outside": outside,
            "font_resources": resources,
            "unembedded_fonts": unembedded,
            "preview_path": str(preview_path.relative_to(ROOT)),
        }


def replacement_map() -> dict[str, tuple[Path, int]]:
    mapping: dict[str, tuple[Path, int]] = {
        "S4A": (REEXPORT / "S04_A_raw_intensity_boxplot_finalsize.pdf", 1),
        "S4B": (REEXPORT / "S04_B_post_RMA_boxplot_finalsize.pdf", 1),
        "S4C": (REEXPORT / "S04_C_post_RMA_density_finalsize.pdf", 1),
        "S4D": (REEXPORT / "S04_D_pca_histology_grade_finalsize.pdf", 1),
        "S4E": (REEXPORT / "S04_E_pca_center_finalsize.pdf", 1),
        "S4F": (REEXPORT / "S04_F_sample_correlation_heatmap_finalsize.pdf", 1),
        "S4G": (REEXPORT / "S04_G_qc_metric_heatmap_finalsize.pdf", 1),
        "S4H": (REEXPORT / "S04_H_pca_development_G2_G3_finalsize.pdf", 1),
        "S5A": (REEXPORT / "S05_A_113_workflow_repeat_AUROC_finalsize.pdf", 1),
        "S5B": (REEXPORT / "S05_B_113_workflow_AUROC_dotplot_finalsize.pdf", 1),
        "S5C": (REEXPORT / "S05_C_113_workflow_feature_count_finalsize.pdf", 1),
        "S16A": (REEXPORT / "S16_A_bulk_TME_grade_boxplots_finalsize.pdf", 1),
    }
    regional = REEXPORT / "S19_B-U_coloc_regional_scatter_finalsize.pdf"
    for page_number, panel in enumerate("BCDEFGHIJKLMNOPQRSTU", start=1):
        mapping[f"S19{panel}"] = (regional, page_number)
    return mapping


def input_files() -> list[Path]:
    return [
        ROOT / "results/gate4/emtab7264_four_modal_core_sample_map.tsv",
        ROOT / "results/gate4/emtab7264_raw_sampled_log2_intensity.tsv.gz",
        ROOT / "results/gate4/emtab7264_rma_unambiguous_gene_matrix.tsv.gz",
        ROOT / "results/gate4/emtab7264_pca_scores.tsv",
        ROOT / "results/gate4/emtab7264_pca_explained_variance.tsv",
        ROOT / "results/gate4/emtab7264_sample_qc.tsv",
        ROOT / "results/gate4/emtab7264_top2000_variable_genes.tsv",
        ROOT / "config/gate5_113_workflow_registry.tsv",
        ROOT / "results/gate5_full_benchmark/gate5_113_workflow_performance_with_ci.tsv",
        ROOT / "results/gate5_full_benchmark/gate5_113_outer_predictions.tsv.gz",
        ROOT / "results/gate19/gate19_bulk_boxplot_source.tsv",
        ROOT / "results/gate14/gate14_coloc_summary.tsv",
        ROOT / "results/gate14/gate14_coloc_harmonized_regions.tsv.gz",
        ROOT / "config/gate14_published_palette.tsv",
    ]


def scientific_checks() -> dict[str, bool]:
    metadata = pd.read_csv(ROOT / "results/gate4/emtab7264_four_modal_core_sample_map.tsv", sep="\t")
    grade = metadata["Characteristics[tumor grading]"].astype(str)
    endpoint = metadata.development_endpoint.astype(str).str.lower().eq("true")
    registry = pd.read_csv(ROOT / "config/gate5_113_workflow_registry.tsv", sep="\t")
    performance = pd.read_csv(
        ROOT / "results/gate5_full_benchmark/gate5_113_workflow_performance_with_ci.tsv", sep="\t"
    )
    box = pd.read_csv(ROOT / "results/gate19/gate19_bulk_boxplot_source.tsv", sep="\t")
    coloc = pd.read_csv(ROOT / "results/gate14/gate14_coloc_summary.tsv", sep="\t")
    regional = pd.read_csv(OUT / "wave28_S19_regional_page_manifest.tsv", sep="\t")
    eligible = coloc.loc[
        coloc.n_overlap.ge(100) & coloc.coloc_status.isin(["COLOC_PASS", "COLOC_FAIL"])
    ].reset_index(drop=True)
    same_regional_order = (
        regional[["gene_symbol", "tissue"]].astype(str).reset_index(drop=True)
        .equals(eligible[["gene_symbol", "tissue"]].astype(str).reset_index(drop=True))
    )
    same_regional_n = regional.n_overlap.astype(int).tolist() == eligible.n_overlap.astype(int).tolist()
    return {
        "gate4_core_samples_102": len(metadata) == 102,
        "gate4_development_G2_39": int((endpoint & grade.eq("G2")).sum()) == 39,
        "gate4_development_G3_17": int((endpoint & grade.eq("G3")).sum()) == 17,
        "gate5_registry_113": registry.shape[0] == 113,
        "gate5_performance_rows_113": performance.shape[0] == 113,
        "gate16_boxplot_source_nonempty": box.shape[0] > 0,
        "gate19_regional_panels_20": regional.shape[0] == 20,
        "gate19_regional_order_matches_frozen_summary": same_regional_order,
        "gate19_regional_overlap_counts_match": same_regional_n,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    PREVIEW.mkdir(parents=True, exist_ok=True)
    base = pd.read_csv(BASE_LOCK, sep="\t")
    replacements = replacement_map()
    if len(replacements) != 32:
        raise RuntimeError(f"Expected 32 priority re-exports, observed {len(replacements)}")
    for path, _ in replacements.values():
        if not path.exists():
            raise FileNotFoundError(path)

    audit_rows = [
        inspect_page(path, page_number, key)
        for key, (path, page_number) in replacements.items()
    ]
    audit = pd.DataFrame(audit_rows).sort_values("panel_key").reset_index(drop=True)
    audit["engineering_ready"] = (
        audit.unembedded_fonts.eq(0)
        & audit.text_spans_outside.eq(0)
        & audit.min_text_pt.ge(4.5)
    )
    audit.to_csv(AUDIT_OUT, sep="\t", index=False)

    fingerprints = pd.DataFrame(
        [
            {
                "file": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for path in input_files()
        ]
    )
    fingerprints.to_csv(INPUT_OUT, sep="\t", index=False)

    upgraded = base.copy()
    upgraded["upgrade_parent_source_path"] = upgraded.source_path
    upgraded["upgrade_parent_sha256"] = upgraded.source_sha256
    upgraded["upgrade_type"] = "UNCHANGED_WAVE24_LOCK"
    upgraded["upgrade_wave"] = ""
    upgraded["upgraded_source_min_text_pt"] = pd.NA
    upgraded["upgraded_source_width_mm"] = pd.NA
    upgraded["upgraded_source_height_mm"] = pd.NA

    # Give dense panels more continuation-sheet area without changing panel order.
    s4_sheet = {"A": 1, "B": 1, "C": 2, "D": 2, "E": 3, "F": 3, "G": 4, "H": 4}
    for panel, sheet in s4_sheet.items():
        upgraded.loc[(upgraded.figure_number == 4) & upgraded.panel.eq(panel), "sheet"] = sheet
    s16_sheet = {"A": 1, "B": 2, "C": 3, "D": 3}
    for panel, sheet in s16_sheet.items():
        upgraded.loc[(upgraded.figure_number == 16) & upgraded.panel.eq(panel), "sheet"] = sheet

    audit_by_key = audit.set_index("panel_key")
    for key, (path, page_number) in replacements.items():
        if key.startswith("S19"):
            figure_number, panel = 19, key[3:]
        elif key.startswith("S16"):
            figure_number, panel = 16, key[3:]
        else:
            figure_number, panel = int(key[1]), key[2:]
        mask = upgraded.figure_number.eq(figure_number) & upgraded.panel.eq(panel)
        if mask.sum() != 1:
            raise RuntimeError(f"Lock row not uniquely resolved for {key}")
        item = audit_by_key.loc[key]
        warnings = []
        if int(item.unembedded_fonts) > 0:
            warnings.append("unembedded_fonts")
        if int(item.text_spans_outside) > 0:
            warnings.append("source_text_overflow")
        if float(item.min_text_pt) < 4.5:
            warnings.append("source_text_below_4.5pt")
        upgraded.loc[mask, "source_path"] = str(path.relative_to(ROOT))
        upgraded.loc[mask, "source_page"] = page_number
        upgraded.loc[mask, "source_page_count"] = int(item.source_page_count)
        upgraded.loc[mask, "source_exists"] = True
        upgraded.loc[mask, "page_valid"] = True
        upgraded.loc[mask, "source_sha256"] = str(item.source_sha256)
        upgraded.loc[mask, "technical_warnings"] = ";".join(warnings)
        upgraded.loc[mask, "source_status"] = "READY" if not warnings else "READY_REEXPORT_REQUIRED"
        upgraded.loc[mask, "upgrade_type"] = "FINAL_SIZE_SOURCE_REEXPORT"
        upgraded.loc[mask, "upgrade_wave"] = "28"
        upgraded.loc[mask, "upgraded_source_min_text_pt"] = float(item.min_text_pt)
        upgraded.loc[mask, "upgraded_source_width_mm"] = float(item.width_mm)
        upgraded.loc[mask, "upgraded_source_height_mm"] = float(item.height_mm)

    upgraded.to_csv(LOCK_OUT, sep="\t", index=False)
    checks = scientific_checks()
    upgraded_rows = upgraded.loc[upgraded.upgrade_type.eq("FINAL_SIZE_SOURCE_REEXPORT")]
    summary = {
        "panels_locked": int(upgraded.shape[0]),
        "priority_panels_reexported": int(upgraded_rows.shape[0]),
        "unchanged_panels": int(upgraded.upgrade_type.eq("UNCHANGED_WAVE24_LOCK").sum()),
        "continuation_sheets_before": int(base[["figure_number", "sheet"]].drop_duplicates().shape[0]),
        "continuation_sheets_after": int(upgraded[["figure_number", "sheet"]].drop_duplicates().shape[0]),
        "all_reexports_fonts_embedded": bool(audit.unembedded_fonts.eq(0).all()),
        "all_reexports_no_text_overflow": bool(audit.text_spans_outside.eq(0).all()),
        "all_reexports_min_text_at_least_4.5pt": bool(audit.min_text_pt.ge(4.5).all()),
        "minimum_reexport_source_text_pt": float(audit.min_text_pt.min()),
        "scientific_checks": checks,
        "all_scientific_checks_pass": bool(all(checks.values())),
    }
    summary["source_lock_pass"] = bool(
        summary["panels_locked"] == 123
        and summary["priority_panels_reexported"] == 32
        and summary["all_reexports_fonts_embedded"]
        and summary["all_reexports_no_text_overflow"]
        and summary["all_reexports_min_text_at_least_4.5pt"]
        and summary["all_scientific_checks_pass"]
    )
    SUMMARY_OUT.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if not summary["source_lock_pass"]:
        raise RuntimeError(summary)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
