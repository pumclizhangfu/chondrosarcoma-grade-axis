#!/usr/bin/env python3
"""Create the active 31-panel registry and audit the Wave61/Wave62 submission state."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/wave62_submission_consistency"
REGISTRY = OUT / "wave62_active_main_panel_registry.tsv"
AUDIT = OUT / "wave62_submission_consistency_audit.tsv"
SUMMARY = OUT / "wave62_submission_consistency_summary.json"

MAIN = ROOT / "manuscript/main_manuscript_v1.md"
MAIN_LEGENDS = ROOT / "manuscript/figure_legends_v1.md"
SUPP_LEGENDS = ROOT / "manuscript/supplementary_figure_legends_v2.md"
SUPP_METHODS = ROOT / "manuscript/supplementary_methods_v1.md"
MAIN_TABLES = ROOT / "manuscript/main_tables_v1.md"
SUPP_TABLES = ROOT / "manuscript/supplementary_tables_v1.md"
CLAIMS = ROOT / "results/manuscript/claim_evidence_map.tsv"
MAIN_MANIFEST = ROOT / "results/wave61_six_figure_release/wave61_active_main_figure_release.tsv"
MAIN_QC = ROOT / "results/wave61_six_figure_release/wave61_release_qc.tsv"
MAIN_PDF = ROOT / "figures/jtm_main_figures_wave61_release/JTM_Main_Figures_1_to_6_review_copy.pdf"
SUPP_LOCK = ROOT / "results/jtm_supplementary_wave62/wave62_supplementary_panel_source_lock.tsv"
SUPP_PDF = ROOT / "results/jtm_supplementary_wave62/final/Supplementary_Figures_S1-S23_complete.pdf"

FIGURE_TITLES = {
    1: "Patient-variable cellular context and post-external localization",
    2: "Leakage-controlled development across 113 machine-learning workflows",
    3: "Locked external transfer and cross-cohort heterogeneity",
    4: "Proliferation dominance across bulk and single-cell decompositions",
    5: "Patient-level association did not become a transferable mechanism",
    6: "Spatial context, functional dependency and translational evidence ceiling",
}
ACTIVE_WAVES = {1: "wave52_v1", 2: "wave40_v1", 3: "wave42_v1", 4: "wave48_v1", 5: "wave51_v10", 6: "wave60_v1"}
PANEL_COUNTS = {1: 5, 2: 5, 3: 5, 4: 5, 5: 5, 6: 6}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def legend_sections(text: str, supplementary: bool = False) -> dict[int, str]:
    prefix = r"Supplementary Figure S" if supplementary else r"Figure "
    pattern = re.compile(rf"^## {prefix}(\d+)\.[^\n]*\n\n(.*?)(?=^## |\Z)", re.M | re.S)
    return {int(number): body.strip() for number, body in pattern.findall(text)}


def panel_roles(section: str) -> dict[str, str]:
    markers = list(re.finditer(r"\*\*([A-Z]),\*\*", section))
    roles: dict[str, str] = {}
    for index, marker in enumerate(markers):
        start = marker.end()
        end = markers[index + 1].start() if index + 1 < len(markers) else len(section)
        role = re.sub(r"\s+", " ", section[start:end]).strip()
        roles[marker.group(1)] = role
    return roles


def exact_panel_sources() -> tuple[dict[tuple[int, str], str], dict[tuple[int, str], str]]:
    sources: dict[tuple[int, str], str] = {
        (1, "A"): "figures/gate2/published_template_wave2/G2_F21_atlas_Su2024_Fig1a.pdf",
        (1, "B"): "figures/gate7/published_template_wave2/G7_F23_localization_Heming2025_Fig3b.pdf",
        (1, "C"): "figures/gate2/published_template_wave2/G2_F22_patient_split_Su2024_Fig1b.pdf",
        (1, "D"): "figures/jtm_main_figure1_wave37/panels/Figure_1D_cNMF_Kotliar2019_exact_size_v2.pdf",
        (1, "E"): "figures/jtm_main_figure1_wave38/panels/Figure_1E_selected_membership_expiMap_GeneSigDB_v3.pdf",
        (2, "A"): "figures/jtm_main_figure2_wave39/panels/Figure_2A_113_workflow_split_Xu2026_Fig5A.pdf",
        (2, "B"): "figures/jtm_main_figure2_wave39/panels/Figure_2B_frozen30_Xu2026_Fig5B.pdf",
        (2, "C"): "figures/jtm_main_figure2_wave39/panels/Figure_2C_ROC_Xu2026_Fig5D.pdf",
        (2, "D"): "figures/jtm_main_figure2_wave39/panels/Figure_2D_permutation_histogram_neutral.pdf",
        (2, "E"): "figures/jtm_main_figure2_wave40/panels/Figure_2E_grouped_sensitivity_Nicolle2019_Fig4f.pdf",
    }
    prototypes: dict[tuple[int, str], str] = {
        (1, "A"): "Su et al. atlas UMAP grammar",
        (1, "B"): "published centered feature-score UMAP grammar",
        (1, "C"): "Su et al. patient-facet/composition grammar",
        (1, "D"): "Kotliar et al. cNMF heatmap grammar",
        (1, "E"): "published sparse gene-set membership grammar",
        (2, "A"): "Xu et al. 2026 Figure 5A",
        (2, "B"): "Xu et al. 2026 Figure 5B",
        (2, "C"): "Xu et al. 2026 Figure 5D",
        (2, "D"): "published permutation-AUROC histogram grammar",
        (2, "E"): "Nicolle et al. 2019 Figure 4f",
    }

    manifest_specs = {
        3: (ROOT / "results/wave42_figure3/Figure_3_wave42_manifest.tsv", "file", "published_prototype"),
        4: (ROOT / "results/wave48_figure4/Figure_4_wave48_manifest.tsv", "source_pdf", "published_source"),
        5: (ROOT / "results/wave51_figure5/Figure_5_wave51_manifest.tsv", "source_pdf", "published_source"),
        6: (ROOT / "results/wave60_figure6_narrative/Figure_6_wave60_layout_manifest.tsv", "source_pdf", "published_prototype"),
    }
    for figure, (path, source_column, prototype_column) in manifest_specs.items():
        table = pd.read_csv(path, sep="\t")
        for _, row in table.iterrows():
            panel = str(row["panel"])
            source = str(row[source_column])
            if not source.lower().endswith(".pdf"):
                continue
            key = (figure, panel)
            if key not in sources:
                sources[key] = source
                prototypes[key] = str(row[prototype_column])
    return sources, prototypes


def build_registry(main_legend_text: str) -> pd.DataFrame:
    sections = legend_sections(main_legend_text)
    sources, prototypes = exact_panel_sources()
    rows: list[dict[str, object]] = []
    for figure in range(1, 7):
        roles = panel_roles(sections[figure])
        release_pdf = ROOT / f"figures/jtm_main_figures_wave61_release/Figure_{figure}.pdf"
        for panel in "ABCDEFGHIJKLMNOPQRSTUVWXYZ"[: PANEL_COUNTS[figure]]:
            source_rel = sources[(figure, panel)]
            source_path = ROOT / source_rel
            rows.append(
                {
                    "release_id": "Wave61_active_main_release",
                    "figure": f"Figure {figure}",
                    "figure_number": figure,
                    "panel": panel,
                    "figure_title": FIGURE_TITLES[figure],
                    "active_wave": ACTIVE_WAVES[figure],
                    "release_pdf": str(release_pdf.relative_to(ROOT)),
                    "release_pdf_sha256": sha256(release_pdf),
                    "panel_source_pdf": source_rel,
                    "panel_source_exists": source_path.exists(),
                    "panel_source_sha256": sha256(source_path) if source_path.exists() else "",
                    "panel_message": roles[panel],
                    "published_visual_prototype": prototypes[(figure, panel)],
                    "analysis_values_changed_by_release": False,
                    "status": "ACTIVE_WAVE61",
                }
            )
    registry = pd.DataFrame(rows)
    registry.to_csv(REGISTRY, sep="\t", index=False)
    return registry


def supplementary_references(text: str) -> set[int]:
    values = {int(value) for value in re.findall(r"(?:Supplementary )?Figure(?:s)?\s+S(\d+)", text)}
    for start, end in re.findall(r"S(\d+)\s*[–-]\s*S(\d+)", text):
        values.update(range(int(start), int(end) + 1))
    return values


def referenced_supplementary_panels(text: str) -> list[tuple[int, str]]:
    results: list[tuple[int, str]] = []
    pattern = re.compile(r"(?:Supplementary )?Figure\s+S(\d+)([A-Z](?:\s*,\s*[A-Z])*)")
    for number, letters in pattern.findall(text):
        results.extend((int(number), letter) for letter in re.findall(r"[A-Z]", letters))
    return results


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    required = [
        MAIN,
        MAIN_LEGENDS,
        SUPP_LEGENDS,
        SUPP_METHODS,
        MAIN_TABLES,
        SUPP_TABLES,
        CLAIMS,
        MAIN_MANIFEST,
        MAIN_QC,
        MAIN_PDF,
        SUPP_LOCK,
        SUPP_PDF,
    ]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError(missing)

    main_text = read(MAIN)
    main_legend_text = read(MAIN_LEGENDS)
    supp_legend_text = read(SUPP_LEGENDS)
    scientific_text = "\n".join(
        [main_text, main_legend_text, supp_legend_text, read(SUPP_METHODS), read(MAIN_TABLES), read(SUPP_TABLES)]
    )
    registry = build_registry(main_legend_text)
    main_manifest = pd.read_csv(MAIN_MANIFEST, sep="\t")
    main_qc = pd.read_csv(MAIN_QC, sep="\t")
    supp_lock = pd.read_csv(SUPP_LOCK, sep="\t")
    claims = pd.read_csv(CLAIMS, sep="\t")

    main_sections = legend_sections(main_legend_text)
    supp_sections = legend_sections(supp_legend_text, supplementary=True)
    expected_main_panels = {figure: set("ABCDEFGHIJKLMNOPQRSTUVWXYZ"[:count]) for figure, count in PANEL_COUNTS.items()}
    observed_main_panels = {figure: set(panel_roles(section)) for figure, section in main_sections.items()}
    observed_supp_panels = {figure: set(panel_roles(section)) for figure, section in supp_sections.items()}
    locked_supp_panels = {
        int(figure): set(rows["panel"].astype(str))
        for figure, rows in supp_lock.groupby(supp_lock["figure_number"].astype(int))
    }

    all_ref_text = "\n".join([main_text, main_legend_text, supp_legend_text, read(SUPP_METHODS), read(SUPP_TABLES)])
    supp_refs = supplementary_references(all_ref_text)
    panel_refs = referenced_supplementary_panels(all_ref_text)
    invalid_panel_refs = [(figure, panel) for figure, panel in panel_refs if panel not in locked_supp_panels.get(figure, set())]
    main_figure_refs = {int(number) for number in re.findall(r"\bFigure(?:s)?\s+([1-9]\d*)", main_text + "\n" + main_legend_text)}

    with fitz.open(MAIN_PDF) as main_pdf:
        main_pdf_pages = len(main_pdf)
    with fitz.open(SUPP_PDF) as supp_pdf:
        supp_pdf_pages = len(supp_pdf)

    key_pair = main_text + "\n" + main_legend_text
    checks: list[tuple[str, bool, str]] = []

    def add(name: str, passed: bool, detail: object = "") -> None:
        checks.append((name, bool(passed), str(detail)))

    add("required_files_present", not missing, f"missing={len(missing)}")
    add("wave61_manifest_has_figures_1_to_6", set(main_manifest["figure"].astype(int)) == set(range(1, 7)), len(main_manifest))
    add("wave61_manifest_has_31_panels", int(main_manifest["panels"].astype(int).sum()) == 31, main_manifest["panels"].sum())
    add("wave61_release_qc_all_pass", main_qc["pass"].astype(str).str.lower().eq("true").all(), main_qc.to_dict("records"))
    add("wave61_combined_main_pdf_has_6_pages", main_pdf_pages == 6, main_pdf_pages)
    add("active_main_panel_registry_has_31_rows", len(registry) == 31, len(registry))
    add("active_main_panel_registry_all_sources_exist", registry["panel_source_exists"].all(), registry.loc[~registry["panel_source_exists"], "panel_source_pdf"].tolist())
    add("active_main_registry_has_no_figure7", registry["figure_number"].astype(int).max() == 6, registry["figure_number"].max())
    add("main_legend_headings_are_exactly_1_to_6", set(main_sections) == set(range(1, 7)), sorted(main_sections))
    add("main_legend_panel_sets_match_release", observed_main_panels == expected_main_panels, observed_main_panels)
    add("main_text_and_legends_reference_only_figures_1_to_6", main_figure_refs <= set(range(1, 7)), sorted(main_figure_refs))
    add("no_stale_figure7_in_main_text_or_legends", re.search(r"\bFigure\s*7\b", main_text + "\n" + main_legend_text) is None)
    add("claims_map_has_no_stale_figure7", ~claims["planned_main_figure"].fillna("").str.contains(r"Figure\s*7", regex=True).any())

    add("wave62_supplementary_pdf_has_58_pages", supp_pdf_pages == 58, supp_pdf_pages)
    add("wave62_supplementary_lock_has_124_rows", len(supp_lock) == 124, len(supp_lock))
    add("wave62_supplementary_lock_has_s1_to_s23", set(supp_lock["figure_number"].astype(int)) == set(range(1, 24)), sorted(set(supp_lock["figure_number"].astype(int))))
    add("supplementary_legend_headings_are_exactly_s1_to_s23", set(supp_sections) == set(range(1, 24)), sorted(supp_sections))
    add("supplementary_legend_panel_sets_match_source_lock", observed_supp_panels == locked_supp_panels, f"legend={sum(map(len, observed_supp_panels.values()))}; lock={sum(map(len, locked_supp_panels.values()))}")
    add("all_referenced_supplementary_figures_exist", supp_refs <= set(range(1, 24)), sorted(supp_refs))
    add("all_explicit_supplementary_panel_references_exist", not invalid_panel_refs, invalid_panel_refs)
    add("supplementary_table_s13_is_present", "## Supplementary Table S13." in read(SUPP_TABLES))

    add("figure6_has_panels_A_to_F", set(panel_roles(main_sections[6])) == set("ABCDEF"))
    add("figure6_reports_4_of_12_spatial_coverage", "4/12" in key_pair)
    add("figure6_reports_1965_spatial_genes", "1,965" in key_pair)
    add("figure6_reports_1178_depmap_models", "1,178" in key_pair)
    add("figure6_reports_198_of_200_gdsc_values", "198/200" in key_pair)
    add("figure6_reports_13_frozen_mr_targets", bool(re.search(r"13 (?:frozen )?cis-MR targets", key_pair)))
    add("figure6_reports_zero_of_13_joint_upgrades", "0/13" in key_pair)
    add("figure6_reports_coloc_threshold", "PP.H4≥0.70" in key_pair)
    add("main_text_names_PLK1_and_FLT1_as_nominal_only", "PLK1 and FLT1 had nominal Wald associations" in main_text)
    add("main_text_reports_PLK1_FLT1_FDR", "both had BH FDR=0.2956" in main_text)
    add("main_text_reports_20_of_26_colocalizations", "Twenty of 26 prespecified gene–tissue colocalizations were evaluable" in main_text)
    add("supplementary_s19_reports_20_evaluable_pairs", "20 evaluable gene–tissue pairs" in supp_sections[19])
    add("figure6_maps_overlapfree_spatial_to_table_s13", "Supplementary Table S13" in main_sections[6])
    add("figure6_maps_tme_to_s16", "Supplementary Figures S11, S16 and S19" in main_sections[6])
    add("figure6_maps_dependency_drug_detail_to_s11", "Figure S11" in main_text)
    add("figure6_maps_mr_coloc_detail_to_s19", "Figure S19" in main_text)
    add("former_core12_gsea_is_assigned_to_s23", "Supplementary Figure S23" in main_legend_text)
    add("no_provisional_tbd_todo_in_scientific_documents", re.search(r"\b(?:provisional|TBD|TODO)\b", scientific_text, re.I) is None)

    audit = pd.DataFrame(checks, columns=["check", "pass", "detail"])
    audit.to_csv(AUDIT, sep="\t", index=False)
    summary = {
        "release_state": "Wave61 main figures + Wave62 supplementary figures",
        "main_figures": 6,
        "main_panels": int(len(registry)),
        "supplementary_figures": 23,
        "supplementary_panels": int(len(supp_lock)),
        "main_review_pdf_pages": main_pdf_pages,
        "supplementary_review_pdf_pages": supp_pdf_pages,
        "checks_passed": int(audit["pass"].sum()),
        "checks_total": int(len(audit)),
        "all_checks_pass": bool(audit["pass"].all()),
        "failed_checks": audit.loc[~audit["pass"], "check"].tolist(),
        "active_registry_sha256": sha256(REGISTRY),
        "audit_sha256": sha256(AUDIT),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    if not summary["all_checks_pass"]:
        print(audit.loc[~audit["pass"]].to_string(index=False))
        raise RuntimeError("Wave62 submission consistency audit failed")


if __name__ == "__main__":
    main()
