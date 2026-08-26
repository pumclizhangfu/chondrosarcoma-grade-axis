#!/usr/bin/env python3
"""Final manuscript-wide numeric, cross-reference and boundary audit."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/wave82_presubmission_minor_revision"
SOURCES = {
    "main": ROOT / "manuscript/main_manuscript_v1.md",
    "tables": ROOT / "manuscript/main_tables_v1.md",
    "legends": ROOT / "manuscript/figure_legends_v1.md",
    "supp_methods": ROOT / "manuscript/supplementary_methods_v1.md",
    "supp_tables": ROOT / "manuscript/supplementary_tables_v1.md",
    "supp_legends": ROOT / "manuscript/supplementary_figure_legends_v2.md",
    "abstract": ROOT / "manuscript/bilingual_abstract_v1.md",
}


def read_tsv(path: str) -> pd.DataFrame:
    return pd.read_csv(ROOT / path, sep="\t")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    texts = {name: path.read_text(encoding="utf-8") for name, path in SOURCES.items()}
    all_text = "\n".join(texts.values())
    rows: list[dict[str, object]] = []

    def check(identifier: str, category: str, passed: bool, observed: object,
              expected: object, evidence: str) -> None:
        rows.append({
            "check_id": identifier,
            "category": category,
            "status": "PASS" if passed else "FAIL",
            "observed": observed,
            "expected": expected,
            "evidence_source": evidence,
        })

    # Reference sequence and citation completeness.
    main_text = texts["main"]
    body, references = main_text.split("## References", 1)
    reference_numbers = [int(v) for v in re.findall(r"^(\d+)\.\s", references, flags=re.MULTILINE)]
    cited: set[int] = set()
    citation_contexts = 0
    for match in re.finditer(r"\[([^]]+)\]", body):
        value = match.group(1)
        if not re.fullmatch(r"\d+(?:\s*[–-]\s*\d+)?(?:\s*,\s*\d+)*", value):
            continue
        citation_contexts += 1
        for part in re.split(r"\s*,\s*", value):
            if re.search(r"[–-]", part):
                low, high = map(int, re.split(r"\s*[–-]\s*", part))
                cited.update(range(low, high + 1))
            else:
                cited.add(int(part))
    check("R01", "references", reference_numbers == list(range(1, 56)), reference_numbers[-1],
          "sequential 1-55", "main_manuscript_v1.md")
    check("R02", "references", cited == set(range(1, 56)), len(cited), 55, "main_manuscript_v1.md")
    check("R03", "references", citation_contexts == 71, citation_contexts, 71, "main_manuscript_v1.md")

    # Figure/table cross-reference domains and legend inventory.
    main_figure_refs = [int(v) for v in re.findall(r"Figure\s+([1-6])(?:[A-E])?", body)]
    supp_figure_refs = [int(v) for v in re.findall(r"Figure\s+S(\d+)", all_text)]
    supp_table_refs = [int(v) for v in re.findall(r"(?:Table|Tables)\s+S(\d+)", all_text)]
    main_legend_heads = re.findall(r"^## Figure\s+(\d+)\.", texts["legends"], flags=re.MULTILINE)
    supp_legend_heads = re.findall(r"^## Supplementary Figure\s+S(\d+)\.", texts["supp_legends"], flags=re.MULTILINE)
    check("X01", "cross_reference", set(main_figure_refs).issubset(set(range(1, 7))), sorted(set(main_figure_refs)), "1-6",
          "main manuscript")
    check("X02", "cross_reference", set(supp_figure_refs).issubset(set(range(1, 25))),
          f"S{min(supp_figure_refs)}-S{max(supp_figure_refs)}", "S1-S24", "all manuscript sources")
    check("X03", "cross_reference", set(supp_table_refs).issubset(set(range(1, 19))),
          f"S{min(supp_table_refs)}-S{max(supp_table_refs)}", "S1-S18", "all manuscript sources")
    check("X04", "legend_inventory", main_legend_heads == [str(i) for i in range(1, 7)], main_legend_heads,
          "Figures 1-6", "figure_legends_v1.md")
    check("X05", "legend_inventory", supp_legend_heads == [str(i) for i in range(1, 25)],
          len(supp_legend_heads), 24, "supplementary_figure_legends_v2.md")
    check("X06", "legend_inventory", "S1-S23" not in texts["supp_legends"] and "S1–S23" not in texts["supp_legends"],
          "legacy range absent", "legacy S1-S23 absent", "supplementary_figure_legends_v2.md")

    # Internal model contracts.
    comparison = read_tsv("results/gate5_full_benchmark/gate5_selected_vs_pca_bootstrap_summary.tsv").iloc[0]
    check("N01", "internal_model", round(comparison.selected_auc, 4) == 0.7783,
          round(comparison.selected_auc, 4), 0.7783, "gate5_selected_vs_pca_bootstrap_summary.tsv")
    check("N02", "internal_model", round(comparison.pca_auc, 4) == 0.7557,
          round(comparison.pca_auc, 4), 0.7557, "gate5_selected_vs_pca_bootstrap_summary.tsv")
    check("N03", "internal_model", round(comparison.auc_difference, 4) == 0.0226 and comparison.auc_difference_ci_low < 0 < comparison.auc_difference_ci_high,
          f"{comparison.auc_difference:.4f} ({comparison.auc_difference_ci_low:.4f}, {comparison.auc_difference_ci_high:.4f})",
          "0.0226; interval crosses zero", "gate5_selected_vs_pca_bootstrap_summary.tsv")
    check("N04", "internal_model", comparison.upgrade_rule_pass in (False, 0, "False", "FALSE"),
          comparison.upgrade_rule_pass, False, "gate5_selected_vs_pca_bootstrap_summary.tsv")
    null = read_tsv("results/gate5_permutations/gate5_permutation_null_summary.tsv").iloc[0]
    check("N05", "permutation", int(null.null_auc_ge_observed) == 0 and round(null.empirical_p_one_sided, 3) == 0.005,
          f"{int(null.null_auc_ge_observed)}/200; P={null.empirical_p_one_sided:.3f}", "0/200; P=0.005",
          "gate5_permutation_null_summary.tsv")

    # External frozen model contracts.
    external = read_tsv("results/gate6/gate6_external_metrics_with_bootstrap_ci.tsv").set_index("metric")
    check("N06", "external_model", round(external.loc["AUROC", "estimate"], 4) == 0.6954,
          round(external.loc["AUROC", "estimate"], 4), 0.6954, "gate6_external_metrics_with_bootstrap_ci.tsv")
    check("N07", "external_model", round(external.loc["Sensitivity", "estimate"], 4) == 0.2778,
          round(external.loc["Sensitivity", "estimate"], 4), 0.2778, "gate6_external_metrics_with_bootstrap_ci.tsv")
    check("N08", "external_model", round(external.loc["Specificity", "estimate"], 4) == 0.8966,
          round(external.loc["Specificity", "estimate"], 4), 0.8966, "gate6_external_metrics_with_bootstrap_ci.tsv")
    confusion = read_tsv("results/gate6/gate6_external_confusion_matrix.tsv")
    counts = confusion[["predicted_G2", "predicted_G3"]].to_numpy().tolist()
    check("N09", "external_model", counts == [[26, 3], [13, 5]], counts, "[[26,3],[13,5]]",
          "gate6_external_confusion_matrix.tsv")
    check("B01", "claim_boundary", "transductive" in body.lower() and "cohort-level" in body.lower(),
          "present", "external analysis labelled transductive and cohort-level", "main_manuscript_v1.md")
    check("B02", "claim_boundary", "0.2778" in texts["abstract"] and "0.2778" in texts["legends"],
          "present", "frozen sensitivity visible in abstract and Figure 3 legend", "bilingual abstract; legends")

    # Single-cell heterogeneity and cross-scale program contracts.
    programs = read_tsv("results/gate3/gse184118_cnmf_program_summary.tsv").set_index("program")
    check("N10", "single_cell", int(programs.loc["P7", "patients_meeting_presence_rule"]) == 2,
          int(programs.loc["P7", "patients_meeting_presence_rule"]), 2, "gse184118_cnmf_program_summary.tsv")
    check("B03", "claim_boundary", "2/6" in all_text and "not a universal state" in texts["legends"],
          "present", "P7 occurrence and non-universal boundary explicit", "manuscript sources")
    check("B04", "claim_boundary", "five patients" in texts["legends"] and "patient-level" in texts["legends"],
          "present", "formal grade contrast n=5 and patient-level inference", "Figure 4 legend")
    overlap = read_tsv("results/wave38_figure1E/Figure_1E_complete_source.tsv")
    p7_overlap = int(overlap.loc[overlap.program.eq("P7"), "membership"].sum())
    check("N11", "single_cell", p7_overlap == 12, p7_overlap, 12, "Figure_1E_complete_source.tsv")

    # Explanatory decomposition and multi-omic convergence.
    attenuation = read_tsv("results/wave48_figure4/Figure_4D_source.tsv")
    model30_row = attenuation.loc[(attenuation.evidence.eq("scRNA")) & (attenuation.label.eq("model30"))].iloc[0]
    core12_row = attenuation.loc[(attenuation.evidence.eq("scRNA")) & attenuation.label.str.startswith("Core12")].iloc[0]
    check("N12", "decomposition", round(model30_row.attenuation_pct, 1) == 87.4 and round(core12_row.attenuation_pct, 1) == 96.1,
          f"{model30_row.attenuation_pct:.1f}/{core12_row.attenuation_pct:.1f}", "87.4/96.1",
          "Figure_4D_source.tsv")
    chrome = read_tsv("results/wave64_chrome_paired_analysis/wave64_crossomic_correlations.tsv").set_index("score")
    check("N13", "cross_omic", round(chrome.loc["model30_probability", "spearman_rho"], 3) == 0.325 and round(chrome.loc["model30_probability", "permutation_p_two_sided"], 3) == 0.033,
          f"rho={chrome.loc['model30_probability', 'spearman_rho']:.3f}; P={chrome.loc['model30_probability', 'permutation_p_two_sided']:.3f}",
          "rho=0.325; P=0.033", "wave64_crossomic_correlations.tsv")
    check("B05", "claim_boundary", "same 44 patients" in all_text and "not an independent validation cohort" in texts["legends"],
          "present", "CHROME same-patient/no-new-patient boundary", "Figure 3 legend")
    survival = read_tsv("results/wave64_chrome_paired_analysis/wave64_univariable_dfs_cox_models.tsv").set_index("score")
    p7 = survival.loc["P7_top30"]
    grade = survival.loc["grade_G3_vs_G2"]
    check("N14", "survival", round(p7.ci_low, 2) == 0.44 and round(grade.ci_high, 2) == 3.03,
          f"P7 low={p7.ci_low:.2f}; grade high={grade.ci_high:.2f}", "0.44; 3.03",
          "wave64_univariable_dfs_cox_models.tsv")

    preservation = read_tsv("results/gate23/gate23_wgcna_module_preservation.tsv")
    zmin, zmax = preservation.Zsummary.min(), preservation.Zsummary.max()
    check("N15", "module_preservation", round(zmin, 3) == 6.821 and round(zmax, 3) == 10.288,
          f"{zmin:.3f}-{zmax:.3f}", "6.821-10.288", "gate23_wgcna_module_preservation.tsv")

    # Final specificity additions.
    universe = read_tsv("results/wave80_extended_cell_cycle_ablation/wave80_gene_universe_audit.tsv").set_index("item")
    check("N16", "specificity", int(universe.loc["extended_union_unique_genes", "value"]) == 2196,
          int(universe.loc["extended_union_unique_genes", "value"]), 2196, "wave80_gene_universe_audit.tsv")
    check("N17", "specificity", int(universe.loc["original_Model30_inside_extended_union", "value"]) == 23,
          int(universe.loc["original_Model30_inside_extended_union", "value"]), 23, "wave80_gene_universe_audit.tsv")
    concordance = read_tsv("results/wave78_cross_cohort_transcriptome_concordance/wave78_effect_concordance_metrics.tsv").set_index("stratum")
    cycle = concordance.loc["E2F_G2M_union"]
    check("N18", "specificity", int(cycle.same_direction_n) == 242 and round(cycle.same_direction_permutation_p_BH, 3) == 0.016,
          f"n={int(cycle.same_direction_n)}; BH={cycle.same_direction_permutation_p_BH:.3f}", "n=242; BH=0.016",
          "wave78_effect_concordance_metrics.tsv")

    # Figure 2 family summary and full-detail retention.
    family = read_tsv("results/wave82_presubmission_readability/Figure_2A_113_workflow_family_summary.tsv")
    joined = read_tsv("results/wave82_presubmission_readability/Figure_2A_113_workflow_complete_joined_source.tsv")
    check("F01", "figure_readability", len(family) == 12 and family.workflow_n.sum() == 113,
          f"{len(family)} families/{family.workflow_n.sum()} workflows", "12/113",
          "Wave82 Figure 2A sources")
    check("F02", "figure_readability", len(joined) == 113 and "Supplementary Figure S5" in texts["legends"] and "Table S4" in texts["legends"],
          "113 rows retained", "complete details retained in S5/Table S4", "Figure 2 legend")
    figure_qc = read_tsv("results/wave82_presubmission_readability/wave82_figure_readability_qc.tsv")
    check("F03", "figure_readability", bool(figure_qc.minimum_text_4_8pt_pass.all()),
          float(figure_qc.minimum_text_pt.min()), ">=4.8 pt", "wave82_figure_readability_qc.tsv")

    # Submission-text hygiene.
    forbidden = ["provisional", "Targeted spatial audit", "No demonstrated gain over PCA5+Ridge", "Selected 113-workflow process:"]
    hits = {token: all_text.lower().count(token.lower()) for token in forbidden}
    check("H01", "submission_hygiene", sum(hits.values()) == 0, hits, "all zero", "all manuscript sources")
    check("H02", "submission_hygiene", "Core12" in texts["supp_legends"] and "post-external" in all_text,
          "present", "Core12 labelled post-external", "manuscript sources")

    report = pd.DataFrame(rows)
    report.to_csv(OUT / "final_numeric_consistency_report.tsv", sep="\t", index=False)
    status = "PASS" if report.status.eq("PASS").all() else "FAIL"
    summary = {
        "status": status,
        "checks_passed": int(report.status.eq("PASS").sum()),
        "checks_total": len(report),
        "failed_checks": report.loc[report.status.eq("FAIL"), "check_id"].tolist(),
        "reference_count": len(reference_numbers),
        "citation_contexts": citation_contexts,
        "main_figures": 6,
        "supplementary_figures": len(supp_legend_heads),
        "supplementary_tables": 18,
    }
    (OUT / "final_numeric_consistency_report.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    lines = [
        "# Final numeric and cross-reference consistency report",
        "",
        f"- Status: **{status}**",
        f"- Checks: {summary['checks_passed']}/{summary['checks_total']} passed",
        f"- References: {len(reference_numbers)}; citation contexts: {citation_contexts}",
        f"- Figure inventory: 6 main and {len(supp_legend_heads)} supplementary figures",
        "",
        "| Check | Category | Status | Observed | Expected |",
        "|---|---|---:|---|---|",
    ]
    lines.extend(
        f"| {row.check_id} | {row.category} | {row.status} | {row.observed} | {row.expected} |"
        for row in report.itertuples(index=False)
    )
    (OUT / "final_numeric_consistency_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    if status != "PASS":
        raise SystemExit(f"Consistency audit failed: {summary['failed_checks']}")


if __name__ == "__main__":
    main()
