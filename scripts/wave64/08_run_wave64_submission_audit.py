#!/usr/bin/env python3
"""Run the Wave64 manuscript, numerical-contract and figure-release audit."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/wave64_submission_audit"
REPORT = ROOT / "reports/175_wave64_submission_audit.md"
TEXT_FILES = [
    ROOT / "README.md",
    ROOT / "manuscript/main_manuscript_v1.md",
    ROOT / "manuscript/bilingual_abstract_v1.md",
    ROOT / "manuscript/main_tables_v1.md",
    ROOT / "manuscript/figure_legends_v1.md",
    ROOT / "manuscript/supplementary_methods_v1.md",
    ROOT / "manuscript/supplementary_tables_v1.md",
    ROOT / "manuscript/supplementary_figure_legends_v2.md",
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def approximately(value: float, expected: float, tolerance: float = 5e-4) -> bool:
    return abs(float(value) - expected) <= tolerance


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    texts = {path.name: path.read_text(encoding="utf-8") for path in TEXT_FILES}
    combined = "\n".join(texts.values())
    main_text = texts["main_manuscript_v1.md"]
    bilingual = texts["bilingual_abstract_v1.md"]
    legends = texts["figure_legends_v1.md"]
    supplement_methods = texts["supplementary_methods_v1.md"]
    rows: list[dict[str, str]] = []

    def check(check_id: str, domain: str, passed: bool, detail: str, severity: str = "P0") -> None:
        rows.append({
            "check_id": check_id,
            "domain": domain,
            "severity": severity,
            "status": "PASS" if passed else "FAIL",
            "detail": detail,
        })

    # Registered numerical result replay.
    corr = pd.read_csv(ROOT / "results/wave64_chrome_paired_analysis/wave64_crossomic_correlations.tsv", sep="\t")
    primary = corr.loc[corr["score"].eq("model30_probability")].iloc[0]
    core = corr.loc[corr["score"].eq("core12_post_external")].iloc[0]
    adjusted = pd.read_csv(ROOT / "results/wave64_chrome_paired_analysis/wave64_crossomic_grade_idh_adjusted_models.tsv", sep="\t")
    adjusted_primary = adjusted.loc[adjusted["score"].eq("model30_probability")].iloc[0]
    lopo = pd.read_csv(ROOT / "results/wave64_chrome_paired_analysis/wave64_leave_one_patient_out_summary.tsv", sep="\t")
    lopo_primary = lopo.loc[lopo["score"].eq("model30_probability")].iloc[0]
    cox = pd.read_csv(ROOT / "results/wave64_chrome_paired_analysis/wave64_univariable_dfs_cox_models.tsv", sep="\t")
    cox_primary = cox.loc[cox["score"].eq("model30_probability")].iloc[0]

    check("W64-001", "population", int(primary["n"]) == 44 and "G2=27, G3=17" in combined,
          "The paired population is n=44 with G2=27 and G3=17.")
    check("W64-002", "cross_omic", approximately(primary["spearman_rho"], 0.325158562) and approximately(primary["permutation_p_two_sided"], 0.032989670),
          "Primary model30–CHROME rho and 100,000-permutation P match the frozen table.")
    check("W64-003", "uncertainty", primary["bootstrap_ci_low"] < 0 < primary["bootstrap_ci_high"],
          "The primary patient-bootstrap interval crosses zero and is not overstated.")
    check("W64-004", "multiplicity", approximately(core["BH_q_within_secondary_family"], 0.041619584),
          "Core12 secondary-family BH q matches the frozen result.")
    check("W64-005", "leave_one_out", bool(lopo_primary["direction_positive_all_omissions"]) and approximately(lopo_primary["minimum_rho"], 0.286167321),
          "All model30 leave-one-patient-out correlations remain positive.")
    check("W64-006", "adjustment", approximately(adjusted_primary["standardized_beta"], 0.243963951) and approximately(adjusted_primary["HC3_p_two_sided"], 0.340708018),
          "Grade- and IDH-adjusted model30 coefficient and HC3 P match the frozen table.")
    check("W64-007", "dfs", int(cox_primary["events"]) == 12 and approximately(cox_primary["hazard_ratio_per_SD"], 1.427205008) and approximately(cox_primary["Wald_p_two_sided"], 0.181699095),
          "Paired-subset model30 DFS model matches n=44/12 events and remains nonsignificant.")

    # Manuscript and claim hierarchy.
    required_strings = [
        "same-patient cross-omic convergence",
        "independent methylation validation",
        "did not validate the RNA scores prognostically",
        "CHROME was trained in the methylation discovery series",
        "Figure 3C and Figure S24",
    ]
    check("W64-008", "manuscript", all(term in main_text for term in required_strings) and "not grade- and IDH-independent convergence, additional patients or independent methylation validation" in main_text,
          "Main text carries the paired-modality, dependence and prognostic boundaries.")
    check("W64-009", "abstract", all(term in bilingual for term in ["44 same-patient RNA–methylation pairs", "rho=0.325", "disease-free-survival associations were nonsignificant"]),
          "English structured abstract reports the positive and negative paired results.")
    check("W64-010", "abstract", all(term in bilingual for term in ["44例完全配对", "rho=0.325", "无病生存分析均未达统计学显著"]),
          "Chinese structured abstract independently reports the same evidence boundary.")
    english_section = bilingual.split("## English abstract", 1)[1].split("---", 1)[0]
    english_words = len(re.findall(r"\b[\w+–-]+\b", re.sub(r"\*\*[^*]+:\*\*", "", english_section)))
    check("W64-011", "abstract", english_words <= 350 and f"| Length | {english_words} words" in bilingual,
          f"English abstract length is {english_words} words and the quality table is synchronized.")
    forbidden_claims = [
        r"independently validated by CHROME",
        r"independent CHROME validation",
        r"new methylation validation cohort",
        r"additional 44 patients",
        r"RNA prognostic validation was established",
        r"grade- and IDH-independent convergence was established",
    ]
    check("W64-012", "claim_boundary", not any(re.search(pattern, combined, flags=re.I) for pattern in forbidden_claims),
          "No prohibited independent-cohort, added-patient, adjusted-independence or prognostic claim appears.")
    check("W64-013", "forbidden_markers", not re.search(r"\bprovisional\b|[\u2715\u2716\u274c]", combined, flags=re.I),
          "No active text contains provisional or forbidden cross markers.")
    check("W64-014", "reference", "doi:10.1002/gcc.70160" in main_text and "[50]" in main_text,
          "The CHROME primary article is cited and present in the reference list.")
    check("W64-015", "methods", "100,000 label permutations and 10,000 patient bootstraps with seed 640135" in supplement_methods and "full-pipeline bootstrap remained not run" in supplement_methods,
          "Registered permutation/bootstrap settings and deferred full-pipeline bootstrap are explicit.")

    # Figure and supplementary release.
    figure_qc_v1 = pd.read_csv(ROOT / "results/wave64_six_figure_release/wave64_six_figure_qc.tsv", sep="\t")
    figure_qc_clean = pd.read_csv(ROOT / "results/wave64_clean_main_figures/wave64_clean_figures_4_to_6_qc.tsv", sep="\t")
    figure_qc = pd.concat([figure_qc_v1.loc[figure_qc_v1["figure"].le(3)], figure_qc_clean], ignore_index=True, sort=False)
    figure_pass = bool(
        len(figure_qc) == 6
        and figure_qc["single_page"].all()
        and figure_qc["dimension_pass"].all()
        and figure_qc["panel_letters_present"].all()
        and figure_qc["out_of_bounds_text_count"].eq(0).all()
        and figure_qc["unembedded_fonts"].fillna("").eq("").all()
        and figure_qc["minimum_text_pass"].all()
        and figure_qc["forbidden_marker_count"].eq(0).all()
        and figure_qc_clean["removed_annotation_token_count"].eq(0).all()
    )
    check("W64-016", "main_figures", figure_pass,
          "All six clean-v2 main figures pass dimension, bounds, font, text-size, removed-annotation and marker checks.")
    copy_manifest = pd.read_csv(ROOT / "results/wave64_clean_main_figures/wave64_clean_figures_1_to_3_copy_manifest.tsv", sep="\t")
    clean_metadata = json.loads((ROOT / "results/wave64_clean_main_figures/wave64_clean_main_figure_metadata.json").read_text())
    check("W64-017", "main_figures", len(copy_manifest) == 12 and copy_manifest["byte_identical"].all() and clean_metadata["status"] == "PASS" and clean_metadata["audit_strips_removed"],
          "Figures 1–3 are byte-identical to approved v1; Figures 4–6 remove only audit strips and retain frozen statistics, palettes and panel grammars.")
    review_path = ROOT / "figures/jtm_main_figures_wave64_clean_candidate/JTM_Main_Figures_1_to_6_wave64_clean_v2_review_copy.pdf"
    review = fitz.open(review_path)
    review_pages = review.page_count
    review.close()
    check("W64-018", "main_figures", review_pages == 6,
          "The Wave64 clean-v2 main-figure review copy contains exactly six pages.")
    figure3_path = ROOT / "figures/jtm_main_figures_wave64_clean_candidate/Figure_3_170x225mm_JTM_wave64_clean_v2.pdf"
    figure3 = fitz.open(figure3_path)
    figure3_text = figure3[0].get_text()
    figure3.close()
    figure3_normalized = figure3_text.replace("\u00ad", "-").replace("\u00a0", " ")
    check("W64-019", "figure3", all(term in figure3_normalized for term in ["CHROME", "0.325", "POST-HOC SENSITIVITY", "sensitivity 0.278"]),
          "Figure 3 retains the CHROME statistic, post-hoc badge and frozen-threshold sensitivity note.")
    check("W64-020", "figure3", "Locked transfer remained limited" not in figure3_text,
          "The rejected evidence-boundary strip is absent from approved Figure 3 v2.")

    supplement_meta = json.loads((ROOT / "results/jtm_supplementary_wave64/final/wave64_supplementary_build_metadata.json").read_text())
    supplement_qc = pd.read_csv(ROOT / "results/jtm_supplementary_wave64/final/wave64_supplementary_page_qc.tsv", sep="\t")
    supplement_pass = bool(
        supplement_meta["status"] == "PASS"
        and supplement_meta["combined_pages"] == 59
        and supplement_meta["last_page_text_matches_s24"]
        and supplement_qc["out_of_bounds_text_count"].eq(0).all()
        and supplement_qc["unembedded_fonts"].fillna("").eq("").all()
        and supplement_qc["forbidden_marker_count"].eq(0).all()
    )
    check("W64-021", "supplement", supplement_pass,
          "The complete S1–S24 PDF has 59 pages and passes page-level bounds/font/marker checks.")
    check("W64-022", "supplement", "## Supplementary Figure S24." in texts["supplementary_figure_legends_v2.md"] and "## Supplementary Table S15." in texts["supplementary_tables_v1.md"],
          "Supplementary Figure S24 and Table S15 are both present.")

    # Repository and administrative checks.
    registry = pd.read_csv(ROOT / "config/gate5_113_workflow_registry.tsv", sep="\t")
    check("W64-023", "machine_learning", len(registry) == 113,
          f"The full registered machine-learning table contains {len(registry)} workflows.")
    reference_numbers = [int(value) for value in re.findall(r"^(\d+)\.", main_text, flags=re.M)]
    check("W64-024", "references", reference_numbers == list(range(1, 51)),
          "Reference numbering is unique and sequential from 1 through 50.")
    check("W64-025", "declarations", main_text.count("### Consent for publication") == 1 and main_text.count("Not applicable to the present secondary analysis. [AUTHOR CONFIRMATION REQUIRED]") == 1,
          "Consent declaration is present once without duplication.")
    placeholder_count = len(re.findall(r"TO BE COMPLETED", main_text))
    check("W64-026", "author_action", placeholder_count >= 6,
          f"Author/funding/repository placeholders remain deliberately open ({placeholder_count} markers).", severity="AUTHOR_ACTION")

    audit = pd.DataFrame(rows)
    audit.to_csv(OUT / "wave64_submission_checks.tsv", sep="\t", index=False)
    p0_failures = audit.loc[(audit["severity"] == "P0") & (audit["status"] == "FAIL")]
    overall = "CONDITIONAL_PASS_AUTHOR_METADATA_AND_PUBLIC_IDENTIFIERS" if p0_failures.empty else "FAIL"
    summary = {
        "status": overall,
        "checks_total": int(len(audit)),
        "scientific_or_display_p0_failures": p0_failures["check_id"].tolist(),
        "author_actions": audit.loc[audit["severity"].eq("AUTHOR_ACTION"), "check_id"].tolist(),
        "full_pipeline_bootstrap_run": False,
        "main_figure_review_sha256": sha256(review_path),
        "supplementary_pdf_sha256": supplement_meta["combined_sha256"],
    }
    (OUT / "wave64_submission_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    report_lines = [
        "# Wave64 clean-v2 JTM submission audit",
        "",
        f"**Overall status:** `{overall}`",
        "",
        "The audit separates scientific/display integrity from author-controlled metadata and public identifiers. CHROME is treated throughout as a same-patient orthogonal modality, not an independent cohort.",
        "",
        "| Check | Domain | Severity | Status | Detail |",
        "|---|---|---|---|---|",
    ]
    for row in audit.itertuples(index=False):
        report_lines.append(f"| {row.check_id} | {row.domain} | {row.severity} | {row.status} | {row.detail} |")
    REPORT.write_text("\n".join(report_lines) + "\n")
    print(json.dumps(summary, indent=2))
    if not p0_failures.empty:
        raise RuntimeError(p0_failures.to_dict(orient="records"))


if __name__ == "__main__":
    main()
