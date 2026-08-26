#!/usr/bin/env python3
"""Audit Gate 21–23 manuscript integration against frozen result tables."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "manuscript" / "main_manuscript_v1.md"
LEGENDS = ROOT / "manuscript" / "figure_legends_v1.md"
ABSTRACT = ROOT / "manuscript" / "bilingual_abstract_v1.md"
OUT = ROOT / "results" / "manuscript_gate21_23_audit"
OUT.mkdir(parents=True, exist_ok=True)


def close(observed: float, expected: float, tolerance: float = 5e-4) -> bool:
    return abs(float(observed) - expected) <= tolerance


def main() -> None:
    manuscript = MANUSCRIPT.read_text()
    legends = LEGENDS.read_text()
    abstract = ABSTRACT.read_text()
    checks: list[dict[str, object]] = []

    def add(check: str, passed: bool, observed: object, expected: object) -> None:
        checks.append({"check": check, "pass": bool(passed), "observed": observed, "expected": expected})

    ordinal = pd.read_csv(ROOT / "results/gate21/gate21_ordinal_primary_tests.tsv", sep="\t").set_index("feature")
    meta = pd.read_csv(ROOT / "results/gate21/gate21_three_study_meta_results.tsv", sep="\t").set_index("feature")
    gate22 = pd.read_csv(ROOT / "results/gate22/gate22_gate_summary.tsv", sep="\t").set_index("item")["value"]
    wgcna = pd.read_csv(ROOT / "results/gate23/gate23_wgcna_module_preservation.tsv", sep="\t")
    closure = pd.read_csv(ROOT / "results/gate23/gate23_cross_layer_activity_closure.tsv", sep="\t")
    support = pd.read_csv(ROOT / "results/gate23/gate23_bulk_activity_support.tsv", sep="\t")

    core = ordinal.loc["core12_score"]
    p7 = ordinal.loc["P7_top30_score"]
    add("gate21_core_tau", close(core.kendall_tau_b, -0.0472686452), core.kendall_tau_b, -0.0472686452)
    add("gate21_core_p", close(core.permutation_p_one_sided, 0.6134438656), core.permutation_p_one_sided, 0.6134438656)
    add("gate21_p7_tau", close(p7.kendall_tau_b, 0.0472686452), p7.kendall_tau_b, 0.0472686452)
    add("gate21_p7_p", close(p7.permutation_p_one_sided, 0.4106258937), p7.permutation_p_one_sided, 0.4106258937)

    core_meta = meta.loc["core12_score"]
    p7_meta = meta.loc["P7_top30_score"]
    add("gate21_core_meta", close(core_meta.reml, 0.5503703751), core_meta.reml, 0.5503703751)
    add("gate21_core_i2", close(core_meta.I2_percent, 86.6787781, 0.01), core_meta.I2_percent, 86.6787781)
    add("gate21_p7_meta", close(p7_meta.reml, 0.6562485710), p7_meta.reml, 0.6562485710)
    add("gate21_p7_i2", close(p7_meta.I2_percent, 82.2095703, 0.01), p7_meta.I2_percent, 82.2095703)

    add("gate22_samples", gate22["released_samples"] == "33", gate22["released_samples"], "33")
    add("gate22_primary_0_of_7", gate22["primary_contrast_pass_n_of_7"] == "0/7", gate22["primary_contrast_pass_n_of_7"], "0/7")
    add("gate22_axes_0_of_5", gate22["independent_axis_pass_n_of_5"] == "0/5", gate22["independent_axis_pass_n_of_5"], "0/5")

    wgcna_expected = {
        ("Core12", "E-MTAB-7264_to_GSE299759"): 6.8213446310,
        ("P7_top30", "E-MTAB-7264_to_GSE299759"): 8.0760348123,
        ("Core12", "GSE299759_to_E-MTAB-7264"): 7.4712062938,
        ("P7_top30", "GSE299759_to_E-MTAB-7264"): 10.2876897253,
    }
    for key, expected in wgcna_expected.items():
        row = wgcna.loc[(wgcna.module == key[0]) & (wgcna.direction == key[1])].iloc[0]
        add(f"wgcna_{key[0]}_{key[1]}", close(row.Zsummary, expected), row.Zsummary, expected)

    add("gate23_four_supported_activities", int(support.bulk_supported.sum()) == 4, int(support.bulk_supported.sum()), 4)
    add("gate23_closure_0_of_4", len(closure) == 4 and int(closure.axes_passed.sum()) == 0, f"{int(closure.axes_passed.sum())}/{len(closure)}", "0/4")

    required_phrases = {
        "third_cohort_negative": "Kendall tau-b −0.0473",
        "third_cohort_small_g3": "G3 contained only two patients",
        "real_perturbation_negative": "0/7 prespecified contrasts",
        "activity_closure_negative": "0/4 closure",
        "density_not_topology": "not a fixed hub ranking or identical regulatory network",
        "docking_not_justified": "does not justify molecular docking or dynamics",
    }
    for name, phrase in required_phrases.items():
        add(f"manuscript_phrase_{name}", phrase in manuscript, phrase if phrase in manuscript else "missing", phrase)

    add("no_stale_figure3E", "Figure 3E" not in manuscript and "**E,**" not in legends.split("## Figure 3.", 1)[1].split("## Figure 4.", 1)[0], "absent" if "Figure 3E" not in manuscript else "present", "absent")
    stale_figure5 = re.findall(r"Figure 5[CD-E]", manuscript)
    add("no_stale_figure5_C_to_E", not stale_figure5, stale_figure5, [])
    add("seven_main_figure_headings", len(re.findall(r"^## Figure [1-7]\.", legends, flags=re.M)) == 7, len(re.findall(r"^## Figure [1-7]\.", legends, flags=re.M)), 7)
    add("figure5_two_panels", "**A,**" in legends.split("## Figure 5.", 1)[1].split("## Figure 6.", 1)[0] and "**B,**" in legends.split("## Figure 5.", 1)[1].split("## Figure 6.", 1)[0] and "**C,**" not in legends.split("## Figure 5.", 1)[1].split("## Figure 6.", 1)[0], "A-B", "A-B")

    reference_numbers = [int(value) for value in re.findall(r"^(\d+)\.", manuscript.split("## References", 1)[1], flags=re.M)]
    add("references_sequential_1_48", reference_numbers == list(range(1, 49)), f"{reference_numbers[0]}-{reference_numbers[-1]} ({len(reference_numbers)})", "1-48 (48)")
    for number in range(45, 49):
        add(f"new_reference_{number}_cited", f"[{number}]" in manuscript.split("## References", 1)[0], f"[{number}]" in manuscript.split("## References", 1)[0], True)

    english = abstract.split("## English abstract", 1)[1].split("---", 1)[0]
    english_words = len(re.findall(r"\b[\w–-]+\b", english))
    chinese = abstract.split("## 中文摘要", 1)[1].split("---", 1)[0]
    chinese_chars = len(re.findall(r"[\u4e00-\u9fff]", chinese))
    add("english_abstract_150_300_words", 150 <= english_words <= 300, english_words, "150-300")
    add("chinese_abstract_300_500_han", 300 <= chinese_chars <= 500, chinese_chars, "300-500")

    assembly_qc = pd.read_csv(ROOT / "figures/jtm_revision_gate21_23/jtm_gate21_23_assembly_qc.tsv", sep="\t")
    add("assembly_qc_all_pass", bool(assembly_qc["pass"].all()), f"{int(assembly_qc['pass'].sum())}/{len(assembly_qc)}", f"{len(assembly_qc)}/{len(assembly_qc)}")
    final_qc = pd.read_csv(ROOT / "results/gate23_publication_v8_2/gate23_publication_v8_2_finalization_qc.tsv", sep="\t")
    add("gate23_v8_2_finalization_all_pass", bool(final_qc["pass"].all()), f"{int(final_qc['pass'].sum())}/{len(final_qc)}", f"{len(final_qc)}/{len(final_qc)}")

    audit = pd.DataFrame(checks)
    audit.to_csv(OUT / "gate21_23_manuscript_integration_audit.tsv", sep="\t", index=False)
    failures = audit.loc[~audit["pass"]]
    if len(failures):
        raise SystemExit(failures.to_string(index=False))
    print(f"GATE21_23_MANUSCRIPT_INTEGRATION_AUDIT_PASS {len(audit)}/{len(audit)}")


if __name__ == "__main__":
    main()
