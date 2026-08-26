#!/usr/bin/env python3
"""Release audit for the external-review analysis and figure revision."""

from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd
from PyPDF2 import PdfReader


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/external_review_revision_audit"
OUT.mkdir(parents=True, exist_ok=True)

checks: list[dict[str, object]] = []


def add(check_id: str, description: str, passed: bool, detail: object) -> None:
    checks.append(
        {
            "check_id": check_id,
            "description": description,
            "status": "PASS" if passed else "FAIL",
            "detail": str(detail),
        }
    )


assignment = pd.read_csv(ROOT / "results/manuscript/figure_assignment.tsv", sep="\t")
main = assignment[assignment["location"] == "Main"].copy()
expected_panels = {
    "Figure 1": list("ABCDEF"),
    "Figure 2": list("ABCD"),
    "Figure 3": list("ABCDE"),
    "Figure 4": list("ABCD"),
    "Figure 5": list("ABCDE"),
    "Figure 6": list("ABCD"),
    "Figure 7": list("ABCDE"),
}
for figure, expected in expected_panels.items():
    observed = main.loc[main["item"] == figure, "panel"].astype(str).tolist()
    add(f"PANEL_{figure.split()[-1]}", f"{figure} has the reviewed panel architecture",
        observed == expected, f"observed={observed}; expected={expected}")

missing: list[str] = []
non_single_page: list[str] = []
for _, row in main.iterrows():
    path = ROOT / row["source_path"]
    if not path.is_file():
        missing.append(str(row["source_path"]))
        continue
    pages = len(PdfReader(str(path)).pages)
    if pages != 1:
        non_single_page.append(f"{row['item']}{row['panel']}={pages}")
add("MAIN_SOURCE_EXISTS", "Every main-panel source PDF exists", not missing,
    missing or f"{len(main)} sources")
add("MAIN_SOURCE_SINGLE_PAGE", "Every main panel is a one-page source", not non_single_page,
    non_single_page or f"{len(main)} one-page panels")
add("MAIN_NO_DUPLICATES", "No PDF is assigned to two main panels",
    main["source_path"].nunique() == len(main),
    f"rows={len(main)}; unique={main['source_path'].nunique()}")

manuscript = (ROOT / "manuscript/main_manuscript_v1.md").read_text(encoding="utf-8")
legend = (ROOT / "manuscript/figure_legends_v1.md").read_text(encoding="utf-8")
bilingual = (ROOT / "manuscript/bilingual_abstract_v1.md").read_text(encoding="utf-8")
supp_methods = (ROOT / "manuscript/supplementary_methods_v1.md").read_text(encoding="utf-8")
supp_tables = (ROOT / "manuscript/supplementary_tables_v1.md").read_text(encoding="utf-8")
title = "Cross-scale public-data analysis identifies a proliferation-dominant transcriptomic correlate of histologic grade in conventional central chondrosarcoma"
add("TITLE_SYNC", "Reviewed restrained title is synchronized across live manuscript files",
    all(title in x for x in (manuscript, bilingual, supp_methods, supp_tables)), "4/4 files")
add("NO_OLD_TITLE", "The superseded ecosystem title is absent from live manuscript files",
    all("transcriptomic ecosystem" not in x for x in (manuscript, bilingual, supp_methods, supp_tables)),
    "main/bilingual/supplementary methods/tables")

english = bilingual.split("## English abstract", 1)[1].split("---", 1)[0].split("**Keywords:**", 1)[0]
english = re.sub(r"\*\*[^*]+:\*\*", "", english)
abstract_words = re.findall(r"\b[A-Za-z0-9]+(?:[–-][A-Za-z0-9]+)*\b", english)
add("ABSTRACT_250", "English structured abstract is at most 250 words",
    len(abstract_words) <= 250, len(abstract_words))
add("NO_FIG7F", "Live manuscript and main legend do not reference removed Figure 7F",
    "Figure 7F" not in manuscript and "**F,**" not in legend.split("## Figure 7", 1)[1].split("## Assembly rule", 1)[0],
    f"manuscript_count={manuscript.count('Figure 7F')}")
add("FIG7_REFS", "Figure 7A-E each has one main-text citation",
    all(manuscript.count(f"Figure 7{x}") == 1 for x in "ABCDE"),
    {x: manuscript.count(f"Figure 7{x}") for x in "ABCDE"})
add("FIG6B_PROVENANCE", "Main Figure 6B uses the corrected four-case source",
    ((main["item"] == "Figure 6") & (main["panel"].astype(str) == "B") &
     (main["source_figure"] == "G11_F02B")).any(),
    main.loc[(main["item"] == "Figure 6") & (main["panel"].astype(str) == "B"),
             ["source_figure", "source_path"]].to_dict("records"))

fig1d = main.loc[(main["item"] == "Figure 1") & (main["panel"].astype(str) == "D"),
                 "manuscript_message"].astype(str).tolist()
add("FIG1D_PROVENANCE", "Figure 1D is identified as the frozen weighted 30-gene score",
    len(fig1d) == 1 and "30-gene" in fig1d[0] and "core12" not in fig1d[0].lower(), fig1d)
fig1f = main.loc[(main["item"] == "Figure 1") & (main["panel"].astype(str) == "F"),
                 "manuscript_message"].astype(str).tolist()
add("FIG1F_PROVENANCE", "Figure 1F states that the 30-gene set overlaps P7 and then defines core12",
    len(fig1f) == 1 and "30-gene" in fig1f[0] and "P7" in fig1f[0] and
    "define core12" in fig1f[0], fig1f)
export_index = pd.read_csv(
    ROOT / "external_review_revision_package_20260820/supporting_files/reviewed_main_panel_index.tsv",
    sep="\t",
)
export_d = export_index.loc[(export_index["figure"] == "Figure 1") &
                            (export_index["panel"] == "D"), "message"].iat[0]
export_f = export_index.loc[(export_index["figure"] == "Figure 1") &
                            (export_index["panel"] == "F"), "message"].iat[0]
add("PROVENANCE_EXPORT_SYNC", "Reviewed panel index preserves corrected Figure 1D/F chronology",
    "30-gene" in export_d and "core12" not in export_d.lower() and
    "30-gene" in export_f and "P7" in export_f and "define core12" in export_f,
    f"D={export_d}; F={export_f}")
add("ABSTRACT_THRESHOLD", "The abstract reports frozen-threshold sensitivity 0.278",
    "frozen-threshold sensitivity 0.278" in manuscript and
    "frozen-threshold sensitivity 0.278" in bilingual, "main and bilingual abstract")
add("COMPETING_LITERATURE", "The 2026 competing multi-cohort study and DOI are cited",
    "10.3390/ijms27125307" in manuscript and
    "methodological transportability and evidence adjudication" in manuscript,
    "Ayhan et al. 2026; doi:10.3390/ijms27125307")
add("CONCLUSION_RESTRAINT", "Conclusion uses inferred-composition wording rather than asserting change",
    "microenvironmental change" not in manuscript.lower() and
    "directional differences in inferred composition" in manuscript,
    "restrained microenvironmental conclusion")

tiers = pd.read_csv(ROOT / "results/gate12/gate12_cross_platform_drug_tiers.tsv", sep="\t")
tier1 = int((tiers["cross_platform_tier"] == "TIER_1").sum())
tier2 = int((tiers["cross_platform_tier"] == "TIER_2").sum())
add("DRUG_TIERS", "Cross-platform drug conclusion is Tier 1=0 and Tier 2=0",
    tier1 == 0 and tier2 == 0, f"Tier1={tier1}; Tier2={tier2}")

mr = pd.read_csv(ROOT / "results/gate14/gate14_wald_screen.tsv", sep="\t")
mr_pass = int((mr["BH_27_evaluable"] < 0.05).sum())
add("MR_COMPLETE", "MR summary retains all 13 evaluable genes and no FDR pass",
    len(mr) == 13 and mr_pass == 0, f"n={len(mr)}; pass={mr_pass}")

coloc = pd.read_csv(ROOT / "results/gate14/gate14_coloc_summary.tsv", sep="\t")
evaluable = coloc[coloc["coloc_status"].isin(["COLOC_PASS", "COLOC_FAIL"])]
coloc_pass = int((evaluable["coloc_status"] == "COLOC_PASS").sum())
max_pph4 = float(evaluable["PP.H4"].max())
add("COLOC_COMPLETE", "Colocalization summary retains all 20 evaluable tests and no pass",
    len(evaluable) == 20 and coloc_pass == 0 and max_pph4 < 0.0851,
    f"n={len(evaluable)}; pass={coloc_pass}; max_PP.H4={max_pph4:.6f}")

required_contracts = [
    "config/gate2_review_figure_contract.tsv", "config/gate3_review_figure_contract.tsv",
    "config/gate5_figure_contract.tsv", "config/gate15_review_figure_contract.tsv",
    "config/gate16_review_figure_contract.tsv", "config/gate17_review_figure_contract.tsv",
    "config/figure5_review_contract.tsv",
    "config/figure6_review_contract.tsv", "config/figure7_review_contract.tsv",
]
add("VISUAL_CONTRACTS", "Published-prototype contracts exist for all reviewed figure groups",
    all((ROOT / x).is_file() for x in required_contracts), required_contracts)

audit = pd.DataFrame(checks)
audit.to_csv(OUT / "external_review_revision_audit.tsv", sep="\t", index=False)
summary = {
    "checks": len(audit),
    "passed": int((audit["status"] == "PASS").sum()),
    "failed": int((audit["status"] == "FAIL").sum()),
    "release_status": "PASS" if (audit["status"] == "PASS").all() else "FAIL",
}
(OUT / "external_review_revision_audit.json").write_text(
    json.dumps(summary, indent=2) + "\n", encoding="utf-8"
)
print(audit.to_string(index=False))
print(json.dumps(summary, indent=2))
if summary["failed"]:
    raise SystemExit(1)
