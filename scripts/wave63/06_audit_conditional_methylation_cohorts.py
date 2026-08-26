#!/usr/bin/env python3
"""Audit GSE280135 and GSE320217 sample identity before any new analysis."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/wave63_conditional_methylation_audit"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_geo_brief(path: Path) -> pd.DataFrame:
    rows = []
    for block in path.read_text(encoding="utf-8", errors="replace").split("^SAMPLE = ")[1:]:
        lines = block.splitlines()
        row: dict[str, str] = {"gsm": lines[0].strip()}
        for line in lines[1:]:
            if line.startswith("!Sample_title = "):
                row["title"] = line.split(" = ", 1)[1]
            elif line.startswith("!Sample_platform_id = "):
                row["platform"] = line.split(" = ", 1)[1]
            elif line.startswith("!Sample_source_name_ch1 = "):
                row["source_material"] = line.split(" = ", 1)[1]
            elif line.startswith("!Sample_description = Sample ID: "):
                row["basename"] = line.split("Sample ID: ", 1)[1]
            elif line.startswith("!Sample_characteristics_ch1 = "):
                item = line.split(" = ", 1)[1]
                if ": " in item:
                    key, value = item.split(": ", 1)
                    row[key.strip().lower().replace(" ", "_")] = value.strip()
        rows.append(row)
    return pd.DataFrame(rows)


def normalize_l_id(value: str) -> str:
    return re.sub(r"^L0+", "L", str(value).upper().strip())


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gse280135-metadata", type=Path, required=True)
    parser.add_argument("--gse280135-soft", type=Path, required=True)
    parser.add_argument("--gse320217-soft", type=Path, required=True)
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    chrome = pd.read_csv(args.gse280135_metadata)
    chrome_soft = parse_geo_brief(args.gse280135_soft)
    gse320 = parse_geo_brief(args.gse320217_soft)
    sample_map = pd.read_csv(ROOT / "config/sample_unit_map.tsv", sep="\t")
    gse299 = sample_map.loc[sample_map["dataset"].eq("GSE299759")].copy()
    emtab = sample_map.loc[sample_map["dataset"].str.startswith("E-MTAB", na=False)].copy()

    if len(chrome) != 69 or len(chrome_soft) != 69 or len(gse320) != 169:
        raise RuntimeError({"chrome_csv": len(chrome), "chrome_soft": len(chrome_soft), "gse320217": len(gse320)})

    chrome["normalized_l_id"] = chrome["L_ID"].map(normalize_l_id)
    gse299["normalized_l_id"] = gse299["patient_or_case_id"].map(normalize_l_id)
    gse320["overlap_gse280135_exact_basename"] = gse320["basename"].isin(set(chrome["Basename"].astype(str)))
    chrome["overlap_gse320217_exact_basename"] = chrome["Basename"].isin(set(gse320["basename"].dropna().astype(str)))
    chrome["overlap_gse299759_normalized_l_id"] = chrome["normalized_l_id"].isin(set(gse299["normalized_l_id"]))

    matched_299 = chrome.loc[chrome["overlap_gse299759_normalized_l_id"]].merge(
        gse299[["normalized_l_id", "repository_sample_id", "patient_or_case_id", "grade_canonical", "include_primary_contrast"]],
        on="normalized_l_id", how="left", validate="one_to_one",
    )
    matched_299["overlap_gse320217_exact_basename"] = matched_299["Basename"].isin(set(gse320["basename"].dropna()))
    matched_299[[
        "normalized_l_id", "L_ID", "Patient_ID", "Basename", "Grade", "repository_sample_id",
        "patient_or_case_id", "grade_canonical", "include_primary_contrast", "overlap_gse320217_exact_basename",
    ]].to_csv(OUT / "gse280135_gse299759_exact_patient_overlap.tsv", sep="\t", index=False)

    keep320 = [
        "gsm", "title", "methylation_class", "who_diagnosis", "grade", "origin", "tumor_site",
        "age", "gender", "tissue", "source_material", "basename", "platform", "overlap_gse280135_exact_basename",
    ]
    for column in keep320:
        if column not in gse320:
            gse320[column] = pd.NA
    gse320[keep320].to_csv(OUT / "gse320217_public_sample_identity_audit.tsv", sep="\t", index=False)

    keep280 = [
        "L_ID", "Patient_ID", "Basename", "Diagnosis", "Grade", "Pri_Rec_Met", "Anatomical_Location",
        "IDH_Status_General", "CHROME_NUMERICAL", "CHROME_CATEGORICAL",
        "overlap_gse299759_normalized_l_id", "overlap_gse320217_exact_basename",
    ]
    chrome[keep280].to_csv(OUT / "gse280135_public_sample_identity_audit.tsv", sep="\t", index=False)

    eligible320 = gse320.loc[
        gse320["who_diagnosis"].eq("Chondrosarcoma")
        & gse320["grade"].isin(["G2", "G3"])
        & ~gse320["overlap_gse280135_exact_basename"]
    ].copy()
    eligible320["conservative_nonkarolinska"] = ~eligible320["origin"].eq("SWE")
    eligible320[keep320 + ["conservative_nonkarolinska"]].to_csv(
        OUT / "gse320217_nonchrome_g2_g3_candidates.tsv", sep="\t", index=False
    )

    chrome_basenames = set(chrome["Basename"].astype(str))
    emtab_ids = set(emtab["patient_or_case_id"].dropna().astype(str)) | set(emtab["sample_label"].dropna().astype(str))
    exact_emtab_overlap = sorted(chrome_basenames & emtab_ids)
    summary_rows = [
        ("GSE280135", "repository_samples", len(chrome)),
        ("GSE280135", "ACT_or_G1", int(chrome["Grade"].astype(str).isin(["ACT", "G1", "1"]).sum())),
        ("GSE280135", "G2", int(chrome["Grade"].astype(str).eq("2").sum())),
        ("GSE280135", "G3", int(chrome["Grade"].astype(str).eq("3").sum())),
        ("GSE280135_vs_GSE299759", "exact_normalized_patient_overlap", len(matched_299)),
        ("GSE280135_vs_GSE299759", "strict_G2_G3_overlap", int(matched_299["include_primary_contrast"].fillna(False).astype(bool).sum())),
        ("GSE280135_vs_GSE320217", "exact_basename_overlap", int(chrome["overlap_gse320217_exact_basename"].sum())),
        ("GSE280135_vs_EMTAB", "exact_identifier_overlap", len(exact_emtab_overlap)),
        ("GSE320217", "repository_samples", len(gse320)),
        ("GSE320217", "G2_G3_chondrosarcoma_total", int((gse320["who_diagnosis"].eq("Chondrosarcoma") & gse320["grade"].isin(["G2", "G3"])).sum())),
        ("GSE320217", "non_CHROME_G2", int(eligible320["grade"].eq("G2").sum())),
        ("GSE320217", "non_CHROME_G3", int(eligible320["grade"].eq("G3").sum())),
        ("GSE320217", "non_CHROME_non_SWE_G2", int((eligible320["conservative_nonkarolinska"] & eligible320["grade"].eq("G2")).sum())),
        ("GSE320217", "non_CHROME_non_SWE_G3", int((eligible320["conservative_nonkarolinska"] & eligible320["grade"].eq("G3")).sum())),
    ]
    pd.DataFrame(summary_rows, columns=["comparison", "metric", "value"]).to_csv(
        OUT / "wave63_conditional_methylation_cohort_summary.tsv", sep="\t", index=False
    )

    decisions = pd.DataFrame([
        {
            "dataset": "GSE280135",
            "independent_new_patient_validation": "NO",
            "permitted_role": "PAIRED_CROSS_OMIC_EXPLORATION_ONLY",
            "decision": "HOLD_FOR_SEPARATE_PRELOCK",
            "reason": "The CHROME discovery cohort contains 47/54 GSE299759 RNA samples, including 44/47 strict G2/G3 tumors and all three ACT samples.",
            "candidate_analysis": "Frozen RNA score versus published CHROME numerical score and outcomes in 44 matched G2/G3 tumors; no added patient count or independent-validation language.",
        },
        {
            "dataset": "GSE320217",
            "independent_new_patient_validation": "CONDITIONAL",
            "permitted_role": "NONOVERLAP_METHYLATION_CNV_CONTEXT",
            "decision": "PASS_TO_PRELOCK_NOT_ANALYSIS",
            "reason": "After removing 68 exact CHROME basenames, 36 conventional G2/G3 specimens remain (13/23); Swedish specimens may overlap the 14-case Karolinska CHROME validation set.",
            "candidate_analysis": "Primary conservative set excludes all CHROME matches and all SWE specimens (G2/G3 6/7); broader 13/23 set may be a labelled sensitivity after a Karolinska crosswalk is obtained.",
        },
    ])
    decisions.to_csv(OUT / "wave63_conditional_methylation_decisions.tsv", sep="\t", index=False)

    fingerprints = pd.DataFrame([
        {"asset": str(args.gse280135_metadata), "bytes": args.gse280135_metadata.stat().st_size, "sha256": sha256(args.gse280135_metadata)},
        {"asset": str(args.gse280135_soft), "bytes": args.gse280135_soft.stat().st_size, "sha256": sha256(args.gse280135_soft)},
        {"asset": str(args.gse320217_soft), "bytes": args.gse320217_soft.stat().st_size, "sha256": sha256(args.gse320217_soft)},
    ])
    fingerprints.to_csv(OUT / "wave63_conditional_methylation_input_fingerprints.tsv", sep="\t", index=False)

    status = {
        "status": "PASS_IDENTITY_AUDIT",
        "gse280135_independent": False,
        "gse280135_gse299759_strict_overlap": int(matched_299["include_primary_contrast"].fillna(False).astype(bool).sum()),
        "gse280135_gse320217_exact_basename_overlap": int(chrome["overlap_gse320217_exact_basename"].sum()),
        "gse320217_nonchrome_g2_g3": {"G2": int(eligible320["grade"].eq("G2").sum()), "G3": int(eligible320["grade"].eq("G3").sum())},
        "gse320217_conservative_nonchrome_nonSWE_g2_g3": {
            "G2": int((eligible320["conservative_nonkarolinska"] & eligible320["grade"].eq("G2")).sum()),
            "G3": int((eligible320["conservative_nonkarolinska"] & eligible320["grade"].eq("G3")).sum()),
        },
        "analysis_run": False,
    }
    (OUT / "wave63_conditional_methylation_status.json").write_text(json.dumps(status, indent=2) + "\n")
    print(json.dumps(status, indent=2))


if __name__ == "__main__":
    main()
