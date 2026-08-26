#!/usr/bin/env python3
"""Independent replay audit for Gate 12 outputs.

This verifier does not import the Gate 12 analysis module. It rereads the
immutable source files and replays the locked high-level decisions.
"""

from __future__ import annotations

import csv
import hashlib
import os
import re
import sys
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/matplotlib-gate12-verify")
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

import openpyxl


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "external"
RESULTS = ROOT / "results" / "gate12"
DEPMAP = DATA / "depmap_24q4"
GDSC = DATA / "gdsc_release8.5"
PRISM = DATA / "prism_repurposing"

CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
FIXED14 = CORE12 + ["FOXM1", "MYC"]
MAIN_SIDS = {"SIDM00929", "SIDM00051", "SIDM00050", "SIDM00176", "SIDM00199"}
PRISM_IDS = {"ACH-000418", "ACH-000516"}

EXPECTED_MD5 = {
    "Model.csv": "675210d17675f3517b0ce39a3c274f16",
    "CRISPRGeneEffect.csv": "6edf7ade09b9b34199210b559d4745d3",
    "CRISPRGeneDependency.csv": "0d3bdadf0c59264e39f7fbadf232ccdb",
    "AchillesCommonEssentialControls.csv": "9cc07e7ebc282984d8107341dfde8f26",
    "AchillesNonessentialControls.csv": "ca6a757db1cae49b913423ce73b818cf",
    "GDSC1_fitted_dose_response_27Oct23.xlsx": "d3db01db37e4bd461641a7bc9231012b",
    "GDSC2_fitted_dose_response_27Oct23.xlsx": "a57b46470f325ae5800dca24c72c19f5",
}


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def symbol(label: str) -> str:
    match = re.match(r"^(.*) \(\d+\)$", str(label))
    return match.group(1) if match else str(label)


def drug_key(value: object) -> str:
    text = re.sub(r"\s+", " ", str(value).strip().upper())
    return text.replace("-", "").replace("/", "")


def bh(values) -> np.ndarray:
    p = np.asarray(values, dtype=float)
    order = np.argsort(p)
    adjusted = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = adjusted
    return np.clip(out, 0, 1)


def read_cal78_row(path: Path):
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        genes = [symbol(x) for x in header[1:]]
        row_ids = []
        values = None
        for row in reader:
            row_ids.append(row[0])
            if row[0] == "ACH-000516":
                values = np.array([float(x) if x else np.nan for x in row[1:]], dtype=float)
    if values is None:
        raise RuntimeError(f"CAL-78 missing from {path}")
    return genes, values, row_ids


def read_gdsc_replay(path: Path, dataset: str) -> pd.DataFrame:
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.active
    ws.reset_dimensions()
    rows = ws.iter_rows(values_only=True)
    header = list(next(rows))
    ix = {x: i for i, x in enumerate(header)}
    out = []
    for row in rows:
        sid = row[ix["SANGER_MODEL_ID"]]
        if sid not in MAIN_SIDS:
            continue
        out.append({
            "dataset": dataset,
            "sid": sid,
            "drug": drug_key(row[ix["DRUG_NAME"]]),
            "auc": float(row[ix["AUC"]]),
            "z": float(row[ix["Z_SCORE"]]),
        })
    wb.close()
    frame = pd.DataFrame(out)
    frame = frame.groupby(["dataset", "sid", "drug"], as_index=False).agg(auc=("auc", "median"), z=("z", "median"))
    frame["pct"] = frame.groupby(["dataset", "sid"])["auc"].transform(lambda x: x.rank(method="average", pct=True))
    return frame


def gdsc_sets(frame: pd.DataFrame):
    per = frame.groupby(["dataset", "drug"], as_index=False).agg(
        n=("sid", "nunique"),
        n_top=("pct", lambda x: int((x <= 0.10).sum())),
        n_z=("z", lambda x: int((x <= -1).sum())),
        med_z=("z", "median"),
    )
    set_by_dataset = {}
    strict_by_dataset = {}
    for dataset in ["GDSC1", "GDSC2"]:
        sub = per[per["dataset"] == dataset]
        set_by_dataset[dataset] = set(sub.loc[(sub["n"] >= 4) & (sub["n_top"] >= 3), "drug"])
        strict_by_dataset[dataset] = set(sub.loc[(sub["n_z"] >= 3) & (sub["med_z"] <= -1), "drug"])
    eligible1 = set(per.loc[(per["dataset"] == "GDSC1") & (per["n"] >= 4), "drug"])
    eligible2 = set(per.loc[(per["dataset"] == "GDSC2") & (per["n"] >= 4), "drug"])
    return eligible1 & eligible2, set_by_dataset["GDSC1"] & set_by_dataset["GDSC2"], strict_by_dataset["GDSC1"] & strict_by_dataset["GDSC2"]


def ffloat(value: object) -> float:
    try:
        ans = float(value)
    except (TypeError, ValueError):
        return np.nan
    return ans if np.isfinite(ans) else np.nan


def read_prism_replay(path: Path):
    rows = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        convergence_absent = "convergence" not in (reader.fieldnames or [])
        for row in reader:
            if row["depmap_id"] not in PRISM_IDS:
                continue
            upper, lower, slope = ffloat(row["upper_limit"]), ffloat(row["lower_limit"]), ffloat(row["slope"])
            r2, auc = ffloat(row["r2"]), ffloat(row["auc"])
            passed = row["passed_str_profiling"].strip().lower() in {"true", "t", "1"}
            qc = passed and all(np.isfinite(x) for x in [upper, lower, slope, r2, auc]) and r2 >= 0.70
            rows.append({
                "depmap_id": row["depmap_id"], "drug": drug_key(row["name"]),
                "screen": row["screen_id"], "auc": auc, "qc": qc,
            })
    frame = pd.DataFrame(rows)
    frame = frame[frame["qc"]].copy()
    chosen = []
    for _, group in frame.groupby(["depmap_id", "drug"], sort=False):
        if (group["screen"] == "MTS010").any():
            group = group[group["screen"] == "MTS010"]
        chosen.append(group)
    frame = pd.concat(chosen, ignore_index=True)
    frame = frame.groupby(["depmap_id", "drug"], as_index=False).agg(auc=("auc", "median"))
    frame["pct"] = frame.groupby("depmap_id")["auc"].transform(lambda x: x.rank(method="average", pct=True))
    per = frame.groupby("drug", as_index=False).agg(n=("depmap_id", "nunique"), n_top=("pct", lambda x: int((x <= 0.10).sum())))
    support = set(per.loc[(per["n"] == 2) & (per["n_top"] == 2), "drug"])
    return convergence_absent, frame, support


def add(checks, name, passed, error=0.0, detail=""):
    checks.append({"check": name, "pass": bool(passed), "max_abs_error": float(error), "detail": detail})


def main() -> None:
    checks = []
    paths = {
        "Model.csv": DEPMAP / "Model.csv",
        "CRISPRGeneEffect.csv": DEPMAP / "CRISPRGeneEffect.csv",
        "CRISPRGeneDependency.csv": DEPMAP / "CRISPRGeneDependency.csv",
        "AchillesCommonEssentialControls.csv": DEPMAP / "AchillesCommonEssentialControls.csv",
        "AchillesNonessentialControls.csv": DEPMAP / "AchillesNonessentialControls.csv",
        "GDSC1_fitted_dose_response_27Oct23.xlsx": GDSC / "GDSC1_fitted_dose_response_27Oct23.xlsx",
        "GDSC2_fitted_dose_response_27Oct23.xlsx": GDSC / "GDSC2_fitted_dose_response_27Oct23.xlsx",
    }
    for name, path in paths.items():
        actual = md5(path)
        add(checks, f"official_md5::{name}", actual == EXPECTED_MD5[name], detail=actual)

    model = pd.read_csv(paths["Model.csv"])
    chs = model[model["OncotreePrimaryDisease"].eq("Chondrosarcoma")]
    add(checks, "depmap_disease_models_9", len(chs) == 9, detail=str(len(chs)))

    genes, effect, effect_rows = read_cal78_row(paths["CRISPRGeneEffect.csv"])
    prob_genes, probability, _ = read_cal78_row(paths["CRISPRGeneDependency.csv"])
    add(checks, "depmap_gene_columns_identical", genes == prob_genes, detail=str(len(genes)))
    disease_rows = set(effect_rows) & set(chs["ModelID"])
    add(checks, "cal78_only_crispr_disease_model", disease_rows == {"ACH-000516"}, detail=";".join(sorted(disease_rows)))

    raw_fixed = pd.DataFrame({
        "gene": FIXED14,
        "gene_effect": [effect[genes.index(g)] for g in FIXED14],
        "dependency_probability": [probability[genes.index(g)] for g in FIXED14],
    })
    reported = pd.read_csv(RESULTS / "gate12_cal78_fixed_gene_dependency.tsv", sep="\t")
    replay = raw_fixed.merge(reported[["gene", "gene_effect", "dependency_probability", "robust_dependency", "strong_dependency"]], on="gene", suffixes=("_raw", "_reported"))
    effect_error = float(np.max(np.abs(replay["gene_effect_raw"] - replay["gene_effect_reported"])))
    prob_error = float(np.max(np.abs(replay["dependency_probability_raw"] - replay["dependency_probability_reported"])))
    robust = (replay["gene_effect_raw"] <= -0.5) & (replay["dependency_probability_raw"] >= 0.70)
    strong = (replay["gene_effect_raw"] <= -1) & (replay["dependency_probability_raw"] >= 0.90)
    add(checks, "fixed14_value_replay", effect_error < 1e-12 and prob_error < 1e-12, max(effect_error, prob_error), "14 effects and probabilities")
    add(checks, "core_robust_7_strong_5", int(robust[:12].sum()) == 7 and int(strong[:12].sum()) == 5, detail=f"robust={int(robust[:12].sum())};strong={int(strong[:12].sum())}")
    add(checks, "foxm1_false_myc_true", (not bool(robust.iloc[12])) and bool(robust.iloc[13]), detail=f"FOXM1={bool(robust.iloc[12])};MYC={bool(robust.iloc[13])}")

    valid = np.isfinite(effect)
    background = [g for g, ok in zip(genes, valid) if ok]
    order = np.argsort(effect[valid])
    sorted_genes = np.asarray(background)[order]
    pvals, overlaps = [], []
    for n in [100, 200, 500]:
        overlap = set(sorted_genes[:n]) & set(CORE12)
        overlaps.append(len(overlap))
        pvals.append(hypergeom.sf(len(overlap) - 1, len(background), 12, n))
    fdr = bh(pvals)
    reported_enrich = pd.read_csv(RESULTS / "gate12_cal78_core_enrichment.tsv", sep="\t")
    fdr_error = float(np.max(np.abs(fdr - reported_enrich["bh_fdr"].to_numpy())))
    add(checks, "core_enrichment_replay", overlaps == [2, 2, 4] and fdr_error < 1e-12, fdr_error, f"overlaps={overlaps}")

    gdsc = pd.concat([
        read_gdsc_replay(paths["GDSC1_fitted_dose_response_27Oct23.xlsx"], "GDSC1"),
        read_gdsc_replay(paths["GDSC2_fitted_dose_response_27Oct23.xlsx"], "GDSC2"),
    ], ignore_index=True)
    eligible, recurrent, strict = gdsc_sets(gdsc)
    add(checks, "gdsc_cross_coverage_76", len(eligible) == 76, detail=str(len(eligible)))
    add(checks, "gdsc_recurrent_exact_two", recurrent == {"SEPANTRONIUM BROMIDE", "FORETINIB"}, detail=";".join(sorted(recurrent)))
    add(checks, "gdsc_strict_z_exact_one", strict == {"PD173074"}, detail=";".join(sorted(strict)))

    convergence_absent, prism, prism_support = read_prism_replay(PRISM / "secondary-screen-dose-response-curve-parameters.csv")
    add(checks, "prism_convergence_field_absent_recorded", convergence_absent, detail="README_FILE_SCHEMA_MISMATCH")
    add(checks, "prism_models_exact_two", set(prism["depmap_id"]) == PRISM_IDS, detail=";".join(sorted(set(prism["depmap_id"]))))
    add(checks, "prism_support_exact_sangivamycin", prism_support == {"SANGIVAMYCIN"}, detail=";".join(sorted(prism_support)))
    add(checks, "cross_platform_tiers_empty", len(recurrent & prism_support) == 0, detail="no exact normalized-name overlap")

    edges = pd.read_csv(RESULTS / "gate12_functional_convergence_edges.tsv", sep="\t")
    add(checks, "functional_edges_empty", edges.empty, detail=str(len(edges)))
    manifest = pd.read_csv(RESULTS / "gate12_figure_provenance_manifest.tsv", sep="\t")
    add(checks, "figure_contract_complete", set(manifest["figure_id"]) == {f"G12_F0{i}" for i in range(1, 8)}, detail=";".join(sorted(set(manifest["figure_id"]))))
    f6 = manifest[manifest["figure_id"] == "G12_F06"]
    add(checks, "network_correctly_not_generated", len(f6) == 1 and f6.iloc[0]["status"] == "NOT_GENERATED_NO_ELIGIBLE_EDGES", detail=f6.iloc[0]["status"] if len(f6) else "missing")

    audit = pd.DataFrame(checks)
    audit.to_csv(RESULTS / "gate12_independent_replay_audit.tsv", sep="\t", index=False)
    print(audit.to_string(index=False))
    print(f"Independent replay: {int(audit['pass'].sum())}/{len(audit)} PASS")
    if not bool(audit["pass"].all()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
