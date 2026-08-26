#!/usr/bin/env python3
"""Independent numerical and visual-contract replay for Gate 11."""

from __future__ import annotations

import hashlib
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from openpyxl import load_workbook
except ModuleNotFoundError as exc:
    raise ModuleNotFoundError(
        "openpyxl is required; install the dependencies listed in environment/requirements.txt"
    ) from exc


ROOT = Path(__file__).resolve().parents[2]
NORM = ROOT / "metadata" / "raw" / "geomx" / "normalized raw chondrosarcoma.xlsx"
RAW = ROOT / "metadata" / "raw" / "geomx" / "counts raw chondrosarcoma.xlsx"
RESULTS = ROOT / "results" / "gate11"
FIGURES = ROOT / "figures" / "gate11"
CORE12 = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]
OBS = ["CCNA2", "CENPF", "PLK1", "TOP2A"]
CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
EXPECTED_BLOBS = {
    RAW.name: "fa473ed31cd39bfa3a5ed56a1b74155c3603c764",
    NORM.name: "6a1c9bc88feea042bd86bc76c5ee3468ef879692",
}


def git_blob(path: Path) -> str:
    data = path.read_bytes()
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def load_matrix() -> tuple[pd.DataFrame, pd.DataFrame]:
    wb = load_workbook(NORM, read_only=True, data_only=True)
    ws = wb["TargetCountMatrix"]
    rows = ws.iter_rows(values_only=True)
    regions = list(next(rows))[1:]
    header = list(next(rows))[1:]
    genes = []
    values = []
    for row in rows:
        genes.append(str(row[0]))
        values.append([float(x) for x in row[1:]])
    matrix = pd.DataFrame(values, index=genes, columns=header)
    sws = wb["SegmentProperties"]
    srows = sws.iter_rows(values_only=True)
    sh = list(next(srows))
    segment = pd.DataFrame(list(srows), columns=sh)
    segment["Region"] = regions
    segment["Compartment3"] = segment["SegmentLabel"].replace(
        {"S100": "S100B", "DAPI": "S100B"}
    )
    return matrix, segment


def main() -> None:
    checks = []
    for path in [RAW, NORM]:
        observed = git_blob(path)
        checks.append(
            {
                "check": f"source_blob::{path.name}",
                "pass": observed == EXPECTED_BLOBS[path.name],
                "max_abs_error": 0.0,
                "detail": observed,
            }
        )

    matrix, segment = load_matrix()
    genes = set(matrix.index)
    checks.append(
        {
            "check": "independent_core_coverage_4_of_12",
            "pass": len(set(CORE12) & genes) == 4,
            "max_abs_error": 0.0,
            "detail": ",".join(sorted(set(CORE12) & genes)),
        }
    )
    logm = np.log2(matrix)

    expected_gene = pd.read_csv(RESULTS / "gate11_patient_gene_effects.tsv", sep="\t")
    errors = []
    recomputed = []
    for gene in OBS + ["FOXM1", "MYC"]:
        for case in CASES:
            case_mask = segment["SlideName"].astype(str).eq(case).to_numpy()
            tmask = case_mask & segment["Region"].eq("tumor").to_numpy()
            pmask = case_mask & segment["Region"].eq("peritumor").to_numpy()
            effect = float(np.median(logm.loc[gene].to_numpy()[tmask]) - np.median(logm.loc[gene].to_numpy()[pmask]))
            stored = float(
                expected_gene[
                    (expected_gene["gene"] == gene) & (expected_gene["case_id"] == case)
                ]["tumor_minus_peritumor"].iloc[0]
            )
            errors.append(abs(effect - stored))
            recomputed.append((gene, case, effect))
    checks.append(
        {
            "check": "patient_gene_effect_replay",
            "pass": max(errors) < 1e-9,
            "max_abs_error": max(errors),
            "detail": f"{len(errors)} locked gene-case effects",
        }
    )

    stored_scores = pd.read_csv(RESULTS / "gate11_partial_core_patient_effects.tsv", sep="\t")
    score_errors = []
    signs = []
    for case in CASES:
        case_mask = segment["SlideName"].astype(str).eq(case).to_numpy()
        sub = logm.loc[OBS, case_mask].T
        z = (sub - sub.mean(axis=0)) / sub.std(axis=0, ddof=0)
        score = z.mean(axis=1).to_numpy()
        region = segment.loc[case_mask, "Region"].to_numpy()
        effect = float(np.median(score[region == "tumor"]) - np.median(score[region == "peritumor"]))
        stored = float(stored_scores.loc[stored_scores["case_id"] == case, "tumor_minus_peritumor"].iloc[0])
        score_errors.append(abs(effect - stored))
        signs.append(effect > 0)
    checks.append(
        {
            "check": "partial_score_replay",
            "pass": max(score_errors) < 1e-9,
            "max_abs_error": max(score_errors),
            "detail": f"positive_cases={sum(signs)}/4",
        }
    )
    checks.append(
        {
            "check": "partial_support_remains_false",
            "pass": sum(signs) == 1,
            "max_abs_error": 0.0,
            "detail": "predeclared threshold requires at least 3/4",
        }
    )

    s100 = pd.read_csv(RESULTS / "gate11_s100b_sensitivity.tsv", sep="\t")
    s100_score = s100[(s100["endpoint"] == "partial_core_score") & s100["eligible"]]
    checks.append(
        {
            "check": "s100b_sensitivity_three_eligible_all_negative",
            "pass": len(s100_score) == 3 and bool((s100_score["tumor_minus_peritumor"] < 0).all()),
            "max_abs_error": 0.0,
            "detail": ",".join(s100_score["case_id"].astype(str)),
        }
    )

    enrich = pd.read_csv(RESULTS / "gate11_p7_enrichment.tsv", sep="\t")
    checks.append(
        {
            "check": "p7_locked_cutoffs_and_null_fdr",
            "pass": enrich["top_n"].tolist() == [50, 100, 200]
            and enrich["observable_p7_genes"].eq(17).all()
            and enrich["bh_fdr"].eq(1.0).all(),
            "max_abs_error": 0.0,
            "detail": "overlap=" + ",".join(enrich["overlap"].astype(str)),
        }
    )

    contract = pd.read_csv(ROOT / "config" / "gate11_figure_contract.tsv", sep="\t")
    manifest = pd.read_csv(RESULTS / "gate11_figure_provenance_manifest.tsv", sep="\t")
    required = set(contract["figure_id"])
    generated = set(manifest.loc[manifest["status"] == "GENERATED", "figure_id"])
    checks.append(
        {
            "check": "figure_contract_complete",
            "pass": required == generated and len(list(FIGURES.glob("G11_F*.png"))) == 4 and len(list(FIGURES.glob("G11_F*.pdf"))) == 4,
            "max_abs_error": 0.0,
            "detail": ",".join(sorted(generated)),
        }
    )
    prohibited = [p.name for p in FIGURES.iterdir() if any(x in p.name.lower() for x in ["volcano", "sankey", "radar", "spatial_map", "umap"])]
    checks.append(
        {
            "check": "no_prohibited_figure_type",
            "pass": not prohibited,
            "max_abs_error": 0.0,
            "detail": ",".join(prohibited) if prohibited else "none",
        }
    )

    out = pd.DataFrame(checks)
    out.to_csv(
        RESULTS / "gate11_independent_replay_audit.tsv",
        sep="\t",
        index=False,
        float_format="%.10g",
    )
    if not out["pass"].all():
        raise RuntimeError(
            "Independent Gate 11 audit failed: "
            + ", ".join(out.loc[~out["pass"], "check"])
        )
    print(out.to_string(index=False))
    print(f"Independent replay: {len(out)}/{len(out)} PASS")


if __name__ == "__main__":
    main()
