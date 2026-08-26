#!/usr/bin/env python3
"""Independent numerical replay for the Wave34 GeoMx proliferation analysis."""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results" / "wave34_geomx_proliferation"
EXPRESSION = ROOT / "results" / "gate11" / "gate11_log2_q3_expression_long.tsv.gz"
AOI = ROOT / "results" / "gate11" / "gate11_aoi_manifest.tsv.gz"
CTA_BACKGROUND = ROOT / "results" / "gate11" / "gate11_whole_panel_patient_effects.tsv"
GMT = ROOT / "config" / "msigdb_hallmark_v2026.1.Hs.symbols.gmt"
MODEL = ROOT / "results" / "gate5_final_model_freeze" / "gate5_frozen_pca5_ridge_gene_parameters.tsv"
CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
SETS = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"]


def parse_gmt() -> dict[str, set[str]]:
    out = {}
    for line in GMT.read_text().splitlines():
        fields = line.split("\t")
        out[fields[0]] = set(fields[2:])
    return out


def add(rows: list[dict[str, object]], check: str, observed: object, expected: object, tolerance: float = 0.0) -> None:
    if isinstance(observed, (np.ndarray, list, tuple)) or isinstance(expected, (np.ndarray, list, tuple)):
        a = np.asarray(observed, dtype=float)
        b = np.asarray(expected, dtype=float)
        error = float(np.nanmax(np.abs(a - b))) if a.size else 0.0
        passed = a.shape == b.shape and error <= tolerance
    elif isinstance(observed, (float, np.floating)) or isinstance(expected, (float, np.floating)):
        error = abs(float(observed) - float(expected))
        passed = error <= tolerance
    else:
        error = 0.0
        passed = observed == expected
    rows.append(
        {
            "check": check,
            "observed": str(observed),
            "expected": str(expected),
            "max_abs_error": error,
            "status": "PASS" if passed else "FAIL",
        }
    )


def main() -> None:
    rows: list[dict[str, object]] = []
    long = pd.read_csv(EXPRESSION, sep="\t")
    matrix_all = long.pivot(index="SegmentDisplayName", columns="gene", values="log2_q3")
    background = pd.read_csv(CTA_BACKGROUND, sep="\t")["gene"].astype(str).tolist()
    matrix = matrix_all.loc[:, background]
    metadata = pd.read_csv(AOI, sep="\t").set_index("SegmentDisplayName").loc[matrix.index]
    sets = parse_gmt()
    model30 = set(pd.read_csv(MODEL, sep="\t")["gene_symbol"].astype(str))
    genes = {name: sorted((sets[name] - model30) & set(matrix.columns)) for name in SETS}
    stored_coverage = pd.read_csv(RESULTS / "wave34_geomx_gene_coverage.tsv", sep="\t").set_index("component")
    for name in SETS:
        add(rows, f"{name} observed coverage", len(genes[name]), int(stored_coverage.loc[name, "cta_observed_genes"]))
        add(rows, f"{name} minimum coverage", len(genes[name]) >= 10, True)
        add(rows, f"{name} forbidden overlap zero", len(set(genes[name]) & model30), 0)

    replay_scores = []
    for case in CASES:
        ids = metadata.index[metadata["SlideName"].astype(str).eq(case)]
        comp = []
        for name in SETS:
            sub = matrix.loc[ids, genes[name]].astype(float)
            sd = sub.std(axis=0, ddof=0)
            z = (sub - sub.mean(axis=0)) / sd.mask(sd.eq(0), 1.0)
            z.loc[:, sd.eq(0)] = 0.0
            raw = z.mean(axis=1)
            comp.append((raw - raw.mean()) / raw.std(ddof=0))
        score = (comp[0] + comp[1]) / 2
        for segment, value in score.items():
            replay_scores.append({"SegmentDisplayName": segment, "score": float(value)})
    replay = pd.DataFrame(replay_scores).set_index("SegmentDisplayName")
    stored = pd.read_csv(RESULTS / "wave34_geomx_aoi_scores.tsv.gz", sep="\t").set_index("SegmentDisplayName")
    replay = replay.loc[stored.index]
    add(
        rows,
        "AOI composite score replay",
        replay["score"].to_numpy(),
        stored["overlap_free_proliferation_score"].to_numpy(),
        1e-9,
    )

    case_effects = []
    for case in CASES:
        idx = metadata.index[metadata["SlideName"].astype(str).eq(case)]
        region = metadata.loc[idx, "Region"].astype(str)
        value = replay.loc[idx, "score"]
        effect = float(value.loc[region.eq("tumor")].median() - value.loc[region.eq("peritumor")].median())
        case_effects.append(effect)
    stored_effects = pd.read_csv(RESULTS / "wave34_geomx_case_effects.tsv", sep="\t")
    stored_effects = stored_effects.loc[stored_effects["analysis_set"].eq("all_primary_aoi")].set_index("case_id").loc[CASES]
    add(rows, "case effects replay", case_effects, stored_effects["tumor_minus_peritumor"].to_numpy(), 1e-9)

    effects = np.asarray(case_effects)
    observed_mean = float(np.mean(effects))
    null = np.asarray([np.mean(effects * np.asarray(s)) for s in itertools.product([-1, 1], repeat=4)])
    pvalue = float(np.mean(null >= observed_mean - 1e-12))
    summary = pd.read_csv(RESULTS / "wave34_geomx_gate_summary.tsv", sep="\t").iloc[0]
    add(rows, "mean effect replay", observed_mean, float(summary["mean_case_effect"]), 1e-9)
    add(rows, "median effect replay", float(np.median(effects)), float(summary["median_case_effect"]), 1e-9)
    add(rows, "sign-flip P replay", pvalue, float(summary["one_sided_signflip_p"]), 1e-12)
    add(rows, "positive case count replay", int(np.sum(effects > 0)), int(summary["positive_cases"]))

    loco = [float(np.median(np.delete(effects, i))) for i in range(4)]
    stored_loco = pd.read_csv(RESULTS / "wave34_geomx_leave_one_case_out.tsv", sep="\t")
    add(rows, "leave-one-case-out replay", loco, stored_loco["median_remaining_effect"].to_numpy(), 1e-9)
    directional = int(np.sum(effects > 0)) >= 3 and np.median(effects) > 0 and np.all(np.asarray(loco) > 0)
    add(rows, "directional decision replay", directional, bool(summary["directional_support"]))

    audit = pd.DataFrame(rows)
    audit.to_csv(RESULTS / "wave34_geomx_independent_replay_audit.tsv", sep="\t", index=False)
    status = "PASS" if audit["status"].eq("PASS").all() else "FAIL"
    (RESULTS / "wave34_geomx_verification_status.txt").write_text(status + "\n")
    print(audit.to_string(index=False))
    print(f"Independent replay: {audit['status'].eq('PASS').sum()}/{len(audit)} PASS")
    if status != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
