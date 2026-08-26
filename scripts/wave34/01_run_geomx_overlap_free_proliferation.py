#!/usr/bin/env python3
"""Wave34 post-external GeoMx overlap-free E2F/G2M analysis.

Implements config/wave34_geomx_overlap_free_proliferation_lock.tsv.  The
biological replicate is the case; AOIs are nested sampling units.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import platform
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config"
RESULTS = ROOT / "results" / "wave34_geomx_proliferation"

EXPRESSION = ROOT / "results" / "gate11" / "gate11_log2_q3_expression_long.tsv.gz"
AOI_MANIFEST = ROOT / "results" / "gate11" / "gate11_aoi_manifest.tsv.gz"
CTA_BACKGROUND = ROOT / "results" / "gate11" / "gate11_whole_panel_patient_effects.tsv"
GMT = CONFIG / "msigdb_hallmark_v2026.1.Hs.symbols.gmt"
MODEL = (
    ROOT
    / "results"
    / "gate5_final_model_freeze"
    / "gate5_frozen_pca5_ridge_gene_parameters.tsv"
)
LOCK = CONFIG / "wave34_geomx_overlap_free_proliferation_lock.tsv"

CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
COMPONENTS = ["HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"]
MIN_GENES = 10
MIN_FRACTION = 0.05


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.10g")


def write_tsv_gz(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(
        path,
        sep="\t",
        index=False,
        na_rep="NA",
        float_format="%.10g",
        compression={"method": "gzip", "compresslevel": 9, "mtime": 0},
    )


def parse_gmt(path: Path) -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 3:
                sets[fields[0]] = fields[2:]
    return sets


def exhaustive_signflip(effects: np.ndarray) -> tuple[float, float, int]:
    observed = float(np.mean(effects))
    null = np.asarray(
        [np.mean(effects * np.asarray(signs, dtype=float)) for signs in itertools.product([-1, 1], repeat=len(effects))],
        dtype=float,
    )
    pvalue = float(np.mean(null >= observed - 1e-12))
    return observed, pvalue, len(null)


def score_case(matrix: pd.DataFrame, component_genes: dict[str, list[str]]) -> pd.DataFrame:
    component_scores: dict[str, np.ndarray] = {}
    zero_variance: dict[str, list[str]] = {}
    for component in COMPONENTS:
        genes = component_genes[component]
        sub = matrix.loc[:, genes].astype(float)
        means = sub.mean(axis=0)
        scales = sub.std(axis=0, ddof=0)
        zero = (~np.isfinite(scales)) | scales.eq(0)
        safe = scales.mask(zero, 1.0)
        z = (sub - means) / safe
        if zero.any():
            z.loc[:, zero] = 0.0
        raw_score = z.mean(axis=1)
        score_scale = float(raw_score.std(ddof=0))
        if not np.isfinite(score_scale) or score_scale == 0:
            raise RuntimeError(f"Zero-variance component score: {component}")
        component_scores[component] = ((raw_score - raw_score.mean()) / score_scale).to_numpy()
        zero_variance[component] = sorted(scales.index[zero].astype(str).tolist())
    out = pd.DataFrame(component_scores, index=matrix.index)
    out = out.rename(
        columns={
            "HALLMARK_E2F_TARGETS": "e2f_score",
            "HALLMARK_G2M_CHECKPOINT": "g2m_score",
        }
    )
    out["overlap_free_proliferation_score"] = out[["e2f_score", "g2m_score"]].mean(axis=1)
    out.attrs["zero_variance"] = zero_variance
    return out


def case_effects(scores: pd.DataFrame, mask: pd.Series, analysis_set: str) -> pd.DataFrame:
    records: list[dict[str, object]] = []
    for case in CASES:
        case_frame = scores.loc[mask & scores["SlideName"].eq(case)]
        tumor = case_frame.loc[case_frame["Region"].eq("tumor"), "overlap_free_proliferation_score"]
        peritumor = case_frame.loc[case_frame["Region"].eq("peritumor"), "overlap_free_proliferation_score"]
        eligible = len(tumor) > 0 and len(peritumor) > 0
        records.append(
            {
                "analysis_set": analysis_set,
                "case_id": case,
                "eligible": eligible,
                "n_tumor_aoi": len(tumor),
                "n_peritumor_aoi": len(peritumor),
                "tumor_median": float(tumor.median()) if len(tumor) else np.nan,
                "peritumor_median": float(peritumor.median()) if len(peritumor) else np.nan,
                "tumor_minus_peritumor": float(tumor.median() - peritumor.median()) if eligible else np.nan,
            }
        )
    return pd.DataFrame(records)


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)

    input_paths = [EXPRESSION, AOI_MANIFEST, CTA_BACKGROUND, GMT, MODEL, LOCK]
    fingerprints = pd.DataFrame(
        [
            {
                "path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for path in input_paths
        ]
    )
    write_tsv(fingerprints, RESULTS / "wave34_geomx_input_fingerprints.tsv")

    hallmark = parse_gmt(GMT)
    missing_sets = [name for name in COMPONENTS if name not in hallmark]
    if missing_sets:
        raise RuntimeError("Missing Hallmark sets: " + ",".join(missing_sets))
    model = pd.read_csv(MODEL, sep="\t")
    model30 = set(model["gene_symbol"].astype(str))
    if len(model30) != 30:
        raise RuntimeError("Frozen model is not exactly 30 unique genes")

    long = pd.read_csv(EXPRESSION, sep="\t")
    required_long = {"gene", "SegmentDisplayName", "log2_q3"}
    if not required_long.issubset(long.columns):
        raise RuntimeError("GeoMx long table lacks required columns")
    if long.duplicated(["gene", "SegmentDisplayName"]).any():
        raise RuntimeError("Duplicated gene-AOI values in GeoMx long table")
    matrix_all = long.pivot(index="SegmentDisplayName", columns="gene", values="log2_q3")
    cta_background = pd.read_csv(CTA_BACKGROUND, sep="\t")["gene"].astype(str).tolist()
    if len(cta_background) != 1779 or len(set(cta_background)) != 1779:
        raise RuntimeError("Gate11 CTA endogenous background is not exactly 1,779 unique genes")
    missing_background = sorted(set(cta_background) - set(matrix_all.columns.astype(str)))
    if missing_background:
        raise RuntimeError("CTA background genes missing from expression: " + ",".join(missing_background))
    matrix = matrix_all.loc[:, cta_background]
    manifest = pd.read_csv(AOI_MANIFEST, sep="\t")
    if manifest["SegmentDisplayName"].duplicated().any():
        raise RuntimeError("Duplicated AOI identifiers")
    manifest = manifest.set_index("SegmentDisplayName").loc[matrix.index].reset_index()
    if sorted(manifest["SlideName"].astype(str).unique()) != sorted(CASES):
        raise RuntimeError("Case identifiers differ from the frozen contract")
    if matrix_all.shape != (141, 1965):
        raise RuntimeError(f"Unexpected unfiltered Gate11 matrix dimensions: {matrix_all.shape}")
    if matrix.shape != (141, 1779):
        raise RuntimeError(f"Unexpected Gate11 matrix dimensions: {matrix.shape}")

    background = set(matrix.columns.astype(str))
    coverage_records: list[dict[str, object]] = []
    membership_records: list[dict[str, object]] = []
    component_genes: dict[str, list[str]] = {}
    coverage_pass = True
    for component in COMPONENTS:
        source = list(dict.fromkeys(hallmark[component]))
        deoverlap = [gene for gene in source if gene not in model30]
        observed = sorted(set(deoverlap) & background)
        fraction = len(observed) / len(deoverlap)
        passed = len(observed) >= MIN_GENES and fraction >= MIN_FRACTION
        coverage_pass = coverage_pass and passed
        component_genes[component] = observed
        coverage_records.append(
            {
                "component": component,
                "source_genes": len(source),
                "model30_overlap_removed": len(set(source) & model30),
                "deoverlapped_source_genes": len(deoverlap),
                "cta_observed_genes": len(observed),
                "coverage_fraction": fraction,
                "minimum_genes": MIN_GENES,
                "minimum_fraction": MIN_FRACTION,
                "coverage_pass": passed,
            }
        )
        for gene in source:
            membership_records.append(
                {
                    "component": component,
                    "gene": gene,
                    "in_model30": gene in model30,
                    "in_cta_background": gene in background,
                    "eligible_for_score": gene in observed,
                }
            )
    coverage = pd.DataFrame(coverage_records)
    membership = pd.DataFrame(membership_records)
    write_tsv(coverage, RESULTS / "wave34_geomx_gene_coverage.tsv")
    write_tsv(membership, RESULTS / "wave34_geomx_gene_membership.tsv")

    if not coverage_pass:
        summary = pd.DataFrame(
            [
                {
                    "status": "NOT_EVALUABLE_PANEL_COVERAGE",
                    "directional_support": False,
                    "n_cases": 0,
                    "positive_cases": 0,
                    "median_case_effect": np.nan,
                    "mean_case_effect": np.nan,
                    "one_sided_signflip_p": np.nan,
                    "signflip_permutations": 0,
                    "interpretation": "Coverage contract failed before score calculation",
                }
            ]
        )
        write_tsv(summary, RESULTS / "wave34_geomx_gate_summary.tsv")
        (RESULTS / "wave34_geomx_status.txt").write_text("NOT_EVALUABLE_PANEL_COVERAGE\n")
        return

    score_parts: list[pd.DataFrame] = []
    zero_rows: list[dict[str, object]] = []
    for case in CASES:
        case_ids = manifest.loc[manifest["SlideName"].astype(str).eq(case), "SegmentDisplayName"]
        scored = score_case(matrix.loc[case_ids], component_genes)
        scored.index.name = "SegmentDisplayName"
        score_parts.append(scored.reset_index())
        for component, genes in scored.attrs.get("zero_variance", {}).items():
            for gene in genes:
                zero_rows.append({"case_id": case, "component": component, "gene": gene})
    scores = pd.concat(score_parts, ignore_index=True)
    metadata_columns = [
        "SegmentDisplayName",
        "SlideName",
        "ROIID",
        "Region",
        "SegmentLabel",
        "Compartment3",
        "TechnicalQCSensitivityPass",
    ]
    scores = scores.merge(
        manifest[metadata_columns],
        on="SegmentDisplayName",
        how="left",
        validate="one_to_one",
    )
    write_tsv_gz(scores, RESULTS / "wave34_geomx_aoi_scores.tsv.gz")
    write_tsv(
        pd.DataFrame(zero_rows, columns=["case_id", "component", "gene"]),
        RESULTS / "wave34_geomx_zero_variance_genes.tsv",
    )

    all_mask = pd.Series(True, index=scores.index)
    primary = case_effects(scores, all_mask, "all_primary_aoi")
    s100 = case_effects(scores, scores["Compartment3"].eq("S100B"), "s100b_like")
    qc_pass = scores["TechnicalQCSensitivityPass"]
    if qc_pass.dtype != bool:
        qc_pass = qc_pass.astype(str).str.lower().eq("true")
    qc = case_effects(scores, qc_pass, "technical_qc_pass")
    effects = pd.concat([primary, s100, qc], ignore_index=True)
    write_tsv(effects, RESULTS / "wave34_geomx_case_effects.tsv")

    x = primary.loc[primary["eligible"], "tumor_minus_peritumor"].to_numpy(dtype=float)
    if len(x) != 4:
        raise RuntimeError("Primary GeoMx contrast did not retain four cases")
    mean_effect, pvalue, permutations = exhaustive_signflip(x)
    positive_cases = int(np.sum(x > 0))
    median_effect = float(np.median(x))

    loco_rows = []
    for omitted in CASES:
        remaining = primary.loc[primary["case_id"].ne(omitted), "tumor_minus_peritumor"].to_numpy(dtype=float)
        loco_rows.append(
            {
                "omitted_case": omitted,
                "n_remaining_cases": len(remaining),
                "median_remaining_effect": float(np.median(remaining)),
                "mean_remaining_effect": float(np.mean(remaining)),
                "positive_remaining_cases": int(np.sum(remaining > 0)),
            }
        )
    loco = pd.DataFrame(loco_rows)
    write_tsv(loco, RESULTS / "wave34_geomx_leave_one_case_out.tsv")

    directional = bool(
        positive_cases >= 3
        and median_effect > 0
        and loco["median_remaining_effect"].gt(0).all()
    )
    status = "COMPLETE_DIRECTIONAL_SUPPORT" if directional else "COMPLETE_NOT_DIRECTIONALLY_SUPPORTIVE"
    s100_eligible = s100.loc[s100["eligible"]]
    qc_eligible = qc.loc[qc["eligible"]]
    summary = pd.DataFrame(
        [
            {
                "status": status,
                "directional_support": directional,
                "n_cases": 4,
                "positive_cases": positive_cases,
                "median_case_effect": median_effect,
                "mean_case_effect": mean_effect,
                "one_sided_signflip_p": pvalue,
                "signflip_permutations": permutations,
                "s100b_eligible_cases": len(s100_eligible),
                "s100b_positive_cases": int(s100_eligible["tumor_minus_peritumor"].gt(0).sum()),
                "technical_qc_all_cases_evaluable": len(qc_eligible) == 4,
                "technical_qc_positive_cases": int(qc_eligible["tumor_minus_peritumor"].gt(0).sum()),
                "interpretation": "Post-external explanatory support only; four-case targeted CTA GeoMx cohort",
            }
        ]
    )
    write_tsv(summary, RESULTS / "wave34_geomx_gate_summary.tsv")
    (RESULTS / "wave34_geomx_status.txt").write_text(status + "\n")

    environment = {
        "python": platform.python_version(),
        "numpy": version("numpy"),
        "pandas": version("pandas"),
        "script": str(Path(__file__).relative_to(ROOT)),
        "chronology": "POST_EXTERNAL_EXPLANATORY_WAVE34",
    }
    (RESULTS / "wave34_geomx_environment.json").write_text(
        json.dumps(environment, indent=2, sort_keys=True) + "\n"
    )

    print(coverage.to_string(index=False))
    print(primary.to_string(index=False))
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
