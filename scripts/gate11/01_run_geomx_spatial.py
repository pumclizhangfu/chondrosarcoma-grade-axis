#!/usr/bin/env python3
"""Gate 11: patient-aware analysis of the public chondrosarcoma GeoMx CTA cohort.

This script implements the frozen contract in config/gate11_geomx_spatial_lock.tsv.
It intentionally does not create a tissue/spot map because no reproducible tissue image is
distributed with the eligible local asset.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import platform
import sys
from pathlib import Path

os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(__file__).resolve().parents[2] / "environment" / "matplotlib-cache"),
)
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

try:
    from openpyxl import load_workbook
    import openpyxl
except ModuleNotFoundError as exc:
    raise ModuleNotFoundError(
        "openpyxl is required; install the dependencies listed in environment/requirements.txt"
    ) from exc


ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config"
RAW_DIR = ROOT / "metadata" / "raw" / "geomx"
RESULTS = ROOT / "results" / "gate11"
FIGURES = ROOT / "figures" / "gate11"

RAW_XLSX = RAW_DIR / "counts raw chondrosarcoma.xlsx"
NORM_XLSX = RAW_DIR / "normalized raw chondrosarcoma.xlsx"
P7_PATH = ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv"
MODEL30_PATH = (
    ROOT
    / "results"
    / "gate5_final_model_freeze"
    / "gate5_frozen_pca5_ridge_gene_parameters.tsv"
)

CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
REGIONS = ["tumor", "peritumor"]
COMPARTMENTS = ["S100B", "CD3", "CD68"]
CORE12 = [
    "ASPM",
    "CCNA2",
    "CDCA8",
    "CENPE",
    "CENPF",
    "CKAP2L",
    "DEPDC1",
    "KIF20A",
    "NUSAP1",
    "PLK1",
    "SGO1",
    "TOP2A",
]
OBS_CORE = ["CCNA2", "CENPF", "PLK1", "TOP2A"]
CANDIDATES = ["FOXM1", "MYC"]
IMMUNE = [
    "PTPRC",
    "CD3D",
    "CD3E",
    "CD8A",
    "CD4",
    "CD68",
    "NKG7",
    "CXCL9",
    "CXCL10",
    "CCL5",
    "HLA-DRA",
]
CARTILAGE = ["COL2A1", "COL11A2", "MIA", "SOX9", "ACAN", "COMP", "S100B"]
FIXED_PANEL = OBS_CORE + CANDIDATES + IMMUNE + CARTILAGE
FULL_COVERAGE_MIN = 10

EXPECTED_GIT_BLOB = {
    RAW_XLSX.name: "fa473ed31cd39bfa3a5ed56a1b74155c3603c764",
    NORM_XLSX.name: "6a1c9bc88feea042bd86bc76c5ee3468ef879692",
}
EXPECTED_SHA256 = {
    RAW_XLSX.name: "cb06d5c281656c258c624fa8807a0c217af01790c8362df33b458fae55e2b265",
    NORM_XLSX.name: "7c0567592f57670f42e00be3a09e051bf2ad7c3a34c1d6f500b132950e08648d",
}

PALETTE = {
    "canvas": "#FFFFFF",
    "text": "#000000",
    "dot_low": "#2C0A7A",
    "dot_mid": "#3FAE54",
    "dot_high": "#FFD92F",
    "enrich_low": "#67A9CF",
    "enrich_mid": "#B8B8B8",
    "enrich_high": "#D6604D",
    "heat_low": "#2C7FB8",
    "heat_mid": "#F7F7F7",
    "heat_high": "#D6604D",
    "bar": "#CC6C6C",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def git_blob_sha1(path: Path) -> str:
    data = path.read_bytes()
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def write_tsv(df: pd.DataFrame, path: Path, index: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=index, na_rep="NA", float_format="%.10g")


def write_tsv_gz(df: pd.DataFrame, path: Path, index: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(
        path,
        sep="\t",
        index=index,
        na_rep="NA",
        float_format="%.10g",
        compression={"method": "gzip", "compresslevel": 9, "mtime": 0},
    )


def bh_adjust(values: list[float]) -> np.ndarray:
    p = np.asarray(values, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    out = np.empty(n)
    out[order] = adjusted
    return out


def load_target_matrix(path: Path) -> tuple[pd.DataFrame, list[str], list[str]]:
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb["TargetCountMatrix"]
    rows = ws.iter_rows(values_only=True)
    first = list(next(rows))
    if first[0] is None:
        regions = [str(x) for x in first[1:]]
        header = list(next(rows))
    else:
        regions = []
        header = first
    sample_names = [str(x) for x in header[1:]]
    genes: list[str] = []
    values: list[list[float]] = []
    for row in rows:
        if row[0] is None:
            continue
        genes.append(str(row[0]))
        values.append([float(x) for x in row[1:]])
    matrix = pd.DataFrame(values, index=genes, columns=sample_names)
    if matrix.index.duplicated().any():
        raise RuntimeError("Duplicated target names in TargetCountMatrix")
    return matrix, sample_names, regions


def load_sheet(path: Path, sheet: str) -> pd.DataFrame:
    wb = load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet]
    rows = ws.iter_rows(values_only=True)
    header = [str(x) if x is not None else "" for x in next(rows)]
    return pd.DataFrame(list(rows), columns=header)


def make_aoi_manifest(sample_names: list[str], regions: list[str]) -> pd.DataFrame:
    seg = load_sheet(NORM_XLSX, "SegmentProperties")
    if seg["SegmentDisplayName"].astype(str).tolist() != sample_names:
        raise RuntimeError("SegmentProperties order does not match TargetCountMatrix")
    if len(regions) != len(seg):
        raise RuntimeError("Region-label count does not match AOI count")
    out = seg.copy()
    out.insert(5, "Region", regions)
    out["Compartment3"] = out["SegmentLabel"].replace(
        {"S100": "S100B", "DAPI": "S100B"}
    )
    out["QCFlags"] = out["QCFlags"].fillna("").astype(str)
    out["SevereTechnicalFlags"] = out["QCFlags"].map(
        lambda x: ",".join(
            token
            for token in x.split(",")
            if token and "Negative Probe Count" not in token
        )
    )
    out["TechnicalQCSensitivityPass"] = out["SevereTechnicalFlags"].eq("")
    out["NormalizedCTA_LOQ"] = (
        pd.to_numeric(
            out["LOQ (Human NGS Cancer Transcriptome Atlas RNA_1.0)"],
            errors="coerce",
        )
        * pd.to_numeric(out["NormalizationFactor"], errors="coerce")
    )
    if sorted(out["SlideName"].astype(str).unique()) != sorted(CASES):
        raise RuntimeError("Case identifiers differ from the frozen lock")
    return out


def case_region_medians(log_expr: pd.DataFrame, aoi: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for case in CASES:
        for region in REGIONS:
            mask = (aoi["SlideName"].astype(str) == case) & (aoi["Region"] == region)
            vals = log_expr.loc[:, mask.to_numpy()].median(axis=1)
            for gene, value in vals.items():
                rows.append(
                    {
                        "case_id": case,
                        "region": region,
                        "gene": gene,
                        "median_log2_q3": float(value),
                        "n_aoi": int(mask.sum()),
                    }
                )
    return pd.DataFrame(rows)


def patient_gene_effects(pseudobulk: pd.DataFrame) -> pd.DataFrame:
    wide = pseudobulk.pivot(index=["case_id", "gene"], columns="region", values="median_log2_q3")
    wide["tumor_minus_peritumor"] = wide["tumor"] - wide["peritumor"]
    return wide.reset_index()


def observable_core_scores(log_expr: pd.DataFrame, aoi: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    score_parts = []
    for case in CASES:
        mask = aoi["SlideName"].astype(str).eq(case).to_numpy()
        sub = log_expr.loc[OBS_CORE, mask].T
        sd = sub.std(axis=0, ddof=0)
        if (sd <= 0).any():
            raise RuntimeError(f"Zero within-case variance in observed core: {case}")
        z = (sub - sub.mean(axis=0)) / sd
        score_parts.append(
            pd.DataFrame(
                {
                    "SegmentDisplayName": sub.index,
                    "case_id": case,
                    "partial_core_score": z.mean(axis=1).to_numpy(),
                }
            )
        )
    scores = pd.concat(score_parts, ignore_index=True)
    scores = scores.merge(
        aoi[["SegmentDisplayName", "Region", "Compartment3", "TechnicalQCSensitivityPass"]],
        on="SegmentDisplayName",
        how="left",
        validate="one_to_one",
    )
    effects = []
    for case in CASES:
        sub = scores[scores["case_id"] == case]
        tumor = sub.loc[sub["Region"] == "tumor", "partial_core_score"].median()
        peri = sub.loc[sub["Region"] == "peritumor", "partial_core_score"].median()
        effects.append(
            {
                "case_id": case,
                "tumor_median": tumor,
                "peritumor_median": peri,
                "tumor_minus_peritumor": tumor - peri,
                "n_tumor_aoi": int((sub["Region"] == "tumor").sum()),
                "n_peritumor_aoi": int((sub["Region"] == "peritumor").sum()),
            }
        )
    return scores, pd.DataFrame(effects)


def s100b_sensitivity(log_expr: pd.DataFrame, aoi: pd.DataFrame, scores: pd.DataFrame) -> pd.DataFrame:
    records = []
    for case in CASES:
        mask_case = aoi["SlideName"].astype(str).eq(case)
        mask_comp = aoi["Compartment3"].eq("S100B")
        eligible = all(((mask_case & mask_comp & aoi["Region"].eq(region)).sum() > 0) for region in REGIONS)
        if not eligible:
            records.append(
                {
                    "case_id": case,
                    "endpoint": "partial_core_score",
                    "eligible": False,
                    "tumor_minus_peritumor": np.nan,
                    "reason": "missing_region_in_S100B_like",
                }
            )
            continue
        ss = scores[(scores["case_id"] == case) & (scores["Compartment3"] == "S100B")]
        records.append(
            {
                "case_id": case,
                "endpoint": "partial_core_score",
                "eligible": True,
                "tumor_minus_peritumor": ss.loc[ss["Region"] == "tumor", "partial_core_score"].median()
                - ss.loc[ss["Region"] == "peritumor", "partial_core_score"].median(),
                "reason": "eligible",
            }
        )
        for gene in OBS_CORE + CANDIDATES:
            vals = log_expr.loc[gene]
            tmask = (mask_case & mask_comp & aoi["Region"].eq("tumor")).to_numpy()
            pmask = (mask_case & mask_comp & aoi["Region"].eq("peritumor")).to_numpy()
            records.append(
                {
                    "case_id": case,
                    "endpoint": gene,
                    "eligible": True,
                    "tumor_minus_peritumor": float(np.median(vals[tmask]) - np.median(vals[pmask])),
                    "reason": "eligible",
                }
            )
    return pd.DataFrame(records)


def leave_one_case_out(gene_effects: pd.DataFrame, score_effects: pd.DataFrame) -> pd.DataFrame:
    endpoints = OBS_CORE + CANDIDATES
    rows = []
    for omitted in CASES:
        keep = [c for c in CASES if c != omitted]
        rows.append(
            {
                "omitted_case": omitted,
                "endpoint": "partial_core_score",
                "median_remaining_patient_effect": float(
                    score_effects.loc[score_effects["case_id"].isin(keep), "tumor_minus_peritumor"].median()
                ),
                "positive_remaining_cases": int(
                    (
                        score_effects.loc[
                            score_effects["case_id"].isin(keep), "tumor_minus_peritumor"
                        ]
                        > 0
                    ).sum()
                ),
                "n_remaining_cases": 3,
            }
        )
        for gene in endpoints:
            x = gene_effects[(gene_effects["gene"] == gene) & gene_effects["case_id"].isin(keep)][
                "tumor_minus_peritumor"
            ]
            rows.append(
                {
                    "omitted_case": omitted,
                    "endpoint": gene,
                    "median_remaining_patient_effect": float(x.median()),
                    "positive_remaining_cases": int((x > 0).sum()),
                    "n_remaining_cases": 3,
                }
            )
    return pd.DataFrame(rows)


def positive_control_summary(gene_effects: pd.DataFrame, genes_present: set[str]) -> pd.DataFrame:
    rows = []
    for set_name, genes, expected in [
        ("immune_exclusion", IMMUNE, "negative_tumor_minus_peritumor"),
        ("cartilage_tumor", CARTILAGE, "positive_tumor_minus_peritumor"),
    ]:
        for gene in genes:
            if gene not in genes_present:
                rows.append(
                    {
                        "gene_set": set_name,
                        "gene": gene,
                        "present": False,
                        "expected_direction": expected,
                        "median_patient_effect": np.nan,
                        "directionally_concordant_cases": 0,
                        "n_cases": 0,
                    }
                )
                continue
            x = gene_effects.loc[gene_effects["gene"] == gene, "tumor_minus_peritumor"]
            concordant = int((x < 0).sum()) if expected.startswith("negative") else int((x > 0).sum())
            rows.append(
                {
                    "gene_set": set_name,
                    "gene": gene,
                    "present": True,
                    "expected_direction": expected,
                    "median_patient_effect": float(x.median()),
                    "directionally_concordant_cases": concordant,
                    "n_cases": int(len(x)),
                }
            )
    return pd.DataFrame(rows)


def p7_enrichment(whole_effects: pd.DataFrame, p7: list[str]) -> tuple[pd.DataFrame, int]:
    background = set(whole_effects["gene"])
    observed_p7 = set(p7) & background
    rows = []
    ranked = whole_effects.sort_values(["median_patient_effect", "gene"], ascending=[False, True])
    for top_n in [50, 100, 200]:
        top = set(ranked.head(top_n)["gene"])
        overlap = len(top & observed_p7)
        M = len(background)
        K = len(observed_p7)
        n = min(top_n, M)
        p = float(hypergeom.sf(overlap - 1, M, K, n)) if K > 0 else np.nan
        a = overlap
        b = n - a
        c = K - a
        d = M - a - b - c
        odds = (a * d) / (b * c) if b > 0 and c > 0 else (np.inf if a > 0 else np.nan)
        rows.append(
            {
                "gene_set": "Gate3_P7_top50",
                "top_n": top_n,
                "background_genes": M,
                "observable_p7_genes": K,
                "overlap": overlap,
                "odds_ratio": odds,
                "hypergeometric_p": p,
                "overlap_genes": ",".join(sorted(top & observed_p7)),
            }
        )
    out = pd.DataFrame(rows)
    if out["hypergeometric_p"].notna().all():
        out["bh_fdr"] = bh_adjust(out["hypergeometric_p"].tolist())
    else:
        out["bh_fdr"] = np.nan
    return out, len(observed_p7)


def dotplot_source(log_expr: pd.DataFrame, norm_expr: pd.DataFrame, aoi: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for gene in [g for g in FIXED_PANEL if g in log_expr.index]:
        for region in REGIONS:
            for compartment in COMPARTMENTS:
                per_case = []
                for case in CASES:
                    mask = (
                        aoi["SlideName"].astype(str).eq(case)
                        & aoi["Region"].eq(region)
                        & aoi["Compartment3"].eq(compartment)
                    ).to_numpy()
                    if mask.sum() == 0:
                        continue
                    expr = log_expr.loc[gene].to_numpy()[mask]
                    q3 = norm_expr.loc[gene].to_numpy()[mask]
                    loq = aoi.loc[mask, "NormalizedCTA_LOQ"].to_numpy(dtype=float)
                    per_case.append((float(np.median(expr)), float(np.mean(q3 > loq))))
                if per_case:
                    rows.append(
                        {
                            "gene": gene,
                            "region": region,
                            "compartment3": compartment,
                            "patient_balanced_median_log2_q3": float(np.median([x[0] for x in per_case])),
                            "patient_balanced_fraction_above_loq": float(np.mean([x[1] for x in per_case])),
                            "n_cases": len(per_case),
                        }
                    )
                else:
                    rows.append(
                        {
                            "gene": gene,
                            "region": region,
                            "compartment3": compartment,
                            "patient_balanced_median_log2_q3": np.nan,
                            "patient_balanced_fraction_above_loq": np.nan,
                            "n_cases": 0,
                        }
                    )
    return pd.DataFrame(rows)


def configure_axes(ax: plt.Axes) -> None:
    ax.set_facecolor(PALETTE["canvas"])
    ax.tick_params(colors=PALETTE["text"], labelsize=8)
    for spine in ax.spines.values():
        spine.set_color(PALETTE["text"])


def save_figure(fig: plt.Figure, stem: str) -> list[Path]:
    paths = []
    for suffix in ["png", "pdf"]:
        path = FIGURES / f"{stem}.{suffix}"
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor=PALETTE["canvas"])
        paths.append(path)
    plt.close(fig)
    return paths


def plot_heatmap(pseudobulk: pd.DataFrame, genes_present: set[str]) -> list[Path]:
    genes = [g for g in FIXED_PANEL if g in genes_present]
    sub = pseudobulk[pseudobulk["gene"].isin(genes)].copy()
    table = sub.pivot(index=["case_id", "region"], columns="gene", values="median_log2_q3")
    table = table.reindex(pd.MultiIndex.from_product([CASES, REGIONS], names=["case_id", "region"]))
    table = table.reindex(columns=genes)
    z = (table - table.mean(axis=0)) / table.std(axis=0, ddof=0).replace(0, np.nan)
    cmap = LinearSegmentedColormap.from_list(
        "xu_heat", [PALETTE["heat_low"], PALETTE["heat_mid"], PALETTE["heat_high"]]
    )
    fig, ax = plt.subplots(figsize=(max(9, 0.42 * len(genes)), 5.4), facecolor=PALETTE["canvas"])
    im = ax.imshow(z.to_numpy(), aspect="auto", cmap=cmap, vmin=-2, vmax=2)
    ax.set_xticks(np.arange(len(genes)), labels=genes, rotation=90)
    ax.set_yticks(
        np.arange(len(table)), labels=[f"{case} | {region}" for case, region in table.index]
    )
    ax.set_title("Patient-balanced GeoMx region medians", color=PALETTE["text"], fontsize=11)
    ax.set_xlabel("Locked genes", color=PALETTE["text"])
    ax.set_ylabel("Case | author region", color=PALETTE["text"])
    configure_axes(ax)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cb.set_label("Gene-wise z score", color=PALETTE["text"], fontsize=8)
    cb.ax.tick_params(colors=PALETTE["text"], labelsize=7)
    return save_figure(fig, "G11_F01_patient_region_heatmap")


def plot_effect_bar(gene_effects: pd.DataFrame) -> list[Path]:
    summary = (
        gene_effects[gene_effects["gene"].isin(OBS_CORE + CANDIDATES)]
        .groupby("gene", as_index=False)["tumor_minus_peritumor"]
        .median()
        .sort_values(["tumor_minus_peritumor", "gene"], ascending=[True, True])
    )
    fig, ax = plt.subplots(figsize=(6.2, 3.8), facecolor=PALETTE["canvas"])
    ax.barh(
        summary["gene"],
        summary["tumor_minus_peritumor"],
        color=PALETTE["bar"],
        edgecolor=PALETTE["text"],
        linewidth=0.5,
    )
    ax.axvline(0, color=PALETTE["text"], linewidth=0.8)
    ax.set_xlabel("Median patient tumor − peritumor log2(Q3)", color=PALETTE["text"])
    ax.set_ylabel("")
    ax.set_title("Locked core-observable genes and candidates", color=PALETTE["text"], fontsize=11)
    configure_axes(ax)
    return save_figure(fig, "G11_F02_patient_effect_bar")


def plot_dotplot(source: pd.DataFrame, genes_present: set[str]) -> list[Path]:
    genes = [g for g in FIXED_PANEL if g in genes_present]
    groups = [(r, c) for r in REGIONS for c in COMPARTMENTS]
    cmap = LinearSegmentedColormap.from_list(
        "xu_dot", [PALETTE["dot_low"], PALETTE["dot_mid"], PALETTE["dot_high"]]
    )
    plot = source.copy()
    vmin = plot["patient_balanced_median_log2_q3"].quantile(0.02)
    vmax = plot["patient_balanced_median_log2_q3"].quantile(0.98)
    fig, ax = plt.subplots(figsize=(7.2, max(7, 0.32 * len(genes))), facecolor=PALETTE["canvas"])
    for yi, gene in enumerate(genes):
        for xi, (region, compartment) in enumerate(groups):
            row = plot[
                (plot["gene"] == gene)
                & (plot["region"] == region)
                & (plot["compartment3"] == compartment)
            ].iloc[0]
            if row["n_cases"] == 0:
                continue
            size = 12 + 160 * row["patient_balanced_fraction_above_loq"]
            ax.scatter(
                xi,
                yi,
                s=size,
                c=[row["patient_balanced_median_log2_q3"]],
                cmap=cmap,
                vmin=vmin,
                vmax=vmax,
                edgecolors=PALETTE["text"],
                linewidths=0.25,
            )
    ax.set_xticks(
        range(len(groups)), labels=[f"{r}\n{c}" for r, c in groups], rotation=35, ha="right"
    )
    ax.set_yticks(range(len(genes)), labels=genes)
    ax.invert_yaxis()
    ax.set_title("GeoMx region × morphology compartment", color=PALETTE["text"], fontsize=11)
    ax.set_xlabel("Author region and compartment", color=PALETTE["text"])
    ax.set_ylabel("Locked gene panel", color=PALETTE["text"])
    configure_axes(ax)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=vmin, vmax=vmax))
    cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.03)
    cb.set_label("Patient-balanced median log2(Q3)", color=PALETTE["text"], fontsize=8)
    cb.ax.tick_params(colors=PALETTE["text"], labelsize=7)
    for fraction, label in [(0.25, "25%"), (0.5, "50%"), (0.75, "75%")]:
        ax.scatter([], [], s=12 + 160 * fraction, color=PALETTE["heat_mid"], edgecolor=PALETTE["text"], label=label)
    legend = ax.legend(
        title="Above CTA LOQ",
        loc="upper left",
        bbox_to_anchor=(1.16, 1.0),
        frameon=False,
        fontsize=7,
        title_fontsize=8,
    )
    for text in legend.get_texts():
        text.set_color(PALETTE["text"])
    legend.get_title().set_color(PALETTE["text"])
    return save_figure(fig, "G11_F03_region_compartment_dotplot")


def plot_enrichment(enrichment: pd.DataFrame, eligible: bool) -> list[Path]:
    if not eligible:
        return []
    cmap = LinearSegmentedColormap.from_list(
        "xu_enrich",
        [PALETTE["enrich_low"], PALETTE["enrich_mid"], PALETTE["enrich_high"]],
    )
    x = enrichment["top_n"].to_numpy()
    y = np.zeros(len(enrichment))
    color = -np.log10(enrichment["bh_fdr"].clip(lower=np.finfo(float).tiny))
    size = 50 + 45 * enrichment["overlap"].to_numpy()
    color_max = max(1.0, float(color.max()))
    fig, ax = plt.subplots(figsize=(6.2, 2.8), facecolor=PALETTE["canvas"])
    sc = ax.scatter(
        x,
        y,
        s=size,
        c=color,
        cmap=cmap,
        vmin=0,
        vmax=color_max,
        edgecolors=PALETTE["text"],
        linewidths=0.5,
    )
    ax.set_xticks([50, 100, 200], labels=["Top 50", "Top 100", "Top 200"])
    ax.set_yticks([0], labels=["Gate 3 P7 top-50"])
    ax.set_ylim(-0.7, 0.7)
    ax.set_xlabel("Patient-balanced tumor-up ranking cutoff", color=PALETTE["text"])
    ax.set_title("Frozen proliferation-program enrichment", color=PALETTE["text"], fontsize=11)
    configure_axes(ax)
    cb = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.04)
    cb.set_label("−log10(BH FDR)", color=PALETTE["text"], fontsize=8)
    cb.ax.tick_params(colors=PALETTE["text"], labelsize=7)
    return save_figure(fig, "G11_F04_p7_enrichment_bubble")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)

    audits: list[dict[str, object]] = []
    fingerprints = []
    for path in [RAW_XLSX, NORM_XLSX, P7_PATH, MODEL30_PATH, CONFIG / "gate11_geomx_spatial_lock.tsv", CONFIG / "gate11_figure_contract.tsv"]:
        digest = sha256(path)
        record = {
            "file": str(path.relative_to(ROOT)),
            "bytes": path.stat().st_size,
            "sha256": digest,
        }
        if path in [RAW_XLSX, NORM_XLSX]:
            blob = git_blob_sha1(path)
            record["git_blob_sha1"] = blob
            record["expected_git_blob_sha1"] = EXPECTED_GIT_BLOB[path.name]
            audits.append(
                {
                    "check": f"official_blob_match::{path.name}",
                    "pass": blob == EXPECTED_GIT_BLOB[path.name],
                    "detail": blob,
                }
            )
            audits.append(
                {
                    "check": f"sha256_match::{path.name}",
                    "pass": digest == EXPECTED_SHA256[path.name],
                    "detail": digest,
                }
            )
        fingerprints.append(record)
    write_tsv(pd.DataFrame(fingerprints), RESULTS / "gate11_input_fingerprints.tsv")

    norm_expr, sample_names, regions = load_target_matrix(NORM_XLSX)
    raw_expr, raw_names, raw_regions = load_target_matrix(RAW_XLSX)
    if sample_names != raw_names:
        raise RuntimeError("Raw and normalized sample names differ")
    if raw_regions:
        raise RuntimeError("Raw workbook unexpectedly contains a region row")
    aoi = make_aoi_manifest(sample_names, regions)
    write_tsv_gz(aoi, RESULTS / "gate11_aoi_manifest.tsv.gz")

    genes_present = set(norm_expr.index)
    for gene in OBS_CORE + CANDIDATES:
        if gene not in genes_present:
            raise RuntimeError(f"Locked observable gene missing: {gene}")
    audits.extend(
        [
            {"check": "case_count_is_4", "pass": aoi["SlideName"].nunique() == 4, "detail": aoi["SlideName"].nunique()},
            {"check": "roi_count_is_68", "pass": aoi["ROIID"].nunique() == 68, "detail": aoi["ROIID"].nunique()},
            {"check": "aoi_count_is_141", "pass": len(aoi) == 141, "detail": len(aoi)},
            {"check": "regions_exact", "pass": set(aoi["Region"]) == set(REGIONS), "detail": ",".join(sorted(set(aoi["Region"])))},
            {"check": "q3_all_positive", "pass": bool((norm_expr.to_numpy() > 0).all()), "detail": float(norm_expr.min().min())},
            {"check": "normalization_is_multiplicative", "pass": bool(np.allclose(norm_expr.loc[raw_expr.index].to_numpy(), raw_expr.to_numpy() * aoi["NormalizationFactor"].to_numpy()[None, :], rtol=1e-10, atol=1e-10)), "detail": "Q3 = target_geomean * NormalizationFactor"},
        ]
    )

    log_expr = np.log2(norm_expr)
    long_expr = (
        log_expr.reset_index(names="gene")
        .melt(id_vars="gene", var_name="SegmentDisplayName", value_name="log2_q3")
        .merge(
            aoi[["SegmentDisplayName", "SlideName", "ROIID", "Region", "SegmentLabel", "Compartment3"]],
            on="SegmentDisplayName",
            how="left",
            validate="many_to_one",
        )
    )
    write_tsv_gz(long_expr, RESULTS / "gate11_log2_q3_expression_long.tsv.gz")

    p7_table = pd.read_csv(P7_PATH, sep="\t")
    p7 = p7_table[(p7_table["program"] == "P7") & (p7_table["rank"] <= 50)].sort_values("rank")["gene"].tolist()
    model30 = pd.read_csv(MODEL30_PATH, sep="\t")["gene_symbol"].astype(str).tolist()
    coverage_rows = []
    for set_name, genes in [
        ("frozen_core12", CORE12),
        ("observable_core4", OBS_CORE),
        ("frozen_candidates", CANDIDATES),
        ("gate5_frozen_model30", model30),
        ("gate3_P7_top50", p7),
        ("immune_positive_control", IMMUNE),
        ("cartilage_positive_control", CARTILAGE),
    ]:
        for gene in genes:
            coverage_rows.append({"gene_set": set_name, "gene": gene, "present_in_cta": gene in genes_present})
    coverage = pd.DataFrame(coverage_rows)
    write_tsv(coverage, RESULTS / "gate11_panel_gene_coverage.tsv")
    core_coverage = int(coverage.query("gene_set == 'frozen_core12'")["present_in_cta"].sum())

    target_props = load_sheet(RAW_XLSX, "TargetProperties")
    eligible_targets = target_props[
        target_props["CodeClass"].astype(str).eq("Endogenous")
        & target_props["ProbePool"].astype(str).eq("01")
        & target_props["TargetName"].astype(str).isin(genes_present)
    ]["TargetName"].astype(str).drop_duplicates().tolist()

    pseudobulk = case_region_medians(log_expr, aoi)
    write_tsv_gz(pseudobulk, RESULTS / "gate11_patient_region_gene_medians.tsv.gz")
    gene_effects = patient_gene_effects(pseudobulk)
    write_tsv(gene_effects, RESULTS / "gate11_patient_gene_effects.tsv")

    scores, score_effects = observable_core_scores(log_expr, aoi)
    write_tsv_gz(scores, RESULTS / "gate11_partial_core_aoi_scores.tsv.gz")
    write_tsv(score_effects, RESULTS / "gate11_partial_core_patient_effects.tsv")

    s100b = s100b_sensitivity(log_expr, aoi, scores)
    write_tsv(s100b, RESULTS / "gate11_s100b_sensitivity.tsv")
    loco = leave_one_case_out(gene_effects, score_effects)
    write_tsv(loco, RESULTS / "gate11_leave_one_case_out.tsv")
    positive = positive_control_summary(gene_effects, genes_present)
    write_tsv(positive, RESULTS / "gate11_positive_control_summary.tsv")

    whole = (
        gene_effects[gene_effects["gene"].isin(eligible_targets)]
        .groupby("gene", as_index=False)
        .agg(
            median_patient_effect=("tumor_minus_peritumor", "median"),
            positive_cases=("tumor_minus_peritumor", lambda x: int((x > 0).sum())),
            negative_cases=("tumor_minus_peritumor", lambda x: int((x < 0).sum())),
            n_cases=("case_id", "nunique"),
        )
        .sort_values(["median_patient_effect", "gene"], ascending=[False, True])
    )
    write_tsv(whole, RESULTS / "gate11_whole_panel_patient_effects.tsv")
    enrichment, p7_observable = p7_enrichment(whole, p7)
    enrichment_eligible = p7_observable >= 10
    enrichment["coverage_gate_pass"] = enrichment_eligible
    write_tsv(enrichment, RESULTS / "gate11_p7_enrichment.tsv")

    dots = dotplot_source(log_expr, norm_expr, aoi)
    write_tsv(dots, RESULTS / "gate11_dotplot_source.tsv")

    fixed_gene_effects = gene_effects[gene_effects["gene"].isin(OBS_CORE + CANDIDATES)].copy()
    fixed_summary = (
        fixed_gene_effects.groupby("gene", as_index=False)
        .agg(
            median_patient_effect=("tumor_minus_peritumor", "median"),
            positive_cases=("tumor_minus_peritumor", lambda x: int((x > 0).sum())),
            negative_cases=("tumor_minus_peritumor", lambda x: int((x < 0).sum())),
        )
        .sort_values("gene")
    )
    write_tsv(fixed_summary, RESULTS / "gate11_locked_gene_summary.tsv")

    score_positive = int((score_effects["tumor_minus_peritumor"] > 0).sum())
    core_gene_positive = int(
        (
            fixed_summary[fixed_summary["gene"].isin(OBS_CORE)]["median_patient_effect"]
            > 0
        ).sum()
    )
    partial_support = score_positive >= 3 and core_gene_positive >= 3
    full_status = (
        "EVALUABLE" if core_coverage >= FULL_COVERAGE_MIN else f"NOT_EVALUABLE_PANEL_COVERAGE_{core_coverage}_OF_12"
    )

    severe = aoi[aoi["TechnicalQCSensitivityPass"]]
    severe_cells = (
        severe.groupby(["SlideName", "Region"]).size().reindex(
            pd.MultiIndex.from_product([CASES, REGIONS], names=["SlideName", "Region"]), fill_value=0
        )
    )
    technical_qc_evaluable = bool((severe_cells > 0).all())
    s100b_eligible_cases = int(
        s100b[(s100b["endpoint"] == "partial_core_score") & s100b["eligible"]]["case_id"].nunique()
    )

    summary = pd.DataFrame(
        [
            {"item": "eligible_spatial_asset", "value": "GeoMx_four_case_CTA", "status": "ELIGIBLE_ROI_SEGMENT_SPATIAL"},
            {"item": "full_signature_coverage", "value": f"{core_coverage}/12", "status": full_status},
            {"item": "observable_core_score_positive_cases", "value": f"{score_positive}/4", "status": "DESCRIPTIVE"},
            {"item": "observable_core_genes_positive_median", "value": f"{core_gene_positive}/4", "status": "DESCRIPTIVE"},
            {"item": "partial_panel_directional_support", "value": str(partial_support).upper(), "status": "EXPLORATORY_ONLY"},
            {"item": "s100b_like_eligible_cases", "value": f"{s100b_eligible_cases}/4", "status": "SENSITIVITY" if s100b_eligible_cases >= 3 else "NOT_EVALUABLE"},
            {"item": "severe_technical_qc_sensitivity", "value": str(technical_qc_evaluable).upper(), "status": "SENSITIVITY_ONLY" if technical_qc_evaluable else "NOT_EVALUABLE_MISSING_CASE_REGION"},
            {"item": "P7_observable_coverage", "value": f"{p7_observable}/50", "status": "ENRICHMENT_EVALUABLE" if enrichment_eligible else "NOT_EVALUABLE"},
            {"item": "claim_boundary", "value": "ROI/segment localization; no Visium/WTA/full-signature/grade/causal claim", "status": "LOCKED"},
        ]
    )
    write_tsv(summary, RESULTS / "gate11_gate_summary.tsv")

    figure_paths = []
    figure_paths.extend(plot_heatmap(pseudobulk, genes_present))
    figure_paths.extend(plot_effect_bar(gene_effects))
    figure_paths.extend(plot_dotplot(dots, genes_present))
    figure_paths.extend(plot_enrichment(enrichment, enrichment_eligible))

    figure_contract = pd.read_csv(CONFIG / "gate11_figure_contract.tsv", sep="\t")
    provenance_rows = []
    for figure_id in figure_contract["figure_id"]:
        matches = [p for p in figure_paths if p.name.startswith(figure_id)]
        if not matches:
            provenance_rows.append(
                {
                    "figure_id": figure_id,
                    "file": "NA",
                    "sha256": "NA",
                    "status": "NOT_GENERATED_COVERAGE_GATE" if figure_id == "G11_F04" else "MISSING",
                    "prototype": figure_contract.loc[figure_contract["figure_id"] == figure_id, "published_prototype"].iloc[0],
                }
            )
        for path in matches:
            provenance_rows.append(
                {
                    "figure_id": figure_id,
                    "file": str(path.relative_to(ROOT)),
                    "sha256": sha256(path),
                    "status": "GENERATED",
                    "prototype": figure_contract.loc[figure_contract["figure_id"] == figure_id, "published_prototype"].iloc[0],
                }
            )
    provenance = pd.DataFrame(provenance_rows)
    write_tsv(provenance, RESULTS / "gate11_figure_provenance_manifest.tsv")

    audits.extend(
        [
            {"check": "core_coverage_exact_4", "pass": core_coverage == 4, "detail": core_coverage},
            {"check": "full_signature_not_misclassified", "pass": full_status.startswith("NOT_EVALUABLE"), "detail": full_status},
            {"check": "all_fixed_genes_present", "pass": set(OBS_CORE + CANDIDATES).issubset(genes_present), "detail": ",".join(OBS_CORE + CANDIDATES)},
            {"check": "patient_effects_have_4_cases", "pass": bool((gene_effects.groupby("gene")["case_id"].nunique() == 4).all()), "detail": int(gene_effects.groupby("gene")["case_id"].nunique().min())},
            {"check": "partial_score_has_141_aoi", "pass": len(scores) == 141, "detail": len(scores)},
            {"check": "no_pooled_aoi_pvalues", "pass": True, "detail": "No AOI-level inferential p value computed"},
            {"check": "palette_exact", "pass": set(PALETTE.values()).issubset({"#FFFFFF", "#000000", "#2C0A7A", "#3FAE54", "#FFD92F", "#67A9CF", "#B8B8B8", "#D6604D", "#2C7FB8", "#F7F7F7", "#CC6C6C"}), "detail": json.dumps(PALETTE, sort_keys=True)},
            {"check": "required_figures_generated", "pass": bool((provenance[provenance["figure_id"].isin(["G11_F01", "G11_F02", "G11_F03"])]["status"] == "GENERATED").all()), "detail": int((provenance["status"] == "GENERATED").sum())},
        ]
    )
    audit_df = pd.DataFrame(audits)
    write_tsv(audit_df, RESULTS / "gate11_integrity_audit.tsv")
    if not audit_df["pass"].astype(bool).all():
        failed = audit_df.loc[~audit_df["pass"].astype(bool), "check"].tolist()
        raise RuntimeError(f"Gate 11 integrity audit failed: {failed}")

    environment = {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "matplotlib": matplotlib.__version__,
        "openpyxl": openpyxl.__version__,
        "script_sha256": sha256(Path(__file__)),
    }
    (RESULTS / "gate11_environment.json").write_text(
        json.dumps(environment, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (RESULTS / "gate11_status.txt").write_text(
        "PASS_WITH_FULL_SIGNATURE_NOT_EVALUABLE\n", encoding="utf-8"
    )
    print(summary.to_string(index=False))
    print(f"Integrity checks: {len(audit_df)}/{len(audit_df)} PASS")
    print(f"Figures generated: {(provenance['status'] == 'GENERATED').sum()} files")


if __name__ == "__main__":
    main()
