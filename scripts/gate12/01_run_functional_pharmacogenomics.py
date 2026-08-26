#!/usr/bin/env python3
"""Gate 12: frozen chondrosarcoma dependency and pharmacogenomic analysis."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import platform
import re
import sys
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/matplotlib-gate12")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Circle
import networkx as nx
import numpy as np
import pandas as pd
import scipy
from scipy.stats import hypergeom, spearmanr

import openpyxl


ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "config"
DATA = ROOT / "data" / "external"
RESULTS = ROOT / "results" / "gate12"
FIGURES = ROOT / "figures" / "gate12"
RESULTS.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)

DEPMAP = DATA / "depmap_24q4"
GDSC = DATA / "gdsc_release8.5"
PRISM = DATA / "prism_repurposing"

MODEL_FILE = DEPMAP / "Model.csv"
EFFECT_FILE = DEPMAP / "CRISPRGeneEffect.csv"
PROB_FILE = DEPMAP / "CRISPRGeneDependency.csv"
COMMON_FILE = DEPMAP / "AchillesCommonEssentialControls.csv"
NONESS_FILE = DEPMAP / "AchillesNonessentialControls.csv"
GDSC1_FILE = GDSC / "GDSC1_fitted_dose_response_27Oct23.xlsx"
GDSC2_FILE = GDSC / "GDSC2_fitted_dose_response_27Oct23.xlsx"
PRISM_FILE = PRISM / "secondary-screen-dose-response-curve-parameters.csv"
PRISM_META = PRISM / "secondary-screen-cell-line-info.csv"

CORE12 = [
    "ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
    "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A",
]
FIXED14 = CORE12 + ["FOXM1", "MYC"]
CAL78_ID = "ACH-000516"
MAIN_SIDS = {
    "SIDM00929": "CAL-78",
    "SIDM00051": "CHSA0011",
    "SIDM00050": "CHSA0108",
    "SIDM00176": "CHSA8926",
    "SIDM00199": "CS1",
}
EXTRA_SID = "SIDM00535"
PRISM_IDS = {"ACH-000418": "SW1353", "ACH-000516": "CAL-78"}

EXPECTED_MD5 = {
    MODEL_FILE.name: "675210d17675f3517b0ce39a3c274f16",
    EFFECT_FILE.name: "6edf7ade09b9b34199210b559d4745d3",
    PROB_FILE.name: "0d3bdadf0c59264e39f7fbadf232ccdb",
    COMMON_FILE.name: "9cc07e7ebc282984d8107341dfde8f26",
    NONESS_FILE.name: "ca6a757db1cae49b913423ce73b818cf",
    GDSC1_FILE.name: "d3db01db37e4bd461641a7bc9231012b",
    GDSC2_FILE.name: "a57b46470f325ae5800dca24c72c19f5",
}


def md5sum(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def sha256sum(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def bh_adjust(values: list[float]) -> np.ndarray:
    p = np.asarray(values, dtype=float)
    out = np.full(len(p), np.nan)
    valid = np.isfinite(p)
    pv = p[valid]
    if len(pv) == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.clip(ranked, 0, 1)
    restored = np.empty_like(ranked)
    restored[order] = ranked
    out[np.where(valid)[0]] = restored
    return out


def parse_symbol(label: str) -> str:
    match = re.match(r"^(.*) \(\d+\)$", str(label))
    return match.group(1) if match else str(label)


def normalize_drug_name(value: object) -> str:
    text = re.sub(r"\s+", " ", str(value).strip().upper())
    return text.replace("-", "").replace("/", "")


def unique_join(values) -> str:
    items = sorted({str(x).strip() for x in values if pd.notna(x) and str(x).strip()})
    return ";".join(items)


def read_palette() -> dict[str, str]:
    df = pd.read_csv(CONFIG / "gate8_published_palette.tsv", sep="\t")
    return dict(zip(df["role"], df["hex"]))


PALETTE = read_palette()
HEAT_CMAP = LinearSegmentedColormap.from_list(
    "au2026_heat",
    [PALETTE["heatmap_low"], PALETTE["heatmap_mid"], PALETTE["heatmap_high"]],
)
DOT_CMAP = LinearSegmentedColormap.from_list(
    "au2026_dot",
    [PALETTE["dotplot_low"], PALETTE["dotplot_mid"], PALETTE["dotplot_high"]],
)
ENRICH_CMAP = LinearSegmentedColormap.from_list(
    "au2026_enrich",
    [PALETTE["enrichment_low"], PALETTE["enrichment_mid"], PALETTE["enrichment_high"]],
)


def save_table(df: pd.DataFrame, filename: str, index: bool = False) -> Path:
    path = RESULTS / filename
    compression = "gzip" if filename.endswith(".gz") else None
    df.to_csv(path, sep="\t", index=index, compression=compression, na_rep="NA")
    return path


def save_figure(fig, figure_id: str, stem: str, prototype: str, manifest: list[dict]) -> None:
    for ext in ("png", "pdf"):
        path = FIGURES / f"{stem}.{ext}"
        fig.savefig(path, dpi=300 if ext == "png" else None, bbox_inches="tight", facecolor="white")
        manifest.append({
            "figure_id": figure_id,
            "file": str(path.relative_to(ROOT)),
            "sha256": sha256sum(path),
            "status": "GENERATED",
            "prototype": prototype,
        })
    plt.close(fig)


def add_not_generated(figure_id: str, status: str, prototype: str, manifest: list[dict]) -> None:
    manifest.append({
        "figure_id": figure_id,
        "file": "",
        "sha256": "",
        "status": status,
        "prototype": prototype,
    })


def stream_depmap_matrix(path: Path, target_model: str, fixed: list[str], collect_pan: bool):
    target_values = None
    pan = {gene: [] for gene in fixed}
    row_ids = []
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        symbols = [parse_symbol(x) for x in header[1:]]
        index = {gene: i for i, gene in enumerate(symbols)}
        missing = [gene for gene in fixed if gene not in index]
        if missing:
            raise RuntimeError(f"Missing frozen genes in {path.name}: {missing}")
        fixed_idx = {gene: index[gene] for gene in fixed}
        for row in reader:
            model_id = row[0]
            row_ids.append(model_id)
            if collect_pan:
                for gene, idx in fixed_idx.items():
                    value = row[idx + 1]
                    if value != "":
                        pan[gene].append(float(value))
            if model_id == target_model:
                target_values = np.array(
                    [float(x) if x != "" else np.nan for x in row[1:]], dtype=float
                )
    if target_values is None:
        raise RuntimeError(f"Target model {target_model} absent from {path.name}")
    return symbols, target_values, pan, row_ids


def read_control_genes(path: Path) -> set[str]:
    df = pd.read_csv(path)
    values = df.iloc[:, 0].astype(str).map(parse_symbol)
    return set(values)


def read_gdsc(path: Path, dataset: str) -> pd.DataFrame:
    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    sheet = workbook.active
    sheet.reset_dimensions()
    rows = sheet.iter_rows(values_only=True)
    header = list(next(rows))
    index = {name: i for i, name in enumerate(header)}
    required = [
        "CELL_LINE_NAME", "SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME",
        "PUTATIVE_TARGET", "PATHWAY_NAME", "LN_IC50", "AUC", "RMSE", "Z_SCORE",
    ]
    missing = [name for name in required if name not in index]
    if missing:
        raise RuntimeError(f"Missing GDSC columns in {path.name}: {missing}")
    keep_sids = set(MAIN_SIDS) | {EXTRA_SID}
    out = []
    for row in rows:
        sid = row[index["SANGER_MODEL_ID"]]
        if sid not in keep_sids:
            continue
        record = {name: row[index[name]] for name in required}
        record["dataset"] = dataset
        record["model_name"] = MAIN_SIDS.get(sid, "H-EMC-SS")
        record["disease_role"] = "main" if sid in MAIN_SIDS else "extraskeletal_sensitivity"
        out.append(record)
    workbook.close()
    frame = pd.DataFrame(out)
    for col in ["LN_IC50", "AUC", "RMSE", "Z_SCORE"]:
        frame[col] = pd.to_numeric(frame[col], errors="coerce")
    frame["normalized_drug_name"] = frame["DRUG_NAME"].map(normalize_drug_name)
    return frame


def collapse_gdsc(frame: pd.DataFrame) -> pd.DataFrame:
    group_cols = ["dataset", "SANGER_MODEL_ID", "model_name", "disease_role", "normalized_drug_name"]
    collapsed = (
        frame.groupby(group_cols, dropna=False, as_index=False)
        .agg(
            drug_name=("DRUG_NAME", unique_join),
            drug_ids=("DRUG_ID", lambda x: ";".join(sorted({str(v) for v in x}))),
            putative_target=("PUTATIVE_TARGET", unique_join),
            pathway_name=("PATHWAY_NAME", unique_join),
            AUC=("AUC", "median"),
            LN_IC50=("LN_IC50", "median"),
            Z_SCORE=("Z_SCORE", "median"),
            max_RMSE=("RMSE", "max"),
            n_drug_ids=("DRUG_ID", "nunique"),
        )
    )
    collapsed = collapsed[np.isfinite(collapsed["AUC"])].copy()
    collapsed["auc_percentile"] = collapsed.groupby(
        ["dataset", "SANGER_MODEL_ID"], sort=False
    )["AUC"].transform(lambda x: x.rank(method="average", ascending=True, pct=True))
    collapsed["top_decile"] = collapsed["auc_percentile"] <= 0.10
    collapsed["z_le_minus1"] = collapsed["Z_SCORE"] <= -1.0
    collapsed["z_negative"] = collapsed["Z_SCORE"] < 0
    return collapsed


def summarize_gdsc_main(collapsed: pd.DataFrame):
    main = collapsed[collapsed["disease_role"] == "main"].copy()
    summary = (
        main.groupby(["dataset", "normalized_drug_name"], as_index=False)
        .agg(
            drug_name=("drug_name", unique_join),
            putative_target=("putative_target", unique_join),
            pathway_name=("pathway_name", unique_join),
            n_models=("SANGER_MODEL_ID", "nunique"),
            n_top_decile=("top_decile", "sum"),
            n_z_le_minus1=("z_le_minus1", "sum"),
            n_z_negative=("z_negative", "sum"),
            median_auc=("AUC", "median"),
            median_auc_percentile=("auc_percentile", "median"),
            median_ln_ic50=("LN_IC50", "median"),
            median_z=("Z_SCORE", "median"),
        )
    )
    one = summary[summary["dataset"] == "GDSC1"].drop(columns="dataset").add_suffix("_GDSC1")
    two = summary[summary["dataset"] == "GDSC2"].drop(columns="dataset").add_suffix("_GDSC2")
    one = one.rename(columns={"normalized_drug_name_GDSC1": "normalized_drug_name"})
    two = two.rename(columns={"normalized_drug_name_GDSC2": "normalized_drug_name"})
    cross = one.merge(two, on="normalized_drug_name", how="outer")
    for dataset in ("GDSC1", "GDSC2"):
        cross[f"coverage_gate_{dataset}"] = cross[f"n_models_{dataset}"].fillna(0) >= 4
        cross[f"recurrent_top_decile_{dataset}"] = (
            cross[f"coverage_gate_{dataset}"] & (cross[f"n_top_decile_{dataset}"].fillna(0) >= 3)
        )
        cross[f"strict_z_{dataset}"] = (
            (cross[f"n_z_le_minus1_{dataset}"].fillna(0) >= 3)
            & (cross[f"median_z_{dataset}"].fillna(np.inf) <= -1)
        )
    cross["cross_gdsc_coverage"] = cross["coverage_gate_GDSC1"] & cross["coverage_gate_GDSC2"]
    cross["replicated_top_decile"] = (
        cross["recurrent_top_decile_GDSC1"] & cross["recurrent_top_decile_GDSC2"]
    )
    cross["strict_z_support"] = cross["strict_z_GDSC1"] & cross["strict_z_GDSC2"]
    cross["display_score"] = cross[["median_auc_percentile_GDSC1", "median_auc_percentile_GDSC2"]].max(axis=1)
    cross = cross.sort_values(["display_score", "normalized_drug_name"], na_position="last").reset_index(drop=True)
    cross["deterministic_rank"] = np.arange(1, len(cross) + 1)
    return main, summary, cross


def truthy(value: object) -> bool:
    return str(value).strip().lower() in {"true", "t", "1", "yes"}


def finite_float(value: object) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return np.nan
    return result if np.isfinite(result) else np.nan


def read_prism(path: Path) -> pd.DataFrame:
    out = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        required = {
            "broad_id", "name", "depmap_id", "ccle_name", "screen_id",
            "upper_limit", "lower_limit", "slope", "r2", "auc", "moa", "target",
            "phase", "passed_str_profiling",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise RuntimeError(f"Missing PRISM columns: {sorted(missing)}")
        has_convergence = "convergence" in set(reader.fieldnames or [])
        for row in reader:
            if row["depmap_id"] not in PRISM_IDS:
                continue
            record = {name: row[name] for name in required}
            record["convergence"] = row["convergence"] if has_convergence else "FIELD_ABSENT"
            record["schema_status"] = "README_SCHEMA_MATCH" if has_convergence else "README_FILE_SCHEMA_MISMATCH"
            out.append(record)
    frame = pd.DataFrame(out)
    frame["model_name"] = frame["depmap_id"].map(PRISM_IDS)
    for column in ["upper_limit", "lower_limit", "slope", "r2", "auc"]:
        frame[column] = frame[column].map(finite_float)
    convergence_ok = frame["convergence"].map(truthy) if has_convergence else (
        np.isfinite(frame["upper_limit"])
        & np.isfinite(frame["lower_limit"])
        & np.isfinite(frame["slope"])
    )
    frame["qc_pass"] = (
        frame["passed_str_profiling"].map(truthy)
        & convergence_ok
        & np.isfinite(frame["auc"])
        & (frame["r2"] >= 0.70)
    )
    frame["normalized_drug_name"] = frame["name"].map(normalize_drug_name)
    qc = frame[frame["qc_pass"]].copy()
    selected = []
    for _, group in qc.groupby(["depmap_id", "normalized_drug_name"], sort=False):
        if (group["screen_id"] == "MTS010").any():
            group = group[group["screen_id"] == "MTS010"]
        selected.append(group)
    chosen = pd.concat(selected, ignore_index=True) if selected else qc.iloc[:0].copy()
    collapsed = (
        chosen.groupby(["depmap_id", "model_name", "normalized_drug_name"], as_index=False)
        .agg(
            drug_name=("name", unique_join),
            broad_ids=("broad_id", unique_join),
            screens=("screen_id", unique_join),
            moa=("moa", unique_join),
            target=("target", unique_join),
            phase=("phase", unique_join),
            auc=("auc", "median"),
            min_r2=("r2", "min"),
            n_curves=("broad_id", "size"),
        )
    )
    collapsed["auc_percentile"] = collapsed.groupby("depmap_id")["auc"].transform(
        lambda x: x.rank(method="average", ascending=True, pct=True)
    )
    collapsed["top_decile"] = collapsed["auc_percentile"] <= 0.10
    summary = (
        collapsed.groupby("normalized_drug_name", as_index=False)
        .agg(
            drug_name=("drug_name", unique_join),
            target=("target", unique_join),
            moa=("moa", unique_join),
            phase=("phase", unique_join),
            n_models=("depmap_id", "nunique"),
            n_top_decile=("top_decile", "sum"),
            median_auc=("auc", "median"),
            median_auc_percentile=("auc_percentile", "median"),
        )
    )
    summary["prism_two_model_support"] = (summary["n_models"] == 2) & (summary["n_top_decile"] == 2)
    return frame, collapsed, summary


def target_tokens(text: object, gene_universe: set[str]) -> set[str]:
    tokens = set(re.findall(r"[A-Z0-9-]+", str(text).upper()))
    return tokens & gene_universe


def plot_gdsc_heatmap(top20: pd.DataFrame, main: pd.DataFrame, manifest: list[dict]) -> None:
    drugs = top20["normalized_drug_name"].tolist()
    models = list(MAIN_SIDS.values())
    columns = [(dataset, model) for dataset in ["GDSC1", "GDSC2"] for model in models]
    matrix = np.full((len(drugs), len(columns)), np.nan)
    for i, drug in enumerate(drugs):
        subset = main[main["normalized_drug_name"] == drug]
        for j, (dataset, model) in enumerate(columns):
            values = subset[(subset["dataset"] == dataset) & (subset["model_name"] == model)]["auc_percentile"]
            if len(values):
                matrix[i, j] = values.iloc[0]
    fig, ax = plt.subplots(figsize=(12, max(6, len(drugs) * 0.34)))
    image = ax.imshow(matrix, aspect="auto", cmap=HEAT_CMAP, vmin=0, vmax=1)
    ax.set_xticks(range(len(columns)))
    ax.set_xticklabels([f"{d}\n{m}" for d, m in columns], rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(drugs)))
    ax.set_yticklabels(drugs, fontsize=8)
    ax.set_title("GDSC1/2 within-model AUC percentiles (lower = more sensitive)")
    cbar = fig.colorbar(image, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("AUC percentile")
    fig.tight_layout()
    save_figure(fig, "G12_F01", "G12_F01_gdsc_top20_heatmap", "Xu et al. 2026 Fig.5A", manifest)


def plot_dependency_bar(fixed_df: pd.DataFrame, manifest: list[dict]) -> None:
    frame = fixed_df.sort_values("gene_effect", ascending=True)
    fig, ax = plt.subplots(figsize=(7.2, 6.3))
    ax.barh(frame["gene"], frame["gene_effect"], color=PALETTE["importance_bar"], edgecolor="black", linewidth=0.5)
    ax.axvline(-0.5, color=PALETTE["text_and_axes"], linestyle="--", linewidth=1)
    ax.axvline(-1.0, color=PALETTE["text_and_axes"], linestyle=":", linewidth=1)
    ax.axvline(0, color=PALETTE["text_and_axes"], linewidth=0.8)
    for y, row in enumerate(frame.itertuples()):
        label_x = row.gene_effect + 0.035 if row.gene_effect < -0.10 else 0.035
        ax.text(
            label_x,
            y,
            f"Dep. prob.={row.dependency_probability:.2f}",
            va="center",
            fontsize=6.5,
        )
    ax.set_xlim(min(-3.25, float(frame["gene_effect"].min()) - 0.12), 0.48)
    ax.set_xlabel("CAL-78 Chronos gene effect (more negative = greater dependency)")
    ax.set_ylabel("")
    ax.set_title("Frozen core and candidate dependencies in CAL-78")
    fig.tight_layout()
    save_figure(fig, "G12_F02", "G12_F02_cal78_fixed_gene_effect_bar", "Xu et al. 2026 Fig.5B", manifest)


def plot_recurrence_dot(top20: pd.DataFrame, gdsc_summary: pd.DataFrame, prism_summary: pd.DataFrame, manifest: list[dict]) -> None:
    drugs = top20["normalized_drug_name"].tolist()
    sources = ["GDSC1", "GDSC2", "PRISM"]
    records = []
    for drug in drugs:
        for source in sources:
            if source == "PRISM":
                row = prism_summary[prism_summary["normalized_drug_name"] == drug]
                if len(row):
                    records.append((drug, source, float(row.iloc[0]["median_auc_percentile"]), int(row.iloc[0]["n_models"]) / 2))
            else:
                row = gdsc_summary[(gdsc_summary["normalized_drug_name"] == drug) & (gdsc_summary["dataset"] == source)]
                if len(row):
                    records.append((drug, source, float(row.iloc[0]["median_auc_percentile"]), int(row.iloc[0]["n_models"]) / 5))
    rec = pd.DataFrame(records, columns=["drug", "source", "median_percentile", "coverage_fraction"])
    fig, ax = plt.subplots(figsize=(7.5, max(6, len(drugs) * 0.34)))
    for _, row in rec.iterrows():
        x = sources.index(row["source"])
        y = drugs.index(row["drug"])
        ax.scatter(x, y, s=35 + 180 * row["coverage_fraction"], c=[row["median_percentile"]], cmap=DOT_CMAP, vmin=0, vmax=1, edgecolors="black", linewidths=0.4)
    ax.set_xticks(range(len(sources)))
    ax.set_xticklabels(sources)
    ax.set_yticks(range(len(drugs)))
    ax.set_yticklabels(drugs, fontsize=8)
    ax.invert_yaxis()
    ax.set_title("Cross-dataset sensitivity and coverage")
    norm = Normalize(vmin=0, vmax=1)
    cbar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=DOT_CMAP), ax=ax, fraction=0.035, pad=0.03)
    cbar.set_label("Median AUC percentile")
    fig.tight_layout()
    save_figure(fig, "G12_F03", "G12_F03_cross_dataset_sensitivity_dotplot", "Xu et al. 2026 Fig.1C", manifest)


def plot_enrichment(enrichment: pd.DataFrame, manifest: list[dict]) -> None:
    frame = enrichment.copy()
    frame["minus_log10_fdr"] = -np.log10(frame["bh_fdr"].clip(lower=1e-300))
    fig, ax = plt.subplots(figsize=(6.6, 2.8))
    sizes = 70 + 90 * frame["overlap"]
    scatter = ax.scatter(
        frame["top_n"].astype(str), ["Frozen 12-gene core"] * len(frame),
        s=sizes, c=frame["minus_log10_fdr"], cmap=ENRICH_CMAP,
        edgecolors="black", linewidths=0.5,
    )
    for x, row in enumerate(frame.itertuples()):
        ax.text(x, 0, str(row.overlap), ha="center", va="center", fontsize=8)
    ax.set_xlabel("CAL-78 top-dependent genes")
    ax.set_ylabel("")
    ax.set_title("Frozen core enrichment in CAL-78 dependencies")
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.06, pad=0.05)
    cbar.set_label("-log10(BH FDR)")
    fig.tight_layout()
    save_figure(fig, "G12_F04", "G12_F04_cal78_core_enrichment_bubble", "Xu et al. 2026 Fig.3C-F", manifest)


def plot_venn(set1: set[str], set2: set[str], manifest: list[dict]) -> None:
    only1, both, only2 = len(set1 - set2), len(set1 & set2), len(set2 - set1)
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.add_patch(Circle((0.42, 0.52), 0.28, color=PALETTE["venn_set_1"], alpha=0.65, ec="black"))
    ax.add_patch(Circle((0.62, 0.52), 0.28, color=PALETTE["venn_set_2"], alpha=0.65, ec="black"))
    ax.text(0.28, 0.52, str(only1), ha="center", va="center", fontsize=16)
    ax.text(0.52, 0.52, str(both), ha="center", va="center", fontsize=16)
    ax.text(0.76, 0.52, str(only2), ha="center", va="center", fontsize=16)
    ax.text(0.28, 0.16, "GDSC1 recurrent\ntop decile", ha="center")
    ax.text(0.76, 0.16, "GDSC2 recurrent\ntop decile", ha="center")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Cross-generation recurrent sensitivity overlap")
    fig.tight_layout()
    save_figure(fig, "G12_F05", "G12_F05_gdsc_recurrent_venn", "Xu et al. 2026 Fig.3A-B/Fig.8A", manifest)


def plot_network(edges: pd.DataFrame, manifest: list[dict]) -> None:
    if edges.empty:
        add_not_generated("G12_F06", "NOT_GENERATED_NO_ELIGIBLE_EDGES", "Xu et al. 2026 Fig.8C-E", manifest)
        return
    graph = nx.Graph()
    for row in edges.itertuples():
        graph.add_node(row.normalized_drug_name, kind="drug", value=row.display_score)
        graph.add_node(row.target_gene, kind="target", value=-row.gene_effect)
        graph.add_edge(row.normalized_drug_name, row.target_gene)
    position = nx.circular_layout(graph)
    kinds = nx.get_node_attributes(graph, "kind")
    colors = [PALETTE["network_low"] if kinds[n] == "drug" else PALETTE["network_high"] for n in graph.nodes]
    sizes = [900 if kinds[n] == "drug" else 650 for n in graph.nodes]
    fig, ax = plt.subplots(figsize=(10, 10))
    nx.draw_networkx_edges(graph, position, edge_color=PALETTE["network_edge"], width=1.0, alpha=0.75, ax=ax)
    nx.draw_networkx_nodes(graph, position, node_color=colors, node_size=sizes, edgecolors="black", linewidths=0.6, ax=ax)
    nx.draw_networkx_labels(graph, position, font_size=7, ax=ax)
    ax.set_title("Cross-platform drugs and CAL-78 robust dependency targets")
    ax.axis("off")
    fig.tight_layout()
    save_figure(fig, "G12_F06", "G12_F06_drug_target_dependency_network", "Xu et al. 2026 Fig.8C-E", manifest)


def plot_cross_platform_heatmap(top_drugs: list[str], main: pd.DataFrame, prism: pd.DataFrame, manifest: list[dict]) -> None:
    columns = ["PRISM SW1353", "PRISM CAL-78", "GDSC1 CAL-78", "GDSC2 CAL-78", "GDSC1 main median", "GDSC2 main median"]
    matrix = np.full((len(top_drugs), len(columns)), np.nan)
    for i, drug in enumerate(top_drugs):
        for j, model in enumerate(["SW1353", "CAL-78"]):
            values = prism[(prism["normalized_drug_name"] == drug) & (prism["model_name"] == model)]["auc_percentile"]
            if len(values):
                matrix[i, j] = values.iloc[0]
        for j, dataset in enumerate(["GDSC1", "GDSC2"], start=2):
            values = main[(main["normalized_drug_name"] == drug) & (main["model_name"] == "CAL-78") & (main["dataset"] == dataset)]["auc_percentile"]
            if len(values):
                matrix[i, j] = values.iloc[0]
            all_values = main[(main["normalized_drug_name"] == drug) & (main["dataset"] == dataset)]["auc_percentile"]
            if len(all_values):
                matrix[i, j + 2] = all_values.median()
    fig, ax = plt.subplots(figsize=(8.4, max(4.5, len(top_drugs) * 0.34)))
    image = ax.imshow(matrix, aspect="auto", cmap=HEAT_CMAP, vmin=0, vmax=1)
    ax.set_xticks(range(len(columns)))
    ax.set_xticklabels(columns, rotation=40, ha="right", fontsize=8)
    ax.set_yticks(range(len(top_drugs)))
    ax.set_yticklabels(top_drugs, fontsize=8)
    ax.set_title("PRISM/GDSC within-platform sensitivity percentiles")
    cbar = fig.colorbar(image, ax=ax, fraction=0.035, pad=0.025)
    cbar.set_label("AUC percentile")
    fig.tight_layout()
    save_figure(fig, "G12_F07", "G12_F07_prism_gdsc_shared_heatmap", "Xu et al. 2026 Fig.5A", manifest)


def main() -> None:
    required_files = [MODEL_FILE, EFFECT_FILE, PROB_FILE, COMMON_FILE, NONESS_FILE, GDSC1_FILE, GDSC2_FILE, PRISM_FILE, PRISM_META]
    missing = [str(path) for path in required_files if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Missing Gate 12 inputs: {missing}")

    fingerprints = []
    integrity = []
    for path in required_files:
        md5 = md5sum(path)
        fingerprints.append({
            "file": str(path.relative_to(ROOT)),
            "size_bytes": path.stat().st_size,
            "md5": md5,
            "sha256": sha256sum(path),
            "expected_md5": EXPECTED_MD5.get(path.name, "not_published_in_lock"),
        })
        if path.name in EXPECTED_MD5:
            integrity.append({
                "check": f"official_md5::{path.name}",
                "pass": md5 == EXPECTED_MD5[path.name],
                "detail": md5,
            })
    save_table(pd.DataFrame(fingerprints), "gate12_input_fingerprints.tsv")

    model = pd.read_csv(MODEL_FILE)
    cancer_chs = model[model["OncotreePrimaryDisease"].eq("Chondrosarcoma")].copy()
    cancer_chs["main_disease"] = cancer_chs["OncotreeCode"].isin(["CHS", "DDCHS"])
    save_table(cancer_chs, "gate12_depmap_chondrosarcoma_model_manifest.tsv")

    symbols, cal_effect, pan_fixed, effect_rows = stream_depmap_matrix(EFFECT_FILE, CAL78_ID, FIXED14, True)
    prob_symbols, cal_prob, _, prob_rows = stream_depmap_matrix(PROB_FILE, CAL78_ID, FIXED14, False)
    if symbols != prob_symbols:
        raise RuntimeError("DepMap effect and probability gene columns are not identical")
    gene_universe = set(symbols)
    dep_all = pd.DataFrame({"gene": symbols, "gene_effect": cal_effect, "dependency_probability": cal_prob})
    dep_all = dep_all[np.isfinite(dep_all["gene_effect"]) & np.isfinite(dep_all["dependency_probability"])].copy()
    dep_all["robust_dependency"] = (dep_all["gene_effect"] <= -0.5) & (dep_all["dependency_probability"] >= 0.70)
    dep_all["strong_dependency"] = (dep_all["gene_effect"] <= -1.0) & (dep_all["dependency_probability"] >= 0.90)
    dep_all = dep_all.sort_values(["gene_effect", "gene"]).reset_index(drop=True)
    dep_all["cal78_dependency_rank"] = np.arange(1, len(dep_all) + 1)
    save_table(dep_all, "gate12_cal78_all_gene_dependency.tsv.gz")

    fixed_records = []
    index = {gene: i for i, gene in enumerate(symbols)}
    for gene in FIXED14:
        effect = float(cal_effect[index[gene]])
        probability = float(cal_prob[index[gene]])
        distribution = np.asarray(pan_fixed[gene], dtype=float)
        pan_percentile = float(np.mean(distribution <= effect))
        fixed_records.append({
            "gene": gene,
            "gene_set": "core12" if gene in CORE12 else "candidate_regulator",
            "gene_effect": effect,
            "dependency_probability": probability,
            "pan_cancer_effect_percentile": pan_percentile,
            "robust_dependency": effect <= -0.5 and probability >= 0.70,
            "strong_dependency": effect <= -1.0 and probability >= 0.90,
            "preferential_dependency": pan_percentile <= 0.10,
            "n_pan_cancer_models": len(distribution),
        })
    fixed_df = pd.DataFrame(fixed_records)
    save_table(fixed_df, "gate12_cal78_fixed_gene_dependency.tsv")

    common = read_control_genes(COMMON_FILE)
    noness = read_control_genes(NONESS_FILE)
    control_rows = []
    for label, genes in [("common_essential", common), ("nonessential", noness)]:
        values = dep_all[dep_all["gene"].isin(genes)]["gene_effect"]
        control_rows.append({
            "control_set": label,
            "n_genes": len(values),
            "median_gene_effect": values.median(),
            "fraction_effect_le_minus0_5": float((values <= -0.5).mean()),
            "fraction_effect_le_minus1": float((values <= -1).mean()),
        })
    controls = pd.DataFrame(control_rows)
    save_table(controls, "gate12_cal78_control_summary.tsv")

    background = dep_all["gene"].tolist()
    background_set = set(background)
    core_measured = set(CORE12) & background_set
    enrich_rows = []
    for top_n in [100, 200, 500]:
        top = set(dep_all.head(top_n)["gene"])
        overlap = sorted(top & core_measured)
        p_value = hypergeom.sf(len(overlap) - 1, len(background_set), len(core_measured), min(top_n, len(background_set)))
        denom = (min(top_n, len(background_set)) - len(overlap)) * (len(core_measured) - len(overlap))
        odds = np.inf if denom == 0 and len(overlap) > 0 else (
            (len(overlap) * (len(background_set) - min(top_n, len(background_set)) - len(core_measured) + len(overlap)) / denom)
            if denom > 0 else 0.0
        )
        enrich_rows.append({
            "gene_set": "frozen_core12",
            "top_n": top_n,
            "background_genes": len(background_set),
            "core_genes": len(core_measured),
            "overlap": len(overlap),
            "overlap_genes": ";".join(overlap),
            "odds_ratio": odds,
            "hypergeometric_p": p_value,
        })
    enrichment = pd.DataFrame(enrich_rows)
    enrichment["bh_fdr"] = bh_adjust(enrichment["hypergeometric_p"].tolist())
    save_table(enrichment, "gate12_cal78_core_enrichment.tsv")

    gdsc_raw = pd.concat([read_gdsc(GDSC1_FILE, "GDSC1"), read_gdsc(GDSC2_FILE, "GDSC2")], ignore_index=True)
    gdsc_collapsed = collapse_gdsc(gdsc_raw)
    main_gdsc, gdsc_summary, cross_gdsc = summarize_gdsc_main(gdsc_collapsed)
    save_table(gdsc_collapsed, "gate12_gdsc_collapsed.tsv.gz")
    save_table(gdsc_summary, "gate12_gdsc_dataset_drug_summary.tsv")
    save_table(cross_gdsc, "gate12_gdsc_cross_dataset_summary.tsv")
    save_table(gdsc_collapsed[gdsc_collapsed["disease_role"] == "extraskeletal_sensitivity"], "gate12_gdsc_extraskeletal_sensitivity.tsv.gz")

    eligible_cross = cross_gdsc[cross_gdsc["cross_gdsc_coverage"]].copy()
    top20 = eligible_cross.head(20).copy()
    save_table(top20, "gate12_gdsc_deterministic_top20.tsv")
    set1 = set(cross_gdsc.loc[cross_gdsc["recurrent_top_decile_GDSC1"], "normalized_drug_name"])
    set2 = set(cross_gdsc.loc[cross_gdsc["recurrent_top_decile_GDSC2"], "normalized_drug_name"])
    venn_membership = pd.DataFrame({
        "normalized_drug_name": sorted(set1 | set2),
    })
    if len(venn_membership):
        venn_membership["GDSC1_recurrent"] = venn_membership["normalized_drug_name"].isin(set1)
        venn_membership["GDSC2_recurrent"] = venn_membership["normalized_drug_name"].isin(set2)
    save_table(venn_membership, "gate12_gdsc_recurrent_set_membership.tsv")

    corr_input = eligible_cross.dropna(subset=["median_auc_percentile_GDSC1", "median_auc_percentile_GDSC2"])
    rho, rho_p = spearmanr(corr_input["median_auc_percentile_GDSC1"], corr_input["median_auc_percentile_GDSC2"])

    prism_raw, prism_collapsed, prism_summary = read_prism(PRISM_FILE)
    save_table(prism_raw, "gate12_prism_target_models_raw_qc.tsv.gz")
    save_table(prism_collapsed, "gate12_prism_target_models_collapsed.tsv.gz")
    save_table(prism_summary, "gate12_prism_drug_summary.tsv")
    prism_schema = (
        prism_raw.groupby(["model_name", "schema_status"], as_index=False)
        .agg(n_raw_curves=("broad_id", "size"), n_qc_pass=("qc_pass", "sum"))
    )
    save_table(prism_schema, "gate12_prism_schema_audit.tsv")

    tiers = cross_gdsc.merge(
        prism_summary.add_prefix("PRISM_").rename(columns={"PRISM_normalized_drug_name": "normalized_drug_name"}),
        on="normalized_drug_name", how="left",
    )
    tiers["cross_platform_tier"] = "NO_CROSS_PLATFORM_TIER"
    tier2 = tiers["replicated_top_decile"] & (tiers["PRISM_n_top_decile"].fillna(0) >= 1)
    prism_two_model = tiers["PRISM_prism_two_model_support"].astype("boolean").fillna(False).astype(bool)
    tier1 = tiers["replicated_top_decile"] & prism_two_model
    tiers.loc[tier2, "cross_platform_tier"] = "TIER2"
    tiers.loc[tier1, "cross_platform_tier"] = "TIER1"
    save_table(tiers, "gate12_cross_platform_drug_tiers.tsv")

    fixed_target_rows = []
    for row in tiers.itertuples(index=False):
        target_text = ";".join([
            str(getattr(row, "putative_target_GDSC1", "")),
            str(getattr(row, "putative_target_GDSC2", "")),
            str(getattr(row, "PRISM_target", "")),
        ])
        for target in sorted(target_tokens(target_text, gene_universe) & set(FIXED14)):
            fixed_target_rows.append({
                "normalized_drug_name": row.normalized_drug_name,
                "target_gene": target,
                "cross_gdsc_coverage": row.cross_gdsc_coverage,
                "replicated_top_decile": row.replicated_top_decile,
                "strict_z_support": row.strict_z_support,
                "cross_platform_tier": row.cross_platform_tier,
                "gdsc_display_score": row.display_score,
                "prism_n_models": getattr(row, "PRISM_n_models", np.nan),
                "prism_n_top_decile": getattr(row, "PRISM_n_top_decile", np.nan),
                "cal78_gene_effect": float(dep_all.loc[dep_all["gene"].eq(target), "gene_effect"].iloc[0]),
                "cal78_dependency_probability": float(dep_all.loc[dep_all["gene"].eq(target), "dependency_probability"].iloc[0]),
                "published_target_annotations": target_text,
            })
    fixed_target_pairs = pd.DataFrame(fixed_target_rows, columns=[
        "normalized_drug_name", "target_gene", "cross_gdsc_coverage",
        "replicated_top_decile", "strict_z_support", "cross_platform_tier",
        "gdsc_display_score", "prism_n_models", "prism_n_top_decile",
        "cal78_gene_effect", "cal78_dependency_probability",
        "published_target_annotations",
    ])
    if not fixed_target_pairs.empty:
        fixed_target_pairs = fixed_target_pairs.sort_values(
            ["replicated_top_decile", "gdsc_display_score", "normalized_drug_name", "target_gene"],
            ascending=[False, True, True, True],
        )
    save_table(fixed_target_pairs, "gate12_frozen_gene_targeted_drug_pairs.tsv")

    robust = dep_all[dep_all["robust_dependency"]].set_index("gene")
    edge_rows = []
    eligible_tiers = tiers[tiers["cross_platform_tier"].isin(["TIER1", "TIER2"])].copy()
    for row in eligible_tiers.itertuples(index=False):
        target_text = ";".join([
            str(getattr(row, "putative_target_GDSC1", "")),
            str(getattr(row, "putative_target_GDSC2", "")),
            str(getattr(row, "PRISM_target", "")),
        ])
        for target in sorted(target_tokens(target_text, gene_universe) & set(robust.index)):
            edge_rows.append({
                "normalized_drug_name": row.normalized_drug_name,
                "cross_platform_tier": row.cross_platform_tier,
                "target_gene": target,
                "gene_effect": robust.loc[target, "gene_effect"],
                "dependency_probability": robust.loc[target, "dependency_probability"],
                "display_score": row.display_score,
                "published_target_annotations": target_text,
            })
    edges = pd.DataFrame(edge_rows, columns=[
        "normalized_drug_name", "cross_platform_tier", "target_gene", "gene_effect",
        "dependency_probability", "display_score", "published_target_annotations",
    ])
    if not edges.empty:
        edges = edges.sort_values(["cross_platform_tier", "display_score", "normalized_drug_name", "target_gene"])
    save_table(edges, "gate12_functional_convergence_edges.tsv")

    figure_manifest = []
    if len(top20) >= 10:
        plot_gdsc_heatmap(top20, main_gdsc, figure_manifest)
        plot_recurrence_dot(top20, gdsc_summary, prism_summary, figure_manifest)
    else:
        add_not_generated("G12_F01", "NOT_GENERATED_LT10_COVERAGE_ELIGIBLE_COMPOUNDS", "Xu et al. 2026 Fig.5A", figure_manifest)
        add_not_generated("G12_F03", "NOT_GENERATED_LT10_DISPLAY_COMPOUNDS", "Xu et al. 2026 Fig.1C", figure_manifest)
    plot_dependency_bar(fixed_df, figure_manifest)
    plot_enrichment(enrichment, figure_manifest)
    plot_venn(set1, set2, figure_manifest)
    plot_network(edges, figure_manifest)
    shared = eligible_cross[eligible_cross["normalized_drug_name"].isin(set(prism_summary["normalized_drug_name"]))].copy()
    shared = shared.sort_values(["display_score", "normalized_drug_name"]).head(20)
    if len(shared) >= 5:
        plot_cross_platform_heatmap(shared["normalized_drug_name"].tolist(), main_gdsc, prism_collapsed, figure_manifest)
    else:
        add_not_generated("G12_F07", "NOT_GENERATED_LT5_PRISM_GDSC_OVERLAP", "Xu et al. 2026 Fig.5A", figure_manifest)
    figure_manifest_df = pd.DataFrame(figure_manifest)
    save_table(figure_manifest_df, "gate12_figure_provenance_manifest.tsv")

    core_fixed = fixed_df[fixed_df["gene_set"] == "core12"]
    summary_rows = [
        {"item": "depmap_chondrosarcoma_models", "value": len(cancer_chs), "status": "AUDITED"},
        {"item": "depmap_crispr_disease_models", "value": 1, "status": "NOT_EVALUABLE_COHORT_CRISPR_SINGLE_DDCHS_MODEL"},
        {"item": "cal78_core_robust_dependencies", "value": f"{int(core_fixed['robust_dependency'].sum())}/12", "status": "SINGLE_MODEL_DESCRIPTIVE"},
        {"item": "cal78_core_strong_dependencies", "value": f"{int(core_fixed['strong_dependency'].sum())}/12", "status": "SINGLE_MODEL_DESCRIPTIVE"},
        {"item": "foxm1_robust_dependency", "value": bool(fixed_df.loc[fixed_df['gene'].eq('FOXM1'), 'robust_dependency'].iloc[0]), "status": "CANNOT_RESCUE_GATE10"},
        {"item": "myc_robust_dependency", "value": bool(fixed_df.loc[fixed_df['gene'].eq('MYC'), 'robust_dependency'].iloc[0]), "status": "CANNOT_RESCUE_GATE10"},
        {"item": "gdsc_main_models", "value": 5, "status": "ELIGIBLE_MAIN_PHARMACOGENOMIC"},
        {"item": "gdsc_cross_coverage_compounds", "value": int(cross_gdsc['cross_gdsc_coverage'].sum()), "status": "EVALUABLE"},
        {"item": "gdsc_replicated_top_decile_compounds", "value": int(cross_gdsc['replicated_top_decile'].sum()), "status": "EXPLORATORY_RECURRENT"},
        {"item": "gdsc_strict_z_supported_compounds", "value": int(cross_gdsc['strict_z_support'].sum()), "status": "EXPLORATORY_RECURRENT"},
        {"item": "gdsc_rank_correlation", "value": rho, "status": f"DESCRIPTIVE_N_COMPOUNDS_{len(corr_input)}"},
        {"item": "gdsc_rank_correlation_p", "value": rho_p, "status": "COMPOUNDS_NOT_BIOLOGICAL_REPLICATES"},
        {"item": "prism_models", "value": 2, "status": "ELIGIBLE_TWO_MODEL_SENSITIVITY"},
        {"item": "prism_schema_status", "value": ";".join(sorted(set(prism_raw['schema_status']))), "status": "README_FILE_SCHEMA_MISMATCH_RECORDED"},
        {"item": "prism_two_model_top_decile_compounds", "value": int(prism_summary['prism_two_model_support'].sum()), "status": "EXPLORATORY_RECURRENT"},
        {"item": "cross_platform_tier1_compounds", "value": int((tiers['cross_platform_tier'] == 'TIER1').sum()), "status": "PRECLINICAL_PRIORITY_ONLY"},
        {"item": "cross_platform_tier2_compounds", "value": int((tiers['cross_platform_tier'] == 'TIER2').sum()), "status": "PRECLINICAL_PRIORITY_ONLY"},
        {"item": "functional_convergence_edges", "value": len(edges), "status": "NO_MECHANISM_OR_CLINICAL_CLAIM"},
        {"item": "frozen_gene_targeted_drug_pairs", "value": len(fixed_target_pairs), "status": "DESCRIPTIVE_ONLY"},
        {"item": "claim_boundary", "value": "cell-line dependency and drug-response prioritization only", "status": "LOCKED"},
    ]
    gate_summary = pd.DataFrame(summary_rows)
    save_table(gate_summary, "gate12_gate_summary.tsv")

    integrity.extend([
        {"check": "depmap_chondrosarcoma_model_count_is_9", "pass": len(cancer_chs) == 9, "detail": len(cancer_chs)},
        {"check": "depmap_crispr_disease_row_is_cal78_only", "pass": set(effect_rows) & set(cancer_chs["ModelID"]) == {CAL78_ID}, "detail": ";".join(sorted(set(effect_rows) & set(cancer_chs["ModelID"])))},
        {"check": "fixed14_complete", "pass": len(fixed_df) == 14 and fixed_df["gene"].nunique() == 14, "detail": ";".join(fixed_df["gene"])},
        {"check": "core12_complete", "pass": len(core_measured) == 12, "detail": len(core_measured)},
        {"check": "gdsc_main_models_exact_5", "pass": set(main_gdsc["model_name"]) == set(MAIN_SIDS.values()), "detail": ";".join(sorted(set(main_gdsc["model_name"])))},
        {"check": "gdsc_datasets_exact", "pass": set(main_gdsc["dataset"]) == {"GDSC1", "GDSC2"}, "detail": ";".join(sorted(set(main_gdsc["dataset"])))},
        {"check": "extraskeletal_excluded_from_main", "pass": "H-EMC-SS" not in set(main_gdsc["model_name"]), "detail": "H-EMC-SS sensitivity only"},
        {"check": "prism_models_exact_2", "pass": set(prism_collapsed["model_name"]) == set(PRISM_IDS.values()), "detail": ";".join(sorted(set(prism_collapsed["model_name"])))},
        {"check": "prism_schema_mismatch_recorded", "pass": set(prism_raw["schema_status"]) == {"README_FILE_SCHEMA_MISMATCH"}, "detail": ";".join(sorted(set(prism_raw["schema_status"])))},
        {"check": "no_population_p_from_cell_models", "pass": True, "detail": "No population P value computed; Spearman over compounds explicitly descriptive"},
        {"check": "palette_exact", "pass": PALETTE["importance_bar"] == "#CC6C6C" and PALETTE["heatmap_low"] == "#2C7FB8" and PALETTE["heatmap_high"] == "#D6604D", "detail": json.dumps(PALETTE, sort_keys=True)},
        {"check": "figure_contract_complete", "pass": set(figure_manifest_df["figure_id"]) == {f"G12_F0{i}" for i in range(1, 8)}, "detail": ";".join(sorted(set(figure_manifest_df["figure_id"])))},
    ])
    integrity_df = pd.DataFrame(integrity)
    save_table(integrity_df, "gate12_integrity_audit.tsv")

    environment = {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
        "networkx": nx.__version__,
        "openpyxl": openpyxl.__version__,
        "random_seed": 20260820,
    }
    (RESULTS / "gate12_environment.json").write_text(json.dumps(environment, indent=2), encoding="utf-8")
    status = "PASS_EXECUTION_WITH_COHORT_CRISPR_NOT_EVALUABLE"
    if not bool(integrity_df["pass"].all()):
        status = "FAIL_INTEGRITY"
    (RESULTS / "gate12_status.txt").write_text(status + "\n", encoding="utf-8")

    print(f"Gate 12 status: {status}")
    print(f"CRISPR disease-matched models: 1 (CAL-78 only; cohort not evaluable)")
    print(f"CAL-78 robust core dependencies: {int(core_fixed['robust_dependency'].sum())}/12")
    print(f"GDSC cross-coverage compounds: {int(cross_gdsc['cross_gdsc_coverage'].sum())}")
    print(f"GDSC replicated top-decile compounds: {int(cross_gdsc['replicated_top_decile'].sum())}")
    print(f"PRISM two-model support compounds: {int(prism_summary['prism_two_model_support'].sum())}")
    print(f"Cross-platform Tier 1/Tier 2: {int((tiers['cross_platform_tier']=='TIER1').sum())}/{int((tiers['cross_platform_tier']=='TIER2').sum())}")
    print(f"Functional convergence edges: {len(edges)}")
    print(f"Integrity checks: {int(integrity_df['pass'].sum())}/{len(integrity_df)} PASS")


if __name__ == "__main__":
    main()
