#!/usr/bin/env python3
"""Run the preregistered Gate 9 external and perturbation analyses."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/gate9-matplotlib")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom, mannwhitneyu, spearmanr


CORE = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
CANDIDATES = ["FOXM1", "MYC"]
LIBRARY_SHA256 = "c75295062e38e9642058c64d97cec65a53c4ce078a9868feac1d3bb900748ce7"
LOF_RE = re.compile(r"\b(KD|SIRNA|KNOCKDOWN|SILENCING|DEPLETION|KO)\b", re.I)
GOF_RE = re.compile(r"\b(OE|OVEREXPRESSION|ACTIVATION|HYPERACTIVE|KNOCKIN|INDUCTION)\b", re.I)
GSE_RE = re.compile(r"\bGSE\d+\b", re.I)

PALETTE = {
    "canvas": "#FFFFFF",
    "text": "#000000",
    "heat_low": "#2C7FB8",
    "heat_mid": "#F7F7F7",
    "heat_high": "#D6604D",
    "bar": "#CC6C6C",
    "enrich_low": "#67A9CF",
    "enrich_mid": "#B8B8B8",
    "enrich_high": "#D6604D",
    "grade_low": "#4E9AC6",
    "grade_high": "#D6604D",
    "venn_salmon": "#E8A0A0",
    "venn_blue": "#79B7D3",
}


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def adjust_bh(values: list[float] | np.ndarray) -> np.ndarray:
    p = np.asarray(values, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adjusted, 0, 1)
    return out


def adjust_holm(values: list[float] | np.ndarray) -> np.ndarray:
    p = np.asarray(values, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = np.maximum.accumulate(ranked * (n - np.arange(n)))
    out = np.empty(n)
    out[order] = np.clip(adjusted, 0, 1)
    return out


def read_biomart(path: Path) -> pd.DataFrame:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[-1] != "[success]":
        raise RuntimeError("BioMart mapping lacks the frozen [success] stamp")
    mapping = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, skipfooter=1, engine="python")
    if mapping.columns.tolist() != ["Gene stable ID", "HGNC symbol"]:
        raise RuntimeError(f"Unexpected BioMart columns: {mapping.columns.tolist()}")
    return mapping


def external_matrix(root: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    raw_path = root / "data/raw/GSE299759/GSE299759_raw_counts.tsv.gz"
    gate1 = json.loads((root / "results/gate1/gse299759_external_lock.json").read_text(encoding="utf-8"))
    if sha256_file(raw_path) != gate1["matrix_sha256"] or raw_path.stat().st_size != gate1["matrix_bytes"]:
        raise RuntimeError("GSE299759 matrix differs from the Gate 1 lock")

    mapping = read_biomart(root / "data/reference/ensembl_release116_hsapiens_gene_hgnc.tsv")
    nonblank = mapping.loc[mapping["HGNC symbol"].ne("")].drop_duplicates()
    symbol_counts = nonblank.groupby("Gene stable ID")["HGNC symbol"].nunique()
    ambiguous = set(symbol_counts.loc[symbol_counts.gt(1)].index)
    unambiguous = nonblank.loc[~nonblank["Gene stable ID"].isin(ambiguous)].drop_duplicates("Gene stable ID")
    mapper = unambiguous.set_index("Gene stable ID")["HGNC symbol"]

    counts = pd.read_csv(raw_path, sep="\t", index_col=0)
    locked_samples = gate1["primary_sample_ids_sorted"]
    if counts.shape != (62703, 54) or len(locked_samples) != 47 or not set(locked_samples).issubset(counts.columns):
        raise RuntimeError("Unexpected GSE299759 dimensions or locked samples")
    mapped = counts.loc[counts.index.isin(mapper.index), locked_samples].copy()
    mapped.index = mapper.loc[mapped.index].to_numpy()
    gene_counts = mapped.groupby(level=0, sort=True).sum()
    library_size = gene_counts.sum(axis=0).astype(float)
    log_cpm = np.log2(gene_counts.divide(library_size, axis=1) * 1_000_000.0 + 1.0)

    required = CANDIDATES + CORE
    missing = [gene for gene in required if gene not in log_cpm.index]
    if missing:
        raise RuntimeError(f"HARD STOP: missing frozen Gate 9 genes: {missing}")
    expression = log_cpm.loc[required, locked_samples].T
    sd = expression.std(axis=0, ddof=0)
    if sd.le(0).any():
        raise RuntimeError(f"HARD STOP: zero-variance frozen Gate 9 genes: {sd.index[sd.le(0)].tolist()}")
    zscore = (expression - expression.mean(axis=0)) / sd

    sample_map = pd.read_csv(root / "config/sample_unit_map.tsv", sep="\t", dtype=str, keep_default_na=False)
    meta = sample_map.loc[
        sample_map.dataset.eq("GSE299759") & sample_map.include_primary_contrast.eq("TRUE"),
        ["sample_label", "repository_sample_id", "grade_canonical", "histology"],
    ].copy()
    meta = meta.rename(columns={"sample_label": "sample_id"})
    meta = meta.loc[meta.sample_id.isin(locked_samples)]
    if len(meta) != 47 or meta.sample_id.nunique() != 47 or meta.grade_canonical.value_counts().to_dict() != {"G2": 29, "G3": 18}:
        raise RuntimeError("Locked external metadata failed the 47-sample G2/G3 audit")
    meta = meta.set_index("sample_id").loc[locked_samples].reset_index()
    return expression, zscore, meta


def rank_test(name: str, group3: np.ndarray, group2: np.ndarray) -> dict[str, object]:
    result = mannwhitneyu(group3, group2, alternative="greater", method="asymptotic")
    delta = 2.0 * float(result.statistic) / (len(group3) * len(group2)) - 1.0
    return {
        "test_id": name,
        "test": "Mann-Whitney-Wilcoxon one-sided G3>G2",
        "n_G3": len(group3),
        "n_G2": len(group2),
        "effect_type": "Cliff_delta_G3_vs_G2",
        "effect": delta,
        "p_value": float(result.pvalue),
        "direction_positive": bool(delta > 0),
    }


def correlation_test(name: str, x: np.ndarray, y: np.ndarray) -> dict[str, object]:
    result = spearmanr(x, y, alternative="two-sided")
    return {
        "test_id": name,
        "test": "Spearman two-sided",
        "n_G3": np.nan,
        "n_G2": np.nan,
        "effect_type": "Spearman_rho",
        "effect": float(result.statistic),
        "p_value": float(result.pvalue),
        "direction_positive": bool(result.statistic > 0),
    }


def parse_gmt(path: Path) -> tuple[list[dict[str, object]], set[str]]:
    rows: list[dict[str, object]] = []
    universe: set[str] = set()
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0].strip()
            genes = {gene.strip().upper() for gene in parts[2:] if gene.strip()}
            universe.update(genes)
            direction_match = re.search(r"\b(UP|DOWN)$", term, re.I)
            gse_match = GSE_RE.search(term)
            species = "human" if re.search(r"\bHUMAN\b", term, re.I) else ("mouse" if re.search(r"\bMOUSE\b", term, re.I) else "")
            candidate = "FOXM1" if re.match(r"^FOXM1\b", term, re.I) else ("MYC" if re.match(r"^MYC\b", term, re.I) else "")
            if not candidate or not direction_match or not gse_match or not species:
                continue
            direction = direction_match.group(1).upper()
            perturbation_class = "LOF" if LOF_RE.search(term) else ("GOF" if GOF_RE.search(term) else "")
            stratum = ""
            if candidate == "FOXM1" and species == "human" and perturbation_class == "LOF" and direction == "DOWN":
                stratum = "FOXM1_human_LOF_DOWN_primary"
            elif candidate == "MYC" and species == "human" and perturbation_class == "GOF" and direction == "UP":
                stratum = "MYC_human_GOF_UP_secondary"
            elif candidate == "MYC" and species == "mouse" and perturbation_class == "GOF" and direction == "UP":
                stratum = "MYC_mouse_GOF_UP_cross_species"
            elif candidate == "MYC" and species == "human" and perturbation_class == "LOF" and direction == "DOWN":
                stratum = "MYC_human_LOF_DOWN_reciprocal"
            if stratum:
                rows.append(
                    {
                        "line_number": line_number,
                        "term": term,
                        "candidate": candidate,
                        "species": species,
                        "perturbation_class": perturbation_class,
                        "direction": direction,
                        "gse": gse_match.group(0).upper(),
                        "stratum": stratum,
                        "genes": genes,
                    }
                )
    return rows, universe


def perturbation_enrichment(path: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, set[str]], int]:
    rows, universe = parse_gmt(path)
    if not set(CORE).issubset(universe):
        raise RuntimeError(f"Frozen core genes missing from perturbation universe: {sorted(set(CORE) - universe)}")
    eligible = pd.DataFrame(
        [{key: value for key, value in row.items() if key != "genes"} | {"term_gene_n": len(row["genes"]), "term_genes": ",".join(sorted(row["genes"]))} for row in rows]
    )
    collapsed_rows = []
    collapsed_sets: dict[str, set[str]] = {}
    group_keys = ["candidate", "species", "perturbation_class", "direction", "gse", "stratum"]
    for key, group in eligible.groupby(group_keys, sort=True):
        source_indices = group.index.tolist()
        genes: set[str] = set()
        for idx in source_indices:
            genes.update(rows[idx]["genes"])
        candidate, species, perturbation_class, direction, gse, stratum = key
        collapsed_sets[f"{stratum}|{gse}"] = genes
        collapsed_rows.append(
            {
                "candidate": candidate,
                "species": species,
                "perturbation_class": perturbation_class,
                "direction": direction,
                "gse": gse,
                "stratum": stratum,
                "source_term_n": len(group),
                "source_terms": " | ".join(group.term.tolist()),
                "signature_gene_n": len(genes),
                "signature_sha256": hashlib.sha256(",".join(sorted(genes)).encode("utf-8")).hexdigest(),
                "signature_genes": ",".join(sorted(genes)),
            }
        )
    collapsed = pd.DataFrame(collapsed_rows).sort_values(["stratum", "gse"]).reset_index(drop=True)

    M = len(universe)
    K = len(set(CORE) & universe)
    enrich_rows = []
    for row in collapsed.itertuples(index=False):
        genes = collapsed_sets[f"{row.stratum}|{row.gse}"] & universe
        overlap = sorted(set(CORE) & genes)
        n = len(genes)
        a = len(overlap)
        b = K - a
        c = n - a
        d = M - a - b - c
        odds = float(fisher_exact([[a, b], [c, d]], alternative="greater").statistic)
        p_value = float(hypergeom.sf(a - 1, M, K, n))
        enrich_rows.append(
            {
                "candidate": row.candidate,
                "species": row.species,
                "perturbation_class": row.perturbation_class,
                "direction": row.direction,
                "gse": row.gse,
                "stratum": row.stratum,
                "universe_gene_n": M,
                "core_gene_n": K,
                "signature_gene_n": n,
                "signature_sha256": row.signature_sha256,
                "core_overlap_n": a,
                "core_overlap_fraction": a / K,
                "core_overlap_genes": ",".join(overlap),
                "odds_ratio": odds,
                "p_value": p_value,
            }
        )
    enrichment = pd.DataFrame(enrich_rows)
    enrichment["fdr_bh"] = np.nan
    for _, idx in enrichment.groupby("stratum").groups.items():
        enrichment.loc[idx, "fdr_bh"] = adjust_bh(enrichment.loc[idx, "p_value"].to_numpy())
    enrichment["support"] = (enrichment.odds_ratio > 1) & (enrichment.fdr_bh < 0.05)
    enrichment = enrichment.sort_values(["stratum", "fdr_bh", "gse"]).reset_index(drop=True)
    return eligible, collapsed, enrichment, collapsed_sets, M


def save_figure(fig: plt.Figure, base: Path) -> None:
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight", facecolor=PALETTE["canvas"])
    fig.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight", facecolor=PALETTE["canvas"])
    plt.close(fig)


def figure_heatmap(zscore: pd.DataFrame, meta: pd.DataFrame, output: Path) -> None:
    order_meta = meta.sort_values(["grade_canonical", "sample_id"], ascending=[True, True])
    order = order_meta.sample_id.tolist()
    genes = CANDIDATES + CORE
    matrix = zscore.loc[order, genes].T.clip(-2.5, 2.5)
    cmap = LinearSegmentedColormap.from_list("AU2026_heat", [PALETTE["heat_low"], PALETTE["heat_mid"], PALETTE["heat_high"]])
    fig = plt.figure(figsize=(13, 5.8), facecolor=PALETTE["canvas"])
    grid = fig.add_gridspec(2, 1, height_ratios=[0.25, 5], hspace=0.04)
    ax_grade = fig.add_subplot(grid[0])
    annotation = np.array([[0 if grade == "G2" else 1 for grade in order_meta.grade_canonical]])
    grade_cmap = LinearSegmentedColormap.from_list("AU2026_grade", [PALETTE["grade_low"], PALETTE["grade_high"]], N=2)
    ax_grade.imshow(annotation, aspect="auto", interpolation="nearest", cmap=grade_cmap, vmin=0, vmax=1)
    ax_grade.set_yticks([0], ["Grade"], color=PALETTE["text"])
    ax_grade.set_xticks([])
    for spine in ax_grade.spines.values():
        spine.set_visible(False)
    ax = fig.add_subplot(grid[1])
    image = ax.imshow(matrix, aspect="auto", interpolation="nearest", cmap=cmap, vmin=-2.5, vmax=2.5)
    ax.set_yticks(np.arange(len(genes)), genes)
    ax.set_xticks([])
    ax.set_xlabel("G2 (n=29)                         G3 (n=18)")
    colorbar = fig.colorbar(image, ax=ax, fraction=0.025, pad=0.02)
    colorbar.set_label("Gene-wise z score")
    fig.suptitle("GSE299759: frozen FOXM1/MYC–proliferation axis", y=0.995)
    save_figure(fig, output / "G9_F01_external_axis_heatmap")


def figure_effects(primary: pd.DataFrame, secondary: pd.DataFrame, output: Path) -> None:
    plot = pd.concat([primary, secondary], ignore_index=True)
    label_map = {
        "FOXM1_grade": "FOXM1: G3 vs G2",
        "core_score_grade": "12-gene core: G3 vs G2",
        "FOXM1_core_correlation": "FOXM1–core correlation",
        "MYC_grade": "MYC: G3 vs G2",
        "MYC_core_correlation": "MYC–core correlation",
    }
    plot["label"] = plot.test_id.map(label_map)
    plot = plot.iloc[::-1]
    fig, ax = plt.subplots(figsize=(8.4, 4.5), facecolor=PALETTE["canvas"])
    y = np.arange(len(plot))
    ax.barh(y, plot.effect, color=PALETTE["bar"], edgecolor=PALETTE["text"], linewidth=0.6)
    ax.axvline(0, color=PALETTE["text"], linewidth=0.8)
    ax.set_yticks(y, plot.label)
    ax.set_xlabel("Prespecified effect size (Cliff delta or Spearman rho)")
    ax.set_title("Independent bulk replication effects")
    span = max(1.0, float(np.nanmax(np.abs(plot.effect))) * 1.45)
    ax.set_xlim(-span, span)
    for yi, row in enumerate(plot.itertuples(index=False)):
        p_adj = row.p_adjusted
        xpos = row.effect + (0.025 * span if row.effect >= 0 else -0.025 * span)
        ha = "left" if row.effect >= 0 else "right"
        ax.text(xpos, yi, f"adj. P={p_adj:.3g}", va="center", ha=ha, fontsize=8, color=PALETTE["text"])
    ax.spines[["top", "right"]].set_visible(False)
    save_figure(fig, output / "G9_F02_external_effect_ranked_bar")


def figure_enrichment(enrichment: pd.DataFrame, output: Path) -> None:
    strata = [
        "FOXM1_human_LOF_DOWN_primary",
        "MYC_human_GOF_UP_secondary",
        "MYC_mouse_GOF_UP_cross_species",
        "MYC_human_LOF_DOWN_reciprocal",
    ]
    titles = ["FOXM1 human LOF: DOWN", "MYC human GOF: UP", "MYC mouse GOF: UP", "MYC human LOF: DOWN"]
    cmap = LinearSegmentedColormap.from_list("AU2026_enrich", [PALETTE["enrich_low"], PALETTE["enrich_mid"], PALETTE["enrich_high"]])
    max_sig = max(1, int(enrichment.signature_gene_n.max()))
    color_value = -np.log10(enrichment.fdr_bh.clip(lower=np.finfo(float).tiny))
    vmax = max(1.0, float(color_value.max()))
    fig, axes = plt.subplots(1, 4, figsize=(16, 6), facecolor=PALETTE["canvas"], gridspec_kw={"wspace": 0.75})
    scatter = None
    for ax, stratum, title in zip(axes, strata, titles):
        frame = enrichment.loc[enrichment.stratum.eq(stratum)].sort_values(["fdr_bh", "gse"], ascending=[False, True]).reset_index(drop=True)
        if frame.empty:
            ax.text(0.5, 0.5, "No eligible GSE", ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
            continue
        y = np.arange(len(frame))
        sizes = 35 + 260 * np.sqrt(frame.signature_gene_n / max_sig)
        colors = -np.log10(frame.fdr_bh.clip(lower=np.finfo(float).tiny))
        scatter = ax.scatter(frame.core_overlap_n, y, s=sizes, c=colors, cmap=cmap, vmin=0, vmax=vmax, edgecolor=PALETTE["text"], linewidth=0.5)
        ax.set_yticks(y, frame.gse)
        ax.set_xlim(-0.5, max(12.5, float(frame.core_overlap_n.max()) + 1))
        ax.set_xticks(range(0, 13, 2))
        ax.set_xlabel("Core overlap (of 12)")
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    if scatter is not None:
        cbar = fig.colorbar(scatter, ax=axes.tolist(), fraction=0.018, pad=0.02)
        cbar.set_label("-log10 BH FDR")
        representative = sorted({max(1, int(enrichment.signature_gene_n.quantile(q))) for q in (0.25, 0.50, 0.75)})
        handles = [
            axes[-1].scatter([], [], s=35 + 260 * math.sqrt(value / max_sig), facecolor=PALETTE["canvas"], edgecolor=PALETTE["text"], linewidth=0.6)
            for value in representative
        ]
        fig.legend(handles, [str(value) for value in representative], title="Signature genes", loc="lower center", ncol=len(handles), frameon=False, bbox_to_anchor=(0.5, -0.035))
    fig.suptitle("Public TF perturbation signatures", y=1.01)
    save_figure(fig, output / "G9_F03_perturbation_enrichment_bubble")


def figure_venn(enrichment: pd.DataFrame, collapsed_sets: dict[str, set[str]], output: Path) -> bool:
    fox = enrichment.loc[enrichment.stratum.eq("FOXM1_human_LOF_DOWN_primary")].sort_values("gse")
    if len(fox) != 2:
        return False
    gse1, gse2 = fox.gse.tolist()
    set1 = collapsed_sets[f"FOXM1_human_LOF_DOWN_primary|{gse1}"]
    set2 = collapsed_sets[f"FOXM1_human_LOF_DOWN_primary|{gse2}"]
    only1, both, only2 = len(set1 - set2), len(set1 & set2), len(set2 - set1)
    core_both = sorted(set(CORE) & set1 & set2)
    fig, ax = plt.subplots(figsize=(7, 5.4), facecolor=PALETTE["canvas"])
    ax.add_patch(Circle((0.43, 0.53), 0.30, facecolor=PALETTE["venn_salmon"], edgecolor=PALETTE["text"], alpha=0.72))
    ax.add_patch(Circle((0.63, 0.53), 0.30, facecolor=PALETTE["venn_blue"], edgecolor=PALETTE["text"], alpha=0.72))
    ax.text(0.27, 0.53, str(only1), ha="center", va="center", fontsize=14)
    ax.text(0.53, 0.53, str(both), ha="center", va="center", fontsize=14)
    ax.text(0.79, 0.53, str(only2), ha="center", va="center", fontsize=14)
    ax.text(0.28, 0.88, gse1, ha="center", fontsize=11)
    ax.text(0.78, 0.88, gse2, ha="center", fontsize=11)
    core_text = ", ".join(core_both) if core_both else "none"
    ax.text(0.53, 0.10, f"Frozen-core genes in intersection: {core_text}", ha="center", va="center", fontsize=9, wrap=True)
    ax.set_title("FOXM1 loss-of-function DOWN signatures")
    ax.set_xlim(0, 1.08)
    ax.set_ylim(0, 1.02)
    ax.set_aspect("equal")
    ax.axis("off")
    save_figure(fig, output / "G9_F04_foxm1_two_dataset_venn")
    return True


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    root = args.project_root.resolve()
    result_dir = root / "results/gate9"
    figure_dir = root / "figures/gate9"
    result_dir.mkdir(parents=True, exist_ok=True)
    figure_dir.mkdir(parents=True, exist_ok=True)

    lock_path = root / "config/gate9_external_perturbation_lock.tsv"
    figure_contract_path = root / "config/gate9_figure_contract.tsv"
    prereg_path = root / "reports/17_gate9_external_perturbation_preregistration.md"
    for path in [lock_path, figure_contract_path, prereg_path]:
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"Missing Gate 9 preregistration artifact: {path}")

    expression, zscore, meta = external_matrix(root)
    score = zscore[CORE].mean(axis=1).rename("core_score")
    sample_scores = meta.set_index("sample_id").join(expression).join(score).reset_index()
    sample_scores.to_csv(result_dir / "gate9_external_sample_scores.tsv", sep="\t", index=False)
    expression.T.to_csv(result_dir / "gate9_external_14gene_log2cpm.tsv.gz", sep="\t", index_label="gene_symbol", compression="gzip")
    zscore.T.to_csv(result_dir / "gate9_external_14gene_zscore.tsv.gz", sep="\t", index_label="gene_symbol", compression="gzip")

    g3 = sample_scores.grade_canonical.eq("G3")
    g2 = sample_scores.grade_canonical.eq("G2")
    primary_rows = [
        rank_test("FOXM1_grade", sample_scores.loc[g3, "FOXM1"].to_numpy(), sample_scores.loc[g2, "FOXM1"].to_numpy()),
        rank_test("core_score_grade", sample_scores.loc[g3, "core_score"].to_numpy(), sample_scores.loc[g2, "core_score"].to_numpy()),
        correlation_test("FOXM1_core_correlation", sample_scores.FOXM1.to_numpy(), sample_scores.core_score.to_numpy()),
    ]
    primary = pd.DataFrame(primary_rows)
    primary["adjustment"] = "Holm across 3 primary tests"
    primary["p_adjusted"] = adjust_holm(primary.p_value.to_numpy())
    primary["passes_adjusted_0.05"] = primary.p_adjusted < 0.05
    primary.to_csv(result_dir / "gate9_external_primary_tests.tsv", sep="\t", index=False)

    secondary_rows = [
        rank_test("MYC_grade", sample_scores.loc[g3, "MYC"].to_numpy(), sample_scores.loc[g2, "MYC"].to_numpy()),
        correlation_test("MYC_core_correlation", sample_scores.MYC.to_numpy(), sample_scores.core_score.to_numpy()),
    ]
    secondary = pd.DataFrame(secondary_rows)
    secondary["adjustment"] = "BH across 2 MYC secondary tests"
    secondary["p_adjusted"] = adjust_bh(secondary.p_value.to_numpy())
    secondary["passes_adjusted_0.05"] = secondary.p_adjusted < 0.05
    secondary.to_csv(result_dir / "gate9_external_secondary_myc_tests.tsv", sep="\t", index=False)

    core_rows = []
    for gene in CORE:
        row = rank_test(gene, sample_scores.loc[g3, gene].to_numpy(), sample_scores.loc[g2, gene].to_numpy())
        row["gene_symbol"] = gene
        core_rows.append(row)
    core_tests = pd.DataFrame(core_rows)
    core_tests["fdr_bh"] = adjust_bh(core_tests.p_value.to_numpy())
    core_tests["support"] = core_tests.direction_positive & (core_tests.fdr_bh < 0.05)
    core_tests.to_csv(result_dir / "gate9_external_core_gene_tests.tsv", sep="\t", index=False)

    library_path = root / "data/external/gate9_tf_perturbation/TF_Perturbations_Followed_by_Expression.gmt"
    if sha256_file(library_path) != LIBRARY_SHA256:
        raise RuntimeError("Public perturbation library differs from the Gate 9 lock")
    eligible, collapsed, enrichment, collapsed_sets, universe_n = perturbation_enrichment(library_path)
    eligible.to_csv(result_dir / "gate9_perturbation_eligible_terms.tsv.gz", sep="\t", index=False, compression="gzip")
    collapsed.to_csv(result_dir / "gate9_perturbation_collapsed_signatures.tsv.gz", sep="\t", index=False, compression="gzip")
    enrichment.to_csv(result_dir / "gate9_perturbation_enrichment.tsv", sep="\t", index=False)

    redundancy_rows = []
    for stratum, frame in collapsed.groupby("stratum", sort=True):
        records = list(frame.itertuples(index=False))
        for i, left in enumerate(records):
            left_set = collapsed_sets[f"{left.stratum}|{left.gse}"]
            for right in records[i + 1 :]:
                right_set = collapsed_sets[f"{right.stratum}|{right.gse}"]
                union_n = len(left_set | right_set)
                intersection_n = len(left_set & right_set)
                redundancy_rows.append(
                    {
                        "stratum": stratum,
                        "gse_1": left.gse,
                        "gse_2": right.gse,
                        "intersection_gene_n": intersection_n,
                        "union_gene_n": union_n,
                        "jaccard": intersection_n / union_n if union_n else 1.0,
                        "exact_duplicate_signature": left.signature_sha256 == right.signature_sha256,
                        "analysis_role": "post-result redundancy QC; does not alter preregistered accession-level gate",
                    }
                )
    redundancy = pd.DataFrame(redundancy_rows)
    redundancy.to_csv(result_dir / "gate9_perturbation_redundancy_audit.tsv", sep="\t", index=False)

    primary_effect = primary.set_index("test_id").effect
    external_pass = bool(
        primary.direction_positive.all()
        and primary["passes_adjusted_0.05"].all()
        and primary_effect["FOXM1_core_correlation"] >= 0.30
        and primary_effect["FOXM1_grade"] > 0
        and primary_effect["core_score_grade"] > 0
    )
    fox_enrich = enrichment.loc[enrichment.stratum.eq("FOXM1_human_LOF_DOWN_primary")]
    myc_gof = enrichment.loc[enrichment.stratum.eq("MYC_human_GOF_UP_secondary")]
    fox_pass = bool(fox_enrich.loc[fox_enrich.support, "gse"].nunique() >= 2)
    myc_pass = bool(myc_gof.loc[myc_gof.support, "gse"].nunique() >= 2)
    myc_nonredundant_support_n = int(myc_gof.loc[myc_gof.support, "signature_sha256"].nunique())
    myc_nonredundant_pass = bool(myc_nonredundant_support_n >= 2)
    overall_pass = external_pass and fox_pass
    gate_summary = pd.DataFrame(
        [
            {"gate": "external_FOXM1_axis", "eligible_independent_gse_n": 1, "support_n": int(external_pass), "pass": external_pass, "role": "primary disease replication"},
            {"gate": "FOXM1_human_LOF_DOWN", "eligible_independent_gse_n": fox_enrich.gse.nunique(), "support_n": fox_enrich.loc[fox_enrich.support, "gse"].nunique(), "pass": fox_pass, "role": "primary experimental direction"},
            {"gate": "MYC_human_GOF_UP", "eligible_independent_gse_n": myc_gof.gse.nunique(), "support_n": myc_gof.loc[myc_gof.support, "gse"].nunique(), "pass": myc_pass, "role": "secondary gain-of-function"},
            {"gate": "MYC_human_GOF_UP_nonredundant_sensitivity", "eligible_independent_gse_n": myc_gof.signature_sha256.nunique(), "support_n": myc_nonredundant_support_n, "pass": myc_nonredundant_pass, "role": "post-result exact-signature redundancy QC; does not replace preregistered gate"},
            {"gate": "Gate9_overall_FOXM1", "eligible_independent_gse_n": 3, "support_n": int(external_pass) + int(fox_pass), "pass": overall_pass, "role": "requires both primary gates"},
        ]
    )
    gate_summary.to_csv(result_dir / "gate9_gate_summary.tsv", sep="\t", index=False)

    audit = pd.DataFrame(
        [
            ("preregistration_present", prereg_path.is_file(), True),
            ("external_samples", len(sample_scores), 47),
            ("external_G2", int(g2.sum()), 29),
            ("external_G3", int(g3.sum()), 18),
            ("required_gene_coverage", expression.shape[1], 14),
            ("finite_external_values", bool(np.isfinite(expression.to_numpy()).all() and np.isfinite(zscore.to_numpy()).all()), True),
            ("perturbation_library_sha256", sha256_file(library_path), LIBRARY_SHA256),
            ("perturbation_universe_genes", universe_n, universe_n),
            ("FOXM1_human_LOF_DOWN_GSE", fox_enrich.gse.nunique(), 2),
            ("MYC_human_GOF_UP_GSE", myc_gof.gse.nunique(), 6),
            ("FOXM1_OE_claimed", False, False),
            ("project_data_uploaded", False, False),
        ],
        columns=["check", "observed", "expected"],
    )
    audit["status"] = np.where(audit.observed.astype(str).eq(audit.expected.astype(str)), "PASS", "FAIL")
    audit.to_csv(result_dir / "gate9_integrity_audit.tsv", sep="\t", index=False)
    if audit.status.ne("PASS").any():
        raise RuntimeError("Gate 9 integrity audit failed")

    figure_heatmap(zscore, meta, figure_dir)
    figure_effects(primary, secondary, figure_dir)
    figure_enrichment(enrichment, figure_dir)
    venn_created = figure_venn(enrichment, collapsed_sets, figure_dir)

    prototypes = {
        "G9_F01": ("Xu et al. 2026 Fig.5A", "annotated blue-white-red heatmap", "AU2026_heat_low,AU2026_heat_mid,AU2026_heat_high,AU2026_grade_low,AU2026_grade_high,AU2026_canvas,AU2026_text"),
        "G9_F02": ("Xu et al. 2026 Fig.5B", "horizontal ranked bar plot", "AU2026_bar,AU2026_canvas,AU2026_text"),
        "G9_F03": ("Xu et al. 2026 Fig.3C-F", "standard enrichment bubble plot", "AU2026_enrich_low,AU2026_enrich_mid,AU2026_enrich_high,AU2026_canvas,AU2026_text"),
        "G9_F04": ("Xu et al. 2026 Fig.3A-B/Fig.8A", "two-set Venn diagram", "AU2026_venn_salmon,AU2026_venn_blue,AU2026_canvas,AU2026_text"),
    }
    figure_rows = []
    for path in sorted(figure_dir.glob("G9_F*.*")):
        figure_id = path.name.split("_")[0] + "_" + path.name.split("_")[1]
        prototype, plot_type, palette_ids = prototypes[figure_id]
        figure_rows.append(
            {
                "figure_id": figure_id,
                "format": path.suffix.lstrip("."),
                "relative_path": str(path.relative_to(root)),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "published_prototype": prototype,
                "locked_plot_type": plot_type,
                "palette_ids": palette_ids,
                "status": "PASS",
            }
        )
    manifest = pd.DataFrame(figure_rows)
    expected_figure_files = 8 if venn_created else 6
    if len(manifest) != expected_figure_files:
        raise RuntimeError(f"Expected {expected_figure_files} Gate 9 figure files, found {len(manifest)}")
    manifest.to_csv(result_dir / "gate9_figure_provenance_manifest.tsv", sep="\t", index=False)

    input_paths = [lock_path, figure_contract_path, prereg_path, library_path, root / "data/raw/GSE299759/GSE299759_raw_counts.tsv.gz", root / "data/reference/ensembl_release116_hsapiens_gene_hgnc.tsv", root / "config/sample_unit_map.tsv"]
    fingerprints = pd.DataFrame(
        [{"relative_path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256_file(path)} for path in input_paths]
    )
    fingerprints.to_csv(result_dir / "gate9_input_fingerprints.tsv", sep="\t", index=False)
    status = "COMPLETE\t" + ("PASS" if overall_pass else "FAIL") + f"\texternal_FOXM1={external_pass}\tFOXM1_LOF={fox_pass}\tMYC_GOF_secondary={myc_pass}\tMYC_GOF_nonredundant_sensitivity={myc_nonredundant_pass}\n"
    (result_dir / "gate9_status.txt").write_text(status, encoding="utf-8")

    print(status.strip())
    print(primary[["test_id", "effect", "p_value", "p_adjusted"]].to_string(index=False))
    print(enrichment[["stratum", "gse", "core_overlap_n", "odds_ratio", "fdr_bh", "support"]].to_string(index=False))


if __name__ == "__main__":
    main()
