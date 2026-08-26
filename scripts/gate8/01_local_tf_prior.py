#!/usr/bin/env python3
"""Gate 8 phase A: local, transmission-free TF-prior enrichment.

The analysis contract is frozen in config/gate8_regulatory_virtualko_lock.tsv.
Only public generic gene-set libraries are read; no project-derived gene list is
submitted to an external service.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import anndata as ad
os.environ.setdefault("MPLCONFIGDIR", "/tmp/chondrosarcoma_gate8_mpl")
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


ROOT = Path(__file__).resolve().parents[2]
H5AD = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
LIBRARIES = {
    "ChEA_2022": ROOT / "data/external/gate8_tf_priors/ChEA_2022.gmt",
    "ENCODE_ChEA_Consensus": ROOT
    / "data/external/gate8_tf_priors/ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X.gmt",
}
OUT = ROOT / "results/gate8"
FIG = ROOT / "figures/gate8"
PALETTE = ROOT / "config/gate8_published_palette.tsv"
CORE = [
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


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def bh_adjust(pvalues: pd.Series) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    adjusted = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = adjusted
    return out


def term_to_tf(term: str) -> str:
    # Both downloaded Enrichr resources begin each term with the TF symbol.
    return term.strip().split()[0].upper()


def read_gmt_collapsed(path: Path) -> tuple[dict[str, set[str]], int, int]:
    collapsed: dict[str, set[str]] = {}
    n_terms = 0
    skipped_blank_tf = 0
    with path.open(encoding="utf-8") as handle:
        for raw in handle:
            fields = raw.rstrip("\n\r").split("\t")
            if len(fields) < 3 or not fields[0].strip():
                skipped_blank_tf += 1
                continue
            n_terms += 1
            tf = term_to_tf(fields[0])
            targets = {x.strip().upper() for x in fields[2:] if x.strip()}
            collapsed.setdefault(tf, set()).update(targets)
    return collapsed, n_terms, skipped_blank_tf


def resource_enrichment(
    resource: str, tf_targets: dict[str, set[str]], assay_genes: set[str]
) -> tuple[pd.DataFrame, dict[str, object]]:
    library_genes = set().union(*tf_targets.values())
    universe = assay_genes & library_genes
    core_u = set(CORE) & universe
    rows = []
    for tf, targets in tf_targets.items():
        targets_u = targets & universe
        a = len(targets_u & core_u)
        b = len(core_u) - a
        c = len(targets_u) - a
        d = len(universe) - a - b - c
        odds, pvalue = fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append(
            {
                "resource": resource,
                "tf": tf,
                "core_overlap_n": a,
                "core_overlap_genes": ",".join(sorted(targets_u & core_u)),
                "target_n_in_background": len(targets_u),
                "background_n": len(universe),
                "core_n_in_background": len(core_u),
                "odds_ratio": odds,
                "p_value": pvalue,
            }
        )
    table = pd.DataFrame(rows)
    table["fdr_bh"] = bh_adjust(table["p_value"])
    table = table.sort_values(
        ["p_value", "core_overlap_n", "odds_ratio", "tf"],
        ascending=[True, False, False, True],
        kind="mergesort",
    ).reset_index(drop=True)
    table["resource_rank"] = np.arange(1, len(table) + 1)
    table["resource_rank_percentile"] = table["resource_rank"] / len(table)
    metadata = {
        "resource": resource,
        "collapsed_tf_n": len(tf_targets),
        "library_gene_n": len(library_genes),
        "background_n": len(universe),
        "core_n_in_background": len(core_u),
        "core_genes_in_background": sorted(core_u),
    }
    return table, metadata


def palette() -> dict[str, str]:
    p = pd.read_csv(PALETTE, sep="\t")
    return dict(zip(p["palette_id"], p["hex"]))


def style(pal: dict[str, str]) -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.edgecolor": pal["AU2026_text"],
            "axes.labelcolor": pal["AU2026_text"],
            "text.color": pal["AU2026_text"],
            "xtick.color": pal["AU2026_text"],
            "ytick.color": pal["AU2026_text"],
            "figure.facecolor": pal["AU2026_canvas"],
            "axes.facecolor": pal["AU2026_canvas"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def save_figure(fig: plt.Figure, stem: Path) -> None:
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(fig)


def plot_ranked_bar(top: pd.DataFrame, pal: dict[str, str]) -> None:
    shown = top.head(20).sort_values("consensus_score", ascending=True)
    fig, ax = plt.subplots(figsize=(4.8, 5.0))
    ax.barh(
        shown["tf"],
        shown["consensus_score"],
        color=pal["AU2026_bar"],
        edgecolor=pal["AU2026_text"],
        linewidth=0.35,
    )
    ax.set_xlabel("Two-resource consensus score")
    ax.set_ylabel("")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(0, max(1.0, float(shown["consensus_score"].max()) * 1.05))
    ax.set_title("ChIP-supported upstream TF candidates", fontsize=9)
    fig.text(
        0.01,
        0.005,
        "Visual prototype and bar color: Xu et al. 2026, Fig. 5B.",
        fontsize=6,
    )
    save_figure(fig, FIG / "G8_F01_local_tf_consensus_rank")


def plot_two_set_venn(set_a: set[str], set_b: set[str], pal: dict[str, str]) -> None:
    only_a = len(set_a - set_b)
    both = len(set_a & set_b)
    only_b = len(set_b - set_a)
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.add_patch(
        Circle(
            (0.42, 0.52),
            0.29,
            facecolor=pal["AU2026_venn_salmon"],
            edgecolor=pal["AU2026_text"],
            linewidth=0.6,
            alpha=0.70,
        )
    )
    ax.add_patch(
        Circle(
            (0.62, 0.52),
            0.29,
            facecolor=pal["AU2026_venn_blue"],
            edgecolor=pal["AU2026_text"],
            linewidth=0.6,
            alpha=0.70,
        )
    )
    ax.text(0.27, 0.52, str(only_a), ha="center", va="center", fontsize=11)
    ax.text(0.52, 0.52, str(both), ha="center", va="center", fontsize=11)
    ax.text(0.77, 0.52, str(only_b), ha="center", va="center", fontsize=11)
    ax.text(0.27, 0.16, "ChEA 2022\ntop 50", ha="center", va="top")
    ax.text(0.77, 0.16, "ENCODE/ChEA\ntop 50", ha="center", va="top")
    ax.set_xlim(0.05, 0.99)
    ax.set_ylim(0.08, 0.92)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Overlap of two prespecified TF evidence sets", fontsize=9)
    fig.text(
        0.01,
        0.005,
        "Visual prototype and set colors: Xu et al. 2026, Fig. 3A-B / Fig. 8A.",
        fontsize=6,
    )
    save_figure(fig, FIG / "G8_F09_two_resource_top50_venn")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(H5AD, backed="r")
    assay_genes = {x.upper() for x in adata.var_names.astype(str)}
    adata.file.close()

    resource_tables: dict[str, pd.DataFrame] = {}
    audit = {
        "analysis": "Gate 8 local TF prior",
        "project_data_transmitted_externally": False,
        "core_genes": CORE,
        "h5ad": str(H5AD.relative_to(ROOT)),
        "h5ad_sha256": sha256(H5AD),
        "resources": [],
    }
    for resource, path in LIBRARIES.items():
        tf_targets, raw_terms, skipped_blank_tf = read_gmt_collapsed(path)
        table, metadata = resource_enrichment(resource, tf_targets, assay_genes)
        table.to_csv(OUT / f"gate8_tf_prior_{resource}.tsv", sep="\t", index=False)
        resource_tables[resource] = table
        metadata.update(
            {
                "path": str(path.relative_to(ROOT)),
                "sha256": sha256(path),
                "raw_term_n": raw_terms,
                "skipped_blank_tf_term_n": skipped_blank_tf,
            }
        )
        audit["resources"].append(metadata)

    all_tfs = sorted(set().union(*(set(x["tf"]) for x in resource_tables.values())))
    consensus = pd.DataFrame({"tf": all_tfs})
    overlap_cols = []
    pct_cols = []
    for resource, table in resource_tables.items():
        slim = table[
            [
                "tf",
                "core_overlap_n",
                "core_overlap_genes",
                "p_value",
                "fdr_bh",
                "resource_rank",
                "resource_rank_percentile",
            ]
        ].rename(columns={c: f"{resource}__{c}" for c in table.columns if c != "tf"})
        consensus = consensus.merge(slim, on="tf", how="left")
        overlap_col = f"{resource}__core_overlap_n"
        pct_col = f"{resource}__resource_rank_percentile"
        consensus[overlap_col] = consensus[overlap_col].fillna(0).astype(int)
        consensus[pct_col] = np.where(
            consensus[overlap_col] > 0, consensus[pct_col].fillna(1.0), 1.0
        )
        overlap_cols.append(overlap_col)
        pct_cols.append(pct_col)

    consensus["supporting_resource_n"] = (consensus[overlap_cols] > 0).sum(axis=1)
    consensus["total_core_overlap_n"] = consensus[overlap_cols].sum(axis=1)
    consensus["mean_rank_percentile"] = consensus[pct_cols].mean(axis=1)
    consensus["consensus_score"] = 1.0 - consensus["mean_rank_percentile"]
    consensus = consensus.sort_values(
        ["mean_rank_percentile", "supporting_resource_n", "total_core_overlap_n", "tf"],
        ascending=[True, False, False, True],
        kind="mergesort",
    ).reset_index(drop=True)
    consensus["consensus_rank"] = np.arange(1, len(consensus) + 1)
    eligible = consensus.loc[consensus["supporting_resource_n"] == 2].copy()
    eligible["eligible_consensus_rank"] = np.arange(1, len(eligible) + 1)
    top50 = eligible.head(50).copy()

    consensus.to_csv(OUT / "gate8_tf_prior_two_resource_consensus_all.tsv", sep="\t", index=False)
    top50.to_csv(OUT / "gate8_tf_prior_two_resource_consensus_top50.tsv", sep="\t", index=False)

    top_sets = {}
    for resource, table in resource_tables.items():
        top_sets[resource] = set(table.loc[table["core_overlap_n"] > 0, "tf"].head(50))
    venn_membership = pd.DataFrame(
        {
            "tf": sorted(set.union(*top_sets.values())),
        }
    )
    for resource, members in top_sets.items():
        venn_membership[resource] = venn_membership["tf"].isin(members)
    venn_membership.to_csv(OUT / "gate8_tf_prior_resource_top50_membership.tsv", sep="\t", index=False)

    audit.update(
        {
            "assay_gene_n": len(assay_genes),
            "eligible_two_resource_tf_n": int(len(eligible)),
            "frozen_candidate_prior_n": int(len(top50)),
            "top50_intersection_n": int(len(set.intersection(*top_sets.values()))),
            "outputs": [
                "results/gate8/gate8_tf_prior_two_resource_consensus_all.tsv",
                "results/gate8/gate8_tf_prior_two_resource_consensus_top50.tsv",
                "results/gate8/gate8_tf_prior_resource_top50_membership.tsv",
            ],
        }
    )
    (OUT / "gate8_tf_prior_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    pal = palette()
    style(pal)
    plot_ranked_bar(top50, pal)
    plot_two_set_venn(
        top_sets["ChEA_2022"], top_sets["ENCODE_ChEA_Consensus"], pal
    )

    print(top50[["eligible_consensus_rank", "tf", "consensus_score", "total_core_overlap_n"]].head(20).to_string(index=False))
    print(f"\nEligible in both resources: {len(eligible)}")
    print(f"Top-50 intersection: {len(set.intersection(*top_sets.values()))}")


if __name__ == "__main__":
    main()
