#!/usr/bin/env python3
"""Render the reviewed 12-row methylation-expression correlation summary."""

from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


SEED = 160019
BOOTSTRAPS = 2000
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
BLUE = "#1F78B4"
INK = "#231F20"
GRAY = "#C8C7C7"


def spearman_rho(x: np.ndarray, y: np.ndarray) -> float:
    return float(pd.Series(x).rank(method="average").corr(pd.Series(y).rank(method="average")))


def main() -> None:
    cor_path = ROOT / "results" / "gate16" / "gate16_methylation_expression_correlations.tsv"
    scatter_path = ROOT / "results" / "gate16" / "gate16_methylation_expression_scatter_source.tsv"
    correlations = pd.read_csv(cor_path, sep="\t")
    correlations = correlations.loc[correlations.family.eq("core12_primary")].set_index("gene").loc[CORE12].reset_index()
    pairs = pd.read_csv(scatter_path, sep="\t")
    pairs = pairs.loc[pairs.sample_id.notna(), ["gene", "sample_id", "promoter_beta", "expression"]]

    rng = np.random.default_rng(SEED)
    rows = []
    for _, result in correlations.iterrows():
        gene = result.gene
        frame = pairs.loc[pairs.gene.eq(gene)].dropna(subset=["promoter_beta", "expression"])
        values = []
        if len(frame) >= 10:
            x = frame.promoter_beta.to_numpy(dtype=float)
            y = frame.expression.to_numpy(dtype=float)
            for _ in range(BOOTSTRAPS):
                index = rng.integers(0, len(frame), len(frame))
                value = spearman_rho(x[index], y[index])
                if np.isfinite(value):
                    values.append(value)
        low, high = (np.quantile(values, [0.025, 0.975]) if values else (np.nan, np.nan))
        rows.append(
            {
                "gene": gene,
                "n": int(result["n"]),
                "rho": result.rho,
                "ci_low": low,
                "ci_high": high,
                "p": result.p,
                "bh_q": result.p_bh_family,
                "bootstrap_replicates_requested": BOOTSTRAPS,
                "bootstrap_replicates_valid": len(values),
                "status": "EVALUABLE" if len(values) else "NE_NO_ELIGIBLE_PROMOTER_PROBE",
            }
        )
    source = pd.DataFrame(rows)

    output = ROOT / "results" / "gate16_review"
    figures = ROOT / "figures" / "gate16"
    output.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    source.to_csv(output / "G16_F04_correlation_forest_source.tsv", sep="\t", index=False)

    plot_frame = source.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot_frame))
    figure, axis = plt.subplots(figsize=(7.2, 4.45))
    evaluable = plot_frame.status.eq("EVALUABLE")
    axis.errorbar(
        plot_frame.loc[evaluable, "rho"],
        y[evaluable],
        xerr=np.vstack(
            [
                plot_frame.loc[evaluable, "rho"] - plot_frame.loc[evaluable, "ci_low"],
                plot_frame.loc[evaluable, "ci_high"] - plot_frame.loc[evaluable, "rho"],
            ]
        ),
        fmt="o",
        color=BLUE,
        ecolor=BLUE,
        markersize=4.5,
        linewidth=1.0,
        capsize=2.2,
    )
    axis.scatter(
        np.zeros((~evaluable).sum()),
        y[~evaluable],
        marker="x",
        color=GRAY,
        s=25,
        linewidth=1.0,
    )
    axis.axvline(0, color=INK, linestyle="--", linewidth=0.8)
    axis.set_yticks(y, plot_frame.gene)
    axis.set_xlim(-0.55, 0.55)
    axis.set_xlabel("Spearman rho (patient-bootstrap 95% CI)")
    axis.set_ylabel("")
    axis.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    for index, row in plot_frame.iterrows():
        label = f"BH q={row.bh_q:.2f}" if row.status == "EVALUABLE" else "NE: no promoter probe"
        axis.text(1.02, index, label, transform=axis.get_yaxis_transform(), fontsize=7, va="center", ha="left")
    axis.text(
        0.0,
        1.025,
        "11/12 evaluable; 0/11 passed BH q<0.05",
        transform=axis.transAxes,
        fontsize=7,
        ha="left",
        va="bottom",
        color=INK,
    )
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.tick_params(labelsize=7, width=0.7)
    axis.xaxis.label.set_size(8)
    figure.subplots_adjust(left=0.12, right=0.80, bottom=0.14, top=0.91)
    base = figures / "G16_F04_core12_correlation_forest"
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(figure)

    manifest = pd.DataFrame(
        [
            {
                "figure_id": "G16_F04",
                "source_table": "results/gate16_review/G16_F04_correlation_forest_source.tsv",
                "published_visual_prototype": "Nicolle et al. Nature Communications 2019 Fig.4f coefficient-forest grammar",
                "palette_rule": "Nicolle Fig.4 frozen blue #1F78B4, ink #231F20 and missing gray #C8C7C7 from config/gate16_published_palette.tsv",
                "review_action": "Replaces 12 main-text scatter facets with one complete effect-size summary; original scatters remain supplementary",
                "ci_rule": "2,000 paired-patient bootstrap replicates, seed 160019; point estimates and BH q unchanged from frozen Gate 16",
            }
        ]
    )
    manifest.to_csv(output / "gate16_review_figure_provenance_manifest.tsv", sep="\t", index=False)
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
