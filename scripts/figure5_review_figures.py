#!/usr/bin/env python3
"""Render the externally reviewed main-text perturbation panels for Figure 5."""

from __future__ import annotations

import math
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd


def palette() -> dict[str, str]:
    data = pd.read_csv(ROOT / "config" / "gate8_published_palette.tsv", sep="\t")
    return dict(zip(data.palette_id, data.hex))


def save(figure: plt.Figure, base: Path) -> None:
    figure.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(base.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(figure)


def virtual_ko_panel(pal: dict[str, str]) -> pd.DataFrame:
    primary = pd.read_csv(
        ROOT / "results" / "gate8" / "virtualko_primary" / "gate8_primary_virtualko_core_enrichment.tsv",
        sep="\t",
    )
    primary["analysis"] = "Pooled " + primary.candidate
    patients = pd.read_csv(
        ROOT / "results" / "gate8" / "virtualko_patient_sensitivity" / "gate8_FOXM1_patient_core_enrichment.tsv",
        sep="\t",
    )
    patients["analysis"] = patients.patient_id + " FOXM1"
    frame = pd.concat(
        [
            primary[["analysis", "top_n", "overlap_n", "fdr_bh"]],
            patients[["analysis", "top_n", "overlap_n", "fdr_bh"]],
        ],
        ignore_index=True,
    )
    order = ["Pooled FOXM1", "Pooled MYC"] + [f"{value} FOXM1" for value in sorted(patients.patient_id.unique())]
    frame["minus_log10_fdr"] = -np.log10(frame.fdr_bh.clip(lower=1e-300))
    cap = max(1.0, float(np.quantile(frame.minus_log10_fdr, 0.95)))
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_enrich",
        [pal["AU2026_enrich_low"], pal["AU2026_enrich_mid"], pal["AU2026_enrich_high"]],
    )
    figure, axis = plt.subplots(figsize=(5.6, 4.8))
    for _, row in frame.iterrows():
        axis.scatter(
            row.top_n,
            order.index(row.analysis),
            s=25 + 32 * row.overlap_n,
            c=[cmap(min(row.minus_log10_fdr / cap, 1.0))],
            edgecolors=pal["AU2026_text"],
            linewidths=0.3,
        )
    axis.set_xticks([100, 200, 500])
    axis.set_xlabel("Top perturbed genes")
    axis.set_yticks(range(len(order)), order)
    axis.invert_yaxis()
    axis.set_title("IN SILICO virtual KO: frozen core enrichment", fontsize=9, fontweight="bold")
    cbar = figure.colorbar(
        plt.cm.ScalarMappable(norm=Normalize(vmin=0, vmax=cap), cmap=cmap),
        ax=axis,
        fraction=0.04,
        pad=0.04,
    )
    cbar.set_label("−log10(BH FDR)")
    for n in [1, 4, 8, 12]:
        axis.scatter([], [], s=25 + 32 * n, c=pal["AU2026_canvas"], edgecolors=pal["AU2026_text"], linewidths=0.3, label=str(n))
    axis.legend(title="Core overlap", bbox_to_anchor=(1.27, 0.5), loc="center left", frameon=False)
    figure.subplots_adjust(bottom=0.15, right=0.72)
    figure.text(0.01, 0.01, "Visual prototype and blue–gray–salmon scale: Xu et al. 2026, Fig. 3C–F.", fontsize=5.5)
    save(figure, ROOT / "figures" / "gate8" / "G8_F07B_virtualko_core_enrichment_IN_SILICO")
    return frame


def celloracle_panel(pal: dict[str, str]) -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "results" / "gate10" / "gate10_primary_direction_summary.tsv", sep="\t")
    frame["aligned_effect"] = np.where(frame.direction.eq("OE"), frame.median_patient_core_delta, -frame.median_patient_core_delta)
    frame["label"] = frame.candidate + " " + frame.direction
    frame = frame.sort_values(["aligned_effect", "label"])
    figure, axis = plt.subplots(figsize=(7.2, 4.8))
    bars = axis.barh(
        frame.label,
        frame.aligned_effect,
        color=pal["AU2026_bar"],
        edgecolor=pal["AU2026_text"],
        linewidth=0.6,
    )
    axis.axvline(0, color=pal["AU2026_text"], linewidth=0.8)
    span = max(float(np.max(np.abs(frame.aligned_effect))), 1e-6)
    for bar, row in zip(bars, frame.itertuples(index=False)):
        value = row.aligned_effect
        x = value + (0.025 * span if value >= 0 else -0.025 * span)
        random_status = "PASS" if row.real_exceeds_randomized else "FAIL"
        axis.text(
            x,
            bar.get_y() + bar.get_height() / 2,
            f"{value:.3g} ({row.expected_direction_patient_n}/6); random-GRN {random_status}",
            va="center",
            ha="left" if value >= 0 else "right",
            fontsize=7.2,
        )
    axis.set_xlabel("Expected-direction patient-median core effect")
    axis.set_ylabel("")
    axis.set_title("IN SILICO patient-level bidirectional CellOracle gate: NOT PASSED", fontsize=9, fontweight="bold")
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    figure.tight_layout()
    save(figure, ROOT / "figures" / "gate10" / "G10_F02B_directional_effect_bar_IN_SILICO")
    return frame


def nonredundant_perturbation_panel(pal: dict[str, str]) -> pd.DataFrame:
    original = pd.read_csv(ROOT / "results" / "gate9" / "gate9_perturbation_enrichment.tsv", sep="\t")
    rows = []
    for (_, signature), group in original.groupby(["stratum", "signature_sha256"], sort=False):
        first = group.iloc[0].copy()
        first["accession_unit"] = "/".join(sorted(group.gse.tolist()))
        first["accession_n"] = len(group)
        rows.append(first)
    frame = pd.DataFrame(rows)
    class_label = {
        "FOXM1_human_LOF_DOWN_primary": "FOXM1 human LOF↓",
        "MYC_human_GOF_UP_secondary": "MYC human GOF↑",
        "MYC_mouse_GOF_UP_cross_species": "MYC mouse GOF↑",
        "MYC_human_LOF_DOWN_reciprocal": "MYC human LOF↓",
    }
    class_order = {value: index for index, value in enumerate(class_label)}
    frame["class_order"] = frame.stratum.map(class_order)
    frame = frame.sort_values(["class_order", "fdr_bh", "accession_unit"], ascending=[True, True, True]).reset_index(drop=True)
    frame["display_label"] = frame.accession_unit + " | " + frame.stratum.map(class_label)
    frame["minus_log10_fdr"] = -np.log10(frame.fdr_bh.clip(lower=np.finfo(float).tiny))
    max_sig = max(1, int(frame.signature_gene_n.max()))
    vmax = max(1.0, float(frame.minus_log10_fdr.max()))
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_enrich",
        [pal["AU2026_enrich_low"], pal["AU2026_enrich_mid"], pal["AU2026_enrich_high"]],
    )

    plot_frame = frame.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot_frame))
    sizes = 32 + 180 * np.sqrt(plot_frame.signature_gene_n / max_sig)
    figure, axis = plt.subplots(figsize=(7.2, 6.0))
    scatter = axis.scatter(
        plot_frame.core_overlap_n,
        y,
        s=sizes,
        c=plot_frame.minus_log10_fdr,
        cmap=cmap,
        vmin=0,
        vmax=vmax,
        edgecolor=pal["AU2026_text"],
        linewidth=0.45,
    )
    axis.set_yticks(y, plot_frame.display_label)
    axis.set_xlim(-0.5, 12.5)
    axis.set_xticks(range(0, 13, 2))
    axis.set_xlabel("Core overlap (of 12)")
    axis.set_ylabel("")
    axis.set_title("Nonredundant public TF-perturbation signatures", fontsize=9)
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    cbar = figure.colorbar(scatter, ax=axis, fraction=0.025, pad=0.02)
    cbar.set_label("−log10 BH FDR")
    representative = sorted({max(1, int(frame.signature_gene_n.quantile(q))) for q in (0.25, 0.50, 0.75)})
    handles = [
        axis.scatter([], [], s=32 + 180 * math.sqrt(value / max_sig), facecolor=pal["AU2026_canvas"], edgecolor=pal["AU2026_text"], linewidth=0.5)
        for value in representative
    ]
    axis.legend(handles, [str(value) for value in representative], title="Signature genes", frameon=False, loc="lower right")
    figure.text(
        0.01,
        0.01,
        "GSE59819/GSE66789 had an identical 217-gene signature and are displayed as one evidence unit. Visual prototype: Xu et al. 2026, Fig. 3C–F.",
        fontsize=5.5,
    )
    figure.subplots_adjust(left=0.34, right=0.90, bottom=0.10, top=0.93)
    save(figure, ROOT / "figures" / "gate9" / "G9_F05_nonredundant_perturbation_dotplot")
    return frame


def main() -> None:
    pal = palette()
    output = ROOT / "results" / "figure5_review"
    output.mkdir(parents=True, exist_ok=True)
    virtual = virtual_ko_panel(pal)
    oracle = celloracle_panel(pal)
    perturbation = nonredundant_perturbation_panel(pal)
    virtual.to_csv(output / "G8_F07B_source.tsv", sep="\t", index=False)
    oracle.to_csv(output / "G10_F02B_source.tsv", sep="\t", index=False)
    perturbation.to_csv(output / "G9_F05_source.tsv", sep="\t", index=False)
    manifest = pd.DataFrame(
        [
            ("G8_F07B", "results/figure5_review/G8_F07B_source.tsv", "Xu et al. 2026 Fig.3C-F", "standard enrichment bubble", "Exact frozen AU2026 enrichment palette", "IN SILICO label added inside panel; no data or cutoff change"),
            ("G10_F02B", "results/figure5_review/G10_F02B_source.tsv", "Xu et al. 2026 Fig.5B", "horizontal ranked bar", "Exact frozen AU2026 bar palette", "IN SILICO and NOT PASSED labels plus random-GRN status added inside panel"),
            ("G9_F05", "results/figure5_review/G9_F05_source.tsv", "Xu et al. 2026 Fig.3C-F", "standard enrichment bubble", "Exact frozen AU2026 enrichment palette", "Four small multiples compressed into one nonredundant accession-level dot summary"),
        ],
        columns=["figure_id", "source_table", "published_prototype", "plot_type", "palette_rule", "review_action"],
    )
    manifest.to_csv(output / "figure5_review_provenance_manifest.tsv", sep="\t", index=False)
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
