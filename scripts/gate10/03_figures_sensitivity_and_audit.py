#!/usr/bin/env python3
"""Create only preregistered Xu-2026-style Gate-10 figures and audits."""

from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.patches import Circle
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "results" / "gate10"
FIGURE = ROOT / "figures" / "gate10"
PALETTE_FILE = ROOT / "config" / "gate8_published_palette.tsv"
CONTRACT_FILE = ROOT / "config" / "gate10_figure_contract.tsv"
LOCK_FILE = ROOT / "config" / "gate10_celloracle_bidirectional_lock.tsv"
PREREG_FILE = ROOT / "reports" / "19_gate10_celloracle_preregistration.md"
ENVIRONMENT_DIR = ROOT / "environment" / "gate10-celloracle-python"

CANDIDATES = ["FOXM1", "MYC"]
CORE = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
PATIENT_ORDER = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
GRADE_ORDER = ["low", "low", "low", "intermediate", "high", "high"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_palette() -> tuple[dict[str, str], pd.DataFrame]:
    registry = pd.read_csv(PALETTE_FILE, sep="\t")
    return dict(zip(registry.palette_id, registry.hex)), registry


def save_figure(fig: plt.Figure, figure_id: str) -> list[Path]:
    paths = []
    for extension in ["pdf", "png"]:
        path = FIGURE / f"{figure_id}.{extension}"
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        paths.append(path)
    plt.close(fig)
    return paths


def primary_patient_frame() -> pd.DataFrame:
    frame = pd.read_csv(RESULT / "gate10_patient_core_effects_all_scenarios.tsv", sep="\t")
    return frame.loc[
        frame.grn_unit.eq("cluster")
        & ~frame.randomized
        & frame.n_propagation.eq(3)
        & frame.dose_policy.eq("primary")
    ].copy()


def figure_heatmap(palette: dict[str, str]) -> list[Path]:
    patient = primary_patient_frame()
    columns = [("FOXM1", "OE"), ("FOXM1", "KO"), ("MYC", "OE"), ("MYC", "KO")]
    matrix = np.zeros((len(PATIENT_ORDER), len(columns)))
    for i, patient_id in enumerate(PATIENT_ORDER):
        for j, (candidate, direction) in enumerate(columns):
            matrix[i, j] = patient.loc[
                patient.patient_id.eq(patient_id)
                & patient.candidate.eq(candidate)
                & patient.direction.eq(direction),
                "patient_core_delta",
            ].iloc[0]
    vmax = float(np.max(np.abs(matrix)))
    if vmax == 0:
        vmax = 1.0
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_heat",
        [palette["AU2026_heat_low"], palette["AU2026_heat_mid"], palette["AU2026_heat_high"]],
    )
    grade_colors = {
        "low": palette["AU2026_grade_low"],
        "intermediate": palette["AU2026_grade_intermediate"],
        "high": palette["AU2026_grade_high"],
    }
    grade_cmap = ListedColormap([grade_colors[grade] for grade in GRADE_ORDER])
    fig = plt.figure(figsize=(8.0, 5.7))
    grid = fig.add_gridspec(1, 2, width_ratios=[0.22, 5], wspace=0.05)
    grade_ax = fig.add_subplot(grid[0, 0])
    ax = fig.add_subplot(grid[0, 1])
    grade_ax.imshow(np.arange(6).reshape(-1, 1), cmap=grade_cmap, aspect="auto", interpolation="nearest")
    grade_ax.set_xticks([0], ["Grade"], rotation=90)
    grade_ax.set_yticks([])
    for spine in grade_ax.spines.values():
        spine.set_visible(False)
    image = ax.imshow(matrix, cmap=cmap, vmin=-vmax, vmax=vmax, aspect="auto", interpolation="nearest")
    ax.set_xticks(np.arange(4), [f"{candidate}\n{direction}" for candidate, direction in columns])
    ax.set_yticks(np.arange(6), PATIENT_ORDER)
    ax.set_xlabel("CellOracle perturbation")
    ax.set_ylabel("Patient")
    ax.set_title("Patient-specific 12-gene core response")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix[i, j]
            label = f"{value:.2e}" if abs(value) < 0.001 else f"{value:.3f}"
            ax.text(j, i, label, ha="center", va="center", fontsize=7, color=palette["AU2026_text"])
    cbar = fig.colorbar(image, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("Median core delta_X")
    return save_figure(fig, "G10_F01_patient_core_heatmap")


def figure_bar(palette: dict[str, str]) -> list[Path]:
    summary = pd.read_csv(RESULT / "gate10_primary_direction_summary.tsv", sep="\t")
    summary["aligned_effect"] = np.where(
        summary.direction.eq("OE"), summary.median_patient_core_delta, -summary.median_patient_core_delta
    )
    summary["label"] = summary.candidate + " " + summary.direction
    summary = summary.sort_values(["aligned_effect", "label"])
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    bars = ax.barh(
        summary.label,
        summary.aligned_effect,
        color=palette["AU2026_bar"],
        edgecolor=palette["AU2026_text"],
        linewidth=0.6,
    )
    ax.axvline(0, color=palette["AU2026_text"], linewidth=0.8)
    span = max(float(np.max(np.abs(summary.aligned_effect))), 1e-6)
    for bar, row in zip(bars, summary.itertuples(index=False)):
        value = row.aligned_effect
        x = value + (0.025 * span if value >= 0 else -0.025 * span)
        ax.text(x, bar.get_y() + bar.get_height() / 2, f"{value:.3g} ({row.expected_direction_patient_n}/6)",
                va="center", ha="left" if value >= 0 else "right", fontsize=8)
    ax.set_xlabel("Expected-direction patient-median core effect")
    ax.set_ylabel("")
    ax.set_title("Bidirectional CellOracle effects")
    return save_figure(fig, "G10_F02_directional_effect_bar")


def figure_enrichment(palette: dict[str, str]) -> list[Path]:
    frame = pd.read_csv(RESULT / "gate10_primary_core_enrichment.tsv", sep="\t")
    frame["row"] = frame.candidate + " " + frame.direction
    row_order = ["FOXM1 OE", "FOXM1 KO", "MYC OE", "MYC KO"]
    frame["y"] = frame.row.map({value: index for index, value in enumerate(row_order)})
    frame["color_value"] = -np.log10(frame.fdr_bh.clip(lower=1e-300))
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_enrich",
        [palette["AU2026_enrich_low"], palette["AU2026_enrich_mid"], palette["AU2026_enrich_high"]],
    )
    vmax = max(float(frame.color_value.max()), 1.0)
    sizes = 45 + 28 * frame.overlap_n
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    scatter = ax.scatter(
        frame.top_n,
        frame.y,
        s=sizes,
        c=frame.color_value,
        cmap=cmap,
        vmin=0,
        vmax=vmax,
        edgecolor=palette["AU2026_text"],
        linewidth=0.6,
    )
    for row in frame.itertuples(index=False):
        odds = "Inf" if math.isinf(row.odds_ratio) else f"{row.odds_ratio:.2g}"
        ax.text(row.top_n, row.y + 0.23, f"{row.overlap_n}/12\nOR {odds}", ha="center", va="bottom", fontsize=6.3)
    ax.set_xticks([100, 200, 500])
    ax.set_yticks(range(4), row_order)
    ax.set_xlim(50, 550)
    ax.set_ylim(-0.38, 3.38)
    ax.invert_yaxis()
    ax.set_xlabel("Locked expected-tail top N")
    ax.set_ylabel("")
    ax.set_title("Frozen-core enrichment after bidirectional perturbation")
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("−log10(BH FDR)")
    return save_figure(fig, "G10_F03_core_enrichment_bubble")


def figure_network(palette: dict[str, str]) -> list[Path]:
    edges = pd.read_csv(RESULT / "gate10_candidate_core_patient_grn_edges.tsv", sep="\t")
    reciprocal = pd.read_csv(RESULT / "gate10_primary_reciprocal_core_genes.tsv", sep="\t")
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_network",
        [palette["AU2026_network_low"], palette["AU2026_network_mid"], palette["AU2026_network_high"]],
    )
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 6.0))
    for ax, candidate in zip(axes, CANDIDATES):
        candidate_edges = edges.loc[edges.candidate.eq(candidate) if "candidate" in edges.columns else edges.source.eq(candidate)].copy()
        if "candidate" not in edges.columns:
            candidate_edges = edges.loc[edges.source.eq(candidate)].copy()
        edge_summary = candidate_edges.groupby("target", as_index=False).agg(
            median_coefficient=("ridge_coefficient", "median"),
            promoter_prior_edge=("promoter_prior_edge", "max"),
        )
        response = reciprocal.loc[reciprocal.candidate.eq(candidate)].set_index("gene")
        aligned = ((response.oe_across_patient_median_delta - response.ko_across_patient_median_delta) / 2).clip(lower=0)
        max_response = max(float(aligned.max()), 1e-12)
        angles = np.linspace(0, 2 * np.pi, len(CORE), endpoint=False) + np.pi / 2
        positions = {gene: (math.cos(angle), math.sin(angle)) for gene, angle in zip(CORE, angles)}
        positions[candidate] = (0.0, 0.0)
        present = edge_summary.loc[edge_summary.promoter_prior_edge].copy()
        max_coef = max(float(present.median_coefficient.abs().max()), 1e-12) if len(present) else 1.0
        for row in present.itertuples(index=False):
            x, y = positions[row.target]
            ax.plot([0, x], [0, y], color=palette["AU2026_network_edge"],
                    linewidth=0.5 + 3.0 * abs(row.median_coefficient) / max_coef, zorder=1)
        for gene in CORE:
            x, y = positions[gene]
            color = cmap(float(aligned.loc[gene]) / max_response)
            ax.scatter([x], [y], s=260, c=[color], edgecolor=palette["AU2026_text"], linewidth=0.7, zorder=2)
            ax.text(1.14 * x, 1.14 * y, gene, ha="center", va="center", fontsize=7)
        ax.scatter([0], [0], s=420, c=[palette["AU2026_network_high"]],
                   edgecolor=palette["AU2026_text"], linewidth=0.8, zorder=3)
        ax.text(0, 0, candidate, ha="center", va="center", fontsize=8, fontweight="bold")
        ax.set_title(f"{candidate}: promoter-GRN core links ({len(present)}/12)")
        ax.set_xlim(-1.35, 1.35)
        ax.set_ylim(-1.35, 1.35)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.suptitle("Disease-context candidate–core regulatory network", y=0.98)
    return save_figure(fig, "G10_F04_candidate_core_circular_network")


def figure_venn(palette: dict[str, str]) -> tuple[list[Path], pd.DataFrame]:
    genes = pd.read_csv(RESULT / "gate10_gene_effects_all_scenarios.tsv.gz", sep="\t")
    primary = genes.loc[
        genes.grn_unit.eq("cluster")
        & ~genes.randomized
        & genes.n_propagation.eq(3)
        & genes.dose_policy.eq("primary")
    ].copy()
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 5.0))
    audit_rows = []
    for ax, candidate in zip(axes, CANDIDATES):
        oe = primary.loc[primary.candidate.eq(candidate) & primary.direction.eq("OE")].copy()
        ko = primary.loc[primary.candidate.eq(candidate) & primary.direction.eq("KO")].copy()
        oe = oe.loc[~oe.gene.eq(candidate)].sort_values(["across_patient_median_delta", "gene"], ascending=[False, True])
        ko = ko.loc[~ko.gene.eq(candidate)].sort_values(["across_patient_median_delta", "gene"], ascending=[True, True])
        set_oe = set(oe.head(200).gene)
        set_ko = set(ko.head(200).gene)
        overlap = set_oe & set_ko
        core_overlap = sorted(overlap & set(CORE))
        audit_rows.append(
            {
                "candidate": candidate,
                "oe_up_top200_n": len(set_oe),
                "ko_down_top200_n": len(set_ko),
                "intersection_n": len(overlap),
                "core_intersection_n": len(core_overlap),
                "core_intersection_genes": ",".join(core_overlap),
            }
        )
        left = Circle((0.43, 0.55), 0.29, facecolor=palette["AU2026_venn_salmon"],
                      edgecolor=palette["AU2026_text"], alpha=0.72, linewidth=0.8)
        right = Circle((0.57, 0.55), 0.29, facecolor=palette["AU2026_venn_blue"],
                       edgecolor=palette["AU2026_text"], alpha=0.72, linewidth=0.8)
        ax.add_patch(left)
        ax.add_patch(right)
        ax.text(0.28, 0.55, str(len(set_oe - overlap)), ha="center", va="center", fontsize=13)
        ax.text(0.50, 0.55, str(len(overlap)), ha="center", va="center", fontsize=13, fontweight="bold")
        ax.text(0.72, 0.55, str(len(set_ko - overlap)), ha="center", va="center", fontsize=13)
        ax.text(0.30, 0.88, "OE-up top 200", ha="center", va="center", fontsize=9)
        ax.text(0.70, 0.88, "KO-down top 200", ha="center", va="center", fontsize=9)
        core_text = ", ".join(core_overlap) if core_overlap else "none"
        ax.text(0.50, 0.14, f"Frozen core in intersection: {core_text}", ha="center", va="center", fontsize=7.5, wrap=True)
        ax.set_title(candidate)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.axis("off")
    fig.suptitle("Reciprocal expected-tail overlap", y=0.98)
    paths = save_figure(fig, "G10_F05_bidirectional_top200_venn")
    audit = pd.DataFrame(audit_rows)
    audit.to_csv(RESULT / "gate10_top200_venn_audit.tsv", sep="\t", index=False)
    return paths, audit


def sensitivity_summary() -> pd.DataFrame:
    frame = pd.read_csv(RESULT / "gate10_patient_core_effects_all_scenarios.tsv", sep="\t")
    rows = []
    group_columns = ["candidate", "direction", "grn_unit", "randomized", "n_propagation", "dose_policy"]
    for keys, group in frame.groupby(group_columns, sort=False):
        candidate, direction, grn_unit, randomized, n_propagation, dose_policy = keys
        ordered = group.set_index("patient_id").reindex(PATIENT_ORDER).patient_core_delta
        expected_n = int((ordered > 0).sum()) if direction == "OE" else int((ordered < 0).sum())
        median = float(ordered.median())
        rows.append(
            {
                "candidate": candidate,
                "direction": direction,
                "grn_unit": grn_unit,
                "randomized": randomized,
                "n_propagation": n_propagation,
                "dose_policy": dose_policy,
                "expected_direction_patient_n": expected_n,
                "median_patient_core_delta": median,
                "directional_magnitude": median if direction == "OE" else -median,
                "patient_values_locked_order": ",".join(f"{value:.10g}" for value in ordered),
            }
        )
    output = pd.DataFrame(rows)
    output.to_csv(RESULT / "gate10_sensitivity_summary.tsv", sep="\t", index=False)
    return output


def provenance_manifest(paths_by_id: dict[str, list[Path]], palette_registry: pd.DataFrame) -> pd.DataFrame:
    contract = pd.read_csv(CONTRACT_FILE, sep="\t").set_index("figure_id")
    palette_ids = {
        "G10_F01": "AU2026_heat_low,AU2026_heat_mid,AU2026_heat_high,AU2026_grade_low,AU2026_grade_intermediate,AU2026_grade_high,AU2026_canvas,AU2026_text",
        "G10_F02": "AU2026_bar,AU2026_canvas,AU2026_text",
        "G10_F03": "AU2026_enrich_low,AU2026_enrich_mid,AU2026_enrich_high,AU2026_canvas,AU2026_text",
        "G10_F04": "AU2026_network_low,AU2026_network_mid,AU2026_network_high,AU2026_network_edge,AU2026_canvas,AU2026_text",
        "G10_F05": "AU2026_venn_salmon,AU2026_venn_blue,AU2026_canvas,AU2026_text",
    }
    registered = set(palette_registry.palette_id)
    rows = []
    for figure_id, paths in paths_by_id.items():
        ids = palette_ids[figure_id].split(",")
        if not set(ids).issubset(registered):
            raise RuntimeError(f"Unregistered palette ID in {figure_id}: {set(ids) - registered}")
        for path in paths:
            rows.append(
                {
                    "figure_id": figure_id,
                    "file": str(path.relative_to(ROOT)),
                    "sha256": sha256(path),
                    "published_prototype": contract.loc[figure_id, "published_prototype"],
                    "locked_plot_type": contract.loc[figure_id, "locked_plot_type"],
                    "palette_ids": ",".join(ids),
                    "all_palette_ids_registered": True,
                }
            )
    output = pd.DataFrame(rows)
    output.to_csv(RESULT / "gate10_figure_provenance_manifest.tsv", sep="\t", index=False)
    return output


def integrity_audit(provenance: pd.DataFrame) -> pd.DataFrame:
    safety = pd.read_csv(RESULT / "gate10_simulation_safety_audit.tsv", sep="\t")
    gates = pd.read_csv(RESULT / "gate10_gate_summary.tsv", sep="\t")
    scenario_metadata = sorted((RESULT / "scenario_cache").glob("*.metadata.json"))
    first_scenario_mtime = min(path.stat().st_mtime for path in scenario_metadata)
    rows = [
        ("prereg_exists", PREREG_FILE.exists(), True),
        ("lock_exists", LOCK_FILE.exists(), True),
        ("figure_contract_exists", CONTRACT_FILE.exists(), True),
        ("prereg_precedes_first_simulation", PREREG_FILE.stat().st_mtime < first_scenario_mtime, True),
        ("locked_scenario_n", len(scenario_metadata), 24),
        ("finite_all_scenarios", bool(safety.finite_delta.all()), True),
        ("post_clip_outside_value_total", int(safety.outside_reference_range_values_after_clip.sum()), 0),
        ("candidate_gate_rows", len(gates), 2),
        ("figure_files", len(provenance), 10),
        ("figure_ids", provenance.figure_id.nunique(), 5),
        ("all_figure_palette_ids_registered", bool(provenance.all_palette_ids_registered.all()), True),
        ("environment_freeze_exists", (ROOT / "environment" / "gate10-celloracle-requirements.txt").exists(), True),
        ("environment_build_notes_exist", (ROOT / "environment" / "gate10-celloracle-build-notes.md").exists(), True),
        ("lazy_import_patch_exists", (ROOT / "environment" / "gate10-celloracle-lazy-import.patch").exists(), True),
        ("oracle_core_matches_wheel_sha256", sha256(ENVIRONMENT_DIR / "celloracle" / "trajectory" / "oracle_core.py"), "4b11552f1c03b6990b724d4c867e49bf45a8f9414e77f7e8209afce8c73f5d9b"),
        ("oracle_grn_matches_wheel_sha256", sha256(ENVIRONMENT_DIR / "celloracle" / "trajectory" / "oracle_GRN.py"), "1ab4bb1a8acf9b1758e8b3a9f8d8214d9aa178d9b0f5173096c8c9edff9a37b6"),
        ("knn_implementation_matches_wheel_sha256", sha256(ENVIRONMENT_DIR / "celloracle" / "trajectory" / "modified_VelocytoLoom_class.py"), "5ba836d192b2d8dcf55286dd67add18e2965309f75f1631cc6ecb612f9399b59"),
        ("lazy_load_module_sha256", sha256(ENVIRONMENT_DIR / "celloracle" / "utility" / "load_hdf5.py"), "2cc5db8affd9e8cc463db7b36c5688476517deb5dfb57d36e50ab0382087b282"),
        ("official_base_grn_sha256", sha256(ROOT / "data" / "reference" / "celloracle" / "promoter_base_GRN" / "hg38_TFinfo_dataframe_gimmemotifsv5_fpr2_threshold_10_20210630.parquet"), "652ce6921f811125b4e8a4bed77567d60201aa1664fcb70626af4cf56bcadb74"),
    ]
    audit = pd.DataFrame(rows, columns=["check", "observed", "expected"])
    audit["pass"] = audit.observed.astype(str) == audit.expected.astype(str)
    audit.to_csv(RESULT / "gate10_integrity_audit.tsv", sep="\t", index=False)
    if not audit["pass"].all():
        raise RuntimeError(f"Gate10 integrity audit failed:\n{audit.loc[~audit['pass']].to_string(index=False)}")
    return audit


def main() -> None:
    FIGURE.mkdir(parents=True, exist_ok=True)
    palette, registry = load_palette()
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.edgecolor": palette["AU2026_text"],
            "axes.labelcolor": palette["AU2026_text"],
            "xtick.color": palette["AU2026_text"],
            "ytick.color": palette["AU2026_text"],
            "text.color": palette["AU2026_text"],
            "figure.facecolor": palette["AU2026_canvas"],
            "axes.facecolor": palette["AU2026_canvas"],
        }
    )
    paths_by_id = {
        "G10_F01": figure_heatmap(palette),
        "G10_F02": figure_bar(palette),
        "G10_F03": figure_enrichment(palette),
        "G10_F04": figure_network(palette),
    }
    venn_paths, _ = figure_venn(palette)
    paths_by_id["G10_F05"] = venn_paths
    sensitivity = sensitivity_summary()
    provenance = provenance_manifest(paths_by_id, registry)
    audit = integrity_audit(provenance)
    print(f"figures={len(provenance)} sensitivity_rows={len(sensitivity)} audit_pass={audit['pass'].all()}")


if __name__ == "__main__":
    os.environ.setdefault("MPLBACKEND", "Agg")
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/gate10-mpl")
    main()
