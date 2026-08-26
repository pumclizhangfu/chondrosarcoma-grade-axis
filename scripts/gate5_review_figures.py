#!/usr/bin/env python3
"""Render the externally reviewed, compact Gate 5 main-text panels.

The script only changes presentation. It reuses the locked Gate 5 estimates,
predictions, sensitivity rows, plot grammars and palette roles.
"""

from __future__ import annotations

import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = PROJECT_ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve


COLORS = {
    "nested": "#B2182B",
    "pca": "#2166AC",
    "posthoc": "#737373",
    "point": "#4D4D4D",
    "ci": "#BDBDBD",
    "grid": "#E5E5E5",
}


def style_axis(axis: plt.Axes) -> None:
    axis.spines["top"].set_visible(False)
    axis.spines["right"].set_visible(False)
    axis.tick_params(labelsize=7, width=0.7)
    axis.xaxis.label.set_size(8)
    axis.yaxis.label.set_size(8)


def save_figure(figure: plt.Figure, output_base: Path) -> None:
    figure.savefig(output_base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(output_base.with_suffix(".png"), dpi=600, bbox_inches="tight")
    plt.close(figure)


def compact_rank_plot(performance: pd.DataFrame, figure_root: Path) -> pd.DataFrame:
    frame = performance.sort_values("rank").copy()
    frame["display_group"] = np.where(frame.workflow_id.eq("ML016"), "post-hoc reference", "all other workflows")
    frame["point_color"] = np.where(frame.workflow_id.eq("ML016"), COLORS["posthoc"], COLORS["point"])

    figure, axis = plt.subplots(figsize=(7.2, 2.45))
    axis.plot(
        frame["rank"],
        frame["auc"],
        color=COLORS["ci"],
        linewidth=0.7,
        zorder=1,
    )
    axis.scatter(
        frame.loc[~frame.workflow_id.eq("ML016"), "rank"],
        frame.loc[~frame.workflow_id.eq("ML016"), "auc"],
        color=COLORS["point"],
        s=10,
        linewidth=0,
        zorder=2,
        label="113 fixed workflows",
    )
    top = frame.loc[frame.workflow_id.eq("ML016")].iloc[0]
    axis.scatter(top["rank"], top["auc"], color=COLORS["posthoc"], s=22, zorder=3)
    axis.annotate(
        "glmBoost (post-hoc fixed benchmark)",
        xy=(top["rank"], top["auc"]),
        xytext=(7, 12),
        textcoords="offset points",
        fontsize=7,
        color=COLORS["posthoc"],
        ha="left",
        va="bottom",
    )
    axis.axhline(0.5, color=COLORS["posthoc"], linestyle="--", linewidth=0.8)
    axis.set_xlim(0, 114)
    axis.set_ylim(0.45, min(1.0, float(frame.auc.max()) + 0.07))
    axis.set_xticks([1, 20, 40, 60, 80, 100, 113])
    axis.set_xlabel("Fixed-workflow rank (all 113 shown)")
    axis.set_ylabel("Patient-averaged repeated-OOF AUROC")
    axis.grid(axis="y", color=COLORS["grid"], linewidth=0.5)
    style_axis(axis)
    figure.tight_layout()
    save_figure(figure, figure_root / "G5_F10_compact_113_workflow_rank")
    return frame[
        [
            "rank",
            "workflow_id",
            "reference_equivalent_label",
            "successful_outer_folds",
            "auc",
            "auc_ci_low",
            "auc_ci_high",
            "display_group",
        ]
    ]


def reviewed_roc(root: Path, performance: pd.DataFrame, figure_root: Path) -> pd.DataFrame:
    results = root / "results" / "gate5_full_benchmark"
    selected = pd.read_csv(results / "gate5_selected_process_patient_predictions.tsv", sep="\t")
    baseline = pd.read_csv(results / "gate5_baseline_patient_mean_predictions.tsv", sep="\t")
    patient = pd.read_csv(results / "gate5_113_patient_mean_predictions.tsv.gz", sep="\t")
    top_id = performance.sort_values("rank").iloc[0].workflow_id

    curve_data = [
        (
            "Nested 113 selection",
            selected[["sample_id", "outcome_G3", "mean_probability_G3"]],
            COLORS["nested"],
            "-",
            1.8,
        ),
        (
            "PCA5+Ridge",
            baseline.loc[
                baseline.baseline.eq("PCA5_Ridge"),
                ["sample_id", "outcome_G3", "mean_probability_G3"],
            ],
            COLORS["pca"],
            "-",
            1.8,
        ),
        (
            "glmBoost (post-hoc fixed benchmark; not selected model)",
            patient.loc[
                patient.workflow_id.eq(top_id),
                ["sample_id", "outcome_G3", "mean_probability_G3"],
            ],
            COLORS["posthoc"],
            "--",
            0.9,
        ),
    ]

    figure, axis = plt.subplots(figsize=(4.35, 4.05))
    source_rows = []
    for label, frame, color, linestyle, linewidth in curve_data:
        fpr, tpr, thresholds = roc_curve(frame.outcome_G3, frame.mean_probability_G3)
        auc = roc_auc_score(frame.outcome_G3, frame.mean_probability_G3)
        legend_label = (
            f"glmBoost (post-hoc fixed benchmark;\nnot selected model; AUC={auc:.3f})"
            if label.startswith("glmBoost")
            else f"{label}\n(AUC={auc:.3f})"
        )
        axis.plot(
            fpr,
            tpr,
            color=color,
            linestyle=linestyle,
            linewidth=linewidth,
            label=legend_label,
        )
        source_rows.extend(
            {
                "model": label,
                "fpr": x,
                "tpr": y,
                "threshold": threshold,
                "auc": auc,
                "line_color": color,
                "line_style": linestyle,
                "line_width": linewidth,
            }
            for x, y, threshold in zip(fpr, tpr, thresholds)
        )
    axis.plot([0, 1], [0, 1], color=COLORS["posthoc"], linestyle="--", linewidth=0.8)
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 - Specificity", ylabel="Sensitivity")
    axis.legend(frameon=False, loc="lower right", fontsize=6.2, handlelength=2.4)
    style_axis(axis)
    figure.tight_layout()
    save_figure(figure, figure_root / "G5_F11_primary_ROC_review")
    return pd.DataFrame(source_rows)


def compact_sensitivity(root: Path, figure_root: Path) -> pd.DataFrame:
    metrics = pd.read_csv(
        root / "results" / "gate5_sensitivity" / "gate5_sensitivity_metrics_with_bootstrap_ci.tsv",
        sep="\t",
    )
    display_order = ["FULL", "NO_NY006", "LOCO_POOLED"]
    frame = metrics.loc[metrics.analysis_id.isin(display_order)].copy()
    frame["analysis_id"] = pd.Categorical(frame.analysis_id, display_order, ordered=True)
    frame = frame.sort_values(["analysis_id", "model"])
    label_map = {
        "FULL": "Primary repeated OOF (n=56)",
        "NO_NY006": "NY006 excluded (n=55)",
        "LOCO_POOLED": "Pooled leave-center-out (n=51)",
    }
    model_colors = {"PCA5+Ridge": COLORS["pca"], "Nested 113 selection": COLORS["nested"]}
    offsets = {"PCA5+Ridge": -0.12, "Nested 113 selection": 0.12}
    base_y = np.arange(len(display_order))[::-1]

    figure, axis = plt.subplots(figsize=(7.2, 2.55))
    for model in ["PCA5+Ridge", "Nested 113 selection"]:
        subset = frame.loc[frame.model.eq(model)].set_index("analysis_id").loc[display_order]
        y = base_y + offsets[model]
        axis.errorbar(
            subset.auc,
            y,
            xerr=np.vstack([subset.auc - subset.auc_ci_low, subset.auc_ci_high - subset.auc]),
            fmt="o",
            color=model_colors[model],
            ecolor=model_colors[model],
            capsize=2.5,
            markersize=4.5,
            linewidth=1.0,
            label=model,
        )
    axis.axvline(0.5, color=COLORS["posthoc"], linestyle="--", linewidth=0.8)
    axis.set_yticks(base_y, [label_map[value] for value in display_order])
    axis.set_xlim(0.35, 1.0)
    axis.set_xlabel("AUROC (stratified patient-bootstrap 95% CI)")
    axis.set_ylabel("")
    axis.grid(axis="x", color=COLORS["grid"], linewidth=0.5)
    axis.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        fontsize=7,
        handlelength=2.2,
        columnspacing=1.4,
    )
    style_axis(axis)
    figure.tight_layout()
    save_figure(figure, figure_root / "G5_F12_compact_sensitivity_forest")
    frame["analysis_label_compact"] = frame.analysis_id.astype(str).map(label_map)
    return frame


def main() -> None:
    root = PROJECT_ROOT
    figure_root = root / "figures" / "gate5"
    output_root = root / "results" / "gate5_review"
    figure_root.mkdir(parents=True, exist_ok=True)
    output_root.mkdir(parents=True, exist_ok=True)
    performance = pd.read_csv(
        root / "results" / "gate5_full_benchmark" / "gate5_113_workflow_performance_with_ci.tsv",
        sep="\t",
    )

    rank_source = compact_rank_plot(performance, figure_root)
    roc_source = reviewed_roc(root, performance, figure_root)
    sensitivity_source = compact_sensitivity(root, figure_root)
    rank_source.to_csv(output_root / "G5_F10_source.tsv", sep="\t", index=False)
    roc_source.to_csv(output_root / "G5_F11_source.tsv", sep="\t", index=False)
    sensitivity_source.to_csv(output_root / "G5_F12_source.tsv", sep="\t", index=False)

    manifest = pd.DataFrame(
        [
            {
                "figure_id": "G5_F10",
                "source_table": "results/gate5_review/G5_F10_source.tsv",
                "published_visual_prototype": "Xu et al. 2026 Fig.5A compact 113-workflow performance overview; Gate 5 sorted-dot grammar",
                "palette_rule": "Gate 5 neutral gray roles only; no winner color",
                "review_action": "Main-text compact replacement for G5_F01/G5_F02; all 113 estimates retained",
            },
            {
                "figure_id": "G5_F11",
                "source_table": "results/gate5_review/G5_F11_source.tsv",
                "published_visual_prototype": "Published standard ROC convention used in original G5_F04",
                "palette_rule": "Nested #B2182B; PCA #2166AC; post-hoc #737373 thin dashed",
                "review_action": "Post-hoc glmBoost visually subordinated and explicitly labeled",
            },
            {
                "figure_id": "G5_F12",
                "source_table": "results/gate5_review/G5_F12_source.tsv",
                "published_visual_prototype": "Published forest-plot convention used in original G5_F09",
                "palette_rule": "Nested #B2182B; PCA #2166AC; neutral reference #737373",
                "review_action": "Main retains primary, NY006-excluded and pooled LOCO rows; center-specific rows remain supplementary",
            },
        ]
    )
    manifest.to_csv(output_root / "gate5_review_figure_provenance_manifest.tsv", sep="\t", index=False)
    print(manifest.to_string(index=False))


if __name__ == "__main__":
    main()
