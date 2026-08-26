#!/usr/bin/env python3
"""Generate only the conventional Gate 5 figure types frozen in the contract."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

_PROJECT_ROOT = Path(__file__).resolve().parents[1]
_MPL_CACHE = _PROJECT_ROOT / "environment" / "matplotlib-cache"
_MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_MPL_CACHE))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.calibration import calibration_curve
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve


PALETTE = {
    "Nested 113 selection": "#B2182B",
    "PCA5 + Ridge": "#2166AC",
    "glmBoost (post-hoc fixed)": "#4D9221",
}


def save_figure(figure: plt.Figure, output_base: Path) -> None:
    figure.savefig(output_base.with_suffix(".pdf"), bbox_inches="tight")
    figure.savefig(output_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.project_root.resolve()
    results = root / "results" / "gate5_full_benchmark"
    figure_root = root / "figures" / "gate5"
    figure_root.mkdir(parents=True, exist_ok=True)
    registry = pd.read_csv(root / "config" / "gate5_113_workflow_registry.tsv", sep="\t")
    performance = pd.read_csv(results / "gate5_113_workflow_performance_with_ci.tsv", sep="\t").sort_values("rank")
    predictions = pd.read_csv(results / "gate5_113_outer_predictions.tsv.gz", sep="\t")
    fold_summary = pd.read_csv(results / "gate5_113_outer_fold_summary.tsv.gz", sep="\t")
    selected = pd.read_csv(results / "gate5_selected_process_patient_predictions.tsv", sep="\t")
    baseline = pd.read_csv(results / "gate5_baseline_patient_mean_predictions.tsv", sep="\t")
    patient = pd.read_csv(results / "gate5_113_patient_mean_predictions.tsv.gz", sep="\t")
    top_features = pd.read_csv(results / "gate5_top_fixed_workflow_feature_frequency.tsv", sep="\t")

    label_map = registry.set_index("workflow_id").reference_equivalent_label.to_dict()
    predictions["outer_repeat"] = predictions.outer_split_id.str.extract(r"R(\d+)_", expand=False).astype(int)
    repeat_rows = []
    for (workflow_id, repeat), group in predictions.groupby(["workflow_id", "outer_repeat"]):
        if group.sample_id.nunique() == 56 and len(group) == 56:
            repeat_auc = roc_auc_score(group.outcome_G3, group.calibrated_probability_G3)
        else:
            repeat_auc = np.nan
        repeat_rows.append({"workflow_id": workflow_id, "outer_repeat": repeat, "repeat_auc": repeat_auc})
    repeat_long = pd.DataFrame(repeat_rows)
    repeat_matrix = repeat_long.pivot(index="workflow_id", columns="outer_repeat", values="repeat_auc")
    repeat_matrix = repeat_matrix.reindex(index=performance.workflow_id, columns=range(1, 21))
    repeat_matrix.columns = [f"R{value:02d}" for value in repeat_matrix.columns]
    repeat_matrix.insert(0, "reference_equivalent_label", [label_map[value] for value in repeat_matrix.index])
    repeat_matrix.to_csv(results / "gate5_113_repeat_auc_matrix.tsv", sep="\t", index=True)

    sns.set_theme(style="white", context="paper")
    heat_values = repeat_matrix.drop(columns="reference_equivalent_label")
    figure, axis = plt.subplots(figsize=(8.2, 22))
    cmap = sns.color_palette("RdYlBu_r", as_cmap=True)
    cmap.set_bad("#D9D9D9")
    sns.heatmap(
        heat_values,
        ax=axis,
        cmap=cmap,
        vmin=0,
        vmax=1,
        center=0.5,
        yticklabels=repeat_matrix.reference_equivalent_label,
        xticklabels=True,
        cbar_kws={"label": "Repeated-OOF AUROC"},
    )
    axis.set_xlabel("Outer repeat")
    axis.set_ylabel("Pre-registered workflow (ranked by patient-level AUROC)")
    axis.tick_params(axis="y", labelsize=4)
    axis.tick_params(axis="x", labelsize=7, rotation=0)
    save_figure(figure, figure_root / "G5_F01_113_workflow_repeat_auc_heatmap")

    plot_frame = performance.sort_values("rank", ascending=False).copy()
    y_position = np.arange(len(plot_frame))
    figure, axis = plt.subplots(figsize=(8.2, 22))
    errors = np.vstack(
        [
            plot_frame.auc - plot_frame.auc_ci_low,
            plot_frame.auc_ci_high - plot_frame.auc,
        ]
    )
    colors = np.where(plot_frame.successful_outer_folds < 100, "#B2182B", "#4D4D4D")
    axis.errorbar(
        plot_frame.auc,
        y_position,
        xerr=errors,
        fmt="none",
        ecolor="#BDBDBD",
        elinewidth=0.7,
        capsize=1.5,
    )
    axis.scatter(plot_frame.auc, y_position, c=colors, s=14, zorder=3)
    axis.axvline(0.5, color="#737373", linestyle="--", linewidth=0.8)
    axis.set_yticks(y_position)
    axis.set_yticklabels(plot_frame.reference_equivalent_label, fontsize=4)
    axis.set_xlim(0.3, 1.0)
    axis.set_xlabel("Patient-averaged repeated-OOF AUROC (95% bootstrap CI)")
    axis.set_ylabel("Workflow")
    axis.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    save_figure(figure, figure_root / "G5_F02_113_workflow_auc_dotplot")

    feature_frame = performance.sort_values("rank", ascending=False)
    figure, axis = plt.subplots(figsize=(7.2, 22))
    axis.barh(
        np.arange(len(feature_frame)),
        feature_frame.mean_final_feature_count,
        color="#6BAED6",
        edgecolor="none",
    )
    axis.set_yticks(np.arange(len(feature_frame)))
    axis.set_yticklabels(feature_frame.reference_equivalent_label, fontsize=4)
    axis.set_xlabel("Mean final selected-gene count across successful outer folds")
    axis.set_ylabel("Workflow (same AUROC order as G5_F01/F02)")
    axis.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    save_figure(figure, figure_root / "G5_F03_113_workflow_feature_count_barplot")

    selected_curve = selected[["sample_id", "outcome_G3", "mean_probability_G3"]].copy()
    pca_curve = baseline.loc[baseline.baseline == "PCA5_Ridge", ["sample_id", "outcome_G3", "mean_probability_G3"]].copy()
    top_id = performance.iloc[0].workflow_id
    top_curve = patient.loc[patient.workflow_id == top_id, ["sample_id", "outcome_G3", "mean_probability_G3"]].copy()
    curve_data = {
        "Nested 113 selection": selected_curve,
        "PCA5 + Ridge": pca_curve,
        "glmBoost (post-hoc fixed)": top_curve,
    }
    figure, axis = plt.subplots(figsize=(5.2, 5.2))
    for label, frame in curve_data.items():
        fpr, tpr, _ = roc_curve(frame.outcome_G3, frame.mean_probability_G3)
        value = roc_auc_score(frame.outcome_G3, frame.mean_probability_G3)
        axis.plot(fpr, tpr, color=PALETTE[label], linewidth=1.8, label=f"{label} (AUC={value:.3f})")
    axis.plot([0, 1], [0, 1], color="#737373", linestyle="--", linewidth=0.8)
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 - Specificity", ylabel="Sensitivity")
    axis.legend(frameon=False, loc="lower right", fontsize=7)
    save_figure(figure, figure_root / "G5_F04_patient_mean_oof_roc")

    figure, axis = plt.subplots(figsize=(5.2, 5.2))
    prevalence = float(selected_curve.outcome_G3.mean())
    for label, frame in curve_data.items():
        precision, recall, _ = precision_recall_curve(frame.outcome_G3, frame.mean_probability_G3)
        value = average_precision_score(frame.outcome_G3, frame.mean_probability_G3)
        axis.plot(recall, precision, color=PALETTE[label], linewidth=1.8, label=f"{label} (AP={value:.3f})")
    axis.axhline(prevalence, color="#737373", linestyle="--", linewidth=0.8, label=f"Prevalence={prevalence:.3f}")
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="Recall", ylabel="Precision")
    axis.legend(frameon=False, loc="lower left", fontsize=7)
    save_figure(figure, figure_root / "G5_F05_patient_mean_oof_precision_recall")

    figure, axis = plt.subplots(figsize=(5.2, 5.2))
    for label, frame in curve_data.items():
        observed, predicted = calibration_curve(
            frame.outcome_G3,
            frame.mean_probability_G3,
            n_bins=5,
            strategy="quantile",
        )
        axis.plot(predicted, observed, marker="o", markersize=4, color=PALETTE[label], linewidth=1.5, label=label)
    axis.plot([0, 1], [0, 1], color="#737373", linestyle="--", linewidth=0.8)
    axis.set(xlim=(0, 1), ylim=(0, 1), xlabel="Mean predicted probability", ylabel="Observed G3 proportion")
    axis.legend(frameon=False, loc="upper left", fontsize=7)
    save_figure(figure, figure_root / "G5_F06_patient_mean_oof_calibration")

    feature_display = top_features.loc[top_features.selected_outer_folds >= 20].sort_values("selected_outer_folds")
    figure, axis = plt.subplots(figsize=(5.5, 3.5))
    axis.barh(feature_display.gene_symbol, feature_display.selected_outer_folds, color="#4D9221")
    axis.axvline(20, color="#737373", linestyle="--", linewidth=0.8)
    axis.set_xlim(0, 100)
    axis.set_xlabel("Outer folds selecting gene (of 100)")
    axis.set_ylabel("Gene in post-hoc top fixed glmBoost workflow")
    axis.grid(axis="x", color="#E5E5E5", linewidth=0.5)
    save_figure(figure, figure_root / "G5_F07_top_fixed_workflow_feature_frequency")

    figure_audit = pd.DataFrame(
        [
            ("G5_F01", "performance heatmap", "PASS", "113 workflows x 20 outer repeats"),
            ("G5_F02", "sorted dot plot", "PASS", "all 113 workflows with 2,000-bootstrap CI"),
            ("G5_F03", "feature-count bar plot", "PASS", "all 113 workflows in AUROC order"),
            ("G5_F04", "ROC curve", "PASS", "patient-mean repeated OOF predictions"),
            ("G5_F05", "precision-recall curve", "PASS", "patient-mean repeated OOF predictions"),
            ("G5_F06", "calibration plot", "PASS", "five quantile bins"),
            ("G5_F07", "feature-frequency bar plot", "PASS", "pre-registered >=20% display threshold"),
            ("G5_F08", "permutation null histogram", "PENDING", "requires locked 200-label permutation stage"),
            ("G5_F09", "sensitivity forest plot", "PENDING", "requires NY006 and center sensitivity stages"),
        ],
        columns=["figure_id", "standard_figure_type", "status", "content"],
    )
    figure_audit.to_csv(results / "gate5_standard_figure_audit.tsv", sep="\t", index=False)
    print(figure_audit.to_string(index=False))


if __name__ == "__main__":
    main()
