#!/usr/bin/env python3
"""Render Figure 3A/B from frozen Gate 6 predictions using published prototypes."""

from __future__ import annotations

import hashlib
import os
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from sklearn.metrics import roc_curve


PREDICTIONS = ROOT / "results/gate6/gate6_external_evaluated_predictions.tsv"
METRICS = ROOT / "results/gate6/gate6_external_metrics_with_bootstrap_ci.tsv"
CALIBRATION_BINS = ROOT / "results/gate6/gate6_external_calibration_bins.tsv"
CALIBRATION_STATS = ROOT / "results/gate6/gate6_external_calibration_statistics.tsv"
PALETTE = ROOT / "config/gate6_published_palette.tsv"
OUT = ROOT / "figures/gate6/published_template_wave2"
SOURCE_OUT = ROOT / "results/figure_template_audit/wave2_sources"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE_OUT.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_palette() -> dict[str, str]:
    frame = pd.read_csv(PALETTE, sep="\t")
    return frame.set_index("palette_id")["hex"].to_dict()


def save(fig: plt.Figure, stem: str) -> tuple[Path, Path]:
    pdf = OUT / f"{stem}.pdf"
    png = OUT / f"{stem}.png"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return pdf, png


def natural_cubic_basis(x: np.ndarray, knots: np.ndarray) -> np.ndarray:
    """Restricted cubic-spline basis with intercept; three knots give df=3."""
    x = np.asarray(x, dtype=float)
    knots = np.asarray(knots, dtype=float)
    if len(knots) < 3 or not np.all(np.diff(knots) > 0):
        raise ValueError("Natural cubic spline requires at least three distinct knots")

    def d(knot: float) -> np.ndarray:
        return (
            np.maximum(x - knot, 0.0) ** 3
            - np.maximum(x - knots[-1], 0.0) ** 3
        ) / (knots[-1] - knot)

    nonlinear = [d(knots[j]) - d(knots[-2]) for j in range(len(knots) - 2)]
    return np.column_stack([np.ones_like(x), x, *nonlinear])


def fit_binomial_irls(y: np.ndarray, design: np.ndarray) -> dict[str, object]:
    """Fit an unpenalized binomial GLM and return model-based covariance."""
    beta = np.zeros(design.shape[1], dtype=float)
    for _ in range(100):
        eta = design @ beta
        mu = np.clip(expit(eta), 1e-8, 1 - 1e-8)
        weights = np.clip(mu * (1 - mu), 1e-8, None)
        working = eta + (y - mu) / weights
        fisher = design.T @ (weights[:, None] * design)
        rhs = design.T @ (weights * working)
        beta_new = np.linalg.solve(fisher, rhs)
        if np.max(np.abs(beta_new - beta)) < 1e-10:
            beta = beta_new
            break
        beta = beta_new
    else:
        raise RuntimeError("Calibration spline IRLS did not converge")

    fitted = np.clip(expit(design @ beta), 1e-12, 1 - 1e-12)
    weights = np.clip(fitted * (1 - fitted), 1e-8, None)
    covariance = np.linalg.inv(design.T @ (weights[:, None] * design))
    log_likelihood = float(np.sum(y * np.log(fitted) + (1 - y) * np.log(1 - fitted)))
    deviance = float(-2 * log_likelihood)
    aic = float(2 * design.shape[1] - 2 * log_likelihood)
    return {"params": beta, "covariance": covariance, "deviance": deviance, "aic": aic}


def calibration_spline(y: np.ndarray, probability: np.ndarray) -> tuple[pd.DataFrame, dict[str, object]]:
    clipped = np.clip(probability, 1e-6, 1 - 1e-6)
    x = logit(clipped)
    knots = np.quantile(x, [0.10, 0.50, 0.90])
    design = natural_cubic_basis(x, knots)
    fit = fit_binomial_irls(y, design)

    grid_probability = np.linspace(float(probability.min()), float(probability.max()), 240)
    grid_x = logit(np.clip(grid_probability, 1e-6, 1 - 1e-6))
    grid_design = natural_cubic_basis(grid_x, knots)
    params = np.asarray(fit["params"], dtype=float)
    covariance = np.asarray(fit["covariance"], dtype=float)
    linear = grid_design @ params
    variance = np.einsum("ij,jk,ik->i", grid_design, covariance, grid_design)
    se = np.sqrt(np.clip(variance, 0, None))
    source = pd.DataFrame({
        "estimated_probability": grid_probability,
        "calibration_probability": expit(linear),
        "ci_low": expit(linear - 1.96 * se),
        "ci_high": expit(linear + 1.96 * se),
        "smoother": "binomial GLM with natural cubic spline of logit prediction; 3 knots/3 df; display only",
    })
    fit["knots_logit"] = knots
    return source, fit


def grouped_calibration(y: np.ndarray, probability: np.ndarray) -> pd.DataFrame:
    group = pd.qcut(probability, q=5, labels=False, duplicates="drop")
    rows = []
    for value in sorted(pd.unique(group)):
        use = np.asarray(group == value)
        events = int(y[use].sum())
        total = int(use.sum())
        proportion = events / total
        z = 1.959963984540054
        denominator = 1 + z**2 / total
        center = (proportion + z**2 / (2 * total)) / denominator
        half_width = z * np.sqrt(
            proportion * (1 - proportion) / total + z**2 / (4 * total**2)
        ) / denominator
        low, high = center - half_width, center + half_width
        rows.append({
            "group": int(value) + 1,
            "n": total,
            "events_G3": events,
            "mean_predicted_probability": float(probability[use].mean()),
            "observed_G3_proportion": float(events / total),
            "wilson_ci_low": float(low),
            "wilson_ci_high": float(high),
        })
    return pd.DataFrame(rows)


def bootstrap_roc_band(
    y: np.ndarray,
    probability: np.ndarray,
    iterations: int = 2000,
    seed: int = 20260822,
) -> pd.DataFrame:
    """Pointwise stratified-bootstrap ROC band for display on a fixed FPR grid."""
    rng = np.random.default_rng(seed)
    negative = np.flatnonzero(y == 0)
    positive = np.flatnonzero(y == 1)
    fpr_grid = np.linspace(0, 1, 201)
    curves = np.empty((iterations, len(fpr_grid)), dtype=float)
    for iteration in range(iterations):
        sampled = np.concatenate([
            rng.choice(negative, size=len(negative), replace=True),
            rng.choice(positive, size=len(positive), replace=True),
        ])
        fpr, tpr, _ = roc_curve(y[sampled], probability[sampled])
        curves[iteration] = np.interp(fpr_grid, fpr, tpr)
    return pd.DataFrame({
        "false_positive_rate": fpr_grid,
        "specificity": 1 - fpr_grid,
        "tpr_ci_low": np.quantile(curves, 0.025, axis=0),
        "tpr_ci_high": np.quantile(curves, 0.975, axis=0),
        "bootstrap_iterations": iterations,
        "bootstrap_seed": seed,
    })


def render_roc(y: np.ndarray, probability: np.ndarray, metrics: pd.DataFrame, colors: dict[str, str]) -> tuple[Path, Path]:
    auc = metrics.set_index("metric").loc["AUROC"]
    fpr, tpr, threshold = roc_curve(y, probability)
    band = bootstrap_roc_band(y, probability)
    pd.DataFrame({
        "false_positive_rate": fpr,
        "specificity": 1 - fpr,
        "true_positive_rate": tpr,
        "threshold": threshold,
    }).to_csv(
        SOURCE_OUT / "G6_F23_Campanella2025_Fig2b_ROC_source.tsv", sep="\t", index=False
    )
    band.to_csv(
        SOURCE_OUT / "G6_F23_Campanella2025_Fig2b_ROC_band.tsv", sep="\t", index=False
    )

    fig, ax = plt.subplots(figsize=(3.35, 3.05))
    ax.fill_between(
        band["specificity"], band["tpr_ci_low"], band["tpr_ci_high"],
        color=colors["NATMED2025_ROC_BAND"], alpha=0.52, linewidth=0,
    )
    ax.plot(
        1 - fpr, tpr,
        color=colors["NATMED2025_ROC_CURVE"], linewidth=1.65,
    )
    ax.plot(
        [1, 0], [0, 1],
        color=colors["NATMED2025_ROC_REFERENCE"], linestyle=(0, (4, 2)), linewidth=1.0,
    )
    ax.set_xlim(1.04, -0.04)
    ax.set_ylim(-0.04, 1.04)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Specificity")
    ax.set_ylabel("Sensitivity")
    ax.set_xticks(np.linspace(1, 0, 6))
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.grid(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for name in ["left", "bottom"]:
        ax.spines[name].set_linewidth(0.75)
        ax.spines[name].set_color("#333333")
    ax.text(
        0.96, 0.265, "External validation", transform=ax.transAxes,
        ha="right", va="bottom", fontsize=7.4,
    )
    ax.plot(
        [0.58, 0.67], [0.215, 0.215], transform=ax.transAxes,
        color=colors["NATMED2025_ROC_CURVE"], linewidth=1.65, clip_on=False,
    )
    ax.text(
        0.70, 0.215, f"AUC {auc.estimate:.3f}",
        transform=ax.transAxes, ha="left", va="center", fontsize=7.0,
    )
    ax.text(
        0.96, 0.165,
        f"95% CI {auc.bootstrap_ci_low:.3f}–{auc.bootstrap_ci_high:.3f}",
        transform=ax.transAxes, ha="right", va="center", fontsize=6.4,
    )
    ax.text(
        0.96, 0.115, r"$N$ = 47", transform=ax.transAxes,
        ha="right", va="center", fontsize=7.0,
    )
    fig.subplots_adjust(left=0.16, right=0.98, bottom=0.15, top=0.98)
    return save(fig, "G6_F23_external_ROC_Campanella2025_Fig2b")


def render_calibration(
    y: np.ndarray,
    probability: np.ndarray,
    colors: dict[str, str],
) -> tuple[Path, Path, pd.DataFrame, pd.DataFrame]:
    smooth, fit = calibration_spline(y, probability)
    groups = grouped_calibration(y, probability)

    frozen = pd.read_csv(CALIBRATION_BINS, sep="\t")
    if not np.allclose(
        groups[["mean_predicted_probability", "observed_G3_proportion"]].to_numpy(),
        frozen[["mean_predicted_probability", "observed_G3_proportion"]].to_numpy(),
        atol=1e-12,
    ):
        raise RuntimeError("Five-group calibration no longer matches the frozen Gate 6 bins")

    smooth.to_csv(SOURCE_OUT / "G6_F25_Riley2025_Fig5_spline_source.tsv", sep="\t", index=False)
    groups.to_csv(SOURCE_OUT / "G6_F25_Riley2025_Fig5_group_supplement.tsv", sep="\t", index=False)

    fig = plt.figure(figsize=(3.35, 3.25))
    gs = fig.add_gridspec(2, 1, height_ratios=[5.4, 0.72], hspace=0.025)
    ax = fig.add_subplot(gs[0, 0])
    hist = fig.add_subplot(gs[1, 0], sharex=ax)

    ax.fill_between(
        smooth["estimated_probability"], smooth["ci_low"], smooth["ci_high"],
        color=colors["RILEY2025_BAND"], alpha=1.0, linewidth=0,
    )
    ax.plot(
        smooth["estimated_probability"], smooth["calibration_probability"],
        color=colors["RILEY2025_CURVE"], linewidth=1.35,
    )
    ax.plot(
        [0, 1], [0, 1],
        color="#333333", linestyle="solid", linewidth=0.75,
    )
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal", adjustable="box")
    ax.set_ylabel("Observed probability")
    ax.set_xticks(np.linspace(0, 1, 6))
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.tick_params(labelbottom=False)
    ax.grid(axis="y", color="#B8B8B8", linewidth=0.55)
    ax.grid(axis="x", visible=False)
    for spine in ax.spines.values():
        spine.set_linewidth(0.65)
        spine.set_color("#A6A6A6")

    bins = np.linspace(0, 1, 21)
    g3_counts, edges = np.histogram(probability[y == 1], bins=bins)
    g2_counts, _ = np.histogram(probability[y == 0], bins=bins)
    centers = (edges[:-1] + edges[1:]) / 2
    width = np.diff(edges) * 0.88
    hist.bar(centers, g3_counts, width=width, color=colors["RILEY2025_EVENT"], linewidth=0)
    hist.bar(centers, -g2_counts, width=width, color=colors["RILEY2025_NONEVENT"], linewidth=0)
    hist.axhline(0, color="#A6A6A6", linewidth=0.55)
    limit = max(int(g3_counts.max()), int(g2_counts.max()), 1)
    hist.set_ylim(-limit * 1.18, limit * 1.18)
    hist.set_yticks([])
    hist.set_xlabel("Predicted probability")
    hist.set_xticks(np.linspace(0, 1, 6))
    for name in ["left", "right", "bottom"]:
        hist.spines[name].set_visible(False)
    hist.spines["top"].set_color("#A6A6A6")
    hist.spines["top"].set_linewidth(0.55)

    hist.text(0.985, 0.77, "G3", transform=hist.transAxes, ha="right", va="center",
              color="#6F5200", fontsize=6.5)
    hist.text(0.985, 0.23, "G2", transform=hist.transAxes, ha="right", va="center",
              color="#8C0A5E", fontsize=6.5)
    handles = [
        Line2D([0], [0], color=colors["RILEY2025_CURVE"], lw=1.35, label="Calibration curve"),
        Patch(facecolor=colors["RILEY2025_BAND"], edgecolor="none", label="95% CI"),
        Line2D([0], [0], color="#333333", lw=0.75, label="Ideal calibration"),
    ]
    ax.legend(
        handles=handles, frameon=False, loc="upper left", fontsize=6.5,
        handlelength=1.7, handletextpad=0.45, borderaxespad=0.65, labelspacing=0.32,
    )
    fig.subplots_adjust(left=0.18, right=0.98, bottom=0.14, top=0.98)

    fit_summary = pd.DataFrame([{
        "spline_df": 3,
        "n": len(y),
        "events_G3": int(y.sum()),
        "knots_logit": ";".join(f"{value:.12g}" for value in fit["knots_logit"]),
        "deviance": float(fit["deviance"]),
        "aic": float(fit["aic"]),
        "display_only_no_recalibration": True,
    }])
    fit_summary.to_csv(SOURCE_OUT / "G6_F25_Riley2025_Fig5_spline_fit_audit.tsv", sep="\t", index=False)
    pdf, png = save(fig, "G6_F25_external_calibration_Riley2025_Fig5")
    return pdf, png, smooth, groups


def main() -> None:
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 8.0,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.0,
        "axes.linewidth": 0.75,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })
    data = pd.read_csv(PREDICTIONS, sep="\t")
    metrics = pd.read_csv(METRICS, sep="\t")
    colors = load_palette()
    y = data["outcome_G3"].to_numpy(dtype=int)
    probability = data["calibrated_probability_G3"].to_numpy(dtype=float)

    roc_pdf, roc_png = render_roc(y, probability, metrics, colors)
    cal_pdf, cal_png, smooth, groups = render_calibration(y, probability, colors)

    manifest = pd.DataFrame([
        {
            "figure_id": "F3A_v2",
            "pdf": str(roc_pdf.relative_to(ROOT)),
            "png": str(roc_png.relative_to(ROOT)),
            "exact_prototype": "Campanella et al. 2025 Nature Medicine Figure 2b",
            "mapping": "single frozen external ROC; pointwise stratified-bootstrap band; in-panel AUC and N",
            "source_sha256": sha256(PREDICTIONS),
            "palette_sha256": sha256(PALETTE),
        },
        {
            "figure_id": "F3B_v3",
            "pdf": str(cal_pdf.relative_to(ROOT)),
            "png": str(cal_png.relative_to(ROOT)),
            "exact_prototype": "Riley et al. 2025 BMJ Figure 5",
            "mapping": "smoothed calibration curve and CI without grouped points; outcome-separated marginal histograms; frozen five-group values retained as supplement",
            "source_sha256": sha256(PREDICTIONS),
            "palette_sha256": sha256(PALETTE),
        },
    ])
    manifest.to_csv(ROOT / "results/figure_template_audit/wave2_gate6_manifest_v3.tsv", sep="\t", index=False)
    print(f"Wrote {roc_pdf}")
    print(f"Wrote {cal_pdf}")
    print(f"Calibration spline rows={len(smooth)}; groups={len(groups)}")


if __name__ == "__main__":
    main()
