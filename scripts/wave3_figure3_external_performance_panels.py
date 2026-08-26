#!/usr/bin/env python3
"""Compact external ROC, PR and decision-curve panels for expanded Figure 3.

Visual grammar and palette are reproduced from Bock et al., Nature
Communications 2024, Figure 2. All calculations use the 47 frozen Gate-6
external probabilities. Decision-curve analysis is explicitly post-external
and exploratory; it does not alter the locked model or threshold.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score, roc_curve


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "results/gate6/gate6_external_evaluated_predictions.tsv"
METRICS = ROOT / "results/gate6/gate6_external_metrics_with_bootstrap_ci.tsv"
PALETTE_FILE = ROOT / "config/bock2024_fig2_diagnostic_palette.tsv"
OUT = ROOT / "figures/jtm_main_figure3_wave3/top_panels"
SOURCE = ROOT / "results/figure_template_audit/wave3_sources"
MM = 1 / 25.4
SEED = 20260822
N_BOOT = 2000
LOCKED_THRESHOLD = 0.525304


def palette():
    x = pd.read_csv(PALETTE_FILE, sep="\t")
    return dict(zip(x.role, x.hex))


PAL = palette()
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 6.2,
    "axes.labelsize": 6.8,
    "xtick.labelsize": 6.0,
    "ytick.labelsize": 6.0,
    "axes.linewidth": 0.65,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": PAL["paper"],
    "savefig.facecolor": PAL["paper"],
})


def style_axis(ax):
    ax.set_facecolor(PAL["paper"])
    ax.grid(True, color=PAL["grid"], linewidth=0.55)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color(PAL["grid"])
        spine.set_linewidth(0.7)
    ax.tick_params(colors=PAL["ink"], width=0.6, length=2.2)
    ax.xaxis.label.set_color(PAL["ink"])
    ax.yaxis.label.set_color(PAL["ink"])


def deduplicate_xy(x, y):
    frame = pd.DataFrame({"x": x, "y": y}).groupby("x", as_index=False)["y"].max()
    return frame.x.to_numpy(), frame.y.to_numpy()


def net_benefit(y, p, thresholds):
    n = len(y)
    out = []
    for threshold in thresholds:
        positive = p >= threshold
        tp = np.sum(positive & (y == 1))
        fp = np.sum(positive & (y == 0))
        out.append(tp / n - fp / n * threshold / (1 - threshold))
    return np.asarray(out)


def bootstrap_curves(y, p):
    rng = np.random.default_rng(SEED)
    pos = np.flatnonzero(y == 1)
    neg = np.flatnonzero(y == 0)
    fpr_grid = np.linspace(0, 1, 201)
    recall_grid = np.linspace(0, 1, 201)
    thresholds = np.sort(np.unique(np.append(np.linspace(0.05, 0.65, 121), LOCKED_THRESHOLD)))
    roc_boot = np.empty((N_BOOT, len(fpr_grid)))
    pr_boot = np.empty((N_BOOT, len(recall_grid)))
    dca_boot = np.empty((N_BOOT, len(thresholds)))
    for i in range(N_BOOT):
        idx = np.concatenate([
            rng.choice(pos, size=len(pos), replace=True),
            rng.choice(neg, size=len(neg), replace=True),
        ])
        rng.shuffle(idx)
        yb, pb = y[idx], p[idx]
        fpr, tpr, _ = roc_curve(yb, pb)
        roc_boot[i] = np.interp(fpr_grid, fpr, tpr)
        precision, recall, _ = precision_recall_curve(yb, pb)
        recall, precision = deduplicate_xy(recall[::-1], precision[::-1])
        pr_boot[i] = np.interp(recall_grid, recall, precision)
        dca_boot[i] = net_benefit(yb, pb, thresholds)
    return {
        "fpr": fpr_grid,
        "roc_low": np.quantile(roc_boot, 0.025, axis=0),
        "roc_high": np.quantile(roc_boot, 0.975, axis=0),
        "recall": recall_grid,
        "pr_low": np.quantile(pr_boot, 0.025, axis=0),
        "pr_high": np.quantile(pr_boot, 0.975, axis=0),
        "threshold": thresholds,
        "dca_low": np.quantile(dca_boot, 0.025, axis=0),
        "dca_high": np.quantile(dca_boot, 0.975, axis=0),
    }


def new_square_axis():
    fig, ax = plt.subplots(figsize=(53 * MM, 53 * MM))
    fig.subplots_adjust(left=0.19, right=0.97, bottom=0.18, top=0.97)
    style_axis(ax)
    return fig, ax


def save(fig, stem):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{stem}.pdf")
    fig.savefig(OUT / f"{stem}.png", dpi=600)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    SOURCE.mkdir(parents=True, exist_ok=True)
    x = pd.read_csv(INPUT, sep="\t")
    y = x["outcome_G3"].to_numpy(dtype=int)
    p = x["calibrated_probability_G3"].to_numpy(dtype=float)
    n = len(y)
    prevalence = y.mean()
    auc = roc_auc_score(y, p)
    ap = average_precision_score(y, p)
    locked_threshold = LOCKED_THRESHOLD
    curves = bootstrap_curves(y, p)

    # A: ROC curve, following the upper-left Bock et al. Fig. 2 grammar.
    fpr, tpr, _ = roc_curve(y, p)
    fig, ax = new_square_axis()
    ax.fill_between(curves["fpr"], curves["roc_low"], curves["roc_high"],
                    color=PAL["model_band"], alpha=0.70, linewidth=0)
    ax.step(fpr, tpr, where="post", color=PAL["model"], linewidth=1.35)
    ax.plot([0, 1], [0, 1], color=PAL["treat_all"], linestyle="--", linewidth=0.8)
    ax.set(xlim=(0, 1), ylim=(0, 1.02), xlabel="1 − Specificity", ylabel="Sensitivity")
    ax.text(0.97, 0.05, f"AUROC {auc:.3f}\n95% CI 0.529–0.847\n$N$={n}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.0, color=PAL["ink"])
    save(fig, "Figure_3A_external_ROC_Bock2024_Fig2")

    # B: precision-recall curve, following the upper-right Bock panel.
    precision, recall, _ = precision_recall_curve(y, p)
    fig, ax = new_square_axis()
    ax.fill_between(curves["recall"], curves["pr_low"], curves["pr_high"],
                    color=PAL["model_band"], alpha=0.70, linewidth=0)
    ax.step(recall, precision, where="post", color=PAL["model"], linewidth=1.35)
    ax.axhline(prevalence, color=PAL["treat_all"], linestyle="--", linewidth=0.8)
    ax.set(xlim=(0, 1), ylim=(0, 1.02), xlabel="Recall", ylabel="Precision")
    ax.text(0.97, 0.95, f"AUPRC {ap:.3f}\nPrevalence {prevalence:.3f}\n$N$={n}",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.0, color=PAL["ink"])
    save(fig, "Figure_3B_external_PR_Bock2024_Fig2")

    # C: exploratory external decision curve, following Bock Fig. 2 row 2.
    thresholds = curves["threshold"]
    nb = net_benefit(y, p, thresholds)
    treat_all = prevalence - (1 - prevalence) * thresholds / (1 - thresholds)
    fig, ax = new_square_axis()
    ax.fill_between(thresholds, curves["dca_low"], curves["dca_high"],
                    color=PAL["model_band"], alpha=0.70, linewidth=0)
    ax.plot(thresholds, nb, color=PAL["model"], linewidth=1.35, label="Locked model")
    ax.plot(thresholds, treat_all, color=PAL["treat_all"], linestyle="--",
            linewidth=0.9, label="Treat all")
    ax.axhline(0, color=PAL["treat_none"], linewidth=0.9, label="Treat none")
    ax.axvline(locked_threshold, color=PAL["threshold"], linestyle=":", linewidth=0.9)
    ax.set(xlim=(0.05, 0.65), ylim=(-0.08, 0.42),
           xlabel="Threshold probability", ylabel="Net benefit")
    ax.text(locked_threshold - 0.012, 0.405, "0.525", ha="right", va="top",
            fontsize=6.0, color=PAL["threshold"])
    ax.legend(loc="lower left", frameon=False, fontsize=6.0, handlelength=1.5,
              borderpad=0.1, labelspacing=0.25)
    save(fig, "Figure_3C_external_DCA_Bock2024_Fig2")

    pd.DataFrame({
        "fpr": curves["fpr"], "roc_low": curves["roc_low"],
        "roc_high": curves["roc_high"], "recall": curves["recall"],
        "pr_low": curves["pr_low"], "pr_high": curves["pr_high"],
    }).to_csv(SOURCE / "Figure_3AB_external_curve_bands.tsv", sep="\t", index=False)
    pd.DataFrame({
        "threshold": thresholds, "model_net_benefit": nb,
        "model_low": curves["dca_low"], "model_high": curves["dca_high"],
        "treat_all": treat_all, "treat_none": 0.0,
    }).to_csv(SOURCE / "Figure_3C_external_DCA_source.tsv", sep="\t", index=False)
    pd.DataFrame([{
        "n": n, "events": int(y.sum()), "prevalence": prevalence,
        "auroc": auc, "auprc": ap, "frozen_threshold": locked_threshold,
        "bootstrap_iterations": N_BOOT, "seed": SEED,
        "analysis_role": "post_external_exploratory_display_only",
    }]).to_csv(SOURCE / "Figure_3ABC_external_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
