#!/usr/bin/env python3
"""Render all non-P0 main panels at the exact JBO assembly dimensions.

Every function consumes a frozen source table (or the frozen annotated atlas)
and retains the registered published plot grammar and palette roles.
"""

from __future__ import annotations

import os
from pathlib import Path

ROOT_HINT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT_HINT / "environment" / "matplotlib-cache"))

import h5py
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.patches import Polygon, Rectangle
import numpy as np
import pandas as pd

from render_jbo_priority_panels import ROOT, configure, page, save, clean_axes, au_palette


TAB10 = [mpl.colors.to_hex(plt.get_cmap("tab10")(i)) for i in range(10)]


def _decode(values: np.ndarray) -> np.ndarray:
    return np.asarray([x.decode() if isinstance(x, (bytes, np.bytes_)) else str(x) for x in values])


def h5ad_categorical(group: h5py.Group) -> tuple[np.ndarray, list[str]]:
    categories = _decode(group["categories"][...]).tolist()
    codes = group["codes"][...]
    values = np.asarray([categories[int(x)] if int(x) >= 0 else "NA" for x in codes])
    return values, categories


def figure1ab() -> None:
    path = ROOT / "data/processed/GSE184118/GSE184118_gate2_malignancy_annotated.h5ad"
    with h5py.File(path, "r") as handle:
        umap = handle["obsm/X_umap"][...]
        broad, broad_order = h5ad_categorical(handle["obs/cell_type_broad"])
        malignant, malignant_order = h5ad_categorical(handle["obs/malignancy_consensus"])
    for panel, values, order, title in [
        ("A", broad, broad_order, "Broad cell type"),
        ("B", malignant, malignant_order, "Lineage + CNV consensus"),
    ]:
        fig, ax = page(86, 58)
        for index, label in enumerate(order):
            mask = values == label
            ax.scatter(umap[mask, 0], umap[mask, 1], s=0.30, color=TAB10[index % 10],
                       linewidths=0, rasterized=True, label=label)
        ax.set_title(title, fontweight="bold", pad=2)
        ax.set_axis_off()
        ax.legend(frameon=False, loc="lower right", fontsize=6.5, markerscale=8,
                  labelspacing=0.22, handletextpad=0.25, borderaxespad=0.2)
        fig.subplots_adjust(left=0.01, right=0.99, top=0.90, bottom=0.01)
        save(fig, 1, panel)


def figure1d() -> None:
    frame = pd.read_csv(ROOT / "results/gate7/gate7_cellular_localization_scores.tsv.gz", sep="\t")
    score = frame.gate7_localization_score.to_numpy(float)
    lim = float(np.nanquantile(np.abs(score), 0.98))
    order = np.argsort(score)
    fig, ax = page(74, 70)
    scatter = ax.scatter(frame.umap_1.to_numpy()[order], frame.umap_2.to_numpy()[order],
                         c=score[order], s=0.35, linewidths=0, cmap="coolwarm",
                         norm=TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim), rasterized=True)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_title("Frozen 30-gene localization score", loc="left", fontweight="bold", pad=2)
    cbar = fig.colorbar(scatter, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Within-patient centered score", fontsize=6.5)
    cbar.ax.tick_params(labelsize=6.5, pad=1)
    fig.subplots_adjust(left=0.18, right=0.87, top=0.90, bottom=0.16)
    save(fig, 1, "D")


def figure1e() -> None:
    frame = pd.read_csv(ROOT / "results/gate7_review/G7_F03B_source.tsv", sep="\t")
    palette = {"low": "#4C78A8", "intermediate": "#F2CF5B", "high": "#D62728"}
    fig, ax = page(98, 70)
    for row in frame.itertuples(index=False):
        ax.scatter(row.x_position, row.score, s=28, color=palette[row.grade],
                   edgecolor="black", linewidth=0.4, zorder=3)
        ax.annotate(row.patient_id, (row.x_position, row.score), xytext=(4, 0),
                    textcoords="offset points", fontsize=6.5, va="center")
    ax.axhline(0, color="#737373", linewidth=0.65, linestyle="--")
    ax.text(0.02, 0.98, "Low vs high exact two-sided P=0.10", transform=ax.transAxes,
            ha="left", va="top", fontsize=6.5, color="#4D4D4D")
    ax.set_xticks(range(3), ["Low\n(n=3)", "Intermediate\n(n=1)", "High\n(n=2)"])
    ax.set_xlim(-0.35, 2.45)
    margin = (frame.score.max() - frame.score.min()) * 0.18
    ax.set_ylim(frame.score.min() - margin, frame.score.max() + margin)
    ax.set_xlabel("Source histologic-grade label")
    ax.set_ylabel("Frozen-weight malignant pseudobulk score")
    clean_axes(ax)
    fig.subplots_adjust(left=0.20, right=0.95, top=0.93, bottom=0.21)
    save(fig, 1, "E")


def figure2a() -> None:
    frame = pd.read_csv(ROOT / "results/gate5_review/G5_F10_source.tsv", sep="\t").sort_values("rank")
    fig, ax = page(175, 47)
    ax.plot(frame["rank"], frame.auc, color="#BDBDBD", linewidth=0.65)
    mask = frame.display_group.eq("post-hoc reference")
    ax.scatter(frame.loc[~mask, "rank"], frame.loc[~mask, "auc"], color="#4D4D4D", s=7, linewidth=0)
    top = frame.loc[mask].iloc[0]
    ax.scatter(top["rank"], top.auc, color="#737373", s=24, zorder=3)
    ax.annotate("glmBoost (post-hoc fixed benchmark)", (top["rank"], top.auc),
                xytext=(6, 10), textcoords="offset points", fontsize=6.5, color="#737373")
    ax.axhline(0.5, color="#737373", linestyle="--", linewidth=0.65)
    ax.set_xlim(0, 114)
    ax.set_ylim(0.45, min(1, float(frame.auc.max()) + 0.07))
    ax.set_xticks([1, 20, 40, 60, 80, 100, 113])
    ax.set_xlabel("Fixed-workflow rank (all 113 shown)")
    ax.set_ylabel("Patient-averaged repeated-OOF AUROC")
    ax.grid(axis="y", color="#E5E5E5", linewidth=0.45)
    clean_axes(ax)
    fig.subplots_adjust(left=0.10, right=0.985, top=0.94, bottom=0.23)
    save(fig, 2, "A")


def figure2c() -> None:
    progress = pd.read_csv(ROOT / "results/gate5_permutations/gate5_permutation_progress.tsv", sep="\t")
    summary = pd.read_csv(ROOT / "results/gate5_permutations/gate5_permutation_null_summary.tsv", sep="\t").iloc[0]
    fig, ax = page(86, 68)
    ax.hist(progress.selected_process_auc, bins=20, color="#67A9CF", edgecolor="white", linewidth=0.45)
    ax.axvline(summary.observed_nested_selection_auc, color="#B2182B", linewidth=1.5,
               label=f"Observed {summary.observed_nested_selection_auc:.3f}")
    ax.axvline(summary.null_auc_q95, color="#595959", linestyle="--", linewidth=1.0,
               label=f"Null 95th {summary.null_auc_q95:.3f}")
    ax.set_xlabel("Nested 113-selection AUROC under permuted labels")
    ax.set_ylabel("Permutation count")
    ax.set_title("Complete nested label permutations (n=200)", loc="left", fontweight="bold", pad=2)
    ax.legend(frameon=False, loc="upper left", handlelength=1.8, labelspacing=0.3)
    clean_axes(ax)
    fig.subplots_adjust(left=0.19, right=0.97, top=0.89, bottom=0.21)
    save(fig, 2, "C")


def figure2d() -> None:
    frame = pd.read_csv(ROOT / "results/gate5_review/G5_F12_source.tsv", sep="\t")
    order = ["FULL", "NO_NY006", "LOCO_POOLED"]
    labels = {x: frame.loc[frame.analysis_id.eq(x), "analysis_label_compact"].iloc[0] for x in order}
    colors = {"PCA5+Ridge": "#2166AC", "Nested 113 selection": "#B2182B"}
    offsets = {"PCA5+Ridge": -0.12, "Nested 113 selection": 0.12}
    ybase = np.arange(3)[::-1]
    fig, ax = page(175, 48)
    for model in colors:
        sub = frame.loc[frame.model.eq(model)].set_index("analysis_id").loc[order]
        y = ybase + offsets[model]
        ax.errorbar(sub.auc, y, xerr=np.vstack([sub.auc-sub.auc_ci_low, sub.auc_ci_high-sub.auc]),
                    fmt="o", color=colors[model], ecolor=colors[model], capsize=2,
                    markersize=4, linewidth=0.9, label=model)
    ax.axvline(0.5, color="#737373", linestyle="--", linewidth=0.65)
    ax.set_yticks(ybase, [labels[x] for x in order])
    ax.set_xlim(0.35, 1.0)
    ax.set_xlabel("AUROC (stratified patient-bootstrap 95% CI)")
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.45)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2,
              handlelength=1.8, columnspacing=1.0)
    clean_axes(ax)
    fig.subplots_adjust(left=0.26, right=0.985, top=0.80, bottom=0.24)
    save(fig, 2, "D")


def figure3a() -> None:
    frame = pd.read_csv(ROOT / "results/gate6/gate6_external_evaluated_predictions.tsv", sep="\t")
    metrics = pd.read_csv(ROOT / "results/gate6/gate6_external_metrics_with_bootstrap_ci.tsv", sep="\t")
    from sklearn.metrics import roc_curve
    fpr, tpr, _ = roc_curve(frame.outcome_G3, frame.calibrated_probability_G3)
    auc = metrics.loc[metrics.metric.eq("AUROC")].iloc[0]
    fig, ax = page(84, 66)
    ax.plot(fpr, tpr, color="#2166AC", linewidth=1.5,
            label=f"PCA5+Ridge  {auc.estimate:.3f}\n95% CI {auc.bootstrap_ci_low:.3f}–{auc.bootstrap_ci_high:.3f}")
    ax.plot([0, 1], [0, 1], color="#737373", linestyle="--", linewidth=0.65)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 − Specificity", ylabel="Sensitivity")
    ax.set_title("Locked external cohort ROC", loc="left", fontweight="bold", pad=2)
    ax.legend(frameon=False, loc="lower right", handlelength=1.8)
    clean_axes(ax)
    fig.subplots_adjust(left=0.18, right=0.97, top=0.90, bottom=0.18)
    save(fig, 3, "A")


def figure3c() -> None:
    frame = pd.read_csv(ROOT / "results/gate17_review/gate17_compact_forest_source.tsv", sep="\t")
    pal_df = pd.read_csv(ROOT / "config/gate17_published_palette.tsv", sep="\t")
    pal = dict(zip(pal_df.role, pal_df.hex))
    positions = {("core12_score", "E-MTAB-7264"): 5, ("core12_score", "GSE299759"): 4,
                 ("core12_score", "REML (HK)"): 3, ("P7_top30_score", "E-MTAB-7264"): 1.5,
                 ("P7_top30_score", "GSE299759"): 0.5, ("P7_top30_score", "REML (HK)"): -0.5}
    fig, ax = page(84, 57)
    ax.axvline(0, color=pal["null_line"], linestyle="--", linewidth=0.65)
    for row in frame.itertuples(index=False):
        y = positions[(row.feature, row.cohort)]
        if row.row_type == "study":
            ax.hlines(y, row.ci_low, row.ci_high, color=pal["study_ci"], linewidth=0.8)
            ax.scatter(row.hedges_g, y, marker="s", s=18 + 30 * row.weight,
                       color=pal["study_square"], zorder=3)
        else:
            ax.add_patch(Polygon([[row.ci_low, y], [row.hedges_g, y+0.14],
                                  [row.ci_high, y], [row.hedges_g, y-0.14]],
                                 closed=True, facecolor=pal["pooled_diamond"], edgecolor="none"))
    ax.set_yticks([5,4,3,1.5,0.5,-0.5], ["E-MTAB-7264","GSE299759","REML (HK)"]*2)
    ax.text(-5.1, 5.72, "Core12 score", fontsize=6.5, fontweight="bold")
    ax.text(-5.1, 2.22, "P7 top-30 score", fontsize=6.5, fontweight="bold")
    ax.axhline(2.25, color="#E6E6E6", linewidth=0.65)
    ax.set_xlim(-5.25, 7.0); ax.set_ylim(-1.05, 6.1)
    ax.set_xlabel("Hedges g (G3 minus G2), 95% CI")
    ax.set_title("Directional reproduction; HK intervals cross zero", loc="left", fontweight="bold", pad=2)
    ax.grid(axis="x", color="#E6E6E6", linewidth=0.45)
    clean_axes(ax)
    fig.subplots_adjust(left=0.25, right=0.97, top=0.88, bottom=0.20)
    save(fig, 3, "C")


def figure3e() -> None:
    frame = pd.read_csv(ROOT / "results/gate20/gate20_overlapfree_forest_source.tsv", sep="\t")
    order = ["Raw core12", "Original residual", "Residual: core12 removed from cycle sets",
             "Residual: 30 model genes removed from cycle sets"]
    colors = {"E-MTAB-7264": "#2C7FB8", "GSE299759": "#E31A1C"}
    offsets = {"E-MTAB-7264": -0.12, "GSE299759": 0.12}
    ybase = np.arange(4)[::-1]
    fig, ax = page(175, 61)
    for cohort in colors:
        sub = frame.loc[frame.cohort.eq(cohort)].set_index("label").loc[order]
        y = ybase + offsets[cohort]
        ax.errorbar(sub.standardized_beta, y,
                    xerr=np.vstack([sub.standardized_beta-sub.beta_boot_low,
                                    sub.beta_boot_high-sub.standardized_beta]),
                    fmt="o", color=colors[cohort], ecolor=colors[cohort], capsize=2,
                    markersize=4, linewidth=0.9, label=cohort)
    ax.axvline(0, color="#737373", linestyle="--", linewidth=0.65)
    ax.set_yticks(ybase, order)
    ax.set_xlabel("Standardized G3 coefficient (95% CI)")
    ax.set_title("Overlap-free cell-cycle residualization", loc="left", fontweight="bold", pad=2)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.45)
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2,
              columnspacing=1.0, handlelength=1.5)
    clean_axes(ax)
    fig.subplots_adjust(left=0.34, right=0.985, top=0.82, bottom=0.22)
    save(fig, 3, "E")


def figure4a() -> None:
    curve = pd.read_csv(ROOT / "results/gate15/gate15_km_curve_source.tsv", sep="\t")
    risk = pd.read_csv(ROOT / "results/gate15/gate15_km_risk_table.tsv", sep="\t")
    colors = {"Low": "#1F78B4", "High": "#E31A1C"}
    fig = plt.figure(figsize=(92/25.4, 80/25.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[4, 1.15], hspace=0.13)
    ax = fig.add_subplot(gs[0]); rt = fig.add_subplot(gs[1], sharex=ax)
    for group in ["Low", "High"]:
        sub = curve.loc[curve.score_group.eq(group)].sort_values("time")
        ax.step(sub.time, sub.survival, where="post", color=colors[group], linewidth=1.4, label=group)
        cens = sub.loc[sub.n_censor.gt(0)]
        ax.scatter(cens.time, cens.survival, marker="+", s=18, color=colors[group], linewidth=0.8)
        r = risk.loc[risk.score_group.eq(group)]
        yy = 0 if group == "Low" else 1
        for row in r.itertuples(index=False):
            rt.text(row.time, yy, str(row.n_risk), color=colors[group], ha="left" if row.time == 0 else "center",
                    va="center", fontsize=6.5)
    ax.set_xlim(0, 144); ax.set_ylim(0, 1.02); ax.set_xticks([0,24,48,72,96,120])
    ax.set_ylabel("Cumulative overall survival")
    ax.text(0.98, 0.08, "Log-rank P = 0.0247", transform=ax.transAxes, ha="right", fontsize=6.5)
    ax.legend(frameon=False, loc="upper right")
    clean_axes(ax); plt.setp(ax.get_xticklabels(), visible=False)
    rt.set_yticks([0,1], ["Low", "High"]); rt.set_ylim(-0.6,1.6)
    rt.set_xlabel("Time (months)")
    rt.text(0, 1.43, "Number at risk", ha="left", va="center", fontsize=6.5)
    rt.spines["top"].set_visible(False); rt.spines["right"].set_visible(False); rt.spines["left"].set_visible(False)
    rt.tick_params(axis="y", length=0, pad=2)
    for tick, color in zip(rt.get_yticklabels(), [colors["Low"], colors["High"]]): tick.set_color(color)
    fig.subplots_adjust(left=0.18, right=0.97, top=0.96, bottom=0.13)
    save(fig, 4, "A")


def figure4b() -> None:
    frame = pd.read_csv(ROOT / "results/gate15_review/G15_F02C_source.tsv", sep="\t").sort_values("display_order")
    y = np.arange(len(frame))[::-1]
    fig = plt.figure(figsize=(80/25.4, 80/25.4))
    ax = fig.add_axes([0.40, 0.16, 0.30, 0.68])
    table = fig.add_axes([0.72, 0.16, 0.27, 0.68], sharey=ax)
    table.set_axis_off()
    for i in range(len(frame)):
        if i % 2: ax.axhspan(y[i]-0.5, y[i]+0.5, color="#EDEDED", zorder=0)
    ax.axvline(1, color="#000000", linestyle="--", linewidth=0.7)
    for yi, row in zip(y, frame.itertuples(index=False)):
        color = "#E31A1C" if row.visual_role == "primary" else "#BEBEBE"
        ax.hlines(yi, row.ci_low, row.ci_high, color=color, linewidth=0.9)
        ax.scatter(row.hr, yi, marker="s", s=24, color=color, zorder=3)
        table.text(0.0, yi, f"HR {row.hr:.2f} [{row.ci_low:.2f}–{row.ci_high:.2f}]\nP={row.p:.3f}",
                   va="center", ha="left", fontsize=6.5,
                   color="#000000" if row.visual_role == "primary" else "#666666")
    ax.set_xscale("log"); ax.set_xlim(0.05, 20)
    ax.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])
    ax.set_yticks(y, frame.display_label)
    ax.set_xlabel("Hazard ratio (95% CI)")
    ax.set_title("Separate univariable Cox models\nn=49; 12 deaths", loc="left", fontweight="bold", pad=2)
    clean_axes(ax)
    save(fig, 4, "B")


def figure4c() -> None:
    frame = pd.read_csv(ROOT / "results/gate16_review/G16_F04_correlation_forest_source.tsv", sep="\t")
    plot = frame.iloc[::-1].reset_index(drop=True); y=np.arange(len(plot)); ok=plot.status.eq("EVALUABLE")
    fig, ax = page(110, 62)
    ax.errorbar(plot.loc[ok,"rho"], y[ok], xerr=np.vstack([plot.loc[ok,"rho"]-plot.loc[ok,"ci_low"],
                 plot.loc[ok,"ci_high"]-plot.loc[ok,"rho"]]), fmt="o", color="#1F78B4",
                 ecolor="#1F78B4", markersize=3.5, linewidth=0.8, capsize=1.8)
    ax.scatter(np.zeros((~ok).sum()), y[~ok], marker="x", color="#C8C7C7", s=20)
    ax.axvline(0, color="#231F20", linestyle="--", linewidth=0.7)
    ax.set_yticks(y, plot.gene); ax.set_xlim(-0.55,0.55)
    ax.set_xlabel("Spearman rho (patient-bootstrap 95% CI)")
    for i,row in plot.iterrows():
        label=f"BH q={row.bh_q:.2f}" if row.status=="EVALUABLE" else "NE: no promoter probe"
        ax.text(1.02,i,label,transform=ax.get_yaxis_transform(),va="center",fontsize=6.5)
    ax.set_title("11/12 evaluable; 0/11 passed BH q<0.05", loc="left", fontweight="bold", pad=2)
    ax.grid(axis="x", color="#E5E5E5", linewidth=0.45); clean_axes(ax)
    fig.subplots_adjust(left=0.15,right=0.78,top=0.88,bottom=0.20)
    save(fig,4,"C")


def figure4d() -> None:
    frame=pd.read_csv(ROOT/"results/gate16/gate16_idh_boxplot_source.tsv",sep="\t")
    colors={"wt":"#EB6F68","mut":"#00B2B6"}; rng=np.random.default_rng(160019)
    fig,ax=page(62,62)
    for i,group in enumerate(["wt","mut"]):
        vals=frame.loc[frame.IDH.eq(group),"global_island_beta"].to_numpy()
        q1,med,q3=np.quantile(vals,[.25,.5,.75]); iqr=q3-q1
        lo=vals[vals>=q1-1.5*iqr].min(); hi=vals[vals<=q3+1.5*iqr].max()
        ax.add_patch(Rectangle((i-.24,q1),.48,q3-q1,facecolor=colors[group],edgecolor="#36383A",linewidth=.7))
        ax.plot([i-.24,i+.24],[med,med],color="#36383A",linewidth=.9)
        ax.plot([i,i],[lo,q1],color="#36383A",linewidth=.65);ax.plot([i,i],[q3,hi],color="#36383A",linewidth=.65)
        ax.scatter(i+rng.uniform(-.10,.10,len(vals)),vals,s=10,color=colors[group],edgecolor="#36383A",linewidth=.25)
    ax.set_xticks([0,1],["wt","mut"]);ax.set_ylabel("Median CpG-island beta")
    ax.set_title("IDH-associated CpG-island\nhypermethylation\nchip-adjusted P<0.001",loc="left",fontweight="bold",pad=2)
    clean_axes(ax);fig.subplots_adjust(left=.27,right=.96,top=.82,bottom=.17);save(fig,4,"D")


def figure6a() -> None:
    source=pd.read_csv(ROOT/"results/figure6_review/G11_F01C_source.tsv",sep="\t")
    cases=["NMS22-289343","NMS23-471","S08-25548","S10-479"];regions=["tumor","peritumor"]
    genes=source.gene.drop_duplicates().tolist(); idx=pd.MultiIndex.from_product([cases,regions],names=["case_id","region"])
    matrix=source.pivot(index=["case_id","region"],columns="gene",values="gene_wise_z").reindex(index=idx,columns=genes)
    cmap=LinearSegmentedColormap.from_list("au_heat",["#2C7FB8","#F7F7F7","#D6604D"])
    fig,ax=page(108,66);im=ax.imshow(matrix.to_numpy(),aspect="auto",cmap=cmap,vmin=-2,vmax=2)
    ax.set_xticks(np.arange(len(genes)),genes,rotation=90);ax.set_yticks(np.arange(len(matrix)),[f"{a} | {'T' if b == 'tumor' else 'P'}" for a,b in matrix.index])
    ax.set_xlabel("Locked observable genes and positive controls");ax.set_ylabel("Case | author region")
    ax.set_title("4 cases; 4/12 core genes measurable",loc="left",fontweight="bold",pad=2)
    cb=fig.colorbar(im,ax=ax,fraction=.025,pad=.012);cb.set_label("Gene-wise z score",fontsize=6.5);cb.ax.tick_params(labelsize=6.5,pad=1)
    fig.subplots_adjust(left=.26,right=.94,top=.88,bottom=.30);save(fig,6,"A")


def figure6b() -> None:
    frame=pd.read_csv(ROOT/"results/gate11/gate11_case_partial_score_figure_source.tsv",sep="\t").sort_values(["tumor_minus_peritumor","case_id"])
    fig,ax=page(64,66);ax.barh(frame.case_id,frame.tumor_minus_peritumor,color="#CC6C6C",edgecolor="black",linewidth=.5)
    ax.axvline(0,color="black",linewidth=.7);ax.set_xlabel("Tumor − peritumor partial-core score")
    ax.set_title("Patient-level partial-core effects",loc="left",fontweight="bold",pad=2);clean_axes(ax)
    fig.subplots_adjust(left=.34,right=.97,top=.90,bottom=.19);save(fig,6,"B")


def figure6d() -> None:
    frame=pd.read_csv(ROOT/"results/figure6_review/G19_F03B_source.tsv",sep="\t")
    xlevels=list(dict.fromkeys(frame.contrast.tolist())); ylevels=frame.interaction.tolist()[::-1]
    x=[xlevels.index(v) for v in frame.contrast];y=[ylevels.index(v) for v in frame.interaction]
    norm=mpl.colors.TwoSlopeNorm(vcenter=0,vmin=min(-1e-6,frame.median_delta_strength.min()),vmax=max(1e-6,frame.median_delta_strength.max()))
    cmap=LinearSegmentedColormap.from_list("liana",["#3B4CC0","#FFFFFF","#B40426"])
    fig,ax=page(94,72);sc=ax.scatter(x,y,s=16+14*frame.n_evaluable_patients,c=frame.median_delta_strength,cmap=cmap,norm=norm,edgecolor="black",linewidth=.3)
    ax.set_xticks(range(len(xlevels)),xlevels,rotation=35,ha="right");ax.set_yticks(range(len(ylevels)),ylevels)
    ax.set_title("Top 15 recurrent LIANA contrasts",loc="left",fontweight="bold",pad=2)
    cb=fig.colorbar(sc,ax=ax,fraction=.035,pad=.02);cb.set_label("Median high-minus-low strength",fontsize=6.5);cb.ax.tick_params(labelsize=6.5,pad=1)
    clean_axes(ax);fig.subplots_adjust(left=.36,right=.88,top=.90,bottom=.30);save(fig,6,"D")


def xu_palette() -> dict[str,str]:
    x=pd.read_csv(ROOT/"config/gate14_published_palette.tsv",sep="\t");return dict(zip(x.palette_id,x.hex))


def figure7a(pal:dict[str,str]) -> None:
    f=pd.read_csv(ROOT/"results/figure7_review/figure7A_cal78_dependency_source.tsv",sep="\t");y=np.arange(len(f))
    fig,ax=page(75,70);ax.barh(y,f.gene_effect,color=pal["AU2026_bar"],edgecolor="black",linewidth=.4)
    ax.axvline(0,color="black",linewidth=.7);ax.axvline(-.5,color="black",linestyle="--",linewidth=.65);ax.axvline(-1,color="black",linestyle=":",linewidth=.7)
    px=.17;ax.scatter(np.full(len(f),px),y,s=8+24*f.dependency_probability,color="black")
    ax.set_yticks(y,[f"{g} ({'core12' if s=='core12' else 'regulator'})" for g,s in zip(f.gene,f.gene_set)]);ax.invert_yaxis()
    ax.set_xlim(min(-3.35,f.gene_effect.min()-.15),.43);ax.set_xlabel("Chronos gene effect\n(more negative = greater dependency)")
    ax.set_title("CAL-78 only (DDCHS)\n7/12 core genes robust",loc="left",fontweight="bold",pad=2)
    ax.text(px,-.42,"Dep.\nprob.",ha="center",va="bottom",fontsize=6.5)
    ax.grid(axis="x",color="#E6E6E6",linewidth=.45);clean_axes(ax);fig.subplots_adjust(left=.32,right=.97,top=.84,bottom=.18);save(fig,7,"A")


def figure7b(pal:dict[str,str]) -> None:
    f=pd.read_csv(ROOT/"results/figure7_review/figure7B_cross_platform_source.tsv",sep="\t");src=["GDSC1","GDSC2","PRISM"];drugs=f.sort_values("rank").drug.drop_duplicates().tolist()
    cmap=LinearSegmentedColormap.from_list("au_dot",[pal["AU2026_dot_low"],pal["AU2026_dot_mid"],pal["AU2026_dot_high"]])
    fig,ax=page(97,70)
    for r in f.itertuples(index=False):
        x=src.index(r.source);y=drugs.index(r.drug)
        if r.measurement_status=="MISSING":ax.scatter(x,y,marker="x",s=18,color=pal["AU2026_enrich_mid"],linewidth=1)
        else:ax.scatter(x,y,s=18+55*r.coverage_fraction,c=[r.median_auc_percentile],cmap=cmap,vmin=0,vmax=1,edgecolor="black",linewidth=.3)
    ax.set_xticks(range(3),src);ax.set_yticks(range(len(drugs)),[d if any(c.isdigit() for c in d) else d.title() for d in drugs]);ax.invert_yaxis()
    ax.set_title("Cross-platform pharmacogenomics\nTier 1=0; Tier 2=0",loc="left",fontweight="bold",pad=2)
    ax.text(.98,.02,"× = not measured",transform=ax.transAxes,fontsize=6.5,ha="right",va="bottom")
    cb=fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(0,1),cmap=cmap),ax=ax,fraction=.035,pad=.02);cb.set_label("Median AUC percentile\n(lower = greater sensitivity)",fontsize=6.5);cb.ax.tick_params(labelsize=6.5,pad=1)
    clean_axes(ax);fig.subplots_adjust(left=.34,right=.88,top=.82,bottom=.13);save(fig,7,"B")


def figure7c(pal:dict[str,str]) -> None:
    f=pd.read_csv(ROOT/"results/figure7_review/figure7C_reversal_source.tsv",sep="\t");order=f.contrast_id.drop_duplicates().tolist();arms=["G3_up","G3_down"]
    cmap=LinearSegmentedColormap.from_list("au_dot",[pal["AU2026_dot_low"],pal["AU2026_dot_mid"],pal["AU2026_dot_high"]]);lim=max(2.1,float(np.nanmax(np.abs(f.NES))))
    fig,ax=page(75,64)
    for r in f.itertuples(index=False):
        x=arms.index(r.pathway);y=order.index(r.contrast_id)
        if r.status=="NE":ax.text(x,y,"NE",ha="center",va="center",fontsize=6.5,color=pal["AU2026_enrich_mid"],fontweight="bold")
        else:ax.scatter(x,y,s=18+22*min(-np.log10(max(r.global_BH,1e-300)),6),c=[r.NES],cmap=cmap,vmin=-lim,vmax=lim,edgecolor="black",linewidth=.3)
    ax.set_xticks([0,1],["G3-up","G3-down"]);ax.set_yticks(range(len(order)),[x.replace("_"," ") for x in order]);ax.invert_yaxis()
    ax.set_title("Bidirectional reversal: 0/7 passed\nNE = not evaluable",loc="left",fontweight="bold",pad=2)
    cb=fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(-lim,lim),cmap=cmap),ax=ax,fraction=.045,pad=.02);cb.set_label("NES",fontsize=6.5);cb.ax.tick_params(labelsize=6.5,pad=1)
    clean_axes(ax);fig.subplots_adjust(left=.37,right=.86,top=.82,bottom=.18);save(fig,7,"C")


def figure7d(xu:dict[str,str]) -> None:
    f=pd.read_csv(ROOT/"results/figure7_review/figure7D_mr_forest_source.tsv",sep="\t");y=np.arange(len(f))
    fig,ax=page(97,64)
    for i in range(len(f)):
        if i%2:ax.axhspan(i-.5,i+.5,color=xu["XU2025_forest_band"])
    ax.axvline(0,color="black",linestyle="--",linewidth=.65)
    ax.errorbar(f.beta_wald,y,xerr=np.vstack([f.beta_wald-f.ci_beta_low,f.ci_beta_high-f.beta_wald]),fmt="s",markersize=3.3,color=xu["XU2025_forest_blue"],ecolor=xu["XU2025_forest_blue"],linewidth=.8)
    labels=[f"{g} [{v.replace('_TARGET','').replace('CORE12','core12')}]" for g,v in zip(f.gene_symbol,f.frozen_family)]
    ax.set_yticks(y,labels);ax.invert_yaxis();status_x=float(f.ci_beta_high.max())+.25;ax.set_xlim(float(f.ci_beta_low.min())-.2,status_x+1.0)
    for yi,s in zip(y,f.fdr_status):ax.text(status_x,yi,s,va="center",fontsize=6.5)
    ax.set_xlabel("Single-instrument cis-Wald beta (95% CI)");ax.set_title("MR screen: 0/13 passed FDR",loc="left",fontweight="bold",pad=2)
    ax.grid(axis="x",color="#E6E6E6",linewidth=.45);clean_axes(ax);fig.subplots_adjust(left=.31,right=.96,top=.90,bottom=.18);save(fig,7,"D")


def figure7e(xu:dict[str,str]) -> None:
    f=pd.read_csv(ROOT/"results/figure7_review/figure7E_coloc_pph4_source.tsv",sep="\t");y=np.arange(len(f))
    fig,ax=page(175,63)
    for i in range(len(f)):
        if i%2:ax.axhspan(i-.5,i+.5,color=xu["XU2025_forest_band"])
    ax.scatter(f["PP.H4"],y,s=18,color=xu["XU2025_forest_blue"],edgecolor="black",linewidth=.25)
    ax.axvline(.70,color="black",linestyle="--",linewidth=.7);ax.set_yticks(y,f.display);ax.invert_yaxis();ax.set_xlim(0,.73);ax.set_xticks(np.arange(0,.71,.1))
    ax.set_xlabel("Posterior probability of a shared causal variant (PP.H4)");ax.set_title("Colocalization: 0/20 passed the frozen rule",loc="left",fontweight="bold",pad=2)
    ax.text(.70,-.7,"Frozen threshold 0.70",ha="right",fontsize=6.5);m=f.iloc[0];ax.annotate(f"maximum={m['PP.H4']:.3f}",xy=(m["PP.H4"],0),xytext=(.15,0),fontsize=6.5,arrowprops={"arrowstyle":"-","linewidth":.5})
    ax.grid(axis="x",color="#E6E6E6",linewidth=.45);clean_axes(ax);fig.subplots_adjust(left=.27,right=.98,top=.89,bottom=.20);save(fig,7,"E")


def main() -> None:
    configure(); figure1ab(); figure1d(); figure1e(); figure2a(); figure2c(); figure2d()
    figure3a(); figure3c(); figure3e(); figure4a(); figure4b(); figure4c(); figure4d()
    figure6a(); figure6b(); figure6d(); au=au_palette(); xu=xu_palette()
    figure7a(au);figure7b(au);figure7c(au);figure7d(xu);figure7e(xu)
    print("Rendered 22 remaining final-size panels")


if __name__ == "__main__":
    main()
