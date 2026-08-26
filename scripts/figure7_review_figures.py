#!/usr/bin/env python3
"""External-review revisions for the five main Figure 7 panels.

The script does not refit or reselect any analysis.  It only redraws frozen
Gate 12-14 outputs using registered published plot grammars and palettes.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
FIG12 = ROOT / "figures/gate12"
FIG13 = ROOT / "figures/gate13"
FIG14 = ROOT / "figures/gate14"
OUT = ROOT / "results/figure7_review"
for directory in (FIG12, FIG13, FIG14, OUT):
    directory.mkdir(parents=True, exist_ok=True)


def read_palette(path: Path) -> dict[str, str]:
    frame = pd.read_csv(path, sep="\t")
    return dict(zip(frame["palette_id"], frame["hex"]))


AU = read_palette(ROOT / "config/gate8_published_palette.tsv")
XU = read_palette(ROOT / "config/gate14_published_palette.tsv")

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.labelsize": 9,
        "axes.linewidth": 0.7,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
    }
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


manifest: list[dict[str, str | int]] = []


def save(fig: plt.Figure, directory: Path, stem: str, figure_id: str,
         prototype: str, palette: str, source_table: Path) -> None:
    pdf = directory / f"{stem}.pdf"
    png = directory / f"{stem}.png"
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, dpi=420, bbox_inches="tight")
    plt.close(fig)
    manifest.append(
        {
            "figure_id": figure_id,
            "stem": stem,
            "pdf": str(pdf.relative_to(ROOT)),
            "png": str(png.relative_to(ROOT)),
            "prototype": prototype,
            "palette": palette,
            "source_table": str(source_table.relative_to(ROOT)),
            "source_sha256": sha256(source_table),
        }
    )


def clean_axes(ax: plt.Axes, grid_axis: str | None = None) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color="#E6E6E6", linewidth=0.55, zorder=0)
    ax.tick_params(length=3, width=0.65)


def dependency_panel() -> None:
    source = ROOT / "results/gate12/gate12_cal78_fixed_gene_dependency.tsv"
    frame = pd.read_csv(source, sep="\t").sort_values(
        ["gene_effect", "gene"], ascending=[True, True]
    )
    frame.to_csv(OUT / "figure7A_cal78_dependency_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    y = np.arange(len(frame))
    ax.barh(
        y, frame["gene_effect"], color=AU["AU2026_bar"],
        edgecolor=AU["AU2026_text"], linewidth=0.45, zorder=2,
    )
    ax.axvline(0, color=AU["AU2026_text"], linewidth=0.8)
    ax.axvline(-0.5, color=AU["AU2026_text"], linestyle="--", linewidth=0.75)
    ax.axvline(-1.0, color=AU["AU2026_text"], linestyle=":", linewidth=0.8)

    # Small probability symbols are an annotation layer on the registered
    # Xu et al. horizontal bar grammar, not a second chart or new palette.
    probability_x = 0.17
    sizes = 13 + 42 * frame["dependency_probability"].to_numpy()
    ax.scatter(
        np.full(len(frame), probability_x), y, s=sizes,
        facecolor=AU["AU2026_text"], edgecolor=AU["AU2026_text"],
        linewidth=0.35, zorder=3,
    )
    ax.text(probability_x, -0.92, "Dep. prob.\n(dot area)", ha="center",
            va="bottom", fontsize=7)

    labels = [f"{g}  ({'core12' if s == 'core12' else 'regulator'})"
              for g, s in zip(frame["gene"], frame["gene_set"])]
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(min(-3.35, frame["gene_effect"].min() - 0.15), 0.43)
    ax.set_xlabel("Chronos gene effect (more negative = greater dependency)")
    ax.set_ylabel("")
    ax.set_title("CAL-78 only (DDCHS-annotated)", loc="left", fontweight="bold", pad=28)
    ax.text(
        0.0, 1.01, "7/12 core genes met the frozen robust-dependency rule",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8,
    )
    clean_axes(ax, "x")
    fig.tight_layout()
    save(
        fig, FIG12, "G12_F02B_cal78_dependency_review", "G12_F02B",
        "Xu et al. 2026 Fig.5B horizontal ranked bar; probability shown as a small dot annotation",
        "AU2026_bar/canvas/text only", source,
    )


def cross_platform_panel() -> None:
    top_path = ROOT / "results/gate12/gate12_gdsc_deterministic_top20.tsv"
    prism_path = ROOT / "results/gate12/gate12_prism_drug_summary.tsv"
    tiers_path = ROOT / "results/gate12/gate12_cross_platform_drug_tiers.tsv"
    top = pd.read_csv(top_path, sep="\t")
    prism = pd.read_csv(prism_path, sep="\t").set_index("normalized_drug_name")
    tiers = pd.read_csv(tiers_path, sep="\t")
    tier1 = int((tiers["cross_platform_tier"] == "TIER_1").sum())
    tier2 = int((tiers["cross_platform_tier"] == "TIER_2").sum())

    records: list[dict[str, object]] = []
    for rank, row in top.reset_index(drop=True).iterrows():
        drug = row["normalized_drug_name"]
        for source, value_col, n_col, denom in (
            ("GDSC1", "median_auc_percentile_GDSC1", "n_models_GDSC1", 5),
            ("GDSC2", "median_auc_percentile_GDSC2", "n_models_GDSC2", 5),
        ):
            value = row[value_col]
            records.append(
                {
                    "drug": drug, "rank": rank + 1, "source": source,
                    "median_auc_percentile": value,
                    "coverage_fraction": row[n_col] / denom if pd.notna(value) else np.nan,
                    "measurement_status": "MEASURED" if pd.notna(value) else "MISSING",
                }
            )
        if drug in prism.index:
            pro = prism.loc[drug]
            records.append(
                {
                    "drug": drug, "rank": rank + 1, "source": "PRISM",
                    "median_auc_percentile": pro["median_auc_percentile"],
                    "coverage_fraction": pro["n_models"] / 2,
                    "measurement_status": "MEASURED",
                }
            )
        else:
            records.append(
                {
                    "drug": drug, "rank": rank + 1, "source": "PRISM",
                    "median_auc_percentile": np.nan, "coverage_fraction": np.nan,
                    "measurement_status": "MISSING",
                }
            )
    plot = pd.DataFrame(records)
    plot.to_csv(OUT / "figure7B_cross_platform_source.tsv", sep="\t", index=False)

    sources = ["GDSC1", "GDSC2", "PRISM"]
    drugs = top["normalized_drug_name"].tolist()
    cmap = LinearSegmentedColormap.from_list(
        "AU2026_dot", [AU["AU2026_dot_low"], AU["AU2026_dot_mid"], AU["AU2026_dot_high"]]
    )
    fig, ax = plt.subplots(figsize=(6.4, 6.6))
    for _, row in plot.iterrows():
        x = sources.index(str(row["source"]))
        y = drugs.index(str(row["drug"]))
        if row["measurement_status"] == "MISSING":
            ax.scatter(
                x, y, marker="x", s=34, color=AU["AU2026_enrich_mid"],
                linewidth=1.1, zorder=3,
            )
        else:
            ax.scatter(
                x, y, s=34 + 135 * float(row["coverage_fraction"]),
                c=[float(row["median_auc_percentile"])], cmap=cmap,
                vmin=0, vmax=1, edgecolors=AU["AU2026_text"], linewidths=0.4, zorder=3,
            )
    ax.set_xticks(range(3), sources)
    def display_drug(value: str) -> str:
        return value if any(ch.isdigit() for ch in value) else value.title()

    ax.set_yticks(range(len(drugs)), [display_drug(x) for x in drugs])
    ax.invert_yaxis()
    ax.set_xlim(-0.55, 2.55)
    ax.set_title(
        f"Cross-platform pharmacogenomics: Tier 1={tier1}; Tier 2={tier2}",
        loc="left", fontweight="bold", pad=28,
    )
    ax.text(
        0.0, 1.005, "Circle = measured; × = not measured (not low sensitivity)",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8,
    )
    cbar = fig.colorbar(
        mpl.cm.ScalarMappable(norm=Normalize(0, 1), cmap=cmap), ax=ax,
        fraction=0.045, pad=0.035,
    )
    cbar.set_label("Median AUC percentile\n(lower = greater sensitivity)")
    for frac in (0.5, 1.0):
        ax.scatter([], [], s=34 + 135 * frac, facecolor="white",
                   edgecolor=AU["AU2026_text"], label=f"{frac:.1f}")
    ax.scatter([], [], marker="x", s=34, color=AU["AU2026_enrich_mid"], label="missing")
    ax.legend(
        title="Measured-model fraction", frameon=False, fontsize=7, title_fontsize=7,
        loc="lower right", bbox_to_anchor=(1.28, 0.0), borderaxespad=0,
        labelspacing=0.4, handletextpad=0.3,
    )
    clean_axes(ax)
    fig.tight_layout()
    save(
        fig, FIG12, "G12_F03B_cross_dataset_sensitivity_review", "G12_F03B",
        "Xu et al. 2026 Fig.1C expression-style dot plot with explicit missing-data symbol",
        "AU2026_dot_low/mid/high; AU2026_enrich_mid for missing; canvas/text",
        top_path,
    )


def reversal_panel() -> None:
    source = ROOT / "results/gate13/gate13_bidirectional_fgsea.tsv"
    data = pd.read_csv(source, sep="\t")
    contrast_order = data["contrast_id"].drop_duplicates().tolist()
    arms = ["G3_up", "G3_down"]
    full = pd.MultiIndex.from_product(
        [contrast_order, arms], names=["contrast_id", "pathway"]
    ).to_frame(index=False)
    plot = full.merge(data, on=["contrast_id", "pathway"], how="left")
    plot["status"] = np.where(plot["NES"].isna(), "NE", "EVALUABLE")
    plot.to_csv(OUT / "figure7C_reversal_source.tsv", sep="\t", index=False)

    cmap = LinearSegmentedColormap.from_list(
        "AU2026_dot", [AU["AU2026_dot_low"], AU["AU2026_dot_mid"], AU["AU2026_dot_high"]]
    )
    abs_lim = max(2.1, float(np.nanmax(np.abs(plot["NES"]))))
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    for _, row in plot.iterrows():
        x = arms.index(row["pathway"])
        y = contrast_order.index(row["contrast_id"])
        if row["status"] == "NE":
            ax.text(x, y, "NE", ha="center", va="center", fontsize=7.5,
                    color=AU["AU2026_enrich_mid"], fontweight="bold")
        else:
            size = 38 + 45 * min(-np.log10(max(float(row["global_BH"]), 1e-300)), 6)
            ax.scatter(
                x, y, s=size, c=[float(row["NES"])], cmap=cmap,
                vmin=-abs_lim, vmax=abs_lim, edgecolors=AU["AU2026_text"],
                linewidths=0.45, zorder=3,
            )
    labels = [x.replace("_", " ") for x in contrast_order]
    ax.set_xticks(range(2), ["G3-up", "G3-down"])
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.set_xlim(-0.55, 1.55)
    ax.set_title("Bidirectional reversal: 0/7 conditions passed", loc="left",
                 fontweight="bold", pad=28)
    ax.text(
        0.0, 1.005, "NE = not evaluable; dot size = −log10(BH)",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8,
    )
    cbar = fig.colorbar(
        mpl.cm.ScalarMappable(norm=Normalize(-abs_lim, abs_lim), cmap=cmap),
        ax=ax, fraction=0.05, pad=0.035,
    )
    cbar.set_label("NES")
    clean_axes(ax)
    fig.tight_layout()
    save(
        fig, FIG13, "G13_F03B_reversal_dotplot_NE", "G13_F03B",
        "Xu et al. 2026 Fig.1C expression-style dot plot; explicit NE cells",
        "AU2026_dot_low/mid/high; AU2026_enrich_mid for NE; canvas/text",
        source,
    )


def mr_panel() -> None:
    source = ROOT / "results/gate14/gate14_wald_screen.tsv"
    frame = pd.read_csv(source, sep="\t").copy()
    frame["ci_beta_low"] = frame["beta_wald"] - 1.96 * frame["se_wald"]
    frame["ci_beta_high"] = frame["beta_wald"] + 1.96 * frame["se_wald"]
    frame["fdr_status"] = np.where(
        frame["BH_27_evaluable"] < 0.05, "FDR pass", "FDR NS"
    )
    family_order = {"CORE12": 0, "YM155_TARGET": 1, "FORETINIB_TARGET": 2,
                    "SANGIVAMYCIN_TARGET": 3}
    frame["family_order"] = frame["frozen_family"].map(family_order)
    frame = frame.sort_values(["family_order", "gene_symbol"]).reset_index(drop=True)
    frame.to_csv(OUT / "figure7D_mr_forest_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(7.0, 5.8))
    y = np.arange(len(frame))
    for i in range(len(frame)):
        if i % 2:
            ax.axhspan(i - 0.5, i + 0.5, color=XU["XU2025_forest_band"], zorder=0)
    ax.axvline(0, color=XU["XU2025_text"], linestyle="--", linewidth=0.7, zorder=1)
    xerr = np.vstack(
        [frame["beta_wald"] - frame["ci_beta_low"],
         frame["ci_beta_high"] - frame["beta_wald"]]
    )
    ax.errorbar(
        frame["beta_wald"], y, xerr=xerr, fmt="s", markersize=4.2,
        color=XU["XU2025_forest_blue"], ecolor=XU["XU2025_forest_blue"],
        elinewidth=1.0, capsize=0, zorder=3,
    )
    labels = [f"{g}  [{f.replace('_TARGET', '').replace('CORE12', 'core12')}]"
              for g, f in zip(frame["gene_symbol"], frame["frozen_family"])]
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    x_min = float(frame["ci_beta_low"].min()) - 0.25
    x_max = float(frame["ci_beta_high"].max()) + 1.35
    ax.set_xlim(x_min, x_max)
    status_x = float(frame["ci_beta_high"].max()) + 0.35
    for yi, status in zip(y, frame["fdr_status"]):
        ax.text(status_x, yi, status, ha="left", va="center", fontsize=7.5)
    ax.text(status_x, -0.75, "Multiplicity", ha="left", va="bottom",
            fontsize=7.5, fontweight="bold")
    ax.set_xlabel("Single-instrument cis-Wald beta (95% CI)")
    ax.set_ylabel("")
    ax.set_title("MR screen: 0/13 passed FDR", loc="left", fontweight="bold")
    clean_axes(ax, "x")
    fig.tight_layout()
    save(
        fig, FIG14, "G14_F01B_compact_MR_beta_forest", "G14_F01B",
        "Xu et al. 2025 Fig.2/5 forest grammar; STROBE-MR effect-size reporting",
        "XU2025_forest_blue/band/canvas/text", source,
    )


def coloc_panel() -> None:
    source = ROOT / "results/gate14/gate14_coloc_summary.tsv"
    frame = pd.read_csv(source, sep="\t")
    frame = frame[frame["coloc_status"].isin(["COLOC_PASS", "COLOC_FAIL"])].copy()
    frame["display"] = frame["gene_symbol"] + " — " + frame["tissue"].str.replace("GTEx_", "", regex=False)
    frame = frame.sort_values(["PP.H4", "display"], ascending=[False, True]).reset_index(drop=True)
    frame.to_csv(OUT / "figure7E_coloc_pph4_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(7.0, 7.1))
    y = np.arange(len(frame))
    for i in range(len(frame)):
        if i % 2:
            ax.axhspan(i - 0.5, i + 0.5, color=XU["XU2025_forest_band"], zorder=0)
    ax.scatter(
        frame["PP.H4"], y, s=34, marker="o",
        facecolor=XU["XU2025_forest_blue"], edgecolor=XU["XU2025_text"],
        linewidth=0.4, zorder=3,
    )
    ax.axvline(0.70, color=XU["XU2025_text"], linestyle="--", linewidth=0.85)
    ax.text(0.70, -0.75, "Frozen threshold 0.70", ha="right", va="bottom", fontsize=8)
    ax.set_yticks(y, frame["display"])
    ax.invert_yaxis()
    ax.set_xlim(0, 0.73)
    ax.set_xticks(np.arange(0, 0.71, 0.1))
    ax.set_xlabel("Posterior probability of a shared causal variant (PP.H4)")
    ax.set_ylabel("")
    ax.set_title("Colocalization: 0/20 passed the frozen rule", loc="left", fontweight="bold")
    maximum = frame.iloc[0]
    ax.annotate(
        f"maximum={maximum['PP.H4']:.3f}",
        xy=(maximum["PP.H4"], 0), xytext=(0.15, 0), textcoords="data",
        ha="left", va="center", fontsize=8,
        arrowprops={"arrowstyle": "-", "color": XU["XU2025_text"], "linewidth": 0.6},
    )
    clean_axes(ax, "x")
    fig.tight_layout()
    save(
        fig, FIG14, "G14_F06_coloc_PPH4_summary", "G14_F06",
        "Xue et al. 2025 Int J Chron Obstruct Pulmon Dis Fig.3 gene-wise PP.H4 dot summary; doi:10.2147/COPD.S534335",
        "XU2025_forest_blue/band/canvas/text", source,
    )


def main() -> None:
    dependency_panel()
    cross_platform_panel()
    reversal_panel()
    mr_panel()
    coloc_panel()
    pd.DataFrame(manifest).to_csv(
        OUT / "figure7_review_manifest.tsv", sep="\t", index=False
    )
    (OUT / "figure7_review_summary.json").write_text(
        json.dumps(
            {
                "panels": len(manifest),
                "tier_1": 0,
                "tier_2": 0,
                "mr_fdr_pass": 0,
                "coloc_evaluable": 20,
                "coloc_pass": 0,
                "max_pp_h4": 0.0850411901037274,
            },
            indent=2,
        ) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
