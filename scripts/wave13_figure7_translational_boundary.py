#!/usr/bin/env python3
"""Assemble the 170-mm JTM Figure 7 from frozen Gate 12-14 outputs.

Plot grammars are locked to published prototypes: Xu et al. JTM 2026 for
panels A-C, Xu et al. Discover Oncology 2025 for the table-forest in D, and
Jiang et al. Human Molecular Genetics 2025 for the evidence bubble matrix in E.
No model is refit and no negative result is visually upgraded.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "environment" / "matplotlib-cache"))

import fitz
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

MM = 1 / 25.4
WIDTH_MM, HEIGHT_MM = 170, 225
OUT = ROOT / "figures" / "jtm_main_figure7_wave13"
RESULTS = ROOT / "results" / "jtm_main_figure7_wave13"
OUT.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

INK = "#262626"
GRID = "#E7E7E7"
MISSING = "#B9B9B9"
SALMON = "#CC6C6C"
BLUE = "#4575B4"
BAND = "#EFF3F2"
DOT_CMAP = LinearSegmentedColormap.from_list("published_dot", ["#2C0A7A", "#3FAE54", "#FFD92F"])
NES_CMAP = LinearSegmentedColormap.from_list("published_nes", ["#2C7FB8", "#F7F7F7", "#D6604D"])
PPH4_CMAP = LinearSegmentedColormap.from_list("jiang_pph4", ["#0828E8", "#6A00C8", "#E00063"])

SOURCES = {
    "A": ROOT / "results/figure7_review/figure7A_cal78_dependency_source.tsv",
    "B": ROOT / "results/figure7_review/figure7B_cross_platform_source.tsv",
    "C": ROOT / "results/figure7_review/figure7C_reversal_source.tsv",
    "D": ROOT / "results/figure7_review/figure7D_mr_forest_source.tsv",
    "E": ROOT / "results/gate14/gate14_coloc_summary.tsv",
}


def configure() -> None:
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 6.5, "axes.titlesize": 7.8,
        "axes.labelsize": 6.8, "xtick.labelsize": 5.8, "ytick.labelsize": 5.8,
        "legend.fontsize": 5.3, "axes.linewidth": 0.6, "xtick.major.width": 0.55,
        "ytick.major.width": 0.55, "xtick.major.size": 2.4, "ytick.major.size": 2.4,
        "pdf.fonttype": 42, "ps.fonttype": 42, "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


def clean(ax, grid=None):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.5, zorder=0)
    ax.tick_params(direction="out", pad=1.8)


def label(ax, letter, x=-0.10, y=1.09):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10.2, fontweight="bold",
            ha="left", va="top", clip_on=False)


def title(ax, main, sub):
    ax.set_title(main, loc="left", fontweight="bold", pad=11)
    ax.text(0, 1.01, sub, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=5.7, color="#555555")


def panel_a(fig, slot):
    f = pd.read_csv(SOURCES["A"], sep="\t").sort_values(["gene_effect", "gene"])
    ax = fig.add_subplot(slot)
    y = np.arange(len(f))
    ax.barh(y, f.gene_effect, color=SALMON, edgecolor=INK, linewidth=0.35, zorder=2)
    ax.axvline(0, color=INK, lw=0.7)
    ax.axvline(-0.5, color="#686868", ls="--", lw=0.65)
    ax.axvline(-1, color="#686868", ls=":", lw=0.7)
    px = 0.16
    ax.scatter(np.full(len(f), px), y, s=7 + 21 * f.dependency_probability,
               facecolor=INK, edgecolor="none", zorder=3)
    ax.set_yticks(y, [f"{g}  ({'core12' if s == 'core12' else 'regulator'})"
                      for g, s in zip(f.gene, f.gene_set)])
    ax.invert_yaxis()
    ax.set_xlim(min(-3.35, f.gene_effect.min() - 0.15), 0.39)
    ax.set_xlabel("Chronos gene effect (more negative = greater dependency)")
    title(ax, "CAL-78 dependency screen", "DDCHS line  ·  robust core 7/12  ·  dot area, Dep. prob.")
    label(ax, "A", x=-0.20)
    clean(ax, "x")


def panel_b(fig, slot):
    f = pd.read_csv(SOURCES["B"], sep="\t")
    ax = fig.add_subplot(slot)
    sources = ["GDSC1", "GDSC2", "PRISM"]
    drugs = f.sort_values("rank").drug.drop_duplicates().tolist()
    for r in f.itertuples(index=False):
        x, y = sources.index(r.source), drugs.index(r.drug)
        if r.measurement_status == "MISSING":
            ax.scatter(x, y, s=20, facecolor="none", edgecolor="#C9CDD1",
                       linewidth=0.7, zorder=3)
        else:
            ax.scatter(x, y, s=13 + 42 * r.coverage_fraction,
                       c=[r.median_auc_percentile], cmap=DOT_CMAP, vmin=0, vmax=1,
                       edgecolor="#3A3A3A", linewidth=0.25, zorder=3)
    shown = [d if any(c.isdigit() for c in d) else d.title() for d in drugs]
    ax.set_xticks(range(3), sources)
    ax.set_yticks(range(len(drugs)), shown)
    ax.invert_yaxis()
    ax.set_xlim(-0.55, 2.55)
    title(ax, "Cross-platform pharmacogenomics", "Tier 1 = 0  ·  Tier 2 = 0  ·  dot area, coverage  ·  hollow, not measured")
    label(ax, "B", x=-0.21)
    for s in ax.spines.values(): s.set_visible(False)
    ax.grid(color=GRID, lw=0.5, zorder=0)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(0, 1), cmap=DOT_CMAP),
                      ax=ax, fraction=0.038, pad=0.035)
    cb.ax.set_title("AUC\npercentile", fontsize=5.2, pad=3)
    cb.ax.tick_params(labelsize=5.1, pad=1)


def short_contrast(value):
    parts = value.split("_")
    drug = {"YM155": "YM155", "FORETINIB": "Foretinib",
            "SANGIVAMYCIN": "Sangivamycin"}.get(parts[0], parts[0].title())
    return f"{drug}\n{' · '.join(parts[1:]).replace('H', ' h')}"


def panel_c(fig, slot):
    f = pd.read_csv(SOURCES["C"], sep="\t")
    ax = fig.add_subplot(slot)
    order = f.contrast_id.drop_duplicates().tolist()
    arms = ["G3_up", "G3_down"]
    evaluable = f[f.status != "NE"]
    lim = max(2.1, float(evaluable.NES.abs().max()))
    norm = TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim)
    for r in f.itertuples(index=False):
        x, y = arms.index(r.pathway), order.index(r.contrast_id)
        if r.status == "NE":
            ax.scatter(x, y, s=20, facecolor="none", edgecolor="#C9CDD1",
                       linewidth=0.7, zorder=2)
        else:
            sig = min(-np.log10(max(float(r.global_BH), 1e-300)), 6)
            ax.scatter(x, y, s=15 + 10 * sig, c=[r.NES], cmap=NES_CMAP, norm=norm,
                       edgecolor="#444444", linewidth=0.25, zorder=3)
    ax.set_xticks([0, 1], ["G3-up", "G3-down"])
    ax.set_yticks(range(len(order)), [short_contrast(x) for x in order])
    ax.invert_yaxis()
    ax.set_xlim(-0.55, 1.55)
    title(ax, "Bidirectional signature reversal", "0/7 conditions passed  ·  hollow, not evaluable")
    label(ax, "C", x=-0.24)
    for s in ax.spines.values(): s.set_visible(False)
    ax.grid(color=GRID, lw=0.5, zorder=0)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=NES_CMAP), ax=ax,
                      fraction=0.047, pad=0.04)
    cb.set_label("NES", fontsize=5.4)
    cb.ax.tick_params(labelsize=5.0, pad=1)


def ptext(p):
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"


def panel_d(fig, slot):
    f = pd.read_csv(SOURCES["D"], sep="\t").sort_values(["family_order", "p_wald", "gene_symbol"])
    wrapper = slot.subgridspec(2, 1, height_ratios=[14, 86], hspace=0.0)
    heading = fig.add_subplot(wrapper[0])
    heading.axis("off")
    heading.text(-0.12, 1.02, "D", transform=heading.transAxes, fontsize=10.2,
                 fontweight="bold", ha="left", va="top", clip_on=False)
    heading.text(0.01, 0.78, "Mendelian-randomization screen  ·  0/13 FDR-positive",
                 transform=heading.transAxes,
                 fontsize=7.8, fontweight="bold", ha="left", va="top")
    gs = wrapper[1].subgridspec(1, 6, width_ratios=[1.17, 0.42, 0.86, 1.65, 1.35, 0.54], wspace=0.015)
    axes = [fig.add_subplot(gs[i]) for i in range(6)]
    headers = ["Exposure", "SNP", "Method", "β (95% CI)", "", "P"]
    n = len(f)
    y = np.arange(n)[::-1]
    for i, ax in enumerate(axes):
        ax.set_ylim(-0.8, n - 0.2); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(False)
        for row in range(n):
            if row % 2 == 0: ax.axhspan(row - 0.5, row + 0.5, color=BAND, lw=0, zorder=0)
        ax.set_title(headers[i], loc="left" if i in (0, 3) else "center",
                     fontsize=6.2, fontweight="bold", pad=7)
    for pos, r in zip(y, f.itertuples(index=False)):
        axes[0].text(0.01, pos, r.gene_symbol, ha="left", va="center", fontsize=5.3)
        axes[1].text(0.5, pos, "1", ha="center", va="center", fontsize=5.3)
        axes[2].text(0.5, pos, "Wald ratio", ha="center", va="center", fontsize=5.1)
        axes[3].text(0.01, pos, f"{r.beta_wald:.2f} ({r.ci_beta_low:.2f}, {r.ci_beta_high:.2f})",
                     ha="left", va="center", fontsize=5.05)
        axes[5].text(0.5, pos, ptext(r.p_wald), ha="center", va="center", fontsize=5.2)
    forest = axes[4]
    forest.set_xlim(float(f.ci_beta_low.min()) - 0.25, float(f.ci_beta_high.max()) + 0.25)
    forest.axvline(0, color="#555555", ls="--", lw=0.65, zorder=1)
    forest.errorbar(f.beta_wald, y,
                    xerr=np.vstack([f.beta_wald - f.ci_beta_low, f.ci_beta_high - f.beta_wald]),
                    fmt="s", ms=2.6, color=BLUE, ecolor=BLUE, elinewidth=0.75,
                    capsize=1.4, capthick=0.65, zorder=3)
    forest.set_xticks([-4, -2, 0, 2])
    forest.tick_params(axis="x", labelsize=5.0, length=2.2)
    forest.spines["bottom"].set_visible(True)
    forest.spines["bottom"].set_linewidth(0.55)


def panel_e(fig, slot):
    coloc = pd.read_csv(SOURCES["E"], sep="\t")
    mr = pd.read_csv(SOURCES["D"], sep="\t")
    genes = mr.sort_values(["family_order", "gene_symbol"]).gene_symbol.tolist()
    tissues = ["GTEx_fibroblast", "GTEx_muscle"]
    ax = fig.add_subplot(slot)
    ax.set_facecolor("#FFFFFF")
    # Published bubble-matrix grammar on a quieter table-like canvas.  The
    # alternating row tint and hollow NE symbols replace the visually dominant
    # crosses without converting missing evidence to a numerical zero.
    ax.axhspan(-0.5, 0.5, color="#F5F6F7", lw=0, zorder=0)
    mrp = mr.set_index("gene_symbol").p_wald
    eval_count = 0
    max_pp = pd.to_numeric(coloc["PP.H4"], errors="coerce").max()
    max_sig = max(1.0, float((-np.log10(mrp.clip(lower=np.finfo(float).tiny))).max()))
    for yi, tissue in enumerate(tissues):
        for xi, gene in enumerate(genes):
            hit = coloc[(coloc.gene_symbol == gene) & (coloc.tissue == tissue)]
            val = np.nan if hit.empty else pd.to_numeric(hit.iloc[0]["PP.H4"], errors="coerce")
            if np.isfinite(val):
                eval_count += 1
                sig = -np.log10(max(float(mrp[gene]), np.finfo(float).tiny))
                ax.scatter(xi, yi, s=18 + 42 * sig / max_sig, c=[val], cmap=PPH4_CMAP,
                           vmin=0, vmax=0.8, edgecolor="#FFFFFF", linewidth=0.35, zorder=3)
            else:
                ax.scatter(xi, yi, s=22, facecolor="none", edgecolor="#C9CDD1",
                           linewidth=0.7, zorder=2)
    ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(-0.55, 1.55)
    ax.set_xticks(range(len(genes)), genes, rotation=40, ha="right", rotation_mode="anchor")
    ax.set_yticks([0, 1], ["Fibroblast", "Skeletal muscle"])
    ax.invert_yaxis()
    ax.set_xticks(np.arange(-0.5, len(genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(tissues), 1), minor=True)
    ax.grid(which="minor", color="#E5E7E9", lw=0.55, zorder=1)
    ax.grid(False, which="major")
    for boundary in (5.5, 6.5, 11.5):
        ax.axvline(boundary, color="#C9CDD1", lw=0.9, zorder=1)
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(axis="y", which="both", length=0)
    ax.tick_params(axis="x", which="major", length=2.0)
    ax.tick_params(axis="x", which="minor", length=0)
    title(ax, "MR–colocalization evidence matrix",
          f"{eval_count} evaluable gene–tissue tests  ·  0 passed PP.H4 ≥ 0.70  ·  maximum = {max_pp:.3f}  ·  hollow, not evaluable")
    label(ax, "E", x=-0.105, y=1.14)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=Normalize(0, 0.8), cmap=PPH4_CMAP),
                      ax=ax, fraction=0.018, pad=0.022, aspect=12)
    cb.set_ticks([0, 0.4, 0.8]); cb.ax.set_title("PP.H4", fontsize=5.2, pad=3)
    cb.ax.tick_params(labelsize=5.0, pad=1)
    handles = [ax.scatter([], [], s=18 + 42 * v / max_sig, c=INK, edgecolor="none")
               for v in (0.5, 1.0, 1.5)]
    ne_handle = ax.scatter([], [], s=22, facecolor="none", edgecolor="#AEB3B7", linewidth=0.7)
    ax.legend(handles + [ne_handle], ["0.5", "1.0", "1.5", "NE (hollow)"],
              title="Area: −log10(MR P)",
              frameon=False,
              ncol=4, loc="upper right", bbox_to_anchor=(0.99, 1.23),
              columnspacing=0.55, handletextpad=0.1, title_fontsize=5.4)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""): h.update(chunk)
    return h.hexdigest()


def write_manifest(pdf, png, tiff):
    rows = []
    prototypes = {
        "A-C": "Xu et al., Journal of Translational Medicine 2026, doi:10.1186/s12967-025-07621-w",
        "D": "Xu et al., Discover Oncology 2025 Figure 2, doi:10.1007/s12672-025-02654-5",
        "E": "Jiang et al., Human Molecular Genetics 2025 Figure 3E, doi:10.1093/hmg/ddae159",
    }
    for panel, source in SOURCES.items():
        rows.append({"panel": panel, "source": str(source.relative_to(ROOT)),
                     "sha256": sha256(source),
                     "prototype": prototypes["A-C"] if panel in "ABC" else prototypes[panel]})
    pd.DataFrame(rows).to_csv(RESULTS / "wave13_figure7_panel_manifest.tsv", sep="\t", index=False)
    doc = fitz.open(pdf); page = doc[0]
    metadata = {"width_mm": round(page.rect.width * 25.4 / 72, 3),
                "height_mm": round(page.rect.height * 25.4 / 72, 3),
                "panel_count": 5, "vector_pdf": True, "dpi_png": 300,
                "dpi_tiff": 600, "statistics_refit": False,
                "fixed_pph4_scale": [0, 0.8],
                "pdf": str(pdf.relative_to(ROOT)), "png": str(png.relative_to(ROOT)),
                "tiff": str(tiff.relative_to(ROOT))}
    doc.close()
    (RESULTS / "wave13_figure7_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def main():
    configure()
    fig = plt.figure(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))
    outer = fig.add_gridspec(3, 1, height_ratios=[76, 76, 48], hspace=0.46,
                             left=0.125, right=0.965, top=0.967, bottom=0.066)
    row1 = outer[0].subgridspec(1, 2, width_ratios=[69, 98], wspace=0.47)
    row2 = outer[1].subgridspec(1, 2, width_ratios=[61, 106], wspace=0.48)
    panel_a(fig, row1[0]); panel_b(fig, row1[1])
    panel_c(fig, row2[0]); panel_d(fig, row2[1]); panel_e(fig, outer[2])
    stem = OUT / "Figure_7_170x225mm_JTM_wave13_five_panel_candidate_v8"
    pdf, png, tiff = stem.with_suffix(".pdf"), stem.with_suffix(".png"), stem.with_suffix(".tiff")
    fig.savefig(pdf); fig.savefig(png, dpi=300)
    fig.savefig(tiff, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    write_manifest(pdf, png, tiff)
    print(pdf); print(png); print(tiff)


if __name__ == "__main__":
    main()
