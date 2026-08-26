#!/usr/bin/env python3
"""Build Wave35 Figure 4 using five explicitly locked published grammars.

This is a display-only rebuild of the frozen Gate20 and Wave34 results.  No
model, threshold, statistic, cohort, or cell-state definition is recomputed.
Wave34 assets remain untouched.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
WIDTH_MM = 170.0
HEIGHT_MM = 225.0
OUT = ROOT / "figures" / "jtm_main_figure4_wave35"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave35_figure4"
LOCK = ROOT / "config" / "wave35_figure4_published_prototype_lock.tsv"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

# The hue roles are inherited from the already accepted Wave34 display system:
# muted slate blue for comparison/residual and deep brick for primary/high.
INK = "#202428"
GRAY = "#6E7478"
AXIS = "#9EA3A2"
GRID = "#D9DCDA"
PAPER = "#FFFFFF"
LIGHT_ROW = "#F2F3F2"
SLATE = "#4F7899"
SLATE_PALE = "#DCE5EA"
BRICK = "#8F2D2C"


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.titlesize": 7.6,
            "axes.labelsize": 7.0,
            "xtick.labelsize": 6.1,
            "ytick.labelsize": 6.1,
            "legend.fontsize": 5.8,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def clean(ax: plt.Axes, *, left: bool = True, bottom: bool = True) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(left)
    ax.spines["bottom"].set_visible(bottom)
    if left:
        ax.spines["left"].set_color(AXIS)
    if bottom:
        ax.spines["bottom"].set_color(AXIS)
    ax.tick_params(direction="out", length=2.2, pad=1.8)


def save_panel(fig: plt.Figure, stem: str) -> tuple[Path, Path, Path]:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.035)
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.035)
    fig.savefig(
        tiff,
        dpi=600,
        bbox_inches="tight",
        pad_inches=0.035,
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)
    return pdf, png, tiff


def build_a() -> Path:
    """Nicolle 2019 Fig.4f coefficient-forest grammar."""
    frame = pd.read_csv(
        ROOT / "results/gate20/gate20_overlapfree_forest_source.tsv", sep="\t"
    )
    row_order = [
        "Raw core12",
        "Original residual",
        "Residual: core12 removed from cycle sets",
        "Residual: 30 model genes removed from cycle sets",
    ]
    frame = frame.loc[frame.label.isin(row_order)].copy()
    frame["label"] = pd.Categorical(frame.label, categories=row_order, ordered=True)
    frame = frame.sort_values(["label", "cohort"])
    frame.to_csv(RESULTS / "Figure_4A_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(6.28, 2.55))
    ybase = {label: len(row_order) - 1 - i for i, label in enumerate(row_order)}
    styles = {
        "E-MTAB-7264": {"color": SLATE, "offset": 0.11, "marker": "o"},
        "GSE299759": {"color": BRICK, "offset": -0.11, "marker": "s"},
    }
    for row in frame.itertuples(index=False):
        style = styles[row.cohort]
        yi = ybase[str(row.label)] + style["offset"]
        ax.plot(
            [row.ci_low, row.ci_high],
            [yi, yi],
            color=style["color"],
            lw=1.2,
            zorder=1,
        )
        ax.scatter(
            row.standardized_beta,
            yi,
            s=29,
            marker=style["marker"],
            color=style["color"],
            edgecolor=PAPER,
            linewidth=0.55,
            zorder=3,
        )
    ax.axvline(0, color=AXIS, lw=0.75, ls="--")
    ax.set_xlim(-0.5, 1.85)
    ax.set_ylim(-0.55, 3.55)
    ax.set_yticks([3, 2, 1, 0], row_order)
    ax.set_xlabel("Standardized G3 coefficient (95% CI)")
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    clean(ax)
    ax.legend(
        handles=[
            plt.Line2D(
                [], [], marker="o", linestyle="none", color=SLATE,
                markeredgecolor=PAPER, label="E-MTAB-7264"
            ),
            plt.Line2D(
                [], [], marker="s", linestyle="none", color=BRICK,
                markeredgecolor=PAPER, label="GSE299759"
            ),
        ],
        frameon=False,
        ncol=2,
        loc="lower right",
        bbox_to_anchor=(1.0, 1.0),
        borderaxespad=0,
        handletextpad=0.3,
        columnspacing=1.0,
    )
    return save_panel(
        fig, "Figure_4A_overlapfree_residual_forest_Nicolle2019_Fig4f"
    )[0]


def build_b() -> Path:
    """Xu 2026 Fig.5A value heatmap plus separated summary-bar grammar."""
    frame = pd.read_csv(
        ROOT / "results/gate20/gate20_overlapfree_attenuation_summary.tsv", sep="\t"
    )
    spec_labels = {
        "original": "Original cycle sets",
        "leave_core12_out": "Exclude core12",
        "leave_model30_out": "Exclude model30",
    }
    rows = []
    for cohort in ["E-MTAB-7264", "GSE299759"]:
        for specification in ["original", "leave_core12_out", "leave_model30_out"]:
            row = frame.loc[
                frame.cohort.eq(cohort) & frame.specification.eq(specification)
            ].iloc[0]
            rows.append(
                {
                    "cohort": cohort,
                    "specification": specification,
                    "row_label": f"{cohort}\n{spec_labels[specification]}",
                    "raw_beta": float(row.raw_beta),
                    "residual_beta": float(row.residual_beta),
                    "attenuation_pct": 100.0 * float(row.relative_attenuation),
                }
            )
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_4B_source.tsv", sep="\t", index=False)

    values = source[["raw_beta", "residual_beta"]].to_numpy(float)
    vmax = 1.30
    cmap = LinearSegmentedColormap.from_list(
        "wave35_signed", [SLATE, PAPER, BRICK], N=256
    )
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)

    fig = plt.figure(figsize=(3.25, 2.48))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.18)
    ax_h = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1], sharey=ax_h)
    ax_h.imshow(values, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    for i in range(values.shape[0]):
        if i % 2 == 1:
            ax_h.axhspan(i - 0.5, i + 0.5, color=LIGHT_ROW, alpha=0.18, zorder=1)
        for j in range(values.shape[1]):
            val = values[i, j]
            text_color = PAPER if val > 0.82 else INK
            ax_h.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=5.8,
                      color=text_color, zorder=3)
    ax_h.axhline(2.5, color=PAPER, lw=2.0, zorder=4)
    ax_h.set_xticks([0, 1], ["Raw", "Residual"])
    ax_h.xaxis.tick_top()
    ax_h.tick_params(axis="x", length=0, pad=2.0)
    ax_h.set_yticks(np.arange(len(source)), source.row_label)
    ax_h.tick_params(axis="y", length=0, pad=2.5)
    for spine in ax_h.spines.values():
        spine.set_visible(False)

    y = np.arange(len(source))
    ax_b.barh(y, source.attenuation_pct, color=SLATE, height=0.62, edgecolor=PAPER, linewidth=0.45)
    for yi, value in zip(y, source.attenuation_pct):
        ax_b.text(value - 1.4, yi, f"{value:.1f}%", ha="right", va="center",
                  fontsize=5.8, color=PAPER)
    ax_b.axhline(2.5, color=PAPER, lw=2.0, zorder=4)
    ax_b.set_xlim(0, 75)
    ax_b.set_xticks([0, 25, 50, 75])
    ax_b.xaxis.tick_top()
    ax_b.set_xlabel("Attenuation", labelpad=4.0)
    ax_b.xaxis.set_label_position("top")
    ax_b.tick_params(axis="y", left=False, labelleft=False)
    ax_b.grid(axis="x", color=GRID, lw=0.4, zorder=0)
    clean(ax_b, left=False, bottom=False)
    return save_panel(
        fig, "Figure_4B_attenuation_heatmap_bar_Xu2026_Fig5A"
    )[0]


def build_c() -> Path:
    """Su 2024 Fig.1b patient-wise 100% composition bars."""
    frame = pd.read_csv(
        ROOT / "results/wave34_state_decomposition/wave34_state_patient_counts.tsv",
        sep="\t",
    )
    order = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
    frame = frame.set_index("patient_id").loc[order].reset_index()
    frame["p7_high_pct"] = 100.0 * frame.p7_high_fraction
    frame["p7_non_high_pct"] = 100.0 - frame.p7_high_pct
    frame.to_csv(RESULTS / "Figure_4C_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.20, 2.34))
    x = np.arange(len(frame))
    ax.bar(
        x, frame.p7_non_high_pct, width=0.72, color=SLATE_PALE,
        edgecolor=PAPER, linewidth=0.45, label="P7-non-high"
    )
    ax.bar(
        x, frame.p7_high_pct, width=0.72, bottom=frame.p7_non_high_pct,
        color=BRICK, edgecolor=PAPER, linewidth=0.45, label="P7-high"
    )
    for xi, value in zip(x, frame.p7_high_pct):
        ax.text(xi, 102.0, f"{value:.1f}", ha="center", va="bottom", fontsize=5.8,
                color=INK)
    ax.set_xlim(-0.55, len(frame) - 0.45)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Malignant-cell composition (%)")
    ax.set_xticks(x, frame.patient_id, rotation=38, ha="right", rotation_mode="anchor")
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.grid(axis="y", color=GRID, lw=0.4, zorder=0)
    clean(ax)
    ax.legend(
        frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0.0, 1.0),
        borderaxespad=0, handlelength=1.0, handletextpad=0.35, columnspacing=0.9
    )
    return save_panel(
        fig, "Figure_4C_P7_state_composition_Su2024_Fig1b"
    )[0]


def build_d() -> Path:
    """Xu 2026 Fig.5B horizontal bar grammar without connecting lines."""
    frame = pd.read_csv(
        ROOT / "results/wave34_state_decomposition/wave34_state_grade_effects.tsv",
        sep="\t",
    )
    labels = {
        "model30": "model30",
        "core12_post_external": "core12\n(post-external)",
    }
    order = ["model30", "core12_post_external"]
    rows = []
    for signature in order:
        sub = frame.loc[frame.signature.eq(signature)].set_index("state")
        rows.append(
            {
                "signature": signature,
                "signature_label": labels[signature],
                "all_malignant": float(sub.loc["all_malignant", "high_minus_low_effect"]),
                "p7_non_high": float(sub.loc["p7_non_high", "high_minus_low_effect"]),
                "attenuation_pct": 100.0 * float(
                    sub.loc["p7_non_high", "attenuation_after_p7_high_removal"]
                ),
            }
        )
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_4D_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.20, 2.34))
    y = np.arange(len(source))[::-1]
    height = 0.28
    all_bars = ax.barh(
        y + height / 1.7, source.all_malignant, height=height,
        color=BRICK, edgecolor=PAPER, linewidth=0.45, label="All malignant"
    )
    non_bars = ax.barh(
        y - height / 1.7, source.p7_non_high, height=height,
        color=SLATE, edgecolor=PAPER, linewidth=0.45, label="P7-non-high"
    )
    for bar, value in zip(all_bars, source.all_malignant):
        ax.text(value - 0.035, bar.get_y() + bar.get_height() / 2, f"{value:.2f}",
                ha="right", va="center", fontsize=5.8, color=PAPER)
    for bar, value in zip(non_bars, source.p7_non_high):
        ax.text(value + 0.035, bar.get_y() + bar.get_height() / 2, f"{value:.2f}",
                ha="left", va="center", fontsize=5.8, color=INK)
    for yi, value in zip(y, source.attenuation_pct):
        ax.text(2.02, yi + 0.42, f"{value:.1f}% attenuation", ha="right", va="center",
                fontsize=5.8, color=GRAY)
    ax.set_xlim(0, 2.08)
    ax.set_ylim(-0.65, 1.72)
    ax.set_yticks(y, source.signature_label)
    ax.set_xlabel("High-minus-low patient-level effect")
    ax.grid(axis="x", color=GRID, lw=0.4, zorder=0)
    clean(ax)
    ax.legend(
        frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0.0, 1.0),
        borderaxespad=0, handlelength=1.0, handletextpad=0.35, columnspacing=0.9
    )
    return save_panel(
        fig, "Figure_4D_state_decomposition_bars_Xu2026_Fig5B"
    )[0]


def build_e() -> Path:
    """Nicolle 2019 Fig.4c-d grouped box-and-whisker grammar."""
    frame = pd.read_csv(
        ROOT / "results/wave34_state_decomposition/wave34_state_patient_balanced_draws.tsv",
        sep="\t",
    )
    order = ["model30", "core12_post_external"]
    summaries = []
    draw_rows = []
    for signature in order:
        sub = frame.loc[frame.signature.eq(signature)].copy()
        values = 100.0 * sub.attenuation_after_p7_high_removal.to_numpy(float)
        draw_rows.extend(
            {"signature": signature, "draw": int(draw), "attenuation_pct": float(value)}
            for draw, value in zip(sub.draw, values)
        )
        summaries.append(
            {
                "signature": signature,
                "q025": float(np.quantile(values, 0.025)),
                "q25": float(np.quantile(values, 0.25)),
                "median": float(np.quantile(values, 0.50)),
                "q75": float(np.quantile(values, 0.75)),
                "q975": float(np.quantile(values, 0.975)),
                "n_draws": len(values),
                "fraction_non_high_smaller": float(sub.non_high_smaller_than_all.mean()),
            }
        )
    source = pd.DataFrame(summaries)
    pd.DataFrame(draw_rows).to_csv(RESULTS / "Figure_4E_draw_source.tsv", sep="\t", index=False)
    source.to_csv(RESULTS / "Figure_4E_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.20, 2.34))
    colors = [SLATE, BRICK]
    for position, color, row in zip([1, 2], colors, source.itertuples(index=False)):
        stats = [
            {
                "med": row.median,
                "q1": row.q25,
                "q3": row.q75,
                "whislo": row.q025,
                "whishi": row.q975,
                "fliers": [],
            }
        ]
        artists = ax.bxp(
            stats, positions=[position], widths=0.52, showfliers=False,
            patch_artist=True, manage_ticks=False
        )
        artists["boxes"][0].set(facecolor=color, edgecolor=INK, linewidth=0.65)
        artists["medians"][0].set(color=PAPER, linewidth=1.25)
        for line in artists["whiskers"] + artists["caps"]:
            line.set(color=INK, linewidth=0.65)
        ax.text(position, min(101.2, row.q975 + 1.5), f"{row.median:.1f}%",
                ha="center", va="bottom", fontsize=5.8, color=INK)
    ax.axhline(50, color=AXIS, lw=0.7, ls="--")
    ax.set_xlim(0.45, 2.55)
    ax.set_ylim(50, 102.5)
    ax.set_xticks([1, 2], ["model30", "core12\n(post-external)"])
    ax.set_ylabel("Attenuation after P7-high removal (%)")
    ax.grid(axis="y", color=GRID, lw=0.4, zorder=0)
    clean(ax)
    return save_panel(
        fig, "Figure_4E_patient_balanced_boxplot_Nicolle2019_Fig4cd"
    )[0]


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path]:
    placements = {
        "A": (7.0, 5.0, 156.0, 69.0),
        "B": (5.0, 81.0, 77.0, 64.0),
        "C": (88.0, 81.0, 77.0, 64.0),
        "D": (5.0, 152.0, 77.0, 68.0),
        "E": (88.0, 152.0, 77.0, 68.0),
    }
    letters = {
        "A": (1.5, 8.5),
        "B": (1.5, 84.5),
        "C": (84.5, 84.5),
        "D": (1.5, 155.5),
        "E": (84.5, 155.5),
    }
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, source_path in panel_paths.items():
        source = fitz.open(source_path)
        x, y, w, h = placements[label]
        page.show_pdf_page(
            fitz.Rect(
                x * PT_PER_MM, y * PT_PER_MM,
                (x + w) * PT_PER_MM, (y + h) * PT_PER_MM
            ),
            source,
            0,
            keep_proportion=True,
        )
        source.close()
    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    for label, (x, y) in letters.items():
        page.insert_text(
            (x * PT_PER_MM, y * PT_PER_MM),
            label,
            fontname="ArialBoldEmbedded",
            fontsize=10.5,
            color=(0.08, 0.08, 0.08),
        )

    pdf = OUT / "Figure_4_170x225mm_JTM_wave35_literature_locked_v2.pdf"
    png = OUT / "Figure_4_170x225mm_JTM_wave35_literature_locked_v2.png"
    tiff = OUT / "Figure_4_170x225mm_JTM_wave35_literature_locked_v2.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(
        tiff, dpi=(600, 600), compression="tiff_lzw"
    )
    rendered.close()
    return pdf, png, tiff


def audit(panel_paths: dict[str, Path], outputs: tuple[Path, Path, Path]) -> None:
    pdf, png, tiff = outputs
    doc = fitz.open(pdf)
    page = doc[0]
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
    ]
    outside = [
        span
        for span in spans
        if span["bbox"][0] < -0.1
        or span["bbox"][1] < -0.1
        or span["bbox"][2] > rect.width + 0.1
        or span["bbox"][3] > rect.height + 0.1
    ]
    text = page.get_text()
    fonts = page.get_fonts(full=True)
    unembedded = sorted(
        {font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}}
    )
    min_font = min((span["size"] for span in spans if span.get("text", "").strip()), default=0)
    doc.close()
    forbidden_patterns = [r"\bprovisional\b", r"\bNE\b", r"\bnot evaluable\b"]
    forbidden = [
        pattern for pattern in forbidden_patterns
        if re.search(pattern, text, flags=re.IGNORECASE)
    ]
    expected_rows = {
        "A": 8,
        "B": 6,
        "C": 6,
        "D": 2,
        "E": 2,
    }
    observed_rows = {
        "A": len(pd.read_csv(RESULTS / "Figure_4A_source.tsv", sep="\t")),
        "B": len(pd.read_csv(RESULTS / "Figure_4B_source.tsv", sep="\t")),
        "C": len(pd.read_csv(RESULTS / "Figure_4C_source.tsv", sep="\t")),
        "D": len(pd.read_csv(RESULTS / "Figure_4D_source.tsv", sep="\t")),
        "E": len(pd.read_csv(RESULTS / "Figure_4E_source.tsv", sep="\t")),
    }
    checks = {
        "single_page": True,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "minimum_text_at_least_5pt": min_font >= 5.0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
        "prototype_lock_exists": LOCK.exists(),
        "all_source_rows_retained": observed_rows == expected_rows,
        "all_400_balanced_draws_retained": len(
            pd.read_csv(RESULTS / "Figure_4E_draw_source.tsv", sep="\t")
        ) == 400,
    }
    if not all(checks.values()):
        raise RuntimeError(
            json.dumps(
                {
                    "checks": checks,
                    "outside": outside,
                    "unembedded": unembedded,
                    "forbidden": forbidden,
                    "min_font": min_font,
                    "observed_rows": observed_rows,
                },
                indent=2,
            )
        )

    lock = pd.read_csv(LOCK, sep="\t").set_index("panel")
    manifest = []
    for label, path in panel_paths.items():
        manifest.append(
            {
                "panel": label,
                "source_pdf": str(path.relative_to(ROOT)),
                "source_sha256": sha256(path),
                "published_source": lock.loc[label, "published_source"],
                "doi": lock.loc[label, "doi"],
                "exact_source_panel": lock.loc[label, "exact_source_panel"],
                "locked_grammar": lock.loc[label, "locked_grammar"],
                "analysis_values_changed": False,
            }
        )
    pd.DataFrame(manifest).to_csv(
        RESULTS / "wave35_figure4_panel_manifest.tsv", sep="\t", index=False
    )
    metadata = {
        "width_mm": WIDTH_MM,
        "height_mm": HEIGHT_MM,
        "panel_count": 5,
        "vector_pdf": True,
        "dpi_png": 300,
        "dpi_tiff": 600,
        "statistics_refit": False,
        "wave34_overwritten": False,
        "minimum_embedded_text_pt": min_font,
        "observed_source_rows": observed_rows,
        "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs],
    }
    (RESULTS / "wave35_figure4_build_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )


def main() -> None:
    configure()
    if not LOCK.exists():
        raise FileNotFoundError(LOCK)
    panels = {
        "A": build_a(),
        "B": build_b(),
        "C": build_c(),
        "D": build_d(),
        "E": build_e(),
    }
    outputs = assemble(panels)
    audit(panels, outputs)
    for path in outputs:
        print(path)


if __name__ == "__main__":
    main()
