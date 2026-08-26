#!/usr/bin/env python3
"""Build Wave34 Figure 4: proliferation dominance and state decomposition.

The figure consumes only frozen Gate20 and Wave34 result tables.  It does not
refit a model or change any analysis threshold.  Every panel uses a registered
published forest, patient-composition, or interval-summary grammar.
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
import numpy as np
import pandas as pd
from PIL import Image


PT_PER_MM = 72 / 25.4
WIDTH_MM = 170.0
HEIGHT_MM = 225.0
OUT = ROOT / "figures" / "jtm_main_figure4_wave34"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave34_figure4"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

INK = "#202428"
GRAY = "#6E7478"
LIGHT_GRAY = "#E7E9E8"
GRID = "#D9DCDA"
LOW = "#4F7899"
MID = "#A79A86"
HIGH = "#8F2D2C"
MODEL30 = "#4F7899"
CORE12 = "#8F2D2C"
NON_HIGH = "#68859A"
ALL = "#8F2D2C"


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7.0,
            "axes.titlesize": 7.8,
            "axes.labelsize": 7.0,
            "xtick.labelsize": 6.2,
            "ytick.labelsize": 6.2,
            "legend.fontsize": 5.8,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def clean(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#9EA3A2")
    ax.spines["bottom"].set_color("#9EA3A2")
    ax.tick_params(direction="out", length=2.2, pad=1.8)


def save_panel(fig: plt.Figure, stem: str) -> tuple[Path, Path, Path]:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(tiff, dpi=600, bbox_inches="tight", pad_inches=0.04, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    return pdf, png, tiff


def build_a() -> Path:
    frame = pd.read_csv(ROOT / "results/gate20/gate20_overlapfree_forest_source.tsv", sep="\t")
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

    fig, ax = plt.subplots(figsize=(6.35, 3.65))
    ybase = {label: len(row_order) - 1 - index for index, label in enumerate(row_order)}
    styles = {
        "E-MTAB-7264": {"color": LOW, "offset": 0.11, "marker": "o"},
        "GSE299759": {"color": HIGH, "offset": -0.11, "marker": "s"},
    }
    for row in frame.itertuples(index=False):
        style = styles[row.cohort]
        yi = ybase[str(row.label)] + style["offset"]
        ax.plot([row.ci_low, row.ci_high], [yi, yi], color=style["color"], lw=1.25, zorder=1)
        ax.scatter(row.standardized_beta, yi, s=31, marker=style["marker"], color=style["color"],
                   edgecolor="white", linewidth=0.55, zorder=3)
    ax.axvline(0, color="#9EA3A2", lw=0.75, ls="--")
    ax.set_xlim(-0.5, 1.85)
    ax.set_ylim(-0.55, 3.55)
    ax.set_yticks([3, 2, 1, 0], row_order)
    ax.set_xlabel("Standardized G3 coefficient (95% CI)")
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    clean(ax)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="o", linestyle="none", color=LOW, markeredgecolor="white", label="E-MTAB-7264"),
            plt.Line2D([], [], marker="s", linestyle="none", color=HIGH, markeredgecolor="white", label="GSE299759"),
        ],
        frameon=False,
        ncol=2,
        loc="lower right",
        bbox_to_anchor=(1.0, 1.0),
        borderaxespad=0,
        handletextpad=0.3,
        columnspacing=1.0,
    )
    return save_panel(fig, "Figure_4A_overlapfree_residual_forest_Nicolle2019_Fig4f")[0]


def build_b() -> Path:
    frame = pd.read_csv(ROOT / "results/gate20/gate20_overlapfree_attenuation_summary.tsv", sep="\t")
    labels = {"original": "Original cycle sets", "leave_core12_out": "Exclude core12", "leave_model30_out": "Exclude model30"}
    cohorts = ["E-MTAB-7264", "GSE299759"]
    specs = ["original", "leave_core12_out", "leave_model30_out"]
    rows = []
    for cohort in cohorts:
        for spec in specs:
            row = frame.loc[frame.cohort.eq(cohort) & frame.specification.eq(spec)].iloc[0]
            rows.append(
                {
                    "cohort": cohort,
                    "specification": spec,
                    "label": labels[spec],
                    "raw_beta": row.raw_beta,
                    "residual_beta": row.residual_beta,
                    "attenuation_pct": 100 * row.relative_attenuation,
                }
            )
    source = pd.DataFrame(rows)
    source.to_csv(RESULTS / "Figure_4B_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 2.0))
    y = np.arange(len(source))[::-1]
    for yi, row in zip(y, source.itertuples(index=False)):
        ax.plot([row.residual_beta, row.raw_beta], [yi, yi], color="#B8BDBC", lw=1.0, zorder=1)
        ax.scatter(row.raw_beta, yi, s=22, color=ALL, edgecolor="white", linewidth=0.45, zorder=3)
        ax.scatter(row.residual_beta, yi, s=22, color=NON_HIGH, edgecolor="white", linewidth=0.45, zorder=3)
        ax.text(1.49, yi, f"{row.attenuation_pct:.1f}%", ha="right", va="center", fontsize=5.7, color=INK)
    ax.axvline(0, color="#9EA3A2", lw=0.7)
    ax.set_xlim(-0.10, 1.55)
    ax.set_ylim(-0.75, len(source) - 0.25)
    ax.set_yticks(y, [f"{r.cohort}\n{r.label}" for r in source.itertuples(index=False)])
    ax.set_xlabel("Standardized G3 coefficient")
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    clean(ax)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="o", linestyle="none", color=ALL, markeredgecolor="white", label="Raw core12"),
            plt.Line2D([], [], marker="o", linestyle="none", color=NON_HIGH, markeredgecolor="white", label="Residual"),
        ],
        frameon=False,
        ncol=2,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.0),
        borderaxespad=0,
        handletextpad=0.3,
        columnspacing=0.8,
    )
    return save_panel(fig, "Figure_4B_attenuation_paired_effects_Nicolle2019_Fig4f")[0]


def build_c() -> Path:
    frame = pd.read_csv(ROOT / "results/wave34_state_decomposition/wave34_state_patient_counts.tsv", sep="\t")
    order = ["Low_L07", "Low_L28", "Low_L81", "Med_L63", "High_L31", "High_L44"]
    frame = frame.set_index("patient_id").loc[order].reset_index()
    colors = {"low": LOW, "intermediate": MID, "high": HIGH}
    frame.to_csv(RESULTS / "Figure_4C_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 2.0))
    y = np.arange(len(frame))[::-1]
    for yi, row in zip(y, frame.itertuples(index=False)):
        value = 100 * row.p7_high_fraction
        color = colors[row.grade]
        ax.plot([0, value], [yi, yi], color=LIGHT_GRAY, lw=5.0, solid_capstyle="round", zorder=1)
        ax.scatter(value, yi, s=31, color=color, edgecolor="white", linewidth=0.55, zorder=3)
        ax.text(21.4, yi, f"{row.n_p7_high}/{row.n_primary_malignant}", ha="left", va="center", fontsize=5.5, color=GRAY)
    ax.set_xlim(0, 24.0)
    ax.set_ylim(-0.75, len(frame) - 0.25)
    ax.set_yticks(y, frame.patient_id)
    ax.set_xlabel("P7-high malignant cells (%)")
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    clean(ax)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="o", linestyle="none", color=LOW, label="Low"),
            plt.Line2D([], [], marker="o", linestyle="none", color=MID, label="Intermediate"),
            plt.Line2D([], [], marker="o", linestyle="none", color=HIGH, label="High"),
        ],
        frameon=False,
        ncol=3,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.0),
        borderaxespad=0,
        handletextpad=0.2,
        columnspacing=0.6,
    )
    return save_panel(fig, "Figure_4C_P7_high_patient_abundance_Su2024_Fig1b")[0]


def build_d() -> Path:
    frame = pd.read_csv(ROOT / "results/wave34_state_decomposition/wave34_state_grade_effects.tsv", sep="\t")
    labels = {"model30": "model30", "core12_post_external": "core12 (post-external)"}
    source = frame.copy()
    source["signature_label"] = source.signature.map(labels)
    source.to_csv(RESULTS / "Figure_4D_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 2.15))
    ypos = {"model30": 1, "core12_post_external": 0}
    for signature in ["model30", "core12_post_external"]:
        sub = frame.loc[frame.signature.eq(signature)].set_index("state")
        yi = ypos[signature]
        v_all = sub.loc["all_malignant", "high_minus_low_effect"]
        v_non = sub.loc["p7_non_high", "high_minus_low_effect"]
        ax.plot([v_non, v_all], [yi, yi], color="#B8BDBC", lw=1.2, zorder=1)
        ax.scatter(v_all, yi, s=34, color=ALL, edgecolor="white", linewidth=0.55, zorder=3)
        ax.scatter(v_non, yi, s=34, color=NON_HIGH, edgecolor="white", linewidth=0.55, zorder=3)
        attenuation = 100 * sub.loc["p7_non_high", "attenuation_after_p7_high_removal"]
        ax.text(1.97, yi + 0.23, f"{attenuation:.1f}% attenuation", ha="right", va="center", fontsize=5.6, color=INK)
    ax.axvline(0, color="#9EA3A2", lw=0.7)
    ax.set_xlim(-0.10, 2.05)
    ax.set_ylim(-0.65, 1.65)
    ax.set_yticks([1, 0], [labels["model30"], labels["core12_post_external"]])
    ax.set_xlabel("High-minus-low patient-level effect")
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    clean(ax)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="o", linestyle="none", color=ALL, label="All malignant"),
            plt.Line2D([], [], marker="o", linestyle="none", color=NON_HIGH, label="P7-non-high"),
        ],
        frameon=False,
        ncol=2,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.0),
        borderaxespad=0,
        handletextpad=0.25,
        columnspacing=0.8,
    )
    return save_panel(fig, "Figure_4D_state_decomposition_Nicolle2019_Fig4f")[0]


def build_e() -> Path:
    frame = pd.read_csv(ROOT / "results/wave34_state_decomposition/wave34_state_patient_balanced_draws.tsv", sep="\t")
    summaries = []
    for signature, sub in frame.groupby("signature", sort=False):
        values = 100 * sub.attenuation_after_p7_high_removal.to_numpy(float)
        summaries.append(
            {
                "signature": signature,
                "q025": np.quantile(values, 0.025),
                "q25": np.quantile(values, 0.25),
                "median": np.quantile(values, 0.50),
                "q75": np.quantile(values, 0.75),
                "q975": np.quantile(values, 0.975),
                "n_draws": len(values),
                "fraction_non_high_smaller": sub.non_high_smaller_than_all.mean(),
            }
        )
    source = pd.DataFrame(summaries)
    order = ["model30", "core12_post_external"]
    source = source.set_index("signature").loc[order].reset_index()
    source.to_csv(RESULTS / "Figure_4E_source.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(3.18, 2.15))
    y = np.array([1, 0])
    colors = [MODEL30, CORE12]
    for yi, color, row in zip(y, colors, source.itertuples(index=False)):
        ax.plot([row.q025, row.q975], [yi, yi], color=color, lw=1.1, zorder=1)
        ax.plot([row.q25, row.q75], [yi, yi], color=color, lw=5.0, solid_capstyle="round", zorder=2)
        ax.scatter(row.median, yi, s=32, color=color, edgecolor="white", linewidth=0.55, zorder=3)
        ax.text(101.5, yi + 0.22, f"median {row.median:.1f}%", ha="right", va="center", fontsize=5.6, color=INK)
    ax.axvline(50, color="#9EA3A2", lw=0.7, ls="--")
    ax.set_xlim(45, 103)
    ax.set_ylim(-0.65, 1.65)
    ax.set_yticks(y, ["model30", "core12\n(post-external)"])
    ax.set_xlabel("Attenuation after P7-high removal (%)")
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    clean(ax)
    ax.text(0.01, 0.02, "200 deterministic draws; line = 2.5th–97.5th percentile", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=5.1, color=GRAY)
    return save_panel(fig, "Figure_4E_patient_balanced_interval_forest")[0]


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, Path, Path]:
    placements = {
        "A": (7.0, 4.0, 156.0, 96.0),
        "B": (5.0, 105.0, 77.0, 53.0),
        "C": (88.0, 105.0, 77.0, 53.0),
        "D": (5.0, 164.0, 77.0, 56.0),
        "E": (88.0, 164.0, 77.0, 56.0),
    }
    letters = {"A": (1.5, 8.0), "B": (1.5, 109.0), "C": (84.5, 109.0), "D": (1.5, 168.0), "E": (84.5, 168.0)}
    doc = fitz.open()
    page = doc.new_page(width=WIDTH_MM * PT_PER_MM, height=HEIGHT_MM * PT_PER_MM)
    for label, source_path in panel_paths.items():
        source = fitz.open(source_path)
        x, y, w, h = placements[label]
        page.show_pdf_page(
            fitz.Rect(x * PT_PER_MM, y * PT_PER_MM, (x + w) * PT_PER_MM, (y + h) * PT_PER_MM),
            source,
            0,
            keep_proportion=True,
        )
        source.close()
    bold_font = font_manager.findfont(font_manager.FontProperties(family="Arial", weight="bold"), fallback_to_default=True)
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    for label, (x, y) in letters.items():
        page.insert_text((x * PT_PER_MM, y * PT_PER_MM), label, fontname="ArialBoldEmbedded", fontsize=10.5, color=(0.08, 0.08, 0.08))

    pdf = OUT / "Figure_4_170x225mm_JTM_wave34_proliferation_dominance_v1.pdf"
    png = OUT / "Figure_4_170x225mm_JTM_wave34_proliferation_dominance_v1.png"
    tiff = OUT / "Figure_4_170x225mm_JTM_wave34_proliferation_dominance_v1.tiff"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()
    rendered = fitz.open(pdf)
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(png, dpi=(300, 300))
    pix = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(tiff, dpi=(600, 600), compression="tiff_lzw")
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
    unembedded = sorted({font[3] for font in fonts if font[0] == 0 or font[2] in {"Type1", "MMType1"}})
    doc.close()
    forbidden_patterns = [r"\bprovisional\b", r"\bNE\b", r"\bnot evaluable\b"]
    forbidden = [pattern for pattern in forbidden_patterns if re.search(pattern, text, flags=re.IGNORECASE)]
    checks = {
        "single_page": True,
        "width_170mm": abs(rect.width / PT_PER_MM - WIDTH_MM) < 0.2,
        "height_225mm": abs(rect.height / PT_PER_MM - HEIGHT_MM) < 0.2,
        "panel_letters_A_to_E": all(letter in text for letter in "ABCDE"),
        "zero_text_spans_outside": len(outside) == 0,
        "all_fonts_embedded": len(unembedded) == 0,
        "zero_forbidden_markers": len(forbidden) == 0,
        "all_outputs_exist": all(path.exists() for path in outputs),
    }
    if not all(checks.values()):
        raise RuntimeError(json.dumps({"checks": checks, "outside": outside, "unembedded": unembedded, "forbidden": forbidden}, indent=2))
    manifest = []
    prototypes = {
        "A": "Nicolle et al. 2019 Nature Communications Figure 4f multi-row coefficient forest",
        "B": "Nicolle et al. 2019 Nature Communications Figure 4f paired effect/table grammar",
        "C": "Su et al. 2024 Communications Biology Figure 1b patient-composition grammar",
        "D": "Nicolle et al. 2019 Nature Communications Figure 4f paired effect grammar",
        "E": "Published bootstrap interval/forest grammar",
    }
    for label, path in panel_paths.items():
        manifest.append(
            {
                "panel": label,
                "source_pdf": str(path.relative_to(ROOT)),
                "source_sha256": sha256(path),
                "published_prototype": prototypes[label],
                "analysis_values_changed": False,
            }
        )
    pd.DataFrame(manifest).to_csv(RESULTS / "wave34_figure4_panel_manifest.tsv", sep="\t", index=False)
    metadata = {
        "width_mm": WIDTH_MM,
        "height_mm": HEIGHT_MM,
        "panel_count": 5,
        "vector_pdf": True,
        "dpi_png": 300,
        "dpi_tiff": 600,
        "statistics_refit": False,
        "checks": checks,
        "outputs": [str(path.relative_to(ROOT)) for path in outputs],
    }
    (RESULTS / "wave34_figure4_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    configure()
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
