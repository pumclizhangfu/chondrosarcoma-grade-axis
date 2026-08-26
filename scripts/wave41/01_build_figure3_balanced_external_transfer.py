#!/usr/bin/env python3
"""Wave 41 Figure 3: balanced external-transfer and heterogeneity display.

The upper field is a 2x2 matrix of the locked external result, operating point,
and post-external rank-score sensitivity. The lower field is the unchanged
Nicolle-style cross-cohort table-forest. All calculations are read from frozen
Gate 6/Gate 20/Gate 21/Gate 23 outputs; no model is refit or retuned.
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
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd
from PIL import Image, ImageOps
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_curve


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4
PAPER = "#FFFFFF"
INK = "#222222"
PANEL_W, PANEL_H = 70.0, 58.0

GULER_G2 = "#C1C1C1"
GULER_POINT = "#404040"
GULER_THRESHOLD = "#BFBFBF"
XU_DEEP_BRICK = "#A63C1C"

BOCK_INK = "#4D4D4F"
BOCK_GRID = "#D1D3D4"
BOCK_MODEL = "#009671"
BOCK_BAND = "#C0DCD5"
BOCK_DIAGONAL = "#8C8C8C"

XU_BLUE = "#2166AC"
XU_NEUTRAL = "#737373"

OUT = ROOT / "figures" / "jtm_main_figure3_wave41"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave41_figure3"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

E_SOURCE = (
    ROOT
    / "figures"
    / "jtm_main_figure3_wave3"
    / "forest_panels"
    / "Figure_3D_module_table_forest_Nicolle2019_Fig4f.pdf"
)


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 6.0,
            "axes.labelsize": 5.8,
            "xtick.labelsize": 5.2,
            "ytick.labelsize": 5.2,
            "axes.linewidth": 0.55,
            "xtick.major.width": 0.50,
            "ytick.major.width": 0.50,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )


def save_panel(fig: plt.Figure, stem: str) -> list[Path]:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.set_size_inches(PANEL_W * MM, PANEL_H * MM)
    fig.savefig(pdf, facecolor=PAPER)
    fig.savefig(png, dpi=600, facecolor=PAPER)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, compression="tiff_lzw", dpi=(600, 600))
    return [pdf, png, tiff]


def external_data() -> pd.DataFrame:
    frame = pd.read_csv(
        ROOT / "results" / "gate6" / "gate6_external_evaluated_predictions.tsv",
        sep="\t",
    )
    frame = frame[frame["grade_canonical"].isin(["G2", "G3"])].copy()
    assert len(frame) == 47
    assert frame["sample_id"].nunique() == 47
    assert frame["grade_canonical"].value_counts().to_dict() == {"G2": 29, "G3": 18}
    return frame


def metric_table() -> pd.DataFrame:
    return pd.read_csv(
        ROOT
        / "results"
        / "gate6"
        / "gate6_external_metrics_with_bootstrap_ci.tsv",
        sep="\t",
    ).set_index("metric")


def build_panel_a(frame: pd.DataFrame) -> tuple[list[Path], dict[str, float]]:
    groups = [
        frame.loc[frame["grade_canonical"] == grade, "calibrated_probability_G3"].to_numpy(float)
        for grade in ["G2", "G3"]
    ]
    test = mannwhitneyu(groups[0], groups[1], alternative="two-sided", method="asymptotic")
    threshold = 0.525304

    fig, ax = plt.subplots(figsize=(PANEL_W * MM, PANEL_H * MM))
    boxes = ax.boxplot(
        groups,
        positions=[0, 1],
        widths=0.48,
        patch_artist=True,
        showfliers=False,
        whis=1.5,
        boxprops={"linewidth": 0.75, "edgecolor": "#000000"},
        medianprops={"linewidth": 0.95, "color": "#000000"},
        whiskerprops={"linewidth": 0.70, "color": "#000000"},
        capprops={"linewidth": 0.70, "color": "#000000"},
    )
    for patch, color in zip(boxes["boxes"], [GULER_G2, XU_DEEP_BRICK]):
        patch.set_facecolor(color)

    rng = np.random.default_rng(20260822)
    for position, values in enumerate(groups):
        jitter = rng.uniform(-0.15, 0.15, len(values))
        ax.scatter(
            np.full(len(values), position) + jitter,
            values,
            s=8.0,
            facecolor=GULER_POINT,
            edgecolor="none",
            alpha=0.72,
            zorder=3,
        )
    ax.axhline(
        threshold,
        color=GULER_THRESHOLD,
        linestyle=(0, (3, 2)),
        linewidth=0.80,
        zorder=1,
    )
    ax.text(
        0.02,
        0.90,
        "Frozen threshold 0.525",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=5.2,
        color=GULER_POINT,
    )
    ax.text(
        0.98,
        0.98,
        f"Descriptive $P$={test.pvalue:.3f}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=5.2,
        color=INK,
    )
    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(0, 1.02)
    ax.set_xticks([0, 1], ["G2\n($n$=29)", "G3\n($n$=18)"])
    ax.set_xlabel("Histological grade", labelpad=1.5)
    ax.set_ylabel("Frozen probability of G3")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.1, pad=1.0)
    fig.subplots_adjust(left=0.17, right=0.97, bottom=0.22, top=0.96)
    files = save_panel(fig, "Figure_3A_external_probability_Guler_Xu_deepbrick")
    return files, {"p": float(test.pvalue), "threshold": threshold}


def style_bock_axis(ax: plt.Axes) -> None:
    ax.set_facecolor(PAPER)
    ax.grid(True, color=BOCK_GRID, linewidth=0.50)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color(BOCK_GRID)
        spine.set_linewidth(0.65)
    ax.tick_params(colors=BOCK_INK, width=0.50, length=2.0, pad=1.0)
    ax.xaxis.label.set_color(BOCK_INK)
    ax.yaxis.label.set_color(BOCK_INK)


def build_panel_b(frame: pd.DataFrame, metrics: pd.DataFrame) -> tuple[list[Path], pd.DataFrame]:
    bands = pd.read_csv(
        ROOT
        / "results"
        / "figure_template_audit"
        / "wave3_sources"
        / "Figure_3AB_external_curve_bands.tsv",
        sep="\t",
    )
    y = frame["outcome_G3"].to_numpy(int)
    probability = frame["calibrated_probability_G3"].to_numpy(float)
    fpr, tpr, _ = roc_curve(y, probability)
    auc_row = metrics.loc["AUROC"]

    fig, ax = plt.subplots(figsize=(PANEL_W * MM, PANEL_H * MM))
    style_bock_axis(ax)
    ax.fill_between(
        bands["fpr"],
        bands["roc_low"],
        bands["roc_high"],
        color=BOCK_BAND,
        alpha=0.70,
        linewidth=0,
    )
    ax.step(fpr, tpr, where="post", color=BOCK_MODEL, linewidth=1.25)
    ax.plot([0, 1], [0, 1], color=BOCK_DIAGONAL, linestyle="--", linewidth=0.70)
    ax.set(xlim=(0, 1), ylim=(0, 1.02), xlabel="1 - Specificity", ylabel="Sensitivity")
    ax.text(
        0.97,
        0.05,
        f"AUROC {auc_row['estimate']:.3f}\n95% CI {auc_row['bootstrap_ci_low']:.3f}\u2013{auc_row['bootstrap_ci_high']:.3f}\n$N$=47",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.1,
        color=BOCK_INK,
    )
    fig.subplots_adjust(left=0.16, right=0.97, bottom=0.17, top=0.96)
    return save_panel(fig, "Figure_3B_external_ROC_Bock2024_Fig2_target"), bands


def build_panel_c(metrics: pd.DataFrame) -> tuple[list[Path], np.ndarray]:
    table = pd.read_csv(
        ROOT / "results" / "gate6" / "gate6_external_confusion_matrix.tsv",
        sep="\t",
    )
    confusion = table[["predicted_G2", "predicted_G3"]].to_numpy(int)
    assert confusion.tolist() == [[26, 3], [13, 5]]
    sensitivity = float(metrics.loc["Sensitivity", "estimate"])
    specificity = float(metrics.loc["Specificity", "estimate"])

    fig, ax = plt.subplots(figsize=(PANEL_W * MM, PANEL_H * MM))
    ax.imshow(confusion, cmap="Blues", norm=Normalize(vmin=0, vmax=26), interpolation="none")
    for row in range(2):
        for column in range(2):
            value = int(confusion[row, column])
            ax.text(
                column,
                row,
                str(value),
                ha="center",
                va="center",
                fontsize=7.0,
                color=PAPER if value >= 18 else INK,
            )
    ax.set_xticks([0, 1], ["Predicted G2", "Predicted G3"])
    ax.set_yticks([0, 1], ["Actual G2", "Actual G3"])
    ax.tick_params(length=0, pad=2.0, labelsize=5.2)
    ax.set_xlabel(
        f"Frozen threshold 0.525\nSensitivity {sensitivity:.3f}  |  Specificity {specificity:.3f}",
        fontsize=5.1,
        labelpad=3.0,
    )
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=0.17, right=0.96, bottom=0.23, top=0.97)
    return save_panel(fig, "Figure_3C_confusion_matrix_operating_point"), confusion


def build_panel_d() -> tuple[list[Path], pd.DataFrame, pd.Series]:
    roc = pd.read_csv(
        ROOT / "results" / "gate20" / "gate20_single_sample_rank_roc_source.tsv",
        sep="\t",
    )
    metrics = pd.read_csv(
        ROOT / "results" / "gate20" / "gate20_single_sample_rank_metrics.tsv",
        sep="\t",
    )
    row = metrics[
        (metrics["cohort"] == "GSE299759") & (metrics["metric"] == "AUROC")
    ].iloc[0]

    fig, ax = plt.subplots(figsize=(PANEL_W * MM, PANEL_H * MM))
    ax.plot([0, 1], [0, 1], color=XU_NEUTRAL, linestyle="--", linewidth=0.65)
    ax.step(roc["fpr"], roc["tpr"], where="post", color=XU_BLUE, linewidth=1.25)
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="1 - Specificity", ylabel="Sensitivity")
    ax.text(
        0.97,
        0.05,
        f"Within-sample rank score\nAUROC {row['estimate']:.3f}\n95% CI {row['bootstrap_ci_low']:.3f}\u2013{row['bootstrap_ci_high']:.3f}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.1,
        color=INK,
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.1, pad=1.0)
    fig.subplots_adjust(left=0.16, right=0.97, bottom=0.17, top=0.96)
    return save_panel(fig, "Figure_3D_rank_score_ROC_Xu2026_target"), roc, row


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def assemble(panel_pdfs: dict[str, Path]) -> tuple[list[Path], dict[str, object]]:
    width_mm, height_mm = 170.0, 225.0
    doc = fitz.open()
    page = doc.new_page(width=width_mm * PT_PER_MM, height=height_mm * PT_PER_MM)
    placements = {
        "A": (8.0, 8.5, 70.0, 58.0),
        "B": (93.0, 8.5, 70.0, 58.0),
        "C": (8.0, 75.0, 70.0, 58.0),
        "D": (93.0, 75.0, 70.0, 58.0),
        "E": (6.0, 142.0, 158.0, 80.0),
    }
    for label, (x, y, width, height) in placements.items():
        source = fitz.open(panel_pdfs[label])
        target = fitz.Rect(
            x * PT_PER_MM,
            y * PT_PER_MM,
            (x + width) * PT_PER_MM,
            (y + height) * PT_PER_MM,
        )
        page.show_pdf_page(
            target,
            source,
            0,
            keep_proportion=(label == "E"),
        )
        source.close()

    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    headers = {
        "A": (1.4, 6.0, 8.0, "Locked external probabilities"),
        "B": (86.4, 6.0, 93.0, "Locked external discrimination"),
        "C": (1.4, 72.5, 8.0, "Frozen-threshold operating point"),
        "D": (86.4, 72.5, 93.0, "Post-external rank-score sensitivity"),
        "E": (1.4, 139.5, 8.0, "Cross-cohort program effects"),
    }
    for label, (letter_x, y, title_x, title) in headers.items():
        page.insert_text(
            (letter_x * PT_PER_MM, y * PT_PER_MM),
            label,
            fontname="ArialBoldEmbedded",
            fontsize=10.5,
            color=(0.08, 0.08, 0.08),
        )
        page.insert_text(
            (title_x * PT_PER_MM, y * PT_PER_MM),
            title,
            fontname="ArialBoldEmbedded",
            fontsize=7.0,
            color=(0.10, 0.10, 0.10),
        )

    pdf = OUT / "Figure_3_170x225mm_JTM_wave41_balanced_external_transfer_v1.pdf"
    png = OUT / "Figure_3_170x225mm_JTM_wave41_balanced_external_transfer_v1.png"
    tiff = OUT / "Figure_3_170x225mm_JTM_wave41_balanced_external_transfer_v1.tiff"
    gray = OUT / "Figure_3_wave41_grayscale_check.png"
    doc.save(pdf, garbage=4, deflate=True)
    doc.close()

    rendered = fitz.open(pdf)
    pix300 = rendered[0].get_pixmap(matrix=fitz.Matrix(300 / 72, 300 / 72), alpha=False)
    image300 = Image.frombytes("RGB", (pix300.width, pix300.height), pix300.samples)
    image300.save(png, dpi=(300, 300))
    ImageOps.grayscale(image300).save(gray, dpi=(300, 300))
    pix600 = rendered[0].get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    Image.frombytes("RGB", (pix600.width, pix600.height), pix600.samples).save(
        tiff, compression="tiff_lzw", dpi=(600, 600)
    )
    rendered.close()
    return [pdf, png, tiff, gray], {
        "page_mm": [width_mm, height_mm],
        "placements_mm": placements,
        "pixel_size_300dpi": [pix300.width, pix300.height],
    }


def main() -> None:
    configure()
    if not E_SOURCE.exists():
        raise FileNotFoundError(E_SOURCE)
    frame = external_data()
    metrics = metric_table()
    a_files, a_summary = build_panel_a(frame)
    b_files, b_bands = build_panel_b(frame, metrics)
    c_files, confusion = build_panel_c(metrics)
    d_files, d_roc, d_metric = build_panel_d()
    panel_map = {
        "A": a_files[0],
        "B": b_files[0],
        "C": c_files[0],
        "D": d_files[0],
        "E": E_SOURCE,
    }
    composite_files, geometry = assemble(panel_map)

    doc = fitz.open(composite_files[0])
    page = doc[0]
    rect = page.rect
    text = page.get_text()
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
    fonts = sorted({font[3] for font in page.get_fonts(full=True)})
    doc.close()

    auc = float(metrics.loc["AUROC", "estimate"])
    sens = float(metrics.loc["Sensitivity", "estimate"])
    spec = float(metrics.loc["Specificity", "estimate"])
    forbidden = [
        pattern
        for pattern in [r"\bprovisional\b", r"\bNE\b", r"[\u2715\u2716\u274c]"]
        if re.search(pattern, text, flags=re.I)
    ]
    checks = [
        ("A_all_47_external_patients", len(frame) == 47, len(frame)),
        ("A_grade_counts_29_and_18", frame["grade_canonical"].value_counts().to_dict() == {"G2": 29, "G3": 18}, frame["grade_canonical"].value_counts().to_dict()),
        ("A_threshold_frozen", abs(a_summary["threshold"] - 0.525304) < 1e-12, a_summary["threshold"]),
        ("B_external_auc_frozen", abs(auc - 0.6954022988505747) < 1e-12, auc),
        ("B_stored_2000_bootstrap_envelope", len(b_bands) == 201, len(b_bands)),
        ("C_confusion_counts_frozen", confusion.tolist() == [[26, 3], [13, 5]], confusion.tolist()),
        ("C_sensitivity_frozen", abs(sens - 0.2777777777777778) < 1e-12, sens),
        ("C_specificity_frozen", abs(spec - 0.896551724137931) < 1e-12, spec),
        ("D_rank_auc_frozen", abs(float(d_metric["estimate"]) - 0.683908045977011) < 1e-12, float(d_metric["estimate"])),
        ("D_complete_roc_source", len(d_roc) >= 40 and d_roc.iloc[0]["fpr"] == 0 and d_roc.iloc[-1]["fpr"] == 1, len(d_roc)),
        ("E_source_unchanged", sha256(E_SOURCE) == "9660efcd1e31df3e6ca5a418271a5cdee150d251ba593655e275ed73edd274c5", sha256(E_SOURCE)),
        ("all_panel_tags_A_to_E", all(tag in text for tag in "ABCDE"), "ABCDE"),
        ("page_width_170mm", abs(rect.width / PT_PER_MM - 170) < 0.2, rect.width / PT_PER_MM),
        ("page_height_225mm", abs(rect.height / PT_PER_MM - 225) < 0.2, rect.height / PT_PER_MM),
        ("no_text_outside", len(outside) == 0, len(outside)),
        ("no_forbidden_markers", len(forbidden) == 0, ";".join(forbidden)),
        ("fonts_embedded", len(fonts) > 0, ";".join(fonts)),
        ("all_outputs_exist", all(path.exists() for path in a_files + b_files + c_files + d_files + composite_files), len(a_files + b_files + c_files + d_files + composite_files)),
    ]
    qc = pd.DataFrame(checks, columns=["check", "pass", "observed"])
    qc.to_csv(RESULTS / "Figure_3_wave41_qc.tsv", sep="\t", index=False)
    with (RESULTS / "Figure_3_wave41_geometry.json").open("w") as handle:
        json.dump(geometry, handle, indent=2)

    rows = []
    prototype = {
        "A": "Guler 2020 Fig.4c/f grammar + Xu 2026 deep-brick palette",
        "B": "Bock 2024 Fig.2 ROC grammar",
        "C": "Gate6 standard published confusion-matrix grammar",
        "D": "Xu 2026 classifier ROC convention",
        "E": "Nicolle 2019 Fig.4f table-forest",
        "COMPOSITE": "Balanced literature-locked five-panel assembly",
    }
    for label, files in [
        ("A", a_files),
        ("B", b_files),
        ("C", c_files),
        ("D", d_files),
        ("E", [E_SOURCE]),
        ("COMPOSITE", composite_files),
    ]:
        for path in files:
            rows.append(
                {
                    "panel": label,
                    "file": str(path.relative_to(ROOT)),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                    "published_prototype": prototype[label],
                    "analysis_values_changed": False,
                }
            )
    pd.DataFrame(rows).to_csv(
        RESULTS / "Figure_3_wave41_manifest.tsv", sep="\t", index=False
    )
    if not bool(qc["pass"].all()):
        raise RuntimeError(qc.loc[~qc["pass"]].to_string(index=False))
    print(
        "WAVE41_FIGURE3_READY",
        f"47 external patients; AUC={auc:.3f};",
        f"rank AUC={float(d_metric['estimate']):.3f};",
        f"{len(qc)} QC checks passed",
    )


if __name__ == "__main__":
    main()
