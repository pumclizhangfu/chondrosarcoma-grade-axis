#!/usr/bin/env python3
"""Wave 42 Figure 3: unified high-end literature-locked external validation.

Wave 42 reduces title weight and palette fragmentation, gives the locked
external result visual priority, and redraws the cohort summary as an open
Nicolle/Cochrane-style table-forest. The analysis values are frozen; this is a
display-only revision.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Polygon, Rectangle
import numpy as np
import pandas as pd
from PIL import Image, ImageOps


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4
PAPER = "#FFFFFF"
INK = "#111111"
TEAL = "#009671"
TEAL_LIGHT = "#C0DCD5"
CONTEXT = "#6F6F6F"
POOLED_BAND = "#E8E8E8"
CONTEXT_BAND = "#F7F7F7"
RULE = "#BEBEBE"

OUT = ROOT / "figures" / "jtm_main_figure3_wave42"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave42_figure3"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)


def load_wave41():
    source = ROOT / "scripts" / "wave41" / "01_build_figure3_balanced_external_transfer.py"
    spec = importlib.util.spec_from_file_location("wave41_figure3", source)
    if spec is None or spec.loader is None:
        raise RuntimeError("Cannot load Wave41 Figure 3 renderer")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.OUT = OUT
    module.PANELS = PANELS
    module.RESULTS = RESULTS
    return module


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 5.6,
            "axes.labelsize": 5.4,
            "xtick.labelsize": 4.9,
            "ytick.labelsize": 4.9,
            "axes.linewidth": 0.50,
            "xtick.major.width": 0.45,
            "ytick.major.width": 0.45,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )


def save_custom_panel(
    fig: plt.Figure, stem: str, width_mm: float, height_mm: float
) -> list[Path]:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.set_size_inches(width_mm * MM, height_mm * MM)
    fig.savefig(pdf, facecolor=PAPER)
    fig.savefig(png, dpi=600, facecolor=PAPER)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, compression="tiff_lzw", dpi=(600, 600))
    return [pdf, png, tiff]


def build_panel_c_teal(metrics: pd.DataFrame) -> tuple[list[Path], np.ndarray]:
    table = pd.read_csv(
        ROOT / "results" / "gate6" / "gate6_external_confusion_matrix.tsv",
        sep="\t",
    )
    confusion = table[["predicted_G2", "predicted_G3"]].to_numpy(int)
    assert confusion.tolist() == [[26, 3], [13, 5]]
    sensitivity = float(metrics.loc["Sensitivity", "estimate"])
    specificity = float(metrics.loc["Specificity", "estimate"])
    cmap = LinearSegmentedColormap.from_list(
        "bock_teal_counts", [PAPER, TEAL_LIGHT, TEAL], N=256
    )

    fig, ax = plt.subplots(figsize=(76 * MM, 48 * MM))
    ax.imshow(
        confusion,
        cmap=cmap,
        norm=Normalize(vmin=0, vmax=26),
        interpolation="none",
    )
    for row in range(2):
        for column in range(2):
            value = int(confusion[row, column])
            ax.text(
                column,
                row,
                str(value),
                ha="center",
                va="center",
                fontsize=6.8,
                color=PAPER if value >= 18 else INK,
            )
    ax.set_xticks([0, 1], ["Predicted G2", "Predicted G3"])
    ax.set_yticks([0, 1], ["Actual G2", "Actual G3"])
    ax.tick_params(length=0, pad=1.8, labelsize=4.9)
    ax.set_xlabel(
        f"Threshold 0.525   Sens {sensitivity:.3f}   Spec {specificity:.3f}",
        fontsize=4.8,
        labelpad=2.5,
    )
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.subplots_adjust(left=0.18, right=0.96, bottom=0.22, top=0.98)
    return save_custom_panel(fig, "Figure_3C_teal_confusion_matrix", 76, 48), confusion


def prepare_forest_data() -> pd.DataFrame:
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        from wave2_figure3_nicolle2019_table_forests import prepare_module_data
        frame = prepare_module_data()
    finally:
        sys.path.pop(0)
    assert len(frame) == 10
    frame.to_csv(RESULTS / "Figure_3E_wave42_source.tsv", sep="\t", index=False)
    return frame


def effect_x(value: float, xmin: float, xmax: float, left: float, right: float) -> float:
    return left + (value - xmin) / (xmax - xmin) * (right - left)


def build_panel_e(frame: pd.DataFrame) -> list[Path]:
    width_mm, height_mm = 160.0, 84.0
    fig, ax = plt.subplots(figsize=(width_mm * MM, height_mm * MM))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    header_y = 0.935
    data_top, data_bottom = 0.865, 0.135
    row_h = (data_top - data_bottom) / len(frame)
    program_x, cohort_x, n_x = 0.012, 0.108, 0.357
    forest_left, forest_right = 0.405, 0.615
    numeric_x, p_x = 0.642, 0.985
    xmin, xmax = -3.0, 6.0

    headers = [
        (program_x, "Program", "left"),
        (cohort_x, "Cohort", "left"),
        (n_x, "n low/high", "center"),
        ((forest_left + forest_right) / 2, "Hedges g", "center"),
        (numeric_x, "Estimate (95% CI)", "left"),
        (p_x, "$P$", "right"),
    ]
    for x, label, align in headers:
        ax.text(
            x,
            header_y,
            label,
            ha=align,
            va="center",
            fontsize=5.3,
            fontweight="bold" if label != "$P$" else "normal",
            color=INK,
        )
    ax.plot([0.006, 0.994], [0.895, 0.895], color=RULE, linewidth=0.55)

    null_x = effect_x(0, xmin, xmax, forest_left, forest_right)
    ax.plot(
        [null_x, null_x],
        [data_bottom, data_top],
        color=CONTEXT,
        linestyle=(0, (4, 3)),
        linewidth=0.55,
        zorder=1,
    )

    study_variances = frame.loc[frame["row_type"] == "study", "variance"].dropna()
    precisions = 1 / study_variances
    precision_min, precision_max = float(precisions.min()), float(precisions.max())

    for index, row in frame.iterrows():
        y_top = data_top - index * row_h
        y_bottom = y_top - row_h
        y = (y_top + y_bottom) / 2
        is_primary = row["cohort"] in {"E-MTAB-7264", "GSE299759"}
        is_context = row["row_type"] == "context" or row["cohort"] == "GSE303334"
        is_pooled = row["row_type"] == "pooled"

        if is_pooled:
            ax.add_patch(
                Rectangle(
                    (0.006, y_bottom),
                    0.988,
                    row_h,
                    facecolor=POOLED_BAND,
                    edgecolor="none",
                    zorder=0,
                )
            )
        elif is_context:
            ax.add_patch(
                Rectangle(
                    (0.006, y_bottom),
                    0.988,
                    row_h,
                    facecolor=CONTEXT_BAND,
                    edgecolor="none",
                    zorder=0,
                )
            )

        first_in_program = index == 0 or frame.iloc[index - 1]["module"] != row["module"]
        if first_in_program:
            ax.text(
                program_x,
                y,
                row["module_label"],
                ha="left",
                va="center",
                fontsize=5.0,
                fontweight="bold",
                color=INK,
            )

        label_color = CONTEXT if is_context else INK
        label_weight = "bold" if is_pooled else "normal"
        ax.text(
            cohort_x,
            y,
            row["cohort_label"],
            ha="left",
            va="center",
            fontsize=4.85,
            fontweight=label_weight,
            color=label_color,
        )
        ax.text(
            n_x,
            y,
            row["n_label"],
            ha="center",
            va="center",
            fontsize=4.75,
            color=label_color,
        )

        x_low = effect_x(float(row["ci_low"]), xmin, xmax, forest_left, forest_right)
        x_high = effect_x(float(row["ci_high"]), xmin, xmax, forest_left, forest_right)
        x_mid = effect_x(float(row["g"]), xmin, xmax, forest_left, forest_right)
        if is_pooled:
            diamond_height = row_h * 0.22
            ax.add_patch(
                Polygon(
                    [
                        (x_low, y),
                        (x_mid, y + diamond_height),
                        (x_high, y),
                        (x_mid, y - diamond_height),
                    ],
                    closed=True,
                    facecolor=INK,
                    edgecolor=INK,
                    linewidth=0.45,
                    zorder=4,
                )
            )
        else:
            interval_color = INK if is_primary else CONTEXT
            ax.plot(
                [x_low, x_high],
                [y, y],
                color=interval_color,
                linewidth=0.68,
                solid_capstyle="butt",
                zorder=2,
            )
            if is_primary:
                precision = 1 / float(row["variance"])
                marker_size = (
                    3.4
                    if precision_max == precision_min
                    else 3.1
                    + 1.0
                    * (precision - precision_min)
                    / (precision_max - precision_min)
                )
                ax.plot(
                    x_mid,
                    y,
                    marker="s",
                    markersize=marker_size,
                    markerfacecolor=TEAL,
                    markeredgecolor=TEAL,
                    markeredgewidth=0.35,
                    zorder=4,
                )
            elif row["row_type"] == "context":
                ax.plot(
                    x_mid,
                    y,
                    marker="s",
                    markersize=3.6,
                    markerfacecolor=PAPER,
                    markeredgecolor=CONTEXT,
                    markeredgewidth=0.75,
                    zorder=4,
                )
            else:
                ax.plot(
                    x_mid,
                    y,
                    marker="s",
                    markersize=3.5,
                    markerfacecolor=CONTEXT,
                    markeredgecolor=CONTEXT,
                    markeredgewidth=0.35,
                    zorder=4,
                )

        effect_label = f"{row['g']:.2f} ({row['ci_low']:.2f}, {row['ci_high']:.2f})"
        if is_pooled:
            effect_label += f"; I\u00b2={row['I2_percent']:.1f}%"
        ax.text(
            numeric_x,
            y,
            effect_label,
            ha="left",
            va="center",
            fontsize=4.65,
            fontweight=label_weight,
            color=label_color,
        )
        ax.text(
            p_x,
            y,
            row["p_label"],
            ha="right",
            va="center",
            fontsize=4.70,
            color=label_color,
        )

        if index == 4:
            ax.plot([0.006, 0.994], [y_bottom, y_bottom], color=RULE, linewidth=0.60)

    axis_y = 0.095
    ax.plot([forest_left, forest_right], [axis_y, axis_y], color=INK, linewidth=0.40)
    for tick in [-2, 0, 2, 4, 6]:
        x = effect_x(tick, xmin, xmax, forest_left, forest_right)
        ax.plot([x, x], [axis_y, axis_y + 0.010], color=INK, linewidth=0.40)
        ax.text(x, axis_y - 0.020, str(tick), ha="center", va="top", fontsize=4.4, color=INK)

    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    return save_custom_panel(fig, "Figure_3E_open_grouped_forest", width_mm, height_mm)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def assemble(panel_map: dict[str, Path]) -> tuple[list[Path], dict[str, object]]:
    width_mm, height_mm = 170.0, 225.0
    placements = {
        "A": (5.5, 8.0, 76.0, 62.0),
        "B": (88.5, 8.0, 76.0, 62.0),
        "C": (5.5, 78.0, 76.0, 48.0),
        "D": (88.5, 78.0, 76.0, 48.0),
        "E": (5.0, 137.0, 160.0, 84.0),
    }
    doc = fitz.open()
    page = doc.new_page(width=width_mm * PT_PER_MM, height=height_mm * PT_PER_MM)
    for label, (x, y, width, height) in placements.items():
        source = fitz.open(panel_map[label])
        page.show_pdf_page(
            fitz.Rect(
                x * PT_PER_MM,
                y * PT_PER_MM,
                (x + width) * PT_PER_MM,
                (y + height) * PT_PER_MM,
            ),
            source,
            0,
            keep_proportion=False,
        )
        source.close()

    bold_font = font_manager.findfont(
        font_manager.FontProperties(family="Arial", weight="bold"),
        fallback_to_default=True,
    )
    page.insert_font(fontname="ArialBoldEmbedded", fontfile=bold_font)
    headings = {
        "A": (1.3, 5.6, 6.3, "External probabilities"),
        "B": (84.3, 5.6, 89.3, "External ROC"),
        "C": (1.3, 75.6, 6.3, "Frozen threshold"),
        "D": (84.3, 75.6, 89.3, "Post-hoc rank ROC"),
        "E": (1.3, 134.6, 6.3, "Cross-cohort effects"),
    }
    for label, (letter_x, y, title_x, title) in headings.items():
        page.insert_text(
            (letter_x * PT_PER_MM, y * PT_PER_MM),
            label,
            fontname="ArialBoldEmbedded",
            fontsize=9.5,
            color=(0.06, 0.06, 0.06),
        )
        page.insert_text(
            (title_x * PT_PER_MM, y * PT_PER_MM),
            title,
            fontname="ArialBoldEmbedded",
            fontsize=6.4,
            color=(0.09, 0.09, 0.09),
        )

    pdf = OUT / "Figure_3_170x225mm_JTM_wave42_highend_v1.pdf"
    png = OUT / "Figure_3_170x225mm_JTM_wave42_highend_v1.png"
    tiff = OUT / "Figure_3_170x225mm_JTM_wave42_highend_v1.tiff"
    gray = OUT / "Figure_3_wave42_grayscale_check.png"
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
    w41 = load_wave41()
    w41.configure()
    frame = w41.external_data()
    metrics = w41.metric_table()

    w41.PANEL_W, w41.PANEL_H = 76.0, 62.0
    a_files, a_summary = w41.build_panel_a(frame)
    b_files, b_bands = w41.build_panel_b(frame, metrics)

    c_files, confusion = build_panel_c_teal(metrics)

    w41.PANEL_W, w41.PANEL_H = 76.0, 48.0
    d_files, d_roc, d_metric = w41.build_panel_d()

    forest = prepare_forest_data()
    e_files = build_panel_e(forest)
    panel_map = {
        "A": a_files[0],
        "B": b_files[0],
        "C": c_files[0],
        "D": d_files[0],
        "E": e_files[0],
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
        ("A_all_47_patients", len(frame) == 47, len(frame)),
        ("A_threshold_frozen", abs(a_summary["threshold"] - 0.525304) < 1e-12, a_summary["threshold"]),
        ("B_auc_frozen", abs(auc - 0.6954022988505747) < 1e-12, auc),
        ("B_bootstrap_envelope_preserved", len(b_bands) == 201, len(b_bands)),
        ("C_counts_frozen", confusion.tolist() == [[26, 3], [13, 5]], confusion.tolist()),
        ("C_operating_metrics_frozen", abs(sens - 0.2777777777777778) < 1e-12 and abs(spec - 0.896551724137931) < 1e-12, f"{sens};{spec}"),
        ("D_rank_auc_frozen", abs(float(d_metric["estimate"]) - 0.683908045977011) < 1e-12, float(d_metric["estimate"])),
        ("D_complete_roc_source", len(d_roc) == 49, len(d_roc)),
        ("E_all_10_rows", len(forest) == 10, len(forest)),
        ("E_two_programs", forest["module"].nunique() == 2, forest["module"].nunique()),
        ("E_primary_context_pooled_retained", set(forest["row_type"]) == {"study", "context", "pooled"}, sorted(forest["row_type"].unique())),
        ("all_panel_tags", all(tag in text for tag in "ABCDE"), "ABCDE"),
        ("page_width_170mm", abs(rect.width / PT_PER_MM - 170) < 0.2, rect.width / PT_PER_MM),
        ("page_height_225mm", abs(rect.height / PT_PER_MM - 225) < 0.2, rect.height / PT_PER_MM),
        ("no_text_outside", len(outside) == 0, len(outside)),
        ("no_forbidden_markers", len(forbidden) == 0, ";".join(forbidden)),
        ("fonts_embedded", len(fonts) > 0, ";".join(fonts)),
        ("all_outputs_exist", all(path.exists() for path in a_files + b_files + c_files + d_files + e_files + composite_files), len(a_files + b_files + c_files + d_files + e_files + composite_files)),
    ]
    qc = pd.DataFrame(checks, columns=["check", "pass", "observed"])
    qc.to_csv(RESULTS / "Figure_3_wave42_qc.tsv", sep="\t", index=False)
    with (RESULTS / "Figure_3_wave42_geometry.json").open("w") as handle:
        json.dump(geometry, handle, indent=2)

    prototypes = {
        "A": "Guler 2020 Fig.4c/f + Xu 2026 deep-brick palette",
        "B": "Bock 2024 Fig.2",
        "C": "Gate6 confusion matrix + Bock 2024 sequential teal roles",
        "D": "Xu 2026 ROC convention",
        "E": "Nicolle 2019 Fig.4f + standard forest convention",
        "COMPOSITE": "Unified literature-locked evidence hierarchy",
    }
    manifest_rows = []
    for label, files in [
        ("A", a_files),
        ("B", b_files),
        ("C", c_files),
        ("D", d_files),
        ("E", e_files),
        ("COMPOSITE", composite_files),
    ]:
        for path in files:
            manifest_rows.append(
                {
                    "panel": label,
                    "file": str(path.relative_to(ROOT)),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                    "published_prototype": prototypes[label],
                    "analysis_values_changed": False,
                }
            )
    pd.DataFrame(manifest_rows).to_csv(
        RESULTS / "Figure_3_wave42_manifest.tsv", sep="\t", index=False
    )
    if not bool(qc["pass"].all()):
        raise RuntimeError(qc.loc[~qc["pass"]].to_string(index=False))
    print(
        "WAVE42_FIGURE3_READY",
        f"47 patients; AUC={auc:.3f};",
        f"forest rows={len(forest)};",
        f"{len(qc)} QC checks passed",
    )


if __name__ == "__main__":
    main()
