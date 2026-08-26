#!/usr/bin/env python3
"""Build the Wave60 narrative-layout Figure 6 candidate.

This pass changes composition, physical panel dimensions, and color hierarchy
only.  All frozen source values and previously selected plot grammars remain
unchanged.
"""

from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import fitz
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd
from PIL import Image


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4
W59_SCRIPT = ROOT / "scripts/wave59/01_build_figure6_unified_visual_system.py"
SPEC = importlib.util.spec_from_file_location("wave59_figure6", W59_SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot import {W59_SCRIPT}")
w59 = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(w59)
base = w59.base

FIGDIR = ROOT / "figures/jtm_main_figure6_wave60"
PANELDIR = FIGDIR / "panels"
RESULTDIR = ROOT / "results/wave60_figure6_narrative"

TUMOR = w59.TUMOR
PERITUMOR = w59.PERITUMOR
SIGNED_CMAP = w59.SIGNED_CMAP
INK = w59.INK
MUTED = w59.MUTED

# Exact dominant colors retained from Sharifnia et al. Nature Medicine 2019
# Figure 2a, restoring the quieter blue-purple drug-screen block.
E_POTENT = "#3953A4"
E_MID_DARK = "#8D8EC5"
E_MID_LIGHT = "#DAD7EC"
E_WEAK = "#F7F7FB"
E_MISSING = "#E2E2E2"

# Li et al. Nature Communications 2025 Figure 5A evidence-family colors.
F_CELL = "#E8F1F2"
F_COUNT = "#CEE2E8"
F_COVERAGE = PERITUMOR
F_MR = "#C97935"
F_COLOC_EVAL = "#A2BE6A"
F_COLOC_PASS = "#6F9632"
F_MISSING = "#D9D9D9"
F_JOINT = TUMOR
F_JOINT_BG = "#F5E9E9"


def save_panel(fig: plt.Figure, name: str) -> Path:
    return base.save_panel(fig, PANELDIR / name)


def build_a() -> Path:
    """Compact 138 x 50 mm opening heatmap; no forced full-width stretch."""
    source = pd.read_csv(w59.A_SOURCE, sep="\t")
    index = pd.MultiIndex.from_product(
        [w59.CASES, w59.REGIONS], names=["case_id", "region"]
    )
    matrix = (
        source.pivot(index=["case_id", "region"], columns="gene", values="gene_wise_z")
        .reindex(index=index, columns=w59.GENES)
        .T
    )
    if matrix.shape != (23, 8):
        raise ValueError(f"Unexpected A matrix dimensions: {matrix.shape}")

    fig = plt.figure(figsize=(138 * MM, 50 * MM), facecolor="white")
    ax = fig.add_axes([0.17, 0.105, 0.71, 0.80])
    image = ax.imshow(
        matrix.to_numpy(),
        aspect="auto",
        interpolation="nearest",
        cmap=SIGNED_CMAP,
        norm=TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2),
    )
    short = {
        "NMS22-289343": "NMS22",
        "NMS23-471": "NMS23",
        "S08-25548": "S08",
        "S10-479": "S10",
    }
    labels = [
        f"{short[case]}\n{'T' if region == 'tumor' else 'P'}"
        for case, region in matrix.columns
    ]
    ax.set_xticks(np.arange(len(labels)), labels, fontsize=5.2)
    ax.set_yticks(np.arange(len(w59.GENES)), w59.GENES, fontsize=4.8)
    ax.tick_params(axis="both", length=0, pad=1.2, colors=INK)
    for boundary in [
        len(w59.GENE_GROUPS["Proliferation"]) - 0.5,
        len(w59.GENE_GROUPS["Proliferation"])
        + len(w59.GENE_GROUPS["Immune"])
        - 0.5,
    ]:
        ax.axhline(boundary, color="white", lw=1.1)
    for xi, (_, region) in enumerate(matrix.columns):
        ax.add_patch(
            Rectangle(
                (xi - 0.39, -1.20),
                0.78,
                0.18,
                facecolor=TUMOR if region == "tumor" else PERITUMOR,
                edgecolor="none",
                clip_on=False,
            )
        )
    ax.set_ylim(len(w59.GENES) - 0.5, -1.42)
    for spine in ax.spines.values():
        spine.set_visible(False)

    cax = fig.add_axes([0.905, 0.25, 0.013, 0.50])
    cbar = fig.colorbar(image, cax=cax, ticks=[-2, 0, 2])
    cbar.set_label("gene-wise z", fontsize=5.1, labelpad=1.5)
    cbar.ax.tick_params(labelsize=5.0, length=1.8, width=0.45, pad=1.1)
    cbar.outline.set_linewidth(0.45)
    ax.legend(
        handles=[
            Line2D([], [], marker="s", linestyle="none", color=TUMOR, markersize=4.6, label="Tumor"),
            Line2D([], [], marker="s", linestyle="none", color=PERITUMOR, markersize=4.6, label="Peritumor"),
        ],
        frameon=False,
        ncol=2,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.015),
        borderaxespad=0,
        handletextpad=0.25,
        columnspacing=0.75,
        fontsize=5.3,
    )
    ax.text(
        1.0,
        1.025,
        "core12 coverage 4/12 genes",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.0,
        color=MUTED,
    )
    return save_panel(fig, "Figure_6A_narrative_compact_v1")


def build_e() -> Path:
    """Tall 94 x 84 mm Sharifnia-style drug-screen heatmap."""
    source = pd.read_csv(base.E_SOURCE, sep="\t")
    drugs = (
        source[["drug_order", "drug"]]
        .drop_duplicates()
        .sort_values("drug_order", kind="stable")["drug"]
        .tolist()
    )
    ordered_columns = (
        source[["column_order", "dataset", "model"]]
        .drop_duplicates()
        .sort_values("column_order", kind="stable")
    )
    columns = list(zip(ordered_columns["dataset"], ordered_columns["model"]))
    matrix = np.full((len(drugs), len(columns)), np.nan)
    for _, row in source.iterrows():
        if row["measurement_status"] == "MEASURED":
            matrix[int(row["drug_order"]) - 1, int(row["column_order"]) - 1] = float(
                row["auc_percentile"]
            )
    if matrix.shape != (20, 10) or np.isfinite(matrix).sum() != 198:
        raise ValueError("Unexpected E source dimensions or coverage")

    cmap = LinearSegmentedColormap.from_list(
        "sharifnia_fig2a", [E_POTENT, E_MID_DARK, E_MID_LIGHT, E_WEAK], N=256
    )
    cmap.set_bad(E_MISSING)
    fig = plt.figure(figsize=(94 * MM, 84 * MM), facecolor="white")
    ax = fig.add_axes([0.34, 0.15, 0.51, 0.76])
    mesh = ax.pcolormesh(
        np.arange(11),
        np.arange(21),
        matrix,
        cmap=cmap,
        vmin=0,
        vmax=1,
        shading="flat",
        edgecolors="white",
        linewidth=0.30,
    )
    ax.set_xlim(0, 10)
    ax.set_ylim(20, 0)
    ax.set_xticks(np.arange(10) + 0.5)
    ax.set_xticklabels(
        [model for _, model in columns],
        rotation=47,
        ha="right",
        rotation_mode="anchor",
        fontsize=5.0,
    )
    ax.set_yticks(np.arange(20) + 0.5)
    ax.set_yticklabels(drugs, fontsize=5.1)
    ax.tick_params(axis="both", length=0, pad=1.8, colors=INK)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.axvline(5, color="white", lw=2.5, zorder=4)
    ax.axvline(5, color="#B8B8B8", lw=0.42, zorder=5)
    ax.text(0.25, 1.015, "GDSC1", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.8)
    ax.text(0.75, 1.015, "GDSC2", transform=ax.transAxes, ha="center", va="bottom", fontsize=5.8)

    cax = fig.add_axes([0.895, 0.40, 0.017, 0.31])
    cbar = fig.colorbar(mesh, cax=cax, ticks=[0, 0.5, 1])
    cbar.ax.invert_yaxis()
    cbar.ax.tick_params(labelsize=4.8, width=0.4, length=1.8, pad=1.3)
    cbar.outline.set_linewidth(0.42)
    cbar.set_label("AUC percentile\nlower = more sensitive", fontsize=4.9, labelpad=2.0)
    fig.legend(
        handles=[Patch(facecolor=E_MISSING, edgecolor="#BEBEBE", linewidth=0.35, label="Not measured")],
        loc="upper left",
        bbox_to_anchor=(0.85, 0.32),
        frameon=False,
        fontsize=4.8,
        handlelength=0.85,
        handleheight=0.65,
        handletextpad=0.35,
        borderaxespad=0,
    )
    return save_panel(fig, "Figure_6E_narrative_Sharifnia2019_v1")


def build_f() -> Path:
    """Tall 61 x 84 mm Li-style categorical evidence matrix."""
    frame = pd.read_csv(base.F_SOURCE, sep="\t")
    columns = [
        ("signal_count", "Signal\ncount", "count"),
        ("mr_evaluable", "Tested", "coverage"),
        ("mr_nominal", "Nominal", "mr"),
        ("mr_fdr", "FDR", "mr"),
        ("fibroblast_pp_h4", "Fib", "coloc"),
        ("muscle_pp_h4", "Muscle", "coloc"),
    ]
    if len(frame) != 13:
        raise ValueError("Expected 13 frozen evidence targets")

    fig = plt.figure(figsize=(61 * MM, 84 * MM), facecolor="white")
    ax = fig.add_axes([0.26, 0.22, 0.70, 0.57])
    n_rows, n_cols = len(frame), len(columns)
    ax.set_xlim(0, n_cols + 1)
    ax.set_ylim(n_rows, 0)
    for row_index, row in frame.iterrows():
        for column_index, (field, _label, kind) in enumerate(columns):
            value = row[field]
            if kind == "count":
                background = F_COUNT
            elif kind == "coloc" and pd.isna(value):
                background = F_MISSING
            else:
                background = F_CELL
            ax.add_patch(
                Rectangle(
                    (column_index, row_index),
                    1,
                    1,
                    facecolor=background,
                    edgecolor="white",
                    linewidth=0.75,
                )
            )
            if kind == "count":
                ax.text(
                    column_index + 0.5,
                    row_index + 0.5,
                    str(int(value)),
                    ha="center",
                    va="center",
                    fontsize=5.0,
                    fontweight="bold",
                    color=INK,
                )
            elif kind == "coloc" and not pd.isna(value):
                ax.scatter(
                    column_index + 0.5,
                    row_index + 0.5,
                    s=22,
                    c=F_COLOC_PASS if float(value) >= 0.70 else F_COLOC_EVAL,
                    edgecolors="none",
                    zorder=5,
                )
            elif kind != "coloc" and bool(value):
                ax.scatter(
                    column_index + 0.5,
                    row_index + 0.5,
                    s=22,
                    c=F_COVERAGE if kind == "coverage" else F_MR,
                    edgecolors="none",
                    zorder=5,
                )

    for x in [1, 4, 6]:
        ax.axvline(x, color="white", lw=1.8, zorder=8)
    for y in [6, 7, 12]:
        ax.axhline(y, color="white", lw=1.8, zorder=8)
    joint_x, joint_width = n_cols + 0.08, 0.84
    ax.add_patch(
        Rectangle(
            (joint_x, 0),
            joint_width,
            n_rows,
            facecolor=F_JOINT_BG,
            edgecolor="white",
            linewidth=0.8,
            zorder=10,
        )
    )
    ax.text(
        joint_x + joint_width / 2,
        n_rows / 2,
        f"{int(frame['joint_upgrade'].sum())}/{len(frame)}",
        ha="center",
        va="center",
        fontsize=6.2,
        fontweight="bold",
        color=F_JOINT,
        zorder=11,
    )

    ax.set_xticks(np.arange(n_cols) + 0.5, [label for _, label, _ in columns], fontsize=4.9)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=2.0, colors=INK)
    ax.set_yticks(np.arange(n_rows) + 0.5, frame["gene_symbol"], fontsize=5.0)
    ax.tick_params(axis="y", length=0, pad=2.0, colors=INK)
    for label in ax.get_yticklabels():
        label.set_fontstyle("italic")
    for spine in ax.spines.values():
        spine.set_visible(False)

    bracket_y = -1.55
    for left, right, label, color in [
        (1, 4, "MR", F_MR),
        (4, 6, "Coloc", F_COLOC_PASS),
        (joint_x, joint_x + joint_width, "Joint", F_JOINT),
    ]:
        ax.plot([left + 0.10, right - 0.10], [bracket_y, bracket_y], color=color, lw=0.72, clip_on=False)
        ax.plot([left + 0.10, left + 0.10], [bracket_y, bracket_y + 0.18], color=color, lw=0.72, clip_on=False)
        ax.plot([right - 0.10, right - 0.10], [bracket_y, bracket_y + 0.18], color=color, lw=0.72, clip_on=False)
        ax.text(
            (left + right) / 2,
            bracket_y - 0.13,
            label,
            ha="center",
            va="bottom",
            fontsize=5.2,
            color=INK,
        )

    fig.legend(
        handles=[
            Line2D([], [], marker="o", linestyle="none", markerfacecolor=F_COLOC_EVAL,
                   markeredgecolor="none", markersize=3.1, label="Evaluable; PP.H4 < 0.70"),
            Line2D([], [], marker="o", linestyle="none", markerfacecolor=F_COLOC_PASS,
                   markeredgecolor="none", markersize=3.1, label="PP.H4 ≥ 0.70"),
            Patch(facecolor=F_MISSING, edgecolor="none", label="Not evaluable"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.60, 0.035),
        ncol=1,
        frameon=False,
        fontsize=4.6,
        handletextpad=0.35,
        labelspacing=0.35,
        borderaxespad=0,
    )
    return save_panel(fig, "Figure_6F_narrative_Li2025_v1")


def mm_rect(x: float, y: float, width: float, height: float) -> fitz.Rect:
    return fitz.Rect(
        x * PT_PER_MM,
        y * PT_PER_MM,
        (x + width) * PT_PER_MM,
        (y + height) * PT_PER_MM,
    )


def assemble(panel_paths: dict[str, Path]) -> tuple[Path, list[dict]]:
    slots = {
        "A": (16.0, 4.0, 138.0, 50.0),
        "B": (6.0, 57.0, 76.0, 42.0),
        "C": (88.0, 57.0, 76.0, 42.0),
        "D": (6.0, 102.0, 158.0, 32.0),
        "E": (6.0, 137.0, 94.0, 84.0),
        "F": (103.0, 137.0, 61.0, 84.0),
    }
    label_x = {"A": 1.8, "B": 1.8, "C": 83.8, "D": 1.8, "E": 1.8, "F": 98.8}
    prototypes = {
        "A": "published patient-region heatmap grammar",
        "B": "published annotated signed heatmap grammar",
        "C": "Ao et al. 2026 Figure 1C",
        "D": "Bailey et al. 2023 Figure 1c",
        "E": "Sharifnia et al. 2019 Figure 2a",
        "F": "Li et al. 2025 Figure 5A",
    }
    document = fitz.open()
    page = document.new_page(width=170 * PT_PER_MM, height=225 * PT_PER_MM)
    rows: list[dict] = []
    for label in "ABCDEF":
        path = panel_paths[label]
        source = fitz.open(path)
        source_rect = source[0].rect
        x, y, width, height = slots[label]
        target = mm_rect(x, y, width, height)
        source_aspect = source_rect.width / source_rect.height
        target_aspect = target.width / target.height
        if source_aspect > target_aspect:
            fitted_width = target.width
            fitted_height = fitted_width / source_aspect
            fitted = fitz.Rect(
                target.x0,
                target.y0 + (target.height - fitted_height) / 2,
                target.x1,
                target.y0 + (target.height + fitted_height) / 2,
            )
        else:
            fitted_height = target.height
            fitted_width = fitted_height * source_aspect
            fitted = fitz.Rect(
                target.x0 + (target.width - fitted_width) / 2,
                target.y0,
                target.x0 + (target.width + fitted_width) / 2,
                target.y1,
            )
        page.show_pdf_page(fitted, source, 0, keep_proportion=True, overlay=True)
        source.close()
        page.insert_text(
            fitz.Point(label_x[label] * PT_PER_MM, (y + 4.0) * PT_PER_MM),
            label,
            fontsize=9.0,
            fontname=f"F{label}",
            fontfile=str(base.ARIAL_BOLD),
            color=(0.08, 0.08, 0.08),
            overlay=True,
        )
        rows.append(
            {
                "panel": label,
                "source_pdf": str(path.relative_to(ROOT)),
                "slot_x_mm": x,
                "slot_y_mm": y,
                "slot_width_mm": width,
                "slot_height_mm": height,
                "fitted_width_mm": fitted.width / PT_PER_MM,
                "fitted_height_mm": fitted.height / PT_PER_MM,
                "published_prototype": prototypes[label],
            }
        )
    output = FIGDIR / "Figure_6_170x225mm_JTM_wave60_narrative_layout_v1.pdf"
    document.save(output, garbage=4, deflate=True)
    document.close()
    return output, rows


def luminance(hex_color: str) -> float:
    return w59.relative_luminance(hex_color)


def main() -> None:
    PANELDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)
    w59.FIGDIR = FIGDIR
    w59.PANELDIR = PANELDIR
    w59.RESULTDIR = RESULTDIR
    w59.configure_base()
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 5.3,
            "axes.linewidth": 0.48,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )
    panel_paths = {
        "A": build_a(),
        "B": w59.build_b(),
        "C": base.build_c(),
        "D": base.build_d(),
        "E": build_e(),
        "F": build_f(),
    }
    pdf_path, layout = assemble(panel_paths)
    png_path, tiff_path = base.export_rasters(pdf_path)
    audit = base.audit(pdf_path, layout)
    panel_rows = w59.panel_audit(panel_paths)
    audit["panel_audit"] = panel_rows
    if audit["out_of_bounds_text_count"] or any(
        row["out_of_bounds_text_count"] for row in panel_rows
    ):
        raise ValueError("Text boundary audit failed")

    sequential_luminance = [
        luminance(color)
        for color in [E_POTENT, E_MID_DARK, E_MID_LIGHT, E_WEAK]
    ]
    if not all(a < b for a, b in zip(sequential_luminance, sequential_luminance[1:])):
        raise ValueError(f"E palette is not luminance-monotonic: {sequential_luminance}")

    grayscale_path = RESULTDIR / "Figure_6_wave60_grayscale_qc.png"
    Image.open(png_path).convert("L").save(grayscale_path, dpi=(300, 300), optimize=True)
    pd.DataFrame(layout).to_csv(
        RESULTDIR / "Figure_6_wave60_layout_manifest.tsv", sep="\t", index=False
    )
    pd.DataFrame(panel_rows).to_csv(
        RESULTDIR / "Figure_6_wave60_panel_audit.tsv", sep="\t", index=False
    )
    with (RESULTDIR / "Figure_6_wave60_audit.json").open("w", encoding="utf-8") as handle:
        json.dump(audit, handle, ensure_ascii=False, indent=2)
    metadata = {
        "status": "CANDIDATE_NOT_ACTIVATED",
        "release_protection": "Wave52 active release not overwritten",
        "figure_pdf": str(pdf_path.relative_to(ROOT)),
        "figure_png": str(png_path.relative_to(ROOT)),
        "figure_tiff": str(tiff_path.relative_to(ROOT)),
        "grayscale_qc": str(grayscale_path.relative_to(ROOT)),
        "page_mm": [170, 225],
        "statistics_refit": False,
        "layout_strategy": "narrative hierarchy with bottom E/F two-column module",
        "sequential_luminance_monotonic": True,
        "out_of_bounds_text_count": audit["out_of_bounds_text_count"],
        "minimum_text_size_pt": audit["minimum_text_size_pt"],
    }
    with (RESULTDIR / "Figure_6_wave60_candidate_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, ensure_ascii=False, indent=2)
    print(json.dumps(metadata, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
