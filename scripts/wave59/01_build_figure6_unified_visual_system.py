#!/usr/bin/env python3
"""Build the Wave59 visually unified Figure 6 candidate.

Wave59 is a layout/color harmonization pass only.  Frozen source tables and
published plot grammars are retained; no statistic, threshold, row, or column
is changed.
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
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from PIL import Image


MM = 1 / 25.4
W58_SCRIPT = ROOT / "scripts/wave58/01_build_figure6_compact_assembly.py"
SPEC = importlib.util.spec_from_file_location("wave58_figure6", W58_SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot import {W58_SCRIPT}")
base = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(base)

FIGDIR = ROOT / "figures/jtm_main_figure6_wave59"
PANELDIR = FIGDIR / "panels"
RESULTDIR = ROOT / "results/wave59_figure6_unified"

A_SOURCE = ROOT / "results/wave34_figure6/Figure_6A_source.tsv"
B_SOURCE = ROOT / "results/wave34_figure6/Figure_6B_source.tsv"

CASES = ["NMS22-289343", "NMS23-471", "S08-25548", "S10-479"]
REGIONS = ["tumor", "peritumor"]
GENE_GROUPS = {
    "Proliferation": ["CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC"],
    "Immune": ["PTPRC", "CD3D", "CD3E", "CD8A", "CD4", "CD68", "NKG7", "CXCL9", "CXCL10", "CCL5", "HLA-DRA"],
    "Cartilage": ["COL2A1", "COL11A2", "MIA", "SOX9", "COMP", "S100B"],
}
GENES = [gene for group in GENE_GROUPS.values() for gene in group]
OBSERVABLE = ["CCNA2", "CENPF", "PLK1", "TOP2A", "FOXM1", "MYC"]

# Global visual system.  The signed pair is inherited from the accepted A/B
# panels; the sequential blue anchors use the published ColorBrewer Blues
# family.  F keeps the Li et al. categorical logic with lower saturation.
TUMOR = "#8F2D2C"
PERITUMOR = "#4F7899"
SIGNED_MID = "#FFFFFF"
NEUTRAL = "#D4D7D8"
INK = "#2B2B2B"
MUTED = "#6F7477"
GRID = "#E6E8E8"

POTENT = "#2171B5"
MID_DARK = "#6BAED6"
MID_LIGHT = "#DEEBF7"
WEAK = "#F7FBFF"

SIGNED_CMAP = LinearSegmentedColormap.from_list(
    "wave59_signed", [PERITUMOR, SIGNED_MID, TUMOR]
)


def build_a() -> Path:
    """Re-render the accepted heatmap at its final full-width dimensions."""
    source = pd.read_csv(A_SOURCE, sep="\t")
    index = pd.MultiIndex.from_product([CASES, REGIONS], names=["case_id", "region"])
    matrix = (
        source.pivot(index=["case_id", "region"], columns="gene", values="gene_wise_z")
        .reindex(index=index, columns=GENES)
        .T
    )
    if matrix.shape != (23, 8):
        raise ValueError(f"Unexpected A matrix dimensions: {matrix.shape}")

    fig = plt.figure(figsize=(158 * MM, 48 * MM), facecolor="white")
    ax = fig.add_axes([0.145, 0.105, 0.75, 0.79])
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
    labels = [f"{short[case]}\n{'T' if region == 'tumor' else 'P'}" for case, region in matrix.columns]
    ax.set_xticks(np.arange(len(labels)), labels, fontsize=5.2)
    ax.set_yticks(np.arange(len(GENES)), GENES, fontsize=4.8)
    ax.tick_params(axis="both", length=0, pad=1.2, colors=INK)
    for boundary in [
        len(GENE_GROUPS["Proliferation"]) - 0.5,
        len(GENE_GROUPS["Proliferation"]) + len(GENE_GROUPS["Immune"]) - 0.5,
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
    ax.set_ylim(len(GENES) - 0.5, -1.42)
    for spine in ax.spines.values():
        spine.set_visible(False)

    cax = fig.add_axes([0.917, 0.24, 0.012, 0.51])
    cbar = fig.colorbar(image, cax=cax, ticks=[-2, 0, 2])
    cbar.set_label("gene-wise z", fontsize=5.2, labelpad=1.7)
    cbar.ax.tick_params(labelsize=5.0, length=1.8, width=0.45, pad=1.2)
    cbar.outline.set_linewidth(0.45)
    ax.legend(
        handles=[
            plt.Line2D([], [], marker="s", linestyle="none", color=TUMOR, markersize=4.7, label="Tumor"),
            plt.Line2D([], [], marker="s", linestyle="none", color=PERITUMOR, markersize=4.7, label="Peritumor"),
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
        fontsize=5.1,
        color=MUTED,
    )
    return base.save_panel(fig, PANELDIR / "Figure_6A_fullwidth_unified_v1")


def build_b() -> Path:
    """Re-render B with the same signed palette and typography as A/C."""
    source = pd.read_csv(B_SOURCE, sep="\t")
    order = OBSERVABLE + ["Partial core/P7"]
    matrix = (
        source.pivot(index="gene", columns="case_id", values="tumor_minus_peritumor")
        .reindex(index=order, columns=CASES)
    )
    if matrix.shape != (7, 4):
        raise ValueError(f"Unexpected B matrix dimensions: {matrix.shape}")

    fig = plt.figure(figsize=(76 * MM, 38 * MM), facecolor="white")
    ax = fig.add_axes([0.245, 0.13, 0.61, 0.81])
    image = ax.imshow(
        matrix.to_numpy(),
        aspect="auto",
        interpolation="nearest",
        cmap=SIGNED_CMAP,
        norm=TwoSlopeNorm(vmin=-1.25, vcenter=0, vmax=1.25),
    )
    ax.set_xticks(range(len(CASES)), ["NMS22", "NMS23", "S08", "S10"], fontsize=5.2)
    ax.set_yticks(range(len(order)), order, fontsize=5.2)
    ax.tick_params(axis="both", length=0, pad=1.5, colors=INK)
    for yi in range(matrix.shape[0]):
        for xi in range(matrix.shape[1]):
            value = float(matrix.iat[yi, xi])
            ax.text(
                xi,
                yi,
                f"{value:+.2f}",
                ha="center",
                va="center",
                fontsize=4.9,
                color="white" if abs(value) > 0.72 else INK,
            )
    ax.axhline(len(OBSERVABLE) - 0.5, color="white", lw=1.1)
    for spine in ax.spines.values():
        spine.set_visible(False)
    cax = fig.add_axes([0.89, 0.27, 0.02, 0.55])
    cbar = fig.colorbar(image, cax=cax, ticks=[-1, 0, 1])
    cbar.set_label("Tumor − peritumor", fontsize=5.0, labelpad=1.8)
    cbar.ax.tick_params(labelsize=4.8, length=1.8, width=0.45, pad=1.2)
    cbar.outline.set_linewidth(0.45)
    return base.save_panel(fig, PANELDIR / "Figure_6B_unified_signed_heatmap_v1")


def relative_luminance(hex_color: str) -> float:
    rgb = np.array([int(hex_color[i : i + 2], 16) / 255 for i in (1, 3, 5)])
    linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    return float(np.dot(linear, [0.2126, 0.7152, 0.0722]))


def configure_base() -> None:
    """Point the reviewed builders at Wave59 and apply the shared palette."""
    base.FIGDIR = FIGDIR
    base.PANELDIR = PANELDIR
    base.RESULTDIR = RESULTDIR
    base.PERITUMOR = PERITUMOR
    base.TUMOR = TUMOR
    base.NEUTRAL = NEUTRAL
    base.CAL78_BLUE = PERITUMOR
    base.POTENT = POTENT
    base.MID_DARK = MID_DARK
    base.MID_LIGHT = MID_LIGHT
    base.WEAK = WEAK
    base.CELL_BG = "#E8F1F2"
    base.COUNT_BG = "#CEE2E8"
    base.COVERAGE = PERITUMOR
    base.MR_SUPPORT = "#C97935"
    base.COLOC_EVALUABLE = "#A2BE6A"
    base.COLOC_SUPPORT = "#6F9632"
    base.JOINT_SUPPORT = TUMOR
    base.JOINT_BG = "#F5E9E9"
    # F now fills the same 133-mm internal width as D/E.  This preserves
    # circular markers while making the prototype's cells wider rectangles.
    base.F_MATRIX_ASPECT = 0.088


def panel_audit(panel_paths: dict[str, Path]) -> list[dict]:
    rows = []
    for label, path in panel_paths.items():
        document = fitz.open(path)
        page = document[0]
        spans = [
            span
            for block in page.get_text("dict")["blocks"]
            if "lines" in block
            for line in block["lines"]
            for span in line["spans"]
            if str(span.get("text", "")).strip()
        ]
        out = [
            span["text"]
            for span in spans
            if not page.rect.contains(fitz.Rect(span["bbox"]))
        ]
        rows.append(
            {
                "panel": label,
                "width_mm": page.rect.width / base.PT_PER_MM,
                "height_mm": page.rect.height / base.PT_PER_MM,
                "minimum_text_pt": min(span["size"] for span in spans),
                "maximum_text_pt": max(span["size"] for span in spans),
                "out_of_bounds_text_count": len(out),
                "out_of_bounds_text": " | ".join(out),
                "fonts": " | ".join(sorted({span["font"] for span in spans})),
            }
        )
        document.close()
    return rows


def main() -> None:
    PANELDIR.mkdir(parents=True, exist_ok=True)
    RESULTDIR.mkdir(parents=True, exist_ok=True)
    for path in [A_SOURCE, B_SOURCE, W58_SCRIPT]:
        if not path.exists():
            raise FileNotFoundError(path)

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
    configure_base()
    panel_paths = {
        "A": build_a(),
        "B": build_b(),
        "C": base.build_c(),
        "D": base.build_d(),
        "E": base.build_e(),
        "F": base.build_f(),
    }
    output_name = "Figure_6_170x225mm_JTM_wave59_unified_visual_system_v1.pdf"
    pdf_path, layout = base.assemble(panel_paths, output_name=output_name)
    png_path, tiff_path = base.export_rasters(pdf_path)
    audit = base.audit(pdf_path, layout)
    panel_rows = panel_audit(panel_paths)
    audit["panel_audit"] = panel_rows

    # Grayscale is a QC artifact, not part of the submission package.
    grayscale_path = RESULTDIR / "Figure_6_wave59_grayscale_qc.png"
    Image.open(png_path).convert("L").save(grayscale_path, dpi=(300, 300), optimize=True)

    palette_rows = [
        ("Tumor / positive regional effect", TUMOR, "signed categorical", "accepted Wave34 A/B palette"),
        ("Peritumor / negative regional effect", PERITUMOR, "signed categorical", "accepted Wave34 A/B palette"),
        ("Signed midpoint", SIGNED_MID, "diverging midpoint", "pure-white scientific-diverging standard"),
        ("GDSC potent", POTENT, "sequential", "ColorBrewer Blues"),
        ("GDSC intermediate-dark", MID_DARK, "sequential", "ColorBrewer Blues"),
        ("GDSC intermediate-light", MID_LIGHT, "sequential", "ColorBrewer Blues"),
        ("GDSC weak", WEAK, "sequential", "ColorBrewer Blues"),
        ("MR support", base.MR_SUPPORT, "categorical", "Li et al. 2025 Figure 5A, desaturated"),
        ("Colocalization evaluable", base.COLOC_EVALUABLE, "categorical", "Li et al. 2025 Figure 5A, desaturated"),
        ("Colocalization support", base.COLOC_SUPPORT, "categorical", "Li et al. 2025 Figure 5A, desaturated"),
    ]
    palette = pd.DataFrame(palette_rows, columns=["role", "hex", "data_type", "provenance"])
    palette["relative_luminance"] = palette["hex"].map(relative_luminance)
    palette.to_csv(RESULTDIR / "Figure_6_wave59_palette_manifest.tsv", sep="\t", index=False)
    sequential_luminance = [relative_luminance(color) for color in [POTENT, MID_DARK, MID_LIGHT, WEAK]]
    if not all(a < b for a, b in zip(sequential_luminance, sequential_luminance[1:])):
        raise ValueError(f"GDSC sequential palette is not luminance-monotonic: {sequential_luminance}")
    if any(row["out_of_bounds_text_count"] for row in panel_rows):
        raise ValueError(f"Panel text boundary audit failed: {panel_rows}")
    if audit["out_of_bounds_text_count"]:
        raise ValueError(f"Assembly text boundary audit failed: {audit['out_of_bounds_text']}")

    pd.DataFrame(layout).to_csv(
        RESULTDIR / "Figure_6_wave59_layout_manifest.tsv", sep="\t", index=False
    )
    pd.DataFrame(panel_rows).to_csv(
        RESULTDIR / "Figure_6_wave59_panel_audit.tsv", sep="\t", index=False
    )
    with (RESULTDIR / "Figure_6_wave59_audit.json").open("w", encoding="utf-8") as handle:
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
        "palette_harmonization": True,
        "sequential_luminance_monotonic": True,
        "out_of_bounds_text_count": audit["out_of_bounds_text_count"],
        "minimum_text_size_pt": audit["minimum_text_size_pt"],
    }
    with (RESULTDIR / "Figure_6_wave59_candidate_metadata.json").open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, ensure_ascii=False, indent=2)
    print(json.dumps(metadata, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
