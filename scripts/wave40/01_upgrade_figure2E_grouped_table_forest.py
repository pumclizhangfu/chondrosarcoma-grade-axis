#!/usr/bin/env python3
"""Wave 40: upgrade Figure 2E only using a grouped Nicolle-style table-forest.

The script reads the frozen Gate 5 sensitivity table, renders a new vector E
panel, and overlays it on the literature-locked Wave39 Figure 2. Panels A-D are
inherited without modification. No model is refit and no value is changed.
"""

from __future__ import annotations

import hashlib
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
import numpy as np
import pandas as pd
from PIL import Image, ImageChops, ImageOps


MM = 1 / 25.4
PT_PER_MM = 72 / 25.4

BASE_PDF = (
    ROOT
    / "figures"
    / "jtm_main_figure2_wave39"
    / "Figure_2_170x225mm_JTM_wave39_split113_v1.pdf"
)
BASE_PNG = (
    ROOT
    / "figures"
    / "jtm_main_figure2_wave39"
    / "Figure_2_170x225mm_JTM_wave39_split113_v1.png"
)
OUT = ROOT / "figures" / "jtm_main_figure2_wave40"
PANELS = OUT / "panels"
RESULTS = ROOT / "results" / "wave40_figure2E"
OUT.mkdir(parents=True, exist_ok=True)
PANELS.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

PAPER = "#FFFFFF"
INK = "#111111"
GROUP_BAND = "#E8E8E8"
CONTEXT = "#6F6F6F"
RULE = "#BEBEBE"
NESTED = "#B2182B"
PCA = "#2166AC"


def configure() -> None:
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 5.0,
            "axes.linewidth": 0.45,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
        }
    )


def read_source() -> pd.DataFrame:
    source = pd.read_csv(
        ROOT
        / "results"
        / "gate5_sensitivity"
        / "gate5_sensitivity_metrics_with_bootstrap_ci.tsv",
        sep="\t",
    )
    keep = ["FULL", "NO_NY006", "LOCO_POOLED"]
    analysis_order = {value: index for index, value in enumerate(keep)}
    model_order = {"Nested 113 selection": 0, "PCA5+Ridge": 1}
    frame = source[source["analysis_id"].isin(keep)].copy()
    frame["analysis_order"] = frame["analysis_id"].map(analysis_order)
    frame["model_order"] = frame["model"].map(model_order)
    frame = frame.sort_values(
        ["analysis_order", "model_order"], kind="stable"
    ).reset_index(drop=True)
    assert len(frame) == 6
    assert frame.groupby("analysis_id", sort=False).size().tolist() == [2, 2, 2]
    frame.to_csv(RESULTS / "Figure_2E_wave40_source.tsv", sep="\t", index=False)
    return frame


def save_panel(fig: plt.Figure, stem: str) -> list[Path]:
    pdf = PANELS / f"{stem}.pdf"
    png = PANELS / f"{stem}.png"
    tiff = PANELS / f"{stem}.tiff"
    fig.set_size_inches(95 * MM, 43 * MM)
    fig.savefig(pdf, facecolor=PAPER)
    fig.savefig(png, dpi=600, facecolor=PAPER)
    plt.close(fig)
    with Image.open(png) as image:
        image.save(tiff, compression="tiff_lzw", dpi=(600, 600))
    return [pdf, png, tiff]


def render_panel(frame: pd.DataFrame) -> list[Path]:
    fig, ax = plt.subplots(figsize=(95 * MM, 43 * MM))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(
        0.008,
        0.975,
        "Center and cohort sensitivity",
        ha="left",
        va="top",
        fontsize=6.2,
        fontweight="bold",
        color=INK,
    )

    header_y = 0.795
    data_top, data_bottom = 0.735, 0.185
    row_h = (data_top - data_bottom) / 6
    forest_left, forest_right = 0.465, 0.735
    value_x = 0.765
    xmin, xmax = 0.30, 0.95

    def tx(value: float) -> float:
        return forest_left + (value - xmin) / (xmax - xmin) * (
            forest_right - forest_left
        )

    ax.text(0.012, header_y, "Analysis", ha="left", va="center", fontsize=4.9, fontweight="bold", color=INK)
    ax.text(0.295, header_y, "Model", ha="left", va="center", fontsize=4.9, fontweight="bold", color=INK)
    ax.text((forest_left + forest_right) / 2, header_y, "AUROC", ha="center", va="center", fontsize=4.9, fontweight="bold", color=INK)
    ax.text(value_x, header_y, "Estimate (95% CI)", ha="left", va="center", fontsize=4.9, fontweight="bold", color=INK)
    ax.plot([0.006, 0.994], [0.765, 0.765], color=RULE, linewidth=0.55)

    group_labels = {
        "FULL": "Primary repeated OOF",
        "NO_NY006": "NY006 excluded",
        "LOCO_POOLED": "Pooled leave-center-out",
    }
    model_labels = {
        "Nested 113 selection": "Nested 113",
        "PCA5+Ridge": "PCA5+Ridge",
    }
    model_colors = {"Nested 113 selection": NESTED, "PCA5+Ridge": PCA}

    for group_index, analysis_id in enumerate(["FULL", "NO_NY006", "LOCO_POOLED"]):
        group = frame[frame["analysis_id"] == analysis_id].sort_values("model_order")
        group_top = data_top - group_index * 2 * row_h
        group_bottom = group_top - 2 * row_h
        if group_index % 2 == 0:
            ax.add_patch(
                plt.Rectangle(
                    (0.006, group_bottom),
                    0.988,
                    2 * row_h,
                    facecolor=GROUP_BAND,
                    edgecolor="none",
                    zorder=0,
                )
            )
        ax.plot([0.006, 0.994], [group_bottom, group_bottom], color=RULE, linewidth=0.35)

        group_mid = (group_top + group_bottom) / 2
        patient_n = int(group["patient_n"].iloc[0])
        ax.text(
            0.012,
            group_mid + 0.020,
            group_labels[analysis_id],
            ha="left",
            va="center",
            fontsize=4.65,
            color=INK,
        )
        ax.text(
            0.012,
            group_mid - 0.026,
            f"n = {patient_n}",
            ha="left",
            va="center",
            fontsize=4.15,
            color=CONTEXT,
        )

        for within_group, (_, row) in enumerate(group.iterrows()):
            y = group_top - (within_group + 0.5) * row_h
            color = model_colors[row["model"]]
            ax.scatter(
                [0.286],
                [y],
                marker="s",
                s=7.5,
                color=color,
                edgecolor=color,
                linewidth=0.25,
                zorder=3,
            )
            ax.text(
                0.300,
                y,
                model_labels[row["model"]],
                ha="left",
                va="center",
                fontsize=4.55,
                color=INK,
            )

            lo = float(row["auc_ci_low"])
            hi = float(row["auc_ci_high"])
            estimate = float(row["auc"])
            ax.plot(
                [tx(lo), tx(hi)],
                [y, y],
                color=INK,
                linewidth=0.72,
                solid_capstyle="butt",
                zorder=2,
            )
            ax.scatter(
                [tx(estimate)],
                [y],
                marker="s",
                s=14,
                color=color,
                edgecolor=color,
                linewidth=0.30,
                zorder=4,
            )
            ax.text(
                value_x,
                y,
                f"{estimate:.2f} ({lo:.2f}\u2013{hi:.2f})",
                ha="left",
                va="center",
                fontsize=4.55,
                color=INK,
            )

    ax.plot(
        [tx(0.5), tx(0.5)],
        [data_bottom, data_top],
        color=CONTEXT,
        linestyle="--",
        linewidth=0.60,
        zorder=1,
    )
    axis_y = 0.145
    ax.plot([forest_left, forest_right], [axis_y, axis_y], color=INK, linewidth=0.42)
    for value in [0.3, 0.5, 0.7, 0.9]:
        x = tx(value)
        ax.plot([x, x], [axis_y, axis_y + 0.012], color=INK, linewidth=0.42)
        ax.text(x, axis_y - 0.024, f"{value:.1f}", ha="center", va="top", fontsize=4.35, color=INK)

    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    return save_panel(fig, "Figure_2E_grouped_sensitivity_Nicolle2019_Fig4f")


def assemble(panel_pdf: Path) -> list[Path]:
    doc = fitz.open()
    page = doc.new_page(width=170 * PT_PER_MM, height=225 * PT_PER_MM)
    base = fitz.open(BASE_PDF)
    page.show_pdf_page(page.rect, base, 0, keep_proportion=False)
    base.close()

    # Remove only the old E panel field; the external E tag remains untouched.
    erase = fitz.Rect(
        69.7 * PT_PER_MM,
        178.7 * PT_PER_MM,
        165.3 * PT_PER_MM,
        222.3 * PT_PER_MM,
    )
    page.draw_rect(erase, color=None, fill=(1, 1, 1), overlay=True)
    source = fitz.open(panel_pdf)
    target = fitz.Rect(
        70 * PT_PER_MM,
        179 * PT_PER_MM,
        165 * PT_PER_MM,
        222 * PT_PER_MM,
    )
    page.show_pdf_page(target, source, 0, keep_proportion=False, overlay=True)
    source.close()

    pdf = OUT / "Figure_2_170x225mm_JTM_wave40_E_upgrade_v1.pdf"
    png = OUT / "Figure_2_170x225mm_JTM_wave40_E_upgrade_v1.png"
    tiff = OUT / "Figure_2_170x225mm_JTM_wave40_E_upgrade_v1.tiff"
    gray = OUT / "Figure_2_wave40_E_upgrade_grayscale_check.png"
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
    return [pdf, png, tiff, gray]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def outside_e_pixel_difference(new_png: Path) -> int:
    with Image.open(BASE_PNG).convert("RGB") as base, Image.open(new_png).convert("RGB") as new:
        assert base.size == new.size
        width, height = base.size
        mask_box = (
            int(69.5 / 170 * width),
            int(178.5 / 225 * height),
            int(165.5 / 170 * width),
            int(222.5 / 225 * height),
        )
        base_masked = base.copy()
        new_masked = new.copy()
        base_masked.paste((255, 255, 255), mask_box)
        new_masked.paste((255, 255, 255), mask_box)
        difference = ImageChops.difference(base_masked, new_masked)
        return sum(1 for pixel in difference.getdata() if pixel != (0, 0, 0))


def main() -> None:
    configure()
    if not BASE_PDF.exists() or not BASE_PNG.exists():
        raise FileNotFoundError("Wave39 Figure 2 base is required")
    frame = read_source()
    panel_files = render_panel(frame)
    composite_files = assemble(panel_files[0])

    difference_pixels = outside_e_pixel_difference(composite_files[1])
    doc = fitz.open(composite_files[0])
    page = doc[0]
    text = page.get_text()
    width_mm = page.rect.width / PT_PER_MM
    height_mm = page.rect.height / PT_PER_MM
    fonts = sorted({font[3] for font in page.get_fonts(full=True)})
    doc.close()

    expected = {
        "FULL": (56, 0.7782805429864253, 0.755656108597285),
        "NO_NY006": (55, 0.7523219814241486, 0.7461300309597523),
        "LOCO_POOLED": (51, 0.6928571428571428, 0.6553571428571429),
    }
    value_checks = []
    for analysis_id, (n, nested_auc, pca_auc) in expected.items():
        group = frame[frame["analysis_id"] == analysis_id]
        value_checks.append(int(group["patient_n"].iloc[0]) == n)
        value_checks.append(
            abs(float(group.loc[group["model"] == "Nested 113 selection", "auc"].iloc[0]) - nested_auc) < 1e-12
        )
        value_checks.append(
            abs(float(group.loc[group["model"] == "PCA5+Ridge", "auc"].iloc[0]) - pca_auc) < 1e-12
        )

    checks = [
        ("six_rows_retained", len(frame) == 6, len(frame)),
        ("three_analysis_groups_retained", frame["analysis_id"].nunique() == 3, frame["analysis_id"].nunique()),
        ("two_models_per_group", frame.groupby("analysis_id").size().eq(2).all(), frame.groupby("analysis_id").size().tolist()),
        ("patient_n_and_auc_values_frozen", all(value_checks), sum(value_checks)),
        ("panels_A_to_D_pixel_identical", difference_pixels == 0, difference_pixels),
        ("page_width_170mm", abs(width_mm - 170) < 0.2, width_mm),
        ("page_height_225mm", abs(height_mm - 225) < 0.2, height_mm),
        ("panel_tags_A_to_E_present", all(tag in text for tag in "ABCDE"), "ABCDE"),
        ("new_E_labels_present", all(label in text for label in ["Primary repeated OOF", "NY006 excluded", "Pooled leave-center-out"]), "three grouped analysis labels"),
        ("no_provisional_NE_or_cross_tokens", not any(token in text for token in ["provisional", "not estimable", "NE"]), "clean"),
        ("fonts_embedded", len(fonts) > 0, ";".join(fonts)),
        ("all_outputs_exist", all(path.exists() for path in panel_files + composite_files), len(panel_files + composite_files)),
    ]
    qc = pd.DataFrame(checks, columns=["check", "pass", "observed"])
    qc.to_csv(RESULTS / "Figure_2E_wave40_qc.tsv", sep="\t", index=False)

    files = panel_files + composite_files
    manifest = pd.DataFrame(
        {
            "file": [str(path.relative_to(ROOT)) for path in files],
            "bytes": [path.stat().st_size for path in files],
            "sha256": [sha256(path) for path in files],
            "published_prototype": [
                "Nicolle et al. Nature Communications 2019 Fig.4f"
            ]
            * len(panel_files)
            + ["Wave39 Figure 2 with upgraded Nicolle-style E only"]
            * len(composite_files),
            "analysis_values_changed": [False] * len(files),
        }
    )
    manifest.to_csv(RESULTS / "Figure_2E_wave40_manifest.tsv", sep="\t", index=False)
    with (RESULTS / "Figure_2E_wave40_geometry.json").open("w") as handle:
        json.dump(
            {
                "page_mm": [width_mm, height_mm],
                "E_placement_mm": [70, 179, 95, 43],
                "outside_E_changed_pixels_at_300dpi": difference_pixels,
            },
            handle,
            indent=2,
        )
    if not bool(qc["pass"].all()):
        raise RuntimeError(qc.loc[~qc["pass"]].to_string(index=False))
    print(
        "WAVE40_FIGURE2E_READY",
        f"{len(frame)} rows;",
        f"outside-E changed pixels={difference_pixels};",
        f"{len(qc)} QC checks passed",
    )


if __name__ == "__main__":
    main()
