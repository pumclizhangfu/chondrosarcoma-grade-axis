#!/usr/bin/env python3
"""Reformat frozen Gate-2 coordinates using Su et al. 2024 Figure 1a/b.

The script reads only observation columns and the already frozen X_umap array
from the h5ad file. It does not recompute neighbours, UMAP, labels, or CNV.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE = ROOT / "environment" / "matplotlib-cache"
MPL_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE))

import h5py
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


INPUT = ROOT / "data/processed/GSE184118/GSE184118_gate2_malignancy_annotated.h5ad"
FROZEN_SOURCE = ROOT / "results/figure_template_audit/wave2_sources/G2_F21_F22_frozen_umap_source.tsv.gz"
OUT = ROOT / "figures/gate2/published_template_wave2"
SOURCE_OUT = ROOT / "results/figure_template_audit/wave2_sources"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE_OUT.mkdir(parents=True, exist_ok=True)

# Su et al. 2024 Figure 1 categorical grammar, mapped to the present lineages.
# The Wave 21 production refinement uses the published Tol muted palette to
# prevent the dominant cartilage compartment from becoming a saturated red
# mass while retaining one stable hue per lineage across panels A and D.
CELLTYPE_COLORS = {
    "cartilage_lineage": "#B24745",
    "developmental_cartilage": "#DDCC77",
    "osteogenic_stromal": "#999933",
    "endothelial": "#88CCEE",
    "pericyte": "#AA4499",
    "cycling": "#CC6677",
    "fibroblast_stromal": "#117733",
    "myeloid": "#44AA99",
    "unresolved": "#BDBDBD",
}
CELLTYPE_LABELS = {
    "cartilage_lineage": "Cartilage",
    "developmental_cartilage": "Developmental cartilage",
    "osteogenic_stromal": "Osteogenic stromal",
    "endothelial": "Endothelial",
    "pericyte": "Pericyte",
    "cycling": "Proliferating",
    "fibroblast_stromal": "Fibroblast/stromal",
    "myeloid": "Myeloid",
    "unresolved": "Unresolved",
}
CELLTYPE_ORDER = list(CELLTYPE_COLORS)

# Set2 patient colours used in Su et al. Figure 1a.
PATIENT_COLORS = {
    "Low_L07": "#66C2A5",
    "Low_L28": "#FC8D62",
    "Low_L81": "#8DA0CB",
    "Med_L63": "#E78AC3",
    "High_L31": "#A6D854",
    "High_L44": "#FFD92F",
}
PATIENT_ORDER = list(PATIENT_COLORS)
POINT_ALPHA = 0.86
COMPOSITION_ALPHA = 0.90


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def _decode(values: np.ndarray) -> np.ndarray:
    return np.asarray([
        value.decode("utf-8") if isinstance(value, bytes) else str(value)
        for value in values
    ])


def read_obs_column(group: h5py.Group, key: str) -> np.ndarray:
    obj = group[key]
    if isinstance(obj, h5py.Group) and obj.attrs.get("encoding-type") == "categorical":
        categories = _decode(obj["categories"][()])
        codes = obj["codes"][()].astype(int)
        result = np.full(len(codes), "", dtype=object)
        valid = codes >= 0
        result[valid] = categories[codes[valid]]
        return result
    values = obj[()]
    return _decode(values) if values.dtype.kind in "OSU" else values


def load_frozen_embedding() -> pd.DataFrame:
    if not INPUT.exists():
        frame = pd.read_csv(FROZEN_SOURCE, sep="\t")
        frame["cell_type"] = pd.Categorical(frame["cell_type"], CELLTYPE_ORDER, ordered=True)
        frame["patient"] = pd.Categorical(frame["patient"], PATIENT_ORDER, ordered=True)
        return frame
    with h5py.File(INPUT, "r") as handle:
        coords = handle["obsm/X_umap"][()].astype(float)
        frame = pd.DataFrame({
            "UMAP_1": coords[:, 0],
            "UMAP_2": coords[:, 1],
            "cell_type": read_obs_column(handle["obs"], "cell_type_broad"),
            "patient": read_obs_column(handle["obs"], "sample_label"),
            "grade": read_obs_column(handle["obs"], "grade_canonical"),
            "strict": read_obs_column(handle["obs"], "strict_conventional_central").astype(bool),
        })
    frame = frame.loc[frame["strict"] & frame["patient"].isin(PATIENT_ORDER)].copy()
    frame["cell_type"] = pd.Categorical(frame["cell_type"], CELLTYPE_ORDER, ordered=True)
    frame["patient"] = pd.Categorical(frame["patient"], PATIENT_ORDER, ordered=True)
    return frame


def style_umap(ax: plt.Axes, xlim: tuple[float, float], ylim: tuple[float, float]) -> None:
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xlabel("UMAP_1")
    ax.set_ylabel("UMAP_2")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.tick_params(length=3, width=0.8, labelsize=7)
    ax.set_aspect("equal", adjustable="box")


def categorical_scatter(
    ax: plt.Axes,
    data: pd.DataFrame,
    column: str,
    order: list[str],
    colors: dict[str, str],
    size: float,
) -> None:
    for category in order:
        part = data.loc[data[column].astype(str) == category]
        if part.empty:
            continue
        ax.scatter(
            part["UMAP_1"], part["UMAP_2"], s=size,
            c=colors[category], linewidths=0, alpha=POINT_ALPHA,
            rasterized=True,
        )


def legend_handles(order: list[str], colors: dict[str, str], labels: dict[str, str] | None = None):
    labels = labels or {x: x for x in order}
    return [
        Line2D([0], [0], marker="o", linestyle="", markersize=4.5,
               markerfacecolor=colors[key], markeredgecolor="none", label=labels[key])
        for key in order
    ]


def save(fig: plt.Figure, stem: str) -> tuple[Path, Path]:
    pdf = OUT / f"{stem}.pdf"
    png = OUT / f"{stem}.png"
    fig.savefig(pdf, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=420, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return pdf, png


def panel_f1a(frame: pd.DataFrame, xlim, ylim) -> tuple[Path, Path]:
    fig, axes = plt.subplots(2, 1, figsize=(5.25, 6.05), constrained_layout=True)

    categorical_scatter(axes[0], frame, "cell_type", CELLTYPE_ORDER, CELLTYPE_COLORS, 1.45)
    style_umap(axes[0], xlim, ylim)
    axes[0].set_title("cell type", fontsize=10, fontweight="bold", pad=4)
    axes[0].legend(
        handles=legend_handles(CELLTYPE_ORDER, CELLTYPE_COLORS, CELLTYPE_LABELS),
        loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
        handletextpad=0.3, labelspacing=0.35, fontsize=7,
    )

    categorical_scatter(axes[1], frame, "patient", PATIENT_ORDER, PATIENT_COLORS, 1.45)
    style_umap(axes[1], xlim, ylim)
    axes[1].set_title("patient", fontsize=10, fontweight="bold", pad=4)
    axes[1].legend(
        handles=legend_handles(PATIENT_ORDER, PATIENT_COLORS),
        loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
        handletextpad=0.3, labelspacing=0.45, fontsize=7,
    )
    return save(fig, "G2_F21_atlas_Su2024_Fig1a")


def panel_f1b(frame: pd.DataFrame, xlim, ylim) -> tuple[Path, Path]:
    fig = plt.figure(figsize=(10.8, 5.45))
    grid = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 0.88], wspace=0.18, hspace=0.28)
    axes = [fig.add_subplot(grid[i // 3, i % 3]) for i in range(6)]
    for ax, patient in zip(axes, PATIENT_ORDER):
        part = frame.loc[frame["patient"].astype(str) == patient]
        categorical_scatter(ax, part, "cell_type", CELLTYPE_ORDER, CELLTYPE_COLORS, 1.55)
        style_umap(ax, xlim, ylim)
        ax.set_title(patient, fontsize=9, fontweight="bold", pad=2)
        if ax not in axes[3:]:
            ax.set_xlabel("")
            ax.set_xticklabels([])
        if ax not in [axes[0], axes[3]]:
            ax.set_ylabel("")
            ax.set_yticklabels([])

    comp_ax = fig.add_subplot(grid[:, 3])
    counts = (
        frame.groupby(["patient", "cell_type"], observed=False).size()
        .unstack(fill_value=0).reindex(index=PATIENT_ORDER, columns=CELLTYPE_ORDER, fill_value=0)
    )
    fractions = counts.div(counts.sum(axis=1), axis=0)
    bottom = np.zeros(len(PATIENT_ORDER))
    x = np.arange(len(PATIENT_ORDER))
    for celltype in CELLTYPE_ORDER:
        values = fractions[celltype].to_numpy()
        comp_ax.bar(x, values, bottom=bottom, width=0.84,
                    color=CELLTYPE_COLORS[celltype], linewidth=0,
                    alpha=COMPOSITION_ALPHA)
        bottom += values
    comp_ax.set_ylim(0, 1)
    comp_ax.set_ylabel("percentage")
    comp_ax.set_xlabel("patient")
    comp_ax.set_xticks(x, PATIENT_ORDER, rotation=55, ha="right", fontsize=7)
    comp_ax.set_yticks([0, .25, .5, .75, 1], ["0%", "25%", "50%", "75%", "100%"])
    comp_ax.spines[["top", "right"]].set_visible(False)
    comp_ax.tick_params(length=3, width=0.8, labelsize=7)
    comp_ax.legend(
        handles=legend_handles(CELLTYPE_ORDER, CELLTYPE_COLORS, CELLTYPE_LABELS),
        loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False,
        handletextpad=0.3, labelspacing=0.35, fontsize=7,
    )
    return save(fig, "G2_F22_patient_split_Su2024_Fig1b")


def main() -> None:
    mpl.rcParams.update({
        "font.family": "Arial",
        "font.size": 8,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })
    frame = load_frozen_embedding()
    frozen_input = INPUT if INPUT.exists() else FROZEN_SOURCE
    pad_x = 0.04 * (frame["UMAP_1"].max() - frame["UMAP_1"].min())
    pad_y = 0.04 * (frame["UMAP_2"].max() - frame["UMAP_2"].min())
    xlim = (frame["UMAP_1"].min() - pad_x, frame["UMAP_1"].max() + pad_x)
    ylim = (frame["UMAP_2"].min() - pad_y, frame["UMAP_2"].max() + pad_y)
    f1a_pdf, f1a_png = panel_f1a(frame, xlim, ylim)
    f1b_pdf, f1b_png = panel_f1b(frame, xlim, ylim)

    frame.to_csv(SOURCE_OUT / "G2_F21_F22_frozen_umap_source.tsv.gz", sep="\t", index=False)
    rows = [
        {
            "figure_id": "F1A",
            "pdf": str(f1a_pdf.relative_to(ROOT)),
            "png": str(f1a_png.relative_to(ROOT)),
            "exact_prototype": "Su et al. 2024 Communications Biology Figure 1a",
            "input": str(frozen_input.relative_to(ROOT)),
            "input_sha256": sha256(frozen_input),
            "coordinate_basis": "frozen obsm/X_umap",
            "scope": "six strict conventional-central samples",
        },
        {
            "figure_id": "F1B",
            "pdf": str(f1b_pdf.relative_to(ROOT)),
            "png": str(f1b_png.relative_to(ROOT)),
            "exact_prototype": "Su et al. 2024 Communications Biology Figure 1b",
            "input": str(frozen_input.relative_to(ROOT)),
            "input_sha256": sha256(frozen_input),
            "coordinate_basis": "frozen obsm/X_umap",
            "scope": "patient facets plus 100% lineage composition",
        },
    ]
    pd.DataFrame(rows).to_csv(
        ROOT / "results/figure_template_audit/wave2_gate2_manifest.tsv", sep="\t", index=False
    )
    print(f"Wrote {f1a_pdf}")
    print(f"Wrote {f1b_pdf}")


if __name__ == "__main__":
    main()
