#!/usr/bin/env python3
"""Build the corrected case-level GeoMx partial-score panel for manuscript Figure 6B.

The source result is frozen by Gate 11.  The plotting grammar and palette are copied from
G11_F02 (Xu et al. 2026 Fig. 5B); this script changes only the plotted unit from genes to
the four prespecified cases so that the manuscript panel matches its legend.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(__file__).resolve().parents[2] / "environment" / "matplotlib-cache"),
)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "results" / "gate11" / "gate11_partial_core_patient_effects.tsv"
FIGURES = ROOT / "figures" / "gate11"
RESULTS = ROOT / "results" / "gate11"

# Gate 11's published Xu et al. Fig. 5B palette roles; no new color is introduced.
PALETTE = {"canvas": "#FFFFFF", "text": "#000000", "bar": "#CC6C6C"}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def configure_axes(ax: plt.Axes) -> None:
    ax.set_facecolor(PALETTE["canvas"])
    ax.tick_params(colors=PALETTE["text"], labelsize=8)
    for spine in ax.spines.values():
        spine.set_color(PALETTE["text"])


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    source = pd.read_csv(SOURCE, sep="\t")
    required = {
        "case_id",
        "tumor_minus_peritumor",
        "n_tumor_aoi",
        "n_peritumor_aoi",
    }
    if set(source.columns) != required | {"tumor_median", "peritumor_median"}:
        raise ValueError(f"Unexpected source columns: {list(source.columns)}")
    if len(source) != 4 or source["case_id"].nunique() != 4:
        raise ValueError("The frozen case-level source must contain exactly four cases")

    plot = source.sort_values(
        ["tumor_minus_peritumor", "case_id"], ascending=[True, True]
    ).copy()
    source_out = RESULTS / "gate11_case_partial_score_figure_source.tsv"
    plot.to_csv(source_out, sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(6.2, 3.8), facecolor=PALETTE["canvas"])
    ax.barh(
        plot["case_id"],
        plot["tumor_minus_peritumor"],
        color=PALETTE["bar"],
        edgecolor=PALETTE["text"],
        linewidth=0.5,
    )
    ax.axvline(0, color=PALETTE["text"], linewidth=0.8)
    ax.set_xlabel(
        "Tumor − peritumor partial-core score", color=PALETTE["text"]
    )
    ax.set_ylabel("")
    ax.set_title(
        "Patient-level partial-core effects", color=PALETTE["text"], fontsize=11
    )
    configure_axes(ax)

    output_paths: list[Path] = []
    for suffix in ("png", "pdf"):
        path = FIGURES / f"G11_F02B_case_partial_score_effect_bar.{suffix}"
        fig.savefig(
            path,
            dpi=300,
            bbox_inches="tight",
            facecolor=PALETTE["canvas"],
        )
        output_paths.append(path)
    plt.close(fig)

    manifest = pd.DataFrame(
        {
            "figure_id": ["G11_F02B", "G11_F02B"],
            "file": [str(p.relative_to(ROOT)) for p in output_paths],
            "sha256": [sha256(p) for p in output_paths],
            "plot_type": ["horizontal ranked bar plot"] * 2,
            "published_source": ["Xu et al. 2026 Fig.5B"] * 2,
            "palette": [
                "Gate11 AU2026_bar/canvas/text; unchanged from G11_F02"
            ]
            * 2,
            "source_table": [str(source_out.relative_to(ROOT))] * 2,
            "status": ["GENERATED_BY_LOCKED_CORRECTION_CONTRACT"] * 2,
        }
    )
    manifest.to_csv(
        RESULTS / "gate11_case_partial_figure_correction_manifest.tsv",
        sep="\t",
        index=False,
    )
    print("GENERATED G11_F02B from four frozen case-level effects")


if __name__ == "__main__":
    main()
