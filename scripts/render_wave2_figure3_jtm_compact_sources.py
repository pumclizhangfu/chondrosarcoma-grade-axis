#!/usr/bin/env python3
"""Render compact-height Figure 3B/C sources for the 170x225-mm JTM canvas."""

from pathlib import Path

from wave2_figure3_nicolle2019_table_forests import (
    ROOT,
    prepare_module_data,
    prepare_residual_data,
    render_module_forest,
    render_residual_forest,
    save_figure,
)


OUT = ROOT / "figures/jtm_main_figure3_wave2/compact_sources"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    save_figure(
        render_module_forest(prepare_module_data(), size_mm=(170, 82)),
        OUT,
        "Figure_3B_Nicolle2019_table_forest_JTM_compact",
    )
    save_figure(
        render_residual_forest(prepare_residual_data(), size_mm=(170, 70)),
        OUT,
        "Figure_3C_Nicolle2019_table_forest_JTM_compact",
    )


if __name__ == "__main__":
    main()
