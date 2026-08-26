#!/usr/bin/env python3
"""Render medium-height Nicolle table forests for the five-panel Figure 3."""

from wave2_figure3_nicolle2019_table_forests import (
    ROOT,
    prepare_module_data,
    prepare_residual_data,
    render_module_forest,
    render_residual_forest,
    save_figure,
)


OUT = ROOT / "figures/jtm_main_figure3_wave3/forest_panels"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    save_figure(
        render_module_forest(prepare_module_data(), size_mm=(170, 90)),
        OUT,
        "Figure_3D_module_table_forest_Nicolle2019_Fig4f",
    )
    save_figure(
        render_residual_forest(prepare_residual_data(), size_mm=(170, 77)),
        OUT,
        "Figure_3E_residual_table_forest_Nicolle2019_Fig4f",
    )


if __name__ == "__main__":
    main()
