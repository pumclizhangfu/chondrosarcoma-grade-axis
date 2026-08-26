#!/usr/bin/env python3
"""Activate Wave60 Figure 6 in a new, non-destructive Wave61 release."""

from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE_SCRIPT = ROOT / "scripts/wave52/01_freeze_active_six_figure_release.py"
SPEC = importlib.util.spec_from_file_location("wave52_release_builder", BASE_SCRIPT)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot import {BASE_SCRIPT}")
release = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(release)

release.OUT = ROOT / "figures/jtm_main_figures_wave61_release"
release.RESULTS = ROOT / "results/wave61_six_figure_release"
release.RELEASE_ID = "wave61"
release.RELEASE_STATUS = "ACTIVE_WAVE61"
release.ACTIVE = [dict(item) for item in release.ACTIVE]
release.ACTIVE[-1] = {
    "figure": 6,
    "panels": 6,
    "wave": "wave60_v1",
    "title": "Spatial context, functional dependency and translational evidence ceiling",
    "minimum_text_threshold_pt": 4.5,
    "font_exception": "none",
    "stem": (
        ROOT
        / "figures/jtm_main_figure6_wave60/"
        "Figure_6_170x225mm_JTM_wave60_narrative_layout_v1"
    ),
}


if __name__ == "__main__":
    release.main()
