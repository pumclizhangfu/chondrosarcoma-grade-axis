#!/usr/bin/env python3
"""Audit Wave61 release integrity and Figure 6 manuscript cross-references."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results/wave61_six_figure_release"
RELEASE = ROOT / "figures/jtm_main_figures_wave61_release"
WAVE52 = ROOT / "figures/jtm_main_figures_wave52_release"
WAVE60 = (
    ROOT
    / "figures/jtm_main_figure6_wave60/"
    "Figure_6_170x225mm_JTM_wave60_narrative_layout_v1"
)
MANUSCRIPT = ROOT / "manuscript/main_manuscript_v1.md"
LEGENDS = ROOT / "manuscript/figure_legends_v1.md"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    manuscript = MANUSCRIPT.read_text(encoding="utf-8")
    legends = LEGENDS.read_text(encoding="utf-8")
    manifest = pd.read_csv(RESULTS / "wave61_active_main_figure_release.tsv", sep="\t")
    qc = pd.read_csv(RESULTS / "wave61_release_qc.tsv", sep="\t")

    checks: list[dict[str, object]] = []

    def add(check: str, passed: bool, detail: str) -> None:
        checks.append({"check": check, "pass": bool(passed), "detail": detail})

    add(
        "release_manifest_has_six_figures",
        len(manifest) == 6 and manifest["figure"].nunique() == 6,
        f"rows={len(manifest)}; unique={manifest['figure'].nunique()}",
    )
    add(
        "release_qc_all_pass",
        bool(qc["pass"].all()),
        "; ".join(qc.loc[~qc["pass"], "check"].astype(str)),
    )
    figure6 = manifest.loc[manifest["figure"].eq(6)].iloc[0]
    add(
        "figure6_active_wave60_v1",
        figure6["active_wave"] == "wave60_v1",
        str(figure6["active_wave"]),
    )
    add(
        "figure6_release_matches_wave60_pdf",
        sha256(RELEASE / "Figure_6.pdf") == sha256(WAVE60.with_suffix(".pdf")),
        sha256(RELEASE / "Figure_6.pdf"),
    )
    add(
        "figure6_release_matches_wave60_png",
        sha256(RELEASE / "Figure_6.png") == sha256(WAVE60.with_suffix(".png")),
        sha256(RELEASE / "Figure_6.png"),
    )
    add(
        "figure6_release_matches_wave60_tiff",
        sha256(RELEASE / "Figure_6.tiff") == sha256(WAVE60.with_suffix(".tiff")),
        sha256(RELEASE / "Figure_6.tiff"),
    )
    for figure in range(1, 6):
        add(
            f"figure{figure}_unchanged_from_wave52",
            sha256(RELEASE / f"Figure_{figure}.pdf")
            == sha256(WAVE52 / f"Figure_{figure}.pdf"),
            sha256(RELEASE / f"Figure_{figure}.pdf"),
        )

    combined = fitz.open(RELEASE / "JTM_Main_Figures_1_to_6_review_copy.pdf")
    combined_pages = combined.page_count
    combined.close()
    add("combined_review_has_six_pages", combined_pages == 6, f"pages={combined_pages}")

    required_manuscript = {
        "new_figure6c_gene_display": "all 1,965 measured genes",
        "overlap_free_reassigned_to_table_s13": "0.9375 (Supplementary Table S13)",
        "tme_reassigned_to_figure_s16": "Figure S16A,B",
        "dependency_mapped_to_figure6d": "Figure 6D and Figure S11",
        "gdsc_mapped_to_figure6e": "198/200 measured values (Figure 6E)",
        "mr_coloc_mapped_to_figure6f": "Figure 6F; all estimates and regional panels are in Figure S19",
    }
    for check, phrase in required_manuscript.items():
        add(check, phrase in manuscript, phrase)

    stale_manuscript = {
        "stale_overlap_free_figure6c": "0.9375 (Figure 6C)",
        "stale_tme_figure6d": "higher score (Figure 6D)",
        "stale_dependency_figure6e": "Figure 6E and Figure S11",
        "stale_drug_tier_figure6f": "eligible (Figure 6F)",
    }
    for check, phrase in stale_manuscript.items():
        add(check, phrase not in manuscript, phrase)

    for label in "ABCDEF":
        add(
            f"legend_panel_{label}_present",
            bool(re.search(rf"\*\*{label},\*\*", legends)),
            f"panel={label}",
        )
    add(
        "legend_names_wave61_and_wave60",
        "active Wave61 main-text release" in legends and "Wave60 v1" in legends,
        "Wave61 release; Figure 6 Wave60 v1",
    )
    add(
        "legend_has_no_wave34_active_mapping",
        "Wave34 v1" not in legends,
        "Wave34 v1",
    )
    add(
        "legend_records_published_grammars",
        all(
            token in legends
            for token in ["Ao et al.", "Bailey et al.", "Sharifnia et al.", "Li et al."]
        ),
        "Ao; Bailey; Sharifnia; Li",
    )
    add(
        "no_analysis_refit_in_release",
        bool((~manifest["statistics_refit"]).all()),
        f"refit_rows={int(manifest['statistics_refit'].sum())}",
    )

    frame = pd.DataFrame(checks)
    frame.to_csv(
        RESULTS / "wave61_figure6_manuscript_integration_audit.tsv", sep="\t", index=False
    )
    failed = frame.loc[~frame["pass"]]
    summary = {
        "release": "wave61",
        "figure6_source": "wave60_v1",
        "checks": int(len(frame)),
        "passed": int(frame["pass"].sum()),
        "failed": int((~frame["pass"]).sum()),
        "all_pass": bool(frame["pass"].all()),
        "statistics_refit": False,
        "wave52_preserved": True,
        "failed_checks": failed["check"].tolist(),
    }
    (RESULTS / "wave61_figure6_integration_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    if not frame["pass"].all():
        raise RuntimeError(failed.to_dict(orient="records"))
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
