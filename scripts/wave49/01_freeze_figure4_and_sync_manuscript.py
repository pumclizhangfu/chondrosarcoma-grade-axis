#!/usr/bin/env python3
"""Freeze Wave48 Figure 4 and audit manuscript-to-panel consistency.

This integration step does not refit any analysis. It records the active six-figure
release, binds Figure 4 claims to panels and locked source files, and fails if the
manuscript drifts back to a superseded Figure 4 grammar.
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "wave49_figure4_manuscript_integration"
REPORT = ROOT / "reports" / "156_wave49_figure4_freeze_and_manuscript_integration.md"

FIGURE4_STEM = (
    ROOT
    / "figures"
    / "jtm_main_figure4_wave48"
    / "Figure_4_170x225mm_JTM_wave48_D_decomposition_v1"
)

ACTIVE_FIGURES = {
    "Figure 1": "figures/jtm_main_figure1_wave38/Figure_1_170x225mm_JTM_wave38_E_upgrade_v3",
    "Figure 2": "figures/jtm_main_figure2_wave40/Figure_2_170x225mm_JTM_wave40_E_upgrade_v1",
    "Figure 3": "figures/jtm_main_figure3_wave42/Figure_3_170x225mm_JTM_wave42_highend_v1",
    "Figure 4": "figures/jtm_main_figure4_wave48/Figure_4_170x225mm_JTM_wave48_D_decomposition_v1",
    "Figure 5": "figures/jtm_main_figure5_wave34/Figure_5_170x225mm_JTM_wave34_association_not_mechanism_v1",
    "Figure 6": "figures/jtm_main_figure6_wave34/Figure_6_170x225mm_JTM_wave34_spatial_translational_ceiling_v1",
}

PANEL_CONTRACT = [
    {
        "panel": "4A",
        "manuscript_claim": "P7-high malignant cells are localized on the full 10,108-cell embedding",
        "display_unit": "cell (descriptive only)",
        "source": "results/wave48_figure4/Figure_4A_C_cell_annotations.tsv.gz",
        "locked_grammar": "malignant-cell embedding",
        "inferential_guardrail": "No cell-level hypothesis test",
    },
    {
        "panel": "4B",
        "manuscript_claim": "Continuous P7 usage and exact P7-high fraction are shown for each of six patients",
        "display_unit": "cell distribution stratified by patient",
        "source": "results/wave48_figure4/Figure_4B_source.tsv",
        "locked_grammar": "filled ridge distributions",
        "inferential_guardrail": "Patient-level inference only",
    },
    {
        "panel": "4C",
        "manuscript_claim": "The frozen 30-gene program concentrates in the P7-high tail",
        "display_unit": "all 10,108 malignant cells",
        "source": "results/wave48_figure4/Figure_4C_expression_zscore.npz",
        "locked_grammar": "sorted-cell expression heatmap",
        "inferential_guardrail": "No cell subsampling; display transform only",
    },
    {
        "panel": "4D",
        "manuscript_claim": "Cell-cycle adjustment removes 63.0%-66.8% of bulk effects and P7-high removal attenuates model30/core12 by 87.4%/96.1%",
        "display_unit": "six bulk specifications plus two patient-level single-cell decompositions",
        "source": "results/wave48_figure4/Figure_4D_source.tsv",
        "locked_grammar": "absolute total decomposed into retained and removed components",
        "inferential_guardrail": "Separate bulk and single-cell axes; no cross-unit comparison or causal attribution",
    },
    {
        "panel": "4E",
        "manuscript_claim": "Patient-balanced median attenuation is 87.7% for model30 and 96.3% for core12",
        "display_unit": "200 deterministic sensitivity draws per signature",
        "source": "results/wave48_figure4/Figure_4E_draw_source.tsv",
        "locked_grammar": "filled full violin",
        "inferential_guardrail": "Draws are not independent biological replicates",
    },
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_qc(path: Path) -> dict[str, bool]:
    with path.open(encoding="utf-8", newline="") as handle:
        return {row["check"]: row["pass"] == "True" for row in csv.DictReader(handle, delimiter="\t")}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manuscript = (ROOT / "manuscript" / "main_manuscript_v1.md").read_text(encoding="utf-8")
    legends = (ROOT / "manuscript" / "figure_legends_v1.md").read_text(encoding="utf-8")

    qc48 = read_qc(ROOT / "results" / "wave48_figure4" / "Figure_4_wave48_qc.tsv")
    active_rows: list[dict[str, object]] = []
    all_active_outputs_exist = True
    for figure, relative_stem in ACTIVE_FIGURES.items():
        stem = ROOT / relative_stem
        paths = {suffix: stem.with_suffix(suffix) for suffix in (".pdf", ".png", ".tiff")}
        exists = all(path.exists() for path in paths.values())
        all_active_outputs_exist &= exists
        active_rows.append(
            {
                "figure": figure,
                "active_wave": relative_stem.split("_")[-1].split("/")[0] if False else relative_stem.split("/")[1].rsplit("_", 1)[-1],
                "pdf": paths[".pdf"].relative_to(ROOT),
                "png": paths[".png"].relative_to(ROOT),
                "tiff": paths[".tiff"].relative_to(ROOT),
                "all_outputs_exist": exists,
                "pdf_sha256": sha256(paths[".pdf"]) if paths[".pdf"].exists() else "",
                "release_status": "frozen" if figure in {"Figure 1", "Figure 2", "Figure 3", "Figure 4"} else "active_pending_visual_review",
            }
        )

    for row in PANEL_CONTRACT:
        row["source_exists"] = (ROOT / str(row["source"])).exists()

    required_legend_phrases = [
        "UMAP of all 10,108 strict primary malignant cells",
        "Patient-stratified filled ridge distributions",
        "Expression of all 30 frozen model genes across all 10,108 malignant cells",
        "Absolute effect decomposition after cell-cycle/P7 adjustment",
        "Filled distributions from 200 deterministic patient-balanced draws per signature",
    ]
    forbidden_legacy_phrases = [
        "Raw, overlap-free cell-cycle and residual grade effects",
        "Value-annotated raw and residual coefficient heatmap",
        "Patient-wise 100% malignant-cell composition bars",
        "Boxes show the interquartile range, center lines the median and whiskers",
    ]
    required_text_phrases = [
        "Figure 4D, bulk section, and Figure S18",
        "Figure 4A,B",
        "Figure 4C",
        "Figure 4D, single-cell section",
    ]

    checks = {
        "wave48_all_figure_qc_pass": all(qc48.values()),
        "active_six_figure_outputs_exist": all_active_outputs_exist,
        "figure4_pdf_png_tiff_exist": all(FIGURE4_STEM.with_suffix(x).exists() for x in (".pdf", ".png", ".tiff")),
        "all_panel_contract_sources_exist": all(bool(row["source_exists"]) for row in PANEL_CONTRACT),
        "figure4_legend_matches_wave48_panels": all(x in legends for x in required_legend_phrases),
        "legacy_figure4_legend_removed": not any(x in legends for x in forbidden_legacy_phrases),
        "main_text_panel_citations_synced": all(x in manuscript for x in required_text_phrases),
        "figure4_declared_frozen_at_wave48": "Figure 4 is frozen at Wave48" in legends,
        "no_provisional_marker_in_figure4_legend": "provisional" not in legends.lower().split("## figure 4", 1)[1].split("## figure 5", 1)[0],
        "no_analysis_refit_in_wave48": json.loads((ROOT / "results" / "wave48_figure4" / "Figure_4_wave48_build_metadata.json").read_text(encoding="utf-8"))["statistics_refit"] is False,
    }

    write_tsv(OUT / "wave49_active_main_figure_release.tsv", active_rows)
    write_tsv(OUT / "wave49_figure4_claim_panel_contract.tsv", PANEL_CONTRACT)
    write_tsv(OUT / "wave49_integration_qc.tsv", [{"check": key, "pass": value} for key, value in checks.items()])

    audit = {
        "release": "Wave49 Figure 4 manuscript integration",
        "figure4_wave": "Wave48",
        "display_only": True,
        "statistics_refit": False,
        "figure4_pdf_sha256": sha256(FIGURE4_STEM.with_suffix(".pdf")),
        "manuscript_sha256": sha256(ROOT / "manuscript" / "main_manuscript_v1.md"),
        "figure_legends_sha256": sha256(ROOT / "manuscript" / "figure_legends_v1.md"),
        "checks": checks,
    }
    (OUT / "wave49_integration_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    status = "PASS" if all(checks.values()) else "FAIL"
    report_lines = [
        "# Wave49: Figure 4 freeze and manuscript integration",
        "",
        f"**Integration status: {status}.** Figure 4 is frozen at Wave48. This step synchronized manuscript references and the legend; it did not refit statistics or alter any frozen value.",
        "",
        "## Changes incorporated",
        "",
        "- Replaced the superseded Figure 4 legend with the active A–E display grammar: UMAP, patient ridges, sorted-cell heatmap, absolute effect decomposition and filled sensitivity violins.",
        "- Remapped the bulk attenuation result to Figure 4D, P7 localization/fractions to Figure 4A–B, the 30-gene sorted-cell display to Figure 4C and the single-cell attenuation decomposition to Figure 4D.",
        "- Registered the active six-figure release without overwriting historical Wave34 manifests.",
        "- Bound each Figure 4 claim to its locked Wave48 source and inferential guardrail.",
        "",
        "## QC",
        "",
    ]
    report_lines.extend(f"- {'PASS' if value else 'FAIL'} — {key}" for key, value in checks.items())
    report_lines.extend(
        [
            "",
            "## Next visual-review target",
            "",
            "Figure 5 remains active at Wave34 and is the next unfrozen main figure. Its scientific role remains an association-to-mechanism stress test; visual changes must preserve all negative and discordant results and use registered published panel grammars.",
            "",
        ]
    )
    REPORT.write_text("\n".join(report_lines), encoding="utf-8")

    if not all(checks.values()):
        failed = ", ".join(key for key, value in checks.items() if not value)
        raise SystemExit(f"Wave49 integration failed: {failed}")
    print(f"Wave49 integration PASS: {len(checks)} checks")


if __name__ == "__main__":
    main()
