#!/usr/bin/env python3
"""Finalize Gate 8 figure provenance and output-integrity audit."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
FIG = ROOT / "figures/gate8"
OUT = ROOT / "results/gate8"
CONTRACT = ROOT / "config/gate8_figure_contract.tsv"
PALETTE = ROOT / "config/gate8_published_palette.tsv"

FILES = {
    "G8_F01": "G8_F01_local_tf_consensus_rank",
    "G8_F02": "G8_F02_grn_seed_patient_recurrence_heatmap",
    "G8_F03": "G8_F03_candidate_core_chord",
    "G8_F04": "G8_F04_candidate_tf_expression_umap",
    "G8_F05": "G8_F05_candidate_tf_program_dotplot",
    "G8_F06": "G8_F06_virtualko_ranked_distance_bars",
    "G8_F07": "G8_F07_virtualko_core_enrichment_bubble",
    "G8_F08": "G8_F08_candidate_core_circular_network",
    "G8_F09": "G8_F09_two_resource_top50_venn",
}
PALETTE_IDS = {
    "G8_F01": "AU2026_bar,AU2026_canvas,AU2026_text",
    "G8_F02": "AU2026_heat_low,AU2026_heat_mid,AU2026_heat_high,AU2026_canvas,AU2026_text",
    "G8_F03": "AU2026_chord_ribbon plus registered AU2026 categorical entries,AU2026_canvas,AU2026_text",
    "G8_F04": "AU2026_expr_zero,AU2026_expr_high,AU2026_canvas,AU2026_text",
    "G8_F05": "AU2026_dot_low,AU2026_dot_mid,AU2026_dot_high,AU2026_canvas,AU2026_text",
    "G8_F06": "AU2026_bar,AU2026_canvas,AU2026_text",
    "G8_F07": "AU2026_enrich_low,AU2026_enrich_mid,AU2026_enrich_high,AU2026_canvas,AU2026_text",
    "G8_F08": "AU2026_network_low,AU2026_network_mid,AU2026_network_high,AU2026_network_edge,AU2026_canvas,AU2026_text",
    "G8_F09": "AU2026_venn_salmon,AU2026_venn_blue,AU2026_canvas,AU2026_text",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    contract = pd.read_csv(CONTRACT, sep="\t").set_index("figure_id")
    palette = pd.read_csv(PALETTE, sep="\t")
    registered_hex = set(palette["hex"].str.upper())
    rows = []
    missing = []
    for figure_id, stem in FILES.items():
        for fmt in ["pdf", "png"]:
            path = FIG / f"{stem}.{fmt}"
            if not path.exists() or path.stat().st_size == 0:
                missing.append(str(path))
                continue
            rows.append(
                {
                    "figure_id": figure_id,
                    "format": fmt,
                    "path": str(path.relative_to(ROOT)),
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                    "published_prototype": contract.loc[figure_id, "published_prototype"],
                    "locked_plot_type": contract.loc[figure_id, "locked_plot_type"],
                    "palette_ids": PALETTE_IDS[figure_id],
                    "status": "PASS",
                }
            )
    if missing:
        raise RuntimeError(f"Missing/empty contracted figures: {missing}")
    manifest = pd.DataFrame(rows)
    manifest.to_csv(OUT / "gate8_figure_provenance_manifest.tsv", sep="\t", index=False)

    scripts = sorted((ROOT / "scripts/gate8").glob("*.py"))
    unregistered_literals = []
    for script in scripts:
        text = script.read_text(encoding="utf-8")
        for value in re.findall(r"#[0-9A-Fa-f]{6}\b", text):
            if value.upper() not in registered_hex:
                unregistered_literals.append({"script": str(script.relative_to(ROOT)), "hex": value})
    audit = {
        "analysis": "Gate 8 final output integrity",
        "contracted_figure_n": len(FILES),
        "verified_file_n": len(manifest),
        "missing_or_empty": missing,
        "unregistered_hex_literals_in_gate8_python_scripts": unregistered_literals,
        "gate8_decision": "CROSS_PATIENT_SUPPORT_NOT_MET",
        "rank1_candidate": "FOXM1",
        "rank2_candidate": "MYC",
        "strict_supportive_gate_pass": False,
    }
    (OUT / "gate8_final_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(audit, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
