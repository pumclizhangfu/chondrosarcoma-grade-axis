#!/usr/bin/env python3
"""Audit rebuilt Gate-3 outputs against surviving frozen downstream exports."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
USAGE = ROOT / "results" / "gate3" / "gse184118_cnmf_projected_usage.tsv.gz"
TOP = ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv"
K_DECISION = ROOT / "results" / "gate3" / "gse184118_cnmf_k_decision.tsv"
FROZEN_CELLS = ROOT / "results" / "gate7" / "gate7_cellular_localization_scores.tsv.gz"
FROZEN_OVERLAP = ROOT / "results" / "gate7" / "gate7_signature_cnmf_top50_overlap.tsv"
OUTPUT = ROOT / "results" / "gate3" / "gate3_recovery_downstream_concordance.tsv"
GATE = ROOT / "results" / "gate3" / "gate3_recovery_downstream_concordance_gate.tsv"


def main() -> None:
    rebuilt = pd.read_csv(USAGE, sep="\t", index_col="cell_id")
    frozen = pd.read_csv(FROZEN_CELLS, sep="\t", index_col="cell_id")
    frozen_projected = frozen.loc[
        frozen["sensitivity_malignant_scevan"].astype(bool)
    ].copy()
    if set(rebuilt.index) != set(frozen_projected.index):
        raise RuntimeError("Rebuilt projected-cell IDs do not match the frozen Gate-7 export")
    rebuilt = rebuilt.loc[frozen_projected.index]

    rows: list[dict[str, object]] = []
    for program in [f"P{x}" for x in range(1, 8)]:
        x = rebuilt[program].to_numpy(dtype=float)
        y = frozen_projected[f"cnmf_{program}_usage"].to_numpy(dtype=float)
        rows.append(
            {
                "comparison": "projected_usage",
                "program": program,
                "n": len(x),
                "pearson_r": float(np.corrcoef(x, y)[0, 1]),
                "mean_absolute_difference": float(np.mean(np.abs(x - y))),
                "maximum_absolute_difference": float(np.max(np.abs(x - y))),
            }
        )
    concordance = pd.DataFrame(rows)
    concordance.to_csv(OUTPUT, sep="\t", index=False)

    rebuilt_dominant = rebuilt[[f"P{x}" for x in range(1, 8)]].idxmax(axis=1)
    frozen_dominant = frozen_projected["cnmf_dominant_program"].astype(str)
    dominant_agreement = float((rebuilt_dominant == frozen_dominant).mean())

    top = pd.read_csv(TOP, sep="\t")
    frozen_overlap = pd.read_csv(FROZEN_OVERLAP, sep="\t").set_index("program")
    signature = set(
        str(frozen_overlap.loc["P7", "overlap_genes"]).split(";")
    )
    observed_overlap = {}
    for program in [f"P{x}" for x in range(1, 8)]:
        genes = set(
            top.loc[(top["program"] == program) & (top["rank"] <= 50), "gene"].astype(str)
        )
        observed_overlap[program] = len(genes & signature)
    expected_overlap = frozen_overlap["overlap_count"].astype(int).to_dict()

    decision = pd.read_csv(K_DECISION, sep="\t").iloc[0]
    checks = [
        ("projected cells", len(rebuilt), 10988),
        ("minimum per-program usage Pearson r", concordance["pearson_r"].min() >= 0.999, True),
        ("dominant-program agreement", dominant_agreement >= 0.995, True),
        ("top-50 frozen signature overlap", observed_overlap, expected_overlap),
        ("selected K", int(decision["selected_k"]), 7),
        (
            "selected K silhouette rounds to frozen report",
            round(float(decision["selected_k_silhouette"]), 4),
            0.8656,
        ),
    ]
    gate = pd.DataFrame(
        [
            {
                "check": name,
                "observed": observed,
                "expected": expected,
                "status": "PASS" if str(observed) == str(expected) else "FAIL",
            }
            for name, observed, expected in checks
        ]
    )
    gate.to_csv(GATE, sep="\t", index=False)
    if (gate["status"] != "PASS").any():
        raise RuntimeError(f"Gate-3 recovery concordance failed: {gate.to_dict('records')}")
    print(
        "PASS: rebuilt Gate-3 agrees with frozen downstream exports; "
        f"minimum usage r={concordance['pearson_r'].min():.6f}, "
        f"dominant agreement={dominant_agreement:.4%}"
    )


if __name__ == "__main__":
    main()
