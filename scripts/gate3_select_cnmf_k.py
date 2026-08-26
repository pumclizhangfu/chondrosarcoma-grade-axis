#!/usr/bin/env python3
"""Apply the locked, label-free Gate-3 cNMF K-selection rule."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from cnmf.cnmf import load_df_from_npz


ROOT = Path(__file__).resolve().parents[1]
STATS_NPZ = (
    ROOT
    / "results"
    / "gate3"
    / "cnmf"
    / "GSE184118_balanced"
    / "GSE184118_balanced.k_selection_stats.df.npz"
)
OUTPUT = ROOT / "results" / "gate3" / "gse184118_cnmf_k_selection.tsv"
DECISION = ROOT / "results" / "gate3" / "gse184118_cnmf_k_decision.tsv"
GATE = ROOT / "results" / "gate3" / "gate3_cnmf_k_selection_gate.tsv"

STABILITY_FLOOR = 0.80
EXPECTED_KS = list(range(4, 13))


def main() -> None:
    stats = load_df_from_npz(STATS_NPZ).sort_values("k").reset_index(drop=True)
    stats["k"] = stats["k"].astype(int)
    x = (stats["k"] - stats["k"].min()) / (stats["k"].max() - stats["k"].min())
    log_error = np.log10(stats["prediction_error"])
    y = (log_error - log_error.min()) / (log_error.max() - log_error.min())
    stats["k_scaled"] = x
    stats["log10_error_scaled"] = y
    stats["elbow_perpendicular_distance"] = np.abs(x + y - 1) / np.sqrt(2)
    max_distance = stats["elbow_perpendicular_distance"].max()
    elbow_k = int(
        stats.loc[
            np.isclose(stats["elbow_perpendicular_distance"], max_distance), "k"
        ].min()
    )

    eligible = stats.loc[stats["silhouette"] >= STABILITY_FLOOR].copy()
    used_fallback = eligible.empty
    if used_fallback:
        selected_k = int(
            stats.sort_values(["silhouette", "k"], ascending=[False, True]).iloc[0]["k"]
        )
        decision_rule = "no K met stability floor; maximum silhouette with smaller-K tie break"
    else:
        eligible["distance_to_elbow"] = (eligible["k"] - elbow_k).abs()
        selected_k = int(eligible.sort_values(["distance_to_elbow", "k"]).iloc[0]["k"])
        decision_rule = "closest stability-eligible K to deterministic log-error elbow; smaller-K tie break"

    stats["meets_stability_floor"] = stats["silhouette"] >= STABILITY_FLOOR
    stats["unconstrained_elbow"] = stats["k"] == elbow_k
    stats["selected_k"] = stats["k"] == selected_k
    stats.to_csv(OUTPUT, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "selected_k": selected_k,
                "unconstrained_elbow_k": elbow_k,
                "selected_k_silhouette": float(
                    stats.loc[stats["k"] == selected_k, "silhouette"].iloc[0]
                ),
                "selected_k_prediction_error": float(
                    stats.loc[stats["k"] == selected_k, "prediction_error"].iloc[0]
                ),
                "stability_floor": STABILITY_FLOOR,
                "used_no_eligible_k_fallback": used_fallback,
                "decision_rule": decision_rule,
                "grade_labels_used": False,
            }
        ]
    ).to_csv(DECISION, sep="\t", index=False)

    checks = [
        ("candidate K grid complete", stats["k"].tolist(), EXPECTED_KS),
        ("all statistics finite", bool(np.isfinite(stats[["silhouette", "prediction_error"]]).all().all()), True),
        ("selected K meets stability floor", bool(stats.loc[stats["k"] == selected_k, "meets_stability_floor"].iloc[0]), True),
        ("selected K equals unconstrained elbow when elbow eligible", selected_k, elbow_k),
        ("grade labels used", False, False),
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
    if bool((gate["status"] != "PASS").any()):
        raise RuntimeError(f"Gate-3 K-selection checks failed: {gate.to_dict('records')}")
    print(f"PASS: selected K={selected_k}; unconstrained elbow={elbow_k}")


if __name__ == "__main__":
    main()
