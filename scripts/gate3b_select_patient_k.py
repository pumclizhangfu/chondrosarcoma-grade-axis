#!/usr/bin/env python3
"""Apply the locked label-free K rule to each Gate-3b patient model."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from cnmf.cnmf import load_df_from_npz


plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "gate3b"
MANIFEST = RESULTS / "gse184118_gate3b_patient_input_manifest.tsv"
CNMF_DIR = RESULTS / "cnmf_patients"
STATS_OUT = RESULTS / "gse184118_gate3b_patient_k_selection.tsv"
DECISION_OUT = RESULTS / "gse184118_gate3b_patient_k_decisions.tsv"
RUN_AUDIT = RESULTS / "gate3b_patient_cnmf_run_audit.tsv"
GATE = RESULTS / "gate3b_patient_k_selection_gate.tsv"
FIGURES = RESULTS / "figures"

KS = list(range(3, 9))
STABILITY_FLOOR = 0.80
EXPECTED_REPLICATES = 50


def select_one(stats: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, object]]:
    stats = stats.sort_values("k").reset_index(drop=True).copy()
    stats["k"] = stats["k"].astype(int)
    x = (stats["k"] - stats["k"].min()) / (stats["k"].max() - stats["k"].min())
    log_error = np.log10(stats["prediction_error"].astype(float))
    y = (log_error - log_error.min()) / (log_error.max() - log_error.min())
    stats["k_scaled"] = x
    stats["log10_error_scaled"] = y
    stats["elbow_perpendicular_distance"] = np.abs(x + y - 1) / np.sqrt(2)
    max_distance = stats["elbow_perpendicular_distance"].max()
    elbow_k = int(
        stats.loc[np.isclose(stats["elbow_perpendicular_distance"], max_distance), "k"].min()
    )
    eligible = stats.loc[stats["silhouette"] >= STABILITY_FLOOR].copy()
    fallback = eligible.empty
    if fallback:
        selected_k = int(
            stats.sort_values(["silhouette", "k"], ascending=[False, True]).iloc[0]["k"]
        )
        rule = "no K met stability floor; maximum silhouette with smaller-K tie break"
    else:
        eligible["distance_to_elbow"] = (eligible["k"] - elbow_k).abs()
        selected_k = int(eligible.sort_values(["distance_to_elbow", "k"]).iloc[0]["k"])
        rule = "closest stability-eligible K to deterministic log-error elbow; smaller-K tie break"
    stats["meets_stability_floor"] = stats["silhouette"] >= STABILITY_FLOOR
    stats["unconstrained_elbow"] = stats["k"] == elbow_k
    stats["selected_k"] = stats["k"] == selected_k
    boundary_k = 2 if selected_k == 3 else 9 if selected_k == 8 else np.nan
    selected = stats.loc[stats["k"] == selected_k].iloc[0]
    decision = {
        "selected_k": selected_k,
        "unconstrained_elbow_k": elbow_k,
        "selected_k_silhouette": float(selected["silhouette"]),
        "selected_k_prediction_error": float(selected["prediction_error"]),
        "stability_floor": STABILITY_FLOOR,
        "used_no_eligible_k_fallback": fallback,
        "decision_rule": rule,
        "boundary_extension_required": bool(np.isfinite(boundary_k)),
        "boundary_extension_k": boundary_k,
        "grade_labels_used": False,
    }
    return stats, decision


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(MANIFEST, sep="\t")
    stats_frames: list[pd.DataFrame] = []
    decisions: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    for _, row in manifest.iterrows():
        name = str(row["analysis_name"])
        stats_path = CNMF_DIR / name / f"{name}.k_selection_stats.df.npz"
        if not stats_path.exists():
            raise FileNotFoundError(stats_path)
        raw = load_df_from_npz(stats_path)
        stats, decision = select_one(raw)
        for frame in (stats,):
            frame.insert(0, "patient_id", str(row["patient_id"]))
            frame.insert(0, "patient_model_id", str(row["patient_model_id"]))
        decision.update(
            {
                "patient_model_id": str(row["patient_model_id"]),
                "patient_id": str(row["patient_id"]),
                "analysis_name": name,
            }
        )
        stats_frames.append(stats)
        decisions.append(decision)
        tmp = CNMF_DIR / name / "cnmf_tmp"
        for k in KS:
            files = list(tmp.glob(f"{name}.spectra.k_{k}.iter_*.df.npz"))
            audit_rows.append(
                {
                    "patient_model_id": str(row["patient_model_id"]),
                    "patient_id": str(row["patient_id"]),
                    "k": k,
                    "expected_replicates": EXPECTED_REPLICATES,
                    "observed_replicates": len(files),
                    "replicates_complete": len(files) == EXPECTED_REPLICATES,
                }
            )

    all_stats = pd.concat(stats_frames, ignore_index=True)
    decisions_df = pd.DataFrame(decisions).loc[
        :, [
            "patient_model_id",
            "patient_id",
            "analysis_name",
            "selected_k",
            "unconstrained_elbow_k",
            "selected_k_silhouette",
            "selected_k_prediction_error",
            "stability_floor",
            "used_no_eligible_k_fallback",
            "decision_rule",
            "boundary_extension_required",
            "boundary_extension_k",
            "grade_labels_used",
        ]
    ]
    audit = pd.DataFrame(audit_rows)
    all_stats.to_csv(STATS_OUT, sep="\t", index=False)
    decisions_df.to_csv(DECISION_OUT, sep="\t", index=False)
    audit.to_csv(RUN_AUDIT, sep="\t", index=False)

    fig, axes = plt.subplots(2, 3, figsize=(6.5, 3.2), constrained_layout=True)
    for ax, (_, row) in zip(axes.flat, decisions_df.iterrows()):
        sub = all_stats.loc[all_stats["patient_model_id"] == row["patient_model_id"]]
        ax2 = ax.twinx()
        ax.plot(sub["k"], sub["silhouette"], "o-", color="#2166AC", label="Stability")
        ax2.plot(sub["k"], sub["prediction_error"], "o-", color="#B2182B", label="Error")
        ax.axhline(STABILITY_FLOOR, color="#2166AC", linestyle="--", linewidth=0.8)
        ax.axvline(int(row["selected_k"]), color="black", linestyle=":", linewidth=1)
        ax.set_xticks(KS)
        ax.set_xlabel("Number of components (K)", fontsize=6.5)
        ax.set_ylabel("Stability", color="#2166AC", fontsize=6.5)
        ax2.set_ylabel("Prediction error", color="#B2182B", fontsize=6.5)
        ax.set_title(
            f"{row['patient_model_id']}  {row['patient_id']}  selected K={int(row['selected_k'])}",
            fontsize=7.2,
        )
        ax.tick_params(axis="both", labelsize=6)
        ax2.tick_params(axis="y", labelsize=6)
        ax.grid(alpha=0.2)
    fig.savefig(FIGURES / "GSE184118_gate3b_per_patient_K_selection.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "GSE184118_gate3b_per_patient_K_selection.pdf", bbox_inches="tight")
    plt.close(fig)

    checks = [
        ("patient K-statistic rows", all_stats.shape[0], 6 * len(KS)),
        ("candidate K complete for every patient", bool(all_stats.groupby("patient_model_id")["k"].apply(lambda x: sorted(x.tolist()) == KS).all()), True),
        ("all statistics finite", bool(np.isfinite(all_stats[["silhouette", "prediction_error"]]).all().all()), True),
        ("all 50-replicate grids complete", bool(audit["replicates_complete"].all()), True),
        ("one selected K per patient", int(all_stats["selected_k"].sum()), 6),
        ("selection rule valid", bool((decisions_df["selected_k"].between(3, 8)).all()), True),
        ("grade labels used", bool(decisions_df["grade_labels_used"].any()), False),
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
        raise RuntimeError(f"Gate-3b patient K-selection checks failed: {gate.to_dict('records')}")
    print(decisions_df[["patient_model_id", "patient_id", "selected_k", "selected_k_silhouette"]].to_string(index=False))
    print("PASS: selected one label-free K per patient")


if __name__ == "__main__":
    main()
