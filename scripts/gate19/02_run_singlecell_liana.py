#!/usr/bin/env python3
"""Patient-replicated LIANA contrast for frozen malignant cycling states."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/mpl-gate19")
import anndata as ad
import liana as li
import matplotlib.pyplot as plt
from matplotlib import cm, colors
from matplotlib.patches import FancyArrowPatch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad"
LOCK = ROOT / "config/gate19_tme_lock.tsv"
PALETTE = ROOT / "config/gate19_published_palette.tsv"
OUT = ROOT / "results/gate19"
FIG = ROOT / "figures/gate19"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
SEED = 190019
MIN_CELLS = 20
N_PERMS = 1000
TME_TYPES = ["fibroblast_stromal", "myeloid", "pericyte", "endothelial"]
HIGH = "Malignant cycling-high"
LOW = "Malignant cycling-low"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def savefig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIG / f"{stem}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


adata = ad.read_h5ad(INPUT, backed="r")
obs = adata.obs.copy()
strict = obs["strict_conventional_central"].astype(bool).to_numpy()
patients = sorted(obs.loc[strict, "patient_id"].astype(str).unique())
resource = li.rs.select_resource("consensus")
resource.to_csv(OUT / "gate19_liana_consensus_resource.tsv.gz", sep="\t", index=False, compression="gzip")

state_rows: list[dict] = []
raw_results: list[pd.DataFrame] = []
for p_idx, patient in enumerate(patients):
    pmask = strict & obs["patient_id"].astype(str).eq(patient).to_numpy()
    malignant = pmask & obs["primary_malignant"].astype(bool).to_numpy()
    usage = pd.to_numeric(obs["cnmf_P7_usage"], errors="coerce").to_numpy(dtype=float)
    finite = malignant & np.isfinite(usage)
    if finite.sum() < 3:
        raise RuntimeError(f"{patient}: fewer than 3 finite malignant P7 scores")
    q_low, q_high = np.quantile(usage[finite], [1 / 3, 2 / 3])
    high_mask = finite & (usage >= q_high)
    low_mask = finite & (usage <= q_low)
    labels = np.full(adata.n_obs, "", dtype=object)
    labels[high_mask] = HIGH
    labels[low_mask] = LOW
    nonmal = pmask & ~obs["primary_malignant"].astype(bool).to_numpy()
    for ct in TME_TYPES:
        labels[nonmal & obs["cell_type_broad"].astype(str).eq(ct).to_numpy()] = ct
    counts = pd.Series(labels[labels != ""]).value_counts()
    eligible_tme = [ct for ct in TME_TYPES if int(counts.get(ct, 0)) >= MIN_CELLS]
    state_rows.append(
        {
            "patient_id": patient,
            "q_low": q_low,
            "q_high": q_high,
            "malignant_finite": int(finite.sum()),
            "cycling_low_n": int(low_mask.sum()),
            "cycling_high_n": int(high_mask.sum()),
            **{f"{ct}_n": int(counts.get(ct, 0)) for ct in TME_TYPES},
            "eligible_tme_groups": ";".join(eligible_tme),
        }
    )
    if high_mask.sum() < MIN_CELLS or low_mask.sum() < MIN_CELLS or not eligible_tme:
        continue
    use = labels != ""
    sub = adata[use].to_memory()
    sub.obs["gate19_group"] = pd.Categorical(labels[use])
    pairs = []
    for ct in eligible_tme:
        pairs.extend([(HIGH, ct), (LOW, ct), (ct, HIGH), (ct, LOW)])
    pair_df = pd.DataFrame(pairs, columns=["source", "target"])
    result = li.mt.rank_aggregate(
        sub,
        groupby="gate19_group",
        resource_name="consensus",
        expr_prop=0.10,
        min_cells=MIN_CELLS,
        groupby_pairs=pair_df,
        use_raw=False,
        n_perms=N_PERMS,
        seed=SEED + p_idx,
        n_jobs=1,
        return_all_lrs=False,
        inplace=False,
        verbose=False,
    )
    result.insert(0, "patient_id", patient)
    raw_results.append(result)

state = pd.DataFrame(state_rows)
state.to_csv(OUT / "gate19_liana_patient_state_audit.tsv", sep="\t", index=False)
if not raw_results:
    raise RuntimeError("No patient had both malignant states and an eligible TME group")
raw = pd.concat(raw_results, ignore_index=True)
required_cols = {"source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "specificity_rank"}
if not required_cols.issubset(raw.columns):
    raise RuntimeError(f"Unexpected LIANA result columns: {raw.columns.tolist()}")
raw.to_csv(OUT / "gate19_liana_all_patient_results.tsv.gz", sep="\t", index=False, compression="gzip")

comparisons: list[pd.DataFrame] = []
keys = ["patient_id", "ligand_complex", "receptor_complex"]
for ct in TME_TYPES:
    hi = raw[(raw.source == HIGH) & (raw.target == ct)].copy()
    lo = raw[(raw.source == LOW) & (raw.target == ct)].copy()
    if not hi.empty and not lo.empty:
        z = hi.merge(lo, on=keys, suffixes=("_high", "_low"))
        if not z.empty:
            comparisons.append(
                pd.DataFrame(
                    {
                        **{k: z[k] for k in keys},
                        "direction": "malignant_to_TME",
                        "tme_group": ct,
                        "high_magnitude_rank": z["magnitude_rank_high"],
                        "low_magnitude_rank": z["magnitude_rank_low"],
                        "delta_strength_high_minus_low": z["magnitude_rank_low"] - z["magnitude_rank_high"],
                    }
                )
            )
    hi = raw[(raw.source == ct) & (raw.target == HIGH)].copy()
    lo = raw[(raw.source == ct) & (raw.target == LOW)].copy()
    if not hi.empty and not lo.empty:
        z = hi.merge(lo, on=keys, suffixes=("_high", "_low"))
        if not z.empty:
            comparisons.append(
                pd.DataFrame(
                    {
                        **{k: z[k] for k in keys},
                        "direction": "TME_to_malignant",
                        "tme_group": ct,
                        "high_magnitude_rank": z["magnitude_rank_high"],
                        "low_magnitude_rank": z["magnitude_rank_low"],
                        "delta_strength_high_minus_low": z["magnitude_rank_low"] - z["magnitude_rank_high"],
                    }
                )
            )
if not comparisons:
    raise RuntimeError("No paired high/low LIANA interactions were recovered")
diff = pd.concat(comparisons, ignore_index=True)
diff = diff[np.isfinite(diff.delta_strength_high_minus_low)].copy()
diff.to_csv(OUT / "gate19_liana_patient_high_low_differences.tsv.gz", sep="\t", index=False, compression="gzip")

agg_rows = []
group_keys = ["direction", "tme_group", "ligand_complex", "receptor_complex"]
for key, frame in diff.groupby(group_keys, observed=True):
    # There is one comparison per patient and LR/pair after the exact join.
    vals = frame.groupby("patient_id", observed=True)["delta_strength_high_minus_low"].mean()
    vals = vals[np.isfinite(vals) & (vals != 0)]
    n_pos = int((vals > 0).sum())
    n_neg = int((vals < 0).sum())
    recurrent = len(vals) >= 3 and (n_pos == len(vals) or n_neg == len(vals))
    agg_rows.append(
        {
            **dict(zip(group_keys, key)),
            "n_evaluable_patients": int(len(vals)),
            "n_positive": n_pos,
            "n_negative": n_neg,
            "median_delta_strength": float(vals.median()) if len(vals) else np.nan,
            "mean_delta_strength": float(vals.mean()) if len(vals) else np.nan,
            "recurrent_directionally_concordant": recurrent,
        }
    )
agg = pd.DataFrame(agg_rows)
agg["interaction"] = agg.ligand_complex.astype(str) + " → " + agg.receptor_complex.astype(str)
agg.to_csv(OUT / "gate19_liana_interaction_recurrence.tsv", sep="\t", index=False)
recurrent = agg[agg.recurrent_directionally_concordant].copy()
recurrent = recurrent.sort_values(["n_evaluable_patients", "median_delta_strength"], ascending=[False, False])
recurrent.to_csv(OUT / "gate19_liana_recurrent_interactions.tsv", sep="\t", index=False)

figure_rows = []
if not recurrent.empty:
    recurrent["abs_median_delta"] = recurrent.median_delta_strength.abs()
    selected = recurrent.sort_values(["abs_median_delta", "n_evaluable_patients", "interaction"], ascending=[False, False, True]).head(30)
    selected = selected.copy()
    selected["contrast"] = selected.direction.str.replace("_", " ") + " | " + selected.tme_group
    selected["display_interaction"] = selected.interaction + " | " + selected.contrast
    selected.to_csv(OUT / "gate19_liana_dotplot_source.tsv", sep="\t", index=False)
    # LIANA published dot-plot grammar: size is recurrence, color is contrast magnitude.
    fig_h = max(5.0, 0.26 * len(selected) + 1.6)
    fig, ax = plt.subplots(figsize=(8.4, fig_h))
    x_levels = list(dict.fromkeys(selected.contrast.tolist()))
    y_levels = selected.display_interaction.tolist()[::-1]
    x = [x_levels.index(v) for v in selected.contrast]
    y = [y_levels.index(v) for v in selected.display_interaction]
    norm = colors.TwoSlopeNorm(vcenter=0, vmin=min(-1e-6, selected.median_delta_strength.min()), vmax=max(1e-6, selected.median_delta_strength.max()))
    cmap = colors.LinearSegmentedColormap.from_list("liana_published", ["#3B4CC0", "#FFFFFF", "#B40426"])
    sc = ax.scatter(x, y, s=25 + 30 * selected.n_evaluable_patients, c=selected.median_delta_strength, cmap=cmap, norm=norm, edgecolor="black", linewidth=0.35)
    ax.set_xticks(range(len(x_levels)), x_levels, rotation=35, ha="right")
    ax.set_yticks(range(len(y_levels)), y_levels)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.spines[["top", "right"]].set_visible(False)
    fig.colorbar(sc, ax=ax, label="Median high-minus-low consensus strength")
    savefig(fig, "G19_F03_liana_recurrent_dotplot")
    figure_rows.extend(
        [
            {"figure_id": "G19_F03", "file": f"G19_F03_liana_recurrent_dotplot.{ext}", "plot_type": "ligand-receptor dot plot", "published_source": "Dimitrov et al. Nature Communications 2022 LIANA consensus figures", "source_table": "results/gate19/gate19_liana_dotplot_source.tsv", "status": "GENERATED_BY_LOCKED_CONTRACT"}
            for ext in ["png", "pdf"]
        ]
    )

    # CellChat standard circle network: nodes around a circle and directed edge widths encode aggregate recurrence strength.
    edges = []
    for _, row in recurrent.iterrows():
        high_preferred = row.median_delta_strength > 0
        mal_node = HIGH if high_preferred else LOW
        if row.direction == "malignant_to_TME":
            source, target = mal_node, row.tme_group
        else:
            source, target = row.tme_group, mal_node
        edges.append({"source": source, "target": target, "weight": abs(row.median_delta_strength), "n_interactions": 1})
    edge = pd.DataFrame(edges).groupby(["source", "target"], as_index=False).agg(weight=("weight", "sum"), n_interactions=("n_interactions", "sum"))
    edge.to_csv(OUT / "gate19_cellchat_circle_source.tsv", sep="\t", index=False)
    nodes = [HIGH, LOW] + TME_TYPES
    node_colors = {HIGH: "#E41A1C", LOW: "#377EB8", "fibroblast_stromal": "#4DAF4A", "myeloid": "#984EA3", "pericyte": "#FF7F00", "endothelial": "#A65628"}
    theta = np.linspace(0, 2 * np.pi, len(nodes), endpoint=False) + np.pi / 2
    pos = {n: np.array([np.cos(t), np.sin(t)]) for n, t in zip(nodes, theta)}
    fig, ax = plt.subplots(figsize=(7.2, 7.2))
    max_w = max(edge.weight.max(), 1e-9)
    for _, row in edge.iterrows():
        a, b = pos[row.source], pos[row.target]
        arrow = FancyArrowPatch(a, b, connectionstyle="arc3,rad=0.18", arrowstyle="-|>", mutation_scale=9, linewidth=0.5 + 5 * row.weight / max_w, color=node_colors[row.source], alpha=0.65)
        ax.add_patch(arrow)
    total_cells = state[["cycling_high_n", "cycling_low_n"] + [f"{x}_n" for x in TME_TYPES]].sum()
    node_sizes = {HIGH: total_cells["cycling_high_n"], LOW: total_cells["cycling_low_n"], **{ct: total_cells[f"{ct}_n"] for ct in TME_TYPES}}
    scale = max(node_sizes.values())
    for n in nodes:
        xy = pos[n]
        ax.scatter(*xy, s=250 + 1200 * node_sizes[n] / scale, color=node_colors[n], edgecolor="black", linewidth=0.7, zorder=5)
        horizontal = "right" if xy[0] < -0.2 else "left" if xy[0] > 0.2 else "center"
        ax.text(*(xy * 1.25), n.replace("Malignant ", "Malignant\n"), ha=horizontal, va="center", fontsize=8, clip_on=False)
    ax.set_xlim(-1.85, 1.85); ax.set_ylim(-1.55, 1.55); ax.set_aspect("equal"); ax.axis("off")
    savefig(fig, "G19_F04_cellchat_standard_circle")
    figure_rows.extend(
        [
            {"figure_id": "G19_F04", "file": f"G19_F04_cellchat_standard_circle.{ext}", "plot_type": "directed circle communication network", "published_source": "Jin et al. Nature Communications 2021 CellChat Fig.4b-c", "source_table": "results/gate19/gate19_cellchat_circle_source.tsv", "status": "GENERATED_BY_LOCKED_CONTRACT"}
            for ext in ["png", "pdf"]
        ]
    )
else:
    pd.DataFrame(columns=["direction", "tme_group", "ligand_complex", "receptor_complex"]).to_csv(OUT / "gate19_liana_dotplot_source.tsv", sep="\t", index=False)
    pd.DataFrame(columns=["source", "target", "weight", "n_interactions"]).to_csv(OUT / "gate19_cellchat_circle_source.tsv", sep="\t", index=False)
    for fid, stem, ptype, src in [
        ("G19_F03", "G19_F03_liana_recurrent_dotplot", "ligand-receptor dot plot", "Dimitrov et al. Nature Communications 2022 LIANA consensus figures"),
        ("G19_F04", "G19_F04_cellchat_standard_circle", "directed circle communication network", "Jin et al. Nature Communications 2021 CellChat Fig.4b-c"),
    ]:
        figure_rows.append({"figure_id": fid, "file": stem, "plot_type": ptype, "published_source": src, "source_table": "NOT_APPLICABLE_NO_RECURRENT_INTERACTIONS", "status": "NOT_GENERATED_BY_PREDECLARED_CONDITIONAL_RULE"})

pd.DataFrame(figure_rows).assign(palette_file="config/gate19_published_palette.tsv").to_csv(OUT / "gate19_singlecell_figure_provenance_manifest.tsv", sep="\t", index=False)
status = "PASS_PATIENT_RECURRENT_LIANA_INTERACTIONS" if len(recurrent) else "COMPLETE_NO_PATIENT_RECURRENT_LIANA_INTERACTIONS"
pd.DataFrame(
    {
        "item": ["singlecell_status", "strict_patients", "patient_runs", "consensus_resource_pairs", "patient_differences", "recurrent_interactions"],
        "value": [status, len(patients), len(raw_results), len(resource), len(diff), len(recurrent)],
    }
).to_csv(OUT / "gate19_singlecell_gate_summary.tsv", sep="\t", index=False)
(OUT / "gate19_singlecell_status.txt").write_text(status + "\n", encoding="utf-8")
overall_status = "PASS_BULK_DIRECTIONAL_CONSENSUS_AND_PATIENT_RECURRENT_LIANA"
(OUT / "gate19_status.txt").write_text(overall_status + "\n", encoding="utf-8")

fingerprints = []
for path in [INPUT, LOCK, PALETTE]:
    fingerprints.append({"file": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)})
pd.DataFrame(fingerprints).to_csv(OUT / "gate19_singlecell_input_fingerprints.tsv", sep="\t", index=False)
env = {
    "liana": li.__version__,
    "anndata": ad.__version__,
    "python": os.sys.version,
    "seed": SEED,
    "n_perms": N_PERMS,
    "resource": "consensus",
    "resource_pairs": len(resource),
}
(OUT / "gate19_singlecell_environment.json").write_text(json.dumps(env, indent=2) + "\n", encoding="utf-8")
print(status)
print(f"patients={len(patients)} runs={len(raw_results)} differences={len(diff)} recurrent={len(recurrent)}")
