#!/usr/bin/env python3
"""Independent Gate 19 replay audit for bulk TME and patient-level LIANA outputs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/gate19"
FIG = ROOT / "figures/gate19"
checks: list[dict[str, str]] = []


def add(name: str, observed, expected, passed: bool | None = None) -> None:
    if passed is None:
        passed = observed == expected
    checks.append(
        {
            "check": name,
            "observed": str(observed),
            "expected": str(expected),
            "status": "PASS" if bool(passed) else "FAIL",
        }
    )


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = np.minimum.accumulate((ranked * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty_like(adjusted)
    out[order] = np.minimum(adjusted, 1.0)
    return out


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


# Bulk dimensions, multiplicity and frozen two-cohort/three-method consensus.
mapped = pd.read_csv(RES / "gate19_bulk_mapped_scores.tsv.gz", sep="\t")
assoc = pd.read_csv(RES / "gate19_bulk_association_results.tsv", sep="\t")
cons = pd.read_csv(RES / "gate19_bulk_consensus_results.tsv", sep="\t")
add("bulk_mapped_rows", len(mapped), 2163)
add("bulk_cohort_sample_counts", sorted(mapped.groupby("cohort").sample_id.nunique().tolist()), [47, 56])
add("bulk_three_methods", sorted(mapped.method.unique().tolist()), ["EPIC", "MCPcounter", "xCell"])
add("bulk_seven_populations", mapped.consensus_population.nunique(), 7)
add("bulk_association_tests", len(assoc), 84)
add("bulk_all_models_evaluable", int((assoc.status == "EVALUABLE").sum()), 84)
bh_error = 0.0
for _, frame in assoc.groupby(["cohort", "method", "question"], sort=False):
    bh_error = max(bh_error, float(np.max(np.abs(frame.p_bh.to_numpy() - bh(frame.p.to_numpy())))))
add("bulk_BH_replay_max_error", bh_error, "<=1e-12", bh_error <= 1e-12)

replay_rows = []
for (population, question), frame in assoc.groupby(["consensus_population", "question"], sort=True):
    dirs = []
    for _, method_frame in frame.groupby("method"):
        beta = method_frame.beta.to_numpy()
        dirs.append(1 if np.all(beta > 0) else -1 if np.all(beta < 0) else 0)
    npos, nneg = dirs.count(1), dirs.count(-1)
    direction = 1 if npos >= 2 else -1 if nneg >= 2 else 0
    replay_rows.append((population, question, npos, nneg, direction, direction != 0))
replay = pd.DataFrame(replay_rows, columns=["consensus_population", "question", "positive_recurrent_methods", "negative_recurrent_methods", "consensus_direction", "consensus_supported"])
merged = cons.merge(replay, on=["consensus_population", "question"], suffixes=("_saved", "_replay"))
cols = ["positive_recurrent_methods", "negative_recurrent_methods", "consensus_direction", "consensus_supported"]
consensus_ok = len(merged) == 14 and all((merged[f"{c}_saved"].astype(str) == merged[f"{c}_replay"].astype(str)).all() for c in cols)
add("bulk_consensus_exact_replay", consensus_ok, True)
add("bulk_grade_directional_consensus", int(cons.query("question == 'grade' and consensus_supported == True").shape[0]), 6)
add("bulk_core12_directional_consensus", int(cons.query("question == 'core12' and consensus_supported == True").shape[0]), 5)
lock_text = (ROOT / "config/gate19_tme_lock.tsv").read_text(encoding="utf-8")
add("EPIC_platform_limitation_locked", "platform limitation explicitly reported" in lock_text, True)

bulk_env = json.loads((RES / "gate19_bulk_environment.json").read_text())
add("MCPcounter_version", bulk_env["packages"]["MCPcounter"], "1.2.0")
add("xCell_version", bulk_env["packages"]["xCell"], "1.1.0")
add("EPIC_version", bulk_env["packages"]["EPIC"], "1.1.0")
add("bulk_exact_commits", len(bulk_env["commits"]), 3, all(len(v) == 40 for v in bulk_env["commits"].values()))

# Single-cell eligibility, patient unit and exact recurrence rule.
state = pd.read_csv(RES / "gate19_liana_patient_state_audit.tsv", sep="\t")
raw = pd.read_csv(RES / "gate19_liana_all_patient_results.tsv.gz", sep="\t")
diff = pd.read_csv(RES / "gate19_liana_patient_high_low_differences.tsv.gz", sep="\t")
agg = pd.read_csv(RES / "gate19_liana_interaction_recurrence.tsv", sep="\t")
recurrent = pd.read_csv(RES / "gate19_liana_recurrent_interactions.tsv", sep="\t")
resource = pd.read_csv(RES / "gate19_liana_consensus_resource.tsv.gz", sep="\t")
add("singlecell_six_strict_patients", len(state), 6)
add("singlecell_six_patient_runs", raw.patient_id.nunique(), 6)
add("singlecell_state_min_cells", int(min(state.cycling_low_n.min(), state.cycling_high_n.min())), ">=20", min(state.cycling_low_n.min(), state.cycling_high_n.min()) >= 20)
add("LIANA_consensus_resource_pairs", len(resource), 4624)
allowed_states = {"Malignant cycling-high", "Malignant cycling-low"}
allowed_tme = {"fibroblast_stromal", "myeloid", "pericyte", "endothelial"}
pairs_ok = raw.apply(lambda r: ((r.source in allowed_states and r.target in allowed_tme) or (r.target in allowed_states and r.source in allowed_tme)), axis=1).all()
add("LIANA_only_locked_pairs", bool(pairs_ok), True)
dup_cols = ["patient_id", "direction", "tme_group", "ligand_complex", "receptor_complex"]
add("patient_difference_unique_keys", int(diff.duplicated(dup_cols).sum()), 0)
add("patient_difference_no_pseudoreplicate_pvalue", any("pvalue" in c.lower() or c.lower() == "p" for c in diff.columns), False)

replay_agg = []
gcols = ["direction", "tme_group", "ligand_complex", "receptor_complex"]
for key, frame in diff.groupby(gcols, sort=False):
    vals = frame.groupby("patient_id").delta_strength_high_minus_low.mean()
    vals = vals[np.isfinite(vals) & (vals != 0)]
    npos, nneg = int((vals > 0).sum()), int((vals < 0).sum())
    rec = len(vals) >= 3 and (npos == len(vals) or nneg == len(vals))
    replay_agg.append((*key, len(vals), npos, nneg, float(vals.median()) if len(vals) else np.nan, rec))
ra = pd.DataFrame(replay_agg, columns=gcols + ["n", "npos", "nneg", "median", "recurrent"])
z = agg.merge(ra, on=gcols)
agg_ok = (
    len(z) == len(agg)
    and (z.n_evaluable_patients == z.n).all()
    and (z.n_positive == z.npos).all()
    and (z.n_negative == z.nneg).all()
    and np.nanmax(np.abs(z.median_delta_strength - z["median"])) <= 1e-14
    and (z.recurrent_directionally_concordant.astype(bool) == z.recurrent).all()
)
add("LIANA_patient_recurrence_exact_replay", bool(agg_ok), True)
saved_keys = set(map(tuple, recurrent[gcols].itertuples(index=False, name=None)))
replay_keys = set(map(tuple, ra.loc[ra.recurrent, gcols].itertuples(index=False, name=None)))
add("LIANA_recurrent_set_exact", saved_keys == replay_keys, True)
add("LIANA_recurrent_interactions", len(recurrent), len(replay_keys))
add("LIANA_recurrent_min_patients", int(recurrent.n_evaluable_patients.min()), ">=3", recurrent.n_evaluable_patients.min() >= 3)

sc_env = json.loads((RES / "gate19_singlecell_environment.json").read_text())
add("LIANA_version", sc_env["liana"], "1.8.1")
add("LIANA_permutations", sc_env["n_perms"], 1000)
adata = ad.read_h5ad(ROOT / "data/processed/GSE184118/GSE184118_gate3_programs_final.h5ad", backed="r")
obs = adata.obs
strict_patients = sorted(obs.loc[obs.strict_conventional_central.astype(bool), "patient_id"].astype(str).unique())
add("strict_patient_list_replay", sorted(state.patient_id.astype(str).tolist()), strict_patients)
adata.file.close()
source = (ROOT / "scripts/gate19/02_run_singlecell_liana.py").read_text(encoding="utf-8")
add("singlecell_no_grade_inference", "grade" in source.lower(), False)

# Figure existence/provenance and immutable inputs.
bulk_manifest = pd.read_csv(RES / "gate19_bulk_figure_provenance_manifest.tsv", sep="\t")
sc_manifest = pd.read_csv(RES / "gate19_singlecell_figure_provenance_manifest.tsv", sep="\t")
manifest = pd.concat([bulk_manifest, sc_manifest], ignore_index=True)
figure_paths = [FIG / f for f in manifest.file if f.endswith((".png", ".pdf"))]
add("eight_published_figure_files", len(figure_paths), 8)
add("all_figure_files_nonempty", all(p.exists() and p.stat().st_size > 1000 for p in figure_paths), True)
add("all_figures_named_published_source", bool(manifest.published_source.str.contains("et al.|LIANA", regex=True).all()), True)
add("all_figures_use_locked_palette", bool((manifest.palette_file == "config/gate19_published_palette.tsv").all()), True)
dot = pd.read_csv(RES / "gate19_liana_dotplot_source.tsv", sep="\t")
add("LIANA_dotplot_top30", len(dot), 30)

fingerprints = []
for name in ["gate19_bulk_input_fingerprints.tsv", "gate19_singlecell_input_fingerprints.tsv"]:
    fingerprints.append(pd.read_csv(RES / name, sep="\t"))
fp = pd.concat(fingerprints, ignore_index=True)
fp_ok = True
for row in fp.itertuples(index=False):
    path = Path(row.file)
    fp_ok &= path.exists() and path.stat().st_size == int(row.bytes) and sha256(path) == row.sha256
add("all_input_fingerprints_replay", bool(fp_ok), True)

audit = pd.DataFrame(checks)
audit.to_csv(RES / "gate19_independent_replay_audit.tsv", sep="\t", index=False)
failed = audit[audit.status != "PASS"]
if not failed.empty:
    print(failed.to_string(index=False))
    raise SystemExit("Gate 19 independent replay failed")
print(f"PASS {len(audit)} of {len(audit)} independent checks")
