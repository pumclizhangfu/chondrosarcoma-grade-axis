#!/usr/bin/env python3

from __future__ import annotations

import csv
import gzip
import hashlib
import math
from pathlib import Path


ROOT = Path.cwd().resolve()
assert ROOT.name == "chondrosarcoma_grade_ecosystem_project"
RES = ROOT / "results" / "gate13"
FIG = ROOT / "figures" / "gate13"


def read_tsv(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def f(x):
    return float(x)


checks = []


def check(name: str, passed: bool, observed=""):
    checks.append({"check": name, "pass": str(bool(passed)).upper(), "observed": str(observed)})


query = read_tsv(RES / "gate13_frozen_disease_query.tsv")
n_up = sum(x["query_arm"] == "G3_up" for x in query)
n_down = sum(x["query_arm"] == "G3_down" for x in query)
check("disease_query_exact_150_up_26_down", n_up == 150 and n_down == 26, f"{n_up};{n_down}")
check("disease_query_unique_genes", len({x["gene_symbol"] for x in query}) == len(query), len(query))

coverage = read_tsv(RES / "gate13_query_coverage_by_contrast.tsv")
expected_coverage = {
    "YM155_0.0007_6H": (144, 15, False),
    "YM155_0.00006_6H": (144, 15, False),
    "YM155_0.0007_24H": (144, 15, False),
    "YM155_0.00006_24H": (144, 15, False),
    "FORETINIB_0.214_6H": (144, 15, False),
    "FORETINIB_0.214_24H": (144, 15, False),
    "SANGIVAMYCIN_2_24H": (139, 23, True),
}
for row in coverage:
    eu, ed, ev = expected_coverage[row["contrast_id"]]
    observed_ev = row["coverage_evaluable"] == "TRUE"
    formula_ev = (
        int(row["measured_G3_up"]) >= 20
        and f(row["coverage_G3_up"]) >= 0.80
        and int(row["measured_G3_down"]) >= 20
        and f(row["coverage_G3_down"]) >= 0.80
    )
    check(
        f"coverage_{row['contrast_id']}",
        int(row["measured_G3_up"]) == eu
        and int(row["measured_G3_down"]) == ed
        and observed_ev == ev
        and observed_ev == formula_ev,
        f"{row['measured_G3_up']};{row['measured_G3_down']};{observed_ev}",
    )

qc = read_tsv(RES / "gate13_replicate_qc.tsv")
check("seven_locked_contrasts", len(qc) == 7, len(qc))
check("all_replicate_qc_pass", all(x["qc_evaluable"] == "TRUE" and f(x["minimum_replicate_cor"]) >= 0.90 for x in qc), min(f(x["minimum_replicate_cor"]) for x in qc))

# Arm-level fgsea is descriptive when only one disease-signature arm is covered;
# candidate-level reversal still requires both arms.  Under the frozen coverage
# rule, all seven G3-up arms and only the Sangivamycin G3-down arm are evaluable.
fgsea = read_tsv(RES / "gate13_bidirectional_fgsea.tsv")
n_fgsea_up = sum(x["pathway"] == "G3_up" for x in fgsea)
n_fgsea_down = sum(x["pathway"] == "G3_down" for x in fgsea)
down_candidates = sorted({x["candidate"] for x in fgsea if x["pathway"] == "G3_down"})
check("fgsea_evaluable_arm_total", len(fgsea) == 8, len(fgsea))
check("fgsea_g3_up_arm_count", n_fgsea_up == 7, n_fgsea_up)
check("fgsea_g3_down_arm_count", n_fgsea_down == 1, n_fgsea_down)
check("fgsea_g3_down_candidate", down_candidates == ["Sangivamycin"], down_candidates)

rev = read_tsv(RES / "gate13_reversal_contrast_summary.tsv")
check("only_sangivamycin_bidirectional_evaluable", len(rev) == 1 and rev[0]["contrast_id"] == "SANGIVAMYCIN_2_24H", len(rev))
if rev:
    r = rev[0]
    score = (-f(r["NES_G3_up"]) + f(r["NES_G3_down"])) / 2
    formula_pass = (
        f(r["NES_G3_up"]) < 0
        and f(r["NES_G3_down"]) > 0
        and f(r["P_G3_up"]) < 0.05
        and f(r["P_G3_down"]) < 0.05
        and f(r["BH_G3_up"]) < 0.10
        and f(r["BH_G3_down"]) < 0.10
    )
    check("reversal_score_formula", math.isclose(score, f(r["reversal_score"]), rel_tol=0, abs_tol=1e-12), score)
    check("sangivamycin_primary_reversal_false", r["primary_reversal_pass"] == "FALSE" and not formula_pass, r["primary_reversal_pass"])

candidates = {x["candidate"]: x for x in read_tsv(RES / "gate13_candidate_reversal_summary.tsv")}
check("ym155_not_evaluable_not_negative", candidates["Sepantronium bromide"]["reversal_status"] == "NOT_EVALUABLE_QUERY_COVERAGE", candidates["Sepantronium bromide"]["reversal_status"])
check("foretinib_not_evaluable_not_negative", candidates["Foretinib"]["reversal_status"] == "NOT_EVALUABLE_QUERY_COVERAGE", candidates["Foretinib"]["reversal_status"])
check("sangivamycin_not_supported", candidates["Sangivamycin"]["reversal_status"] == "NOT_SUPPORTED", candidates["Sangivamycin"]["reversal_status"])

core = read_tsv(RES / "gate13_core12_reversal.tsv")
check("all_core12_measured", len(core) == 7 and all(int(x["measured_core"]) == 12 for x in core), len(core))
check("no_core12_reversal_pass", not any(x["core_reversal_pass"] == "TRUE" for x in core), sum(x["core_reversal_pass"] == "TRUE" for x in core))

ctd = read_tsv(RES / "gate13_ctd_exact_summary.tsv")
check("ctd_exact_zero_all_candidates", len(ctd) == 3 and all(int(x["exact_human_direct_rows"]) == 0 for x in ctd), [x["exact_human_direct_rows"] for x in ctd])

l1000 = read_tsv(RES / "gate13_l1000_exact_metadata_coverage.tsv")
check("l1000_sangivamycin_absent_both_phases", len([x for x in l1000 if x["candidate"] == "Sangivamycin" and int(x["n_signatures"]) == 0]) == 2, 2)
check("l1000_ym155_fore_metdata_present", all(int(x["n_signatures"]) > 0 for x in l1000 if x["candidate"] != "Sangivamycin"), [x["n_signatures"] for x in l1000])

chembl_id = read_tsv(RES / "gate13_chembl_exact_identity.tsv")
check("chembl_all_exact_inchikey", len(chembl_id) == 3 and all(x["exact_identity"] == "TRUE" and x["submitted_inchi_key"] == x["returned_inchi_key"] for x in chembl_id), len(chembl_id))

targets = read_tsv(RES / "gate13_target_source_summary.tsv")
def n_target(drug, source):
    return int(next(x["n_genes"] for x in targets if x["candidate"] == drug and x["source"] == source))
check("foretinib_three_populated_sources", sum(n_target("Foretinib", s) > 0 for s in ["GDSC_GATE12", "CTD_DIRECT", "CHEMBL_MECHANISM", "CHEMBL_ACTIVITY"]) == 3, [n_target("Foretinib", s) for s in ["GDSC_GATE12", "CTD_DIRECT", "CHEMBL_MECHANISM", "CHEMBL_ACTIVITY"]])
check("sangivamycin_two_stringent_activity_genes", n_target("Sangivamycin", "CHEMBL_ACTIVITY") == 2, n_target("Sangivamycin", "CHEMBL_ACTIVITY"))

string_edges = read_tsv(RES / "gate13_string_high_confidence_edges.tsv")
query_genes = {x["gene_symbol"] for x in read_tsv(RES / "gate13_network_query_genes.tsv")}
check("string_519_edges", len(string_edges) == 519, len(string_edges))
check("string_all_score_ge_0700", all(f(x["score"]) >= 0.700 for x in string_edges), min(f(x["score"]) for x in string_edges))
check("string_no_first_shell_expansion", all(x["preferredName_A"] in query_genes and x["preferredName_B"] in query_genes for x in string_edges), len(query_genes))

enrich = read_tsv(RES / "gate13_gprofiler_enrichment.tsv")
n_sig = sum(x["significant"] == "TRUE" for x in enrich)
check("gprofiler_has_significant_terms", n_sig > 0, n_sig)
check("gprofiler_intersections_are_genes", all(all(g in query_genes for g in x["intersection_genes"].split(";") if g) for x in enrich), "all mapped")

fig_status = read_tsv(RES / "gate13_figure_status.tsv")
check("eight_figure_contracts_generated", len(fig_status) == 8 and all(x["status"] == "GENERATED" for x in fig_status), [x["status"] for x in fig_status])
for x in fig_status:
    fid = x["figure_id"]
    pdfs = list(FIG.glob(f"{fid}_*.pdf"))
    pngs = list(FIG.glob(f"{fid}_*.png"))
    check(f"{fid}_pdf_png_pair", len(pdfs) == 1 and len(pngs) == 1 and pdfs[0].stat().st_size > 1000 and pngs[0].stat().st_size > 1000, f"{len(pdfs)};{len(pngs)}")

audit_path = RES / "gate13_independent_replay_audit.tsv"
with audit_path.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=["check", "pass", "observed"], delimiter="\t")
    writer.writeheader()
    writer.writerows(checks)

manifest_paths = sorted(
    [p for p in RES.iterdir() if p.is_file() and p.name != "gate13_output_manifest.tsv"]
    + [p for p in FIG.iterdir() if p.is_file()]
)
with (RES / "gate13_output_manifest.tsv").open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=["relative_path", "bytes", "sha256"], delimiter="\t")
    writer.writeheader()
    for path in manifest_paths:
        h = hashlib.sha256()
        with path.open("rb") as src:
            for chunk in iter(lambda: src.read(1024 * 1024), b""):
                h.update(chunk)
        writer.writerow({"relative_path": path.relative_to(ROOT), "bytes": path.stat().st_size, "sha256": h.hexdigest()})

failed = [x for x in checks if x["pass"] != "TRUE"]
print(f"Gate13 independent checks: {len(checks) - len(failed)}/{len(checks)} passed")
for item in failed:
    print("FAIL", item)
raise SystemExit(1 if failed else 0)
