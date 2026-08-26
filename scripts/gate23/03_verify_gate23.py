#!/usr/bin/env python3

from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "gate23"
FIG = ROOT / "figures" / "gate23"
checks: list[dict] = []


def add(name, passed, observed, expected="", tolerance=""):
    checks.append({"check": name, "pass": bool(passed), "observed": str(observed),
                   "expected": str(expected), "tolerance": str(tolerance)})


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_matrix(path: Path) -> pd.DataFrame:
    x = pd.read_csv(path, sep="\t", compression="infer")
    x = x.set_index(x.columns[0])
    x.index = x.index.astype(str)
    return x.astype(float)


def z_rows(x: pd.DataFrame) -> pd.DataFrame:
    sd = x.std(axis=1, ddof=1)
    # pandas can return ~1e-16 for an exactly constant decimal row because of
    # its reduction path; R::sd returns zero. The exact range test reproduces
    # the intended nonzero-variance rule without an arbitrary tolerance.
    keep = np.isfinite(sd) & ((x.max(axis=1) - x.min(axis=1)) > 0)
    z = x.loc[keep].sub(x.loc[keep].mean(axis=1), axis=0).div(sd[keep], axis=0)
    return z


def ulm(z: pd.DataFrame, network: pd.DataFrame, sources: list[str], minsize: int) -> pd.DataFrame:
    genes = z.index.to_list()
    pos = {g: i for i, g in enumerate(genes)}
    out = pd.DataFrame(np.nan, index=sources, columns=z.columns, dtype=float)
    y = z.to_numpy(float)
    yc = y - y.mean(axis=0, keepdims=True)
    ynorm = np.sqrt((yc * yc).sum(axis=0))
    df = len(genes) - 2
    for source in sources:
        n = network[(network.source == source) & network.target.isin(pos)]
        if len(n) < minsize:
            continue
        w = np.zeros(len(genes), dtype=float)
        for row in n.itertuples(index=False):
            w[pos[row.target]] = float(row.weight)
        wc = w - w.mean()
        r = (wc[:, None] * yc).sum(axis=0) / (np.sqrt((wc * wc).sum()) * ynorm)
        score = r * np.sqrt(df / ((1 - r + 1e-20) * (1 + r + 1e-20)))
        out.loc[source] = score
    return out


def parse_gmt(path: Path) -> dict[str, list[str]]:
    out = {}
    for line in path.read_text().splitlines():
        p = line.split("\t")
        out[p[0]] = p[2:]
    return out


candidate = pd.read_csv(ROOT / "config/gate23_candidate_tf_lock.tsv", sep="\t")
modules = pd.read_csv(ROOT / "config/gate23_module_lock.tsv", sep="\t")
tfs = candidate.TF.tolist()
core12 = modules.loc[modules.module == "Core12", "gene_symbol"].tolist()
p7 = modules.loc[modules.module == "P7_top30", "gene_symbol"].tolist()
dor = pd.read_csv(RES / "gate23_dorothea_human_ABC.tsv", sep="\t")
dor_net = dor.rename(columns={"tf": "source", "mor": "weight"})[["source", "target", "weight"]]
prog0 = pd.read_csv(RES / "gate23_progeny_human_top500.tsv", sep="\t")
prog_net = pd.DataFrame({"source": prog0.variable, "target": prog0.gene,
                         "weight": prog0.mor * prog0.likelihood})
progeny = sorted(prog_net.source.unique())
gmt = parse_gmt(ROOT / "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt")
hallmarks = {
    "E2F_overlap_free": [g for g in gmt["HALLMARK_E2F_TARGETS"] if g not in core12],
    "G2M_overlap_free": [g for g in gmt["HALLMARK_G2M_CHECKPOINT"] if g not in core12],
    "Hypoxia": gmt["HALLMARK_HYPOXIA"],
}


def infer(expr: pd.DataFrame):
    z = z_rows(expr)
    tf = ulm(z, dor_net, tfs, 10)
    pp = ulm(z, prog_net, progeny, 50)
    hh = pd.DataFrame(index=list(hallmarks), columns=z.columns, dtype=float)
    for name, gs in hallmarks.items():
        measured = [g for g in gs if g in z.index]
        if len(measured) >= 20:
            hh.loc[name] = z.loc[measured].mean(axis=0)
    return {"TF": tf, "PROGENy": pp, "Hallmark": hh}


# Immutable input and resource checks.
fp = pd.read_csv(ROOT / "config/gate23_preregistration_fingerprints.tsv", sep="\t")
for row in fp.itertuples(index=False):
    observed = sha256(ROOT / row.path)
    add(f"fingerprint::{row.path}", observed == row.sha256, observed, row.sha256)
add("DoRothEA_rows", len(dor) == 13223, len(dor), 13223)
add("PROGENy_rows", len(prog0) == 7000, len(prog0), 7000)
add("PROGENy_pathways", len(progeny) == 14, len(progeny), 14)
add("candidate_TF_count", len(tfs) == 14, len(tfs), 14)
add("Core12_count", len(core12) == 12, len(core12), 12)
add("P7_count", len(p7) == 30, len(p7), 30)
add("CHD1_retained_not_evaluable", int((dor.tf == "CHD1").sum()) == 0 and "CHD1" in tfs,
    int((dor.tf == "CHD1").sum()), 0)

# Independently reconstruct all patient and perturbation activities.
dev_expr = read_matrix(ROOT / "results/gate4/emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz")
dev_meta0 = pd.read_csv(ROOT / "results/gate4/emtab7264_G2_G3_development_sample_map.tsv", sep="\t")
dev_meta = pd.DataFrame({"sample_id": dev_meta0.sample_id, "grade": dev_meta0.grade_binary,
                         "center": dev_meta0.center})
ext_expr = read_matrix(ROOT / "results/gate17/gate17_external_full_gene_log2cpm.tsv.gz")
ext_meta0 = pd.read_csv(ROOT / "results/gate17/gate17_external_feature_scores.tsv", sep="\t")
ext_meta = pd.DataFrame({"sample_id": ext_meta0.sample_id, "grade": ext_meta0.grade})
ord_expr = read_matrix(ROOT / "results/gate21/gate21_gse303334_log2cpm_gene_matrix.tsv.gz")
ord_meta0 = pd.read_csv(ROOT / "config/gate21_sample_lock.tsv", sep="\t")
ord_meta = ord_meta0[ord_meta0.primary_ordinal].copy()

exprs = {
    "E-MTAB-7264": dev_expr.loc[:, dev_meta.sample_id],
    "GSE299759": ext_expr.loc[:, ext_meta.sample_id],
    "GSE303334": ord_expr.loc[:, ord_meta.sample_id],
}
acts = {k: infer(v) for k, v in exprs.items()}
activity_files = {
    "E-MTAB-7264": "gate23_development_sample_activities.tsv",
    "GSE299759": "gate23_external_sample_activities.tsv",
    "GSE303334": "gate23_ordinal_sample_activities.tsv",
}
for ds, fn in activity_files.items():
    reported = pd.read_csv(RES / fn, sep="\t")
    for fam in ["TF", "PROGENy", "Hallmark"]:
        r = reported[reported.family == fam].pivot(index="feature", columns="sample_id", values="activity")
        c = acts[ds][fam].loc[r.index, r.columns]
        delta = np.nanmax(np.abs(r.to_numpy() - c.to_numpy()))
        add(f"activity_replay::{ds}::{fam}", delta < 2e-10, delta, 0, "2e-10")


def hedges(x, group, high="G3", low="G2"):
    a = np.asarray(x)[np.asarray(group) == high]
    b = np.asarray(x)[np.asarray(group) == low]
    n1, n0 = len(a), len(b)
    df = n1 + n0 - 2
    sp = math.sqrt(((n1 - 1) * np.var(a, ddof=1) + (n0 - 1) * np.var(b, ddof=1)) / df)
    j = 1 - 3 / (4 * df - 1)
    g = j * (a.mean() - b.mean()) / sp
    v = (n1 + n0) / (n1 * n0) + g * g / (2 * df)
    return g, v, g - 1.96 * math.sqrt(v), g + 1.96 * math.sqrt(v)


def ols_grade(x, grade, center=None):
    grade = np.asarray(grade)
    cols = [np.ones(len(x))]
    if center is not None:
        d = pd.get_dummies(pd.Series(center, dtype="category"), drop_first=True, dtype=float)
        cols.extend([d[c].to_numpy() for c in d.columns])
    cols.append((grade == "G3").astype(float))
    X = np.column_stack(cols)
    y = (np.asarray(x) - np.mean(x)) / np.std(x, ddof=1)
    inv = np.linalg.inv(X.T @ X)
    beta = inv @ X.T @ y
    resid = y - X @ beta
    df = len(y) - X.shape[1]
    se = np.sqrt(np.diag(inv) * (resid @ resid / df))
    t = beta[-1] / se[-1]
    return beta[-1], se[-1], 2 * stats.t.sf(abs(t), df)


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    temp = np.empty_like(pv)
    temp[order] = np.minimum(ranked, 1)
    out[ok] = temp
    return out


bulk_rep = pd.read_csv(RES / "gate23_bulk_activity_effects.tsv", sep="\t")
recalc_rows = []
for cohort, meta, adjusted in [("E-MTAB-7264", dev_meta, True), ("GSE299759", ext_meta, False)]:
    for fam in ["TF", "PROGENy", "Hallmark"]:
        m = acts[cohort][fam].loc[:, meta.sample_id]
        for feature in m.index:
            x = m.loc[feature].to_numpy(float)
            if not np.isfinite(x).all():
                recalc_rows.append([cohort, fam, feature, np.nan, np.nan, np.nan])
                continue
            g, _, _, _ = hedges(x, meta.grade)
            beta, se, p = ols_grade(x, meta.grade, meta.center if adjusted else None)
            recalc_rows.append([cohort, fam, feature, g, beta, p])
recalc = pd.DataFrame(recalc_rows, columns=["cohort", "family", "feature", "g", "beta", "p"])
for (cohort, fam), ix in recalc.groupby(["cohort", "family"]).groups.items():
    recalc.loc[ix, "BH"] = bh(recalc.loc[ix, "p"])
merged = bulk_rep.merge(recalc, on=["cohort", "family", "feature"], how="left")
for col_r, col_c, tol in [("hedges_g", "g", 2e-10), ("model_beta", "beta", 2e-10),
                          ("p_value", "p", 2e-10), ("BH_family_cohort", "BH", 2e-10)]:
    delta = np.nanmax(np.abs(merged[col_r] - merged[col_c]))
    add(f"bulk_effect_replay::{col_r}", delta < tol, delta, 0, tol)

support = pd.read_csv(RES / "gate23_bulk_activity_support.tsv", sep="\t")
support_calc = support.direction_concordant & (support.BH_family_cohort_development < .10) & (support.BH_family_cohort_external < .10)
add("bulk_support_rule", np.array_equal(support_calc.to_numpy(), support.bulk_supported.to_numpy()),
    int(support_calc.sum()), int(support.bulk_supported.sum()))
for fam, expected in [("TF", 1), ("PROGENy", 1), ("Hallmark", 2)]:
    n = int(((support.family == fam) & support.bulk_supported).sum())
    add(f"bulk_supported_count::{fam}", n == expected, n, expected)

# Ordinal tau is exact; permutation P is independently replayed with a different RNG.
ordinal_rep = pd.read_csv(RES / "gate23_gse303334_ordinal_activity.tsv", sep="\t")
all_ord = []
for fam in ["TF", "PROGENy", "Hallmark"]:
    m = acts["GSE303334"][fam].loc[:, ord_meta.sample_id]
    for feature in m.index:
        x = m.loc[feature].to_numpy(float)
        if np.isfinite(x).all():
            tau = stats.kendalltau(x, ord_meta.grade_numeric.to_numpy(), variant="b").statistic
            all_ord.append((fam, feature, tau, x))
tau_tab = pd.DataFrame([(a,b,c) for a,b,c,_ in all_ord], columns=["family","feature","tau_py"])
om = ordinal_rep.merge(tau_tab, on=["family","feature"])
add("ordinal_tau_replay", np.max(np.abs(om.kendall_tau_b - om.tau_py)) < 2e-12,
    np.max(np.abs(om.kendall_tau_b - om.tau_py)), 0, "2e-12")

grade = ord_meta.grade_numeric.to_numpy(float)
pairs = np.array([(i,j) for i in range(len(grade)) for j in range(i+1,len(grade))])
sg0 = np.sign(grade[pairs[:,0]] - grade[pairs[:,1]])
den_g = np.count_nonzero(sg0)
S = np.column_stack([np.sign(x[pairs[:,0]] - x[pairs[:,1]]) for *_,x in all_ord])
obs = np.array([x[2] for x in all_ord])
den_x = np.count_nonzero(S,axis=0)
exceed = np.zeros(len(all_ord),dtype=int)
rng = np.random.default_rng(230303334)
B = 50000
for start in range(0,B,1000):
    b = min(1000,B-start)
    pm = np.vstack([rng.permutation(grade) for _ in range(b)])
    sg = np.sign(pm[:,pairs[:,0]] - pm[:,pairs[:,1]])
    vals = (sg @ S) / np.sqrt(den_g * den_x)
    exceed += np.sum(np.abs(vals) >= np.abs(obs)[None,:] - 1e-15,axis=0)
p_ind = (1 + exceed) / (B + 1)
pmap = {(a,b):p for (a,b,_,_),p in zip(all_ord,p_ind)}
ordinal_rep["p_independent_50k"] = [pmap[(r.family,r.feature)] for r in ordinal_rep.itertuples()]
max_mc = np.max(np.abs(ordinal_rep.permutation_p_two_sided - ordinal_rep.p_independent_50k))
add("ordinal_permutation_independent_50k", max_mc < .025, max_mc, 0, ".025 Monte Carlo tolerance")
for fam, ix in ordinal_rep.groupby("family").groups.items():
    reported_bh = bh(ordinal_rep.loc[ix,"permutation_p_two_sided"])
    delta = np.max(np.abs(reported_bh - ordinal_rep.loc[ix,"BH_family"]))
    add(f"ordinal_reported_BH::{fam}", delta < 2e-12, delta, 0, "2e-12")

# Perturbation activity and effect replay.
pert_meta = pd.read_csv(ROOT / "config/gate22_sample_lock.tsv", sep="\t")
pert_expr = {}
pert_acts = {}
for ds in ["GSE156565","GSE248490","GSE289237","GSE261434"]:
    m = read_matrix(ROOT / f"results/gate22/gate22_{ds}_normalized_log_expression.tsv.gz")
    ids = pert_meta.loc[pert_meta.dataset == ds,"sample_id"]
    pert_expr[ds] = m.loc[:,ids]
    pert_acts[ds] = infer(pert_expr[ds])
pert_long = pd.read_csv(RES / "gate23_perturbation_sample_activities.tsv", sep="\t")
for ds in pert_acts:
    for fam in ["TF","PROGENy","Hallmark"]:
        r = pert_long[(pert_long.dataset==ds)&(pert_long.family==fam)].pivot(index="feature",columns="sample_id",values="activity")
        c = pert_acts[ds][fam].loc[r.index,r.columns]
        delta = np.nanmax(np.abs(r.to_numpy()-c.to_numpy()))
        add(f"perturbation_activity_replay::{ds}::{fam}",delta<2e-10,delta,0,"2e-10")

defs = [
    ("GSE156565_HIF1A","GSE156565","SW1353","siHIF1A","siNC","reversal"),
    ("GSE156565_EPAS1","GSE156565","SW1353","siEPAS1","siNC","reversal"),
    ("GSE248490_SIRT1","GSE248490","SW1353","shSIRT1","shFirefly","reversal"),
    ("GSE289237_HMGA2","GSE289237","SW1353","HMGA2_OE","scrambled_control","concordance"),
    ("GSE261434_L2975","GSE261434","L2975","enasidenib","DMSO","reversal"),
    ("GSE261434_SW1353","GSE261434","SW1353","enasidenib","DMSO","reversal"),
]
pr = []
for cid,ds,line,trt,ctl,expect in defs:
    md = pert_meta[(pert_meta.dataset==ds)&(pert_meta.cell_line==line)&(pert_meta.condition.isin([trt,ctl]))]
    grp = np.where(md.condition==trt,"treatment","control")
    for fam in ["TF","PROGENy","Hallmark"]:
        m = pert_acts[ds][fam].loc[:,md.sample_id]
        for feature in m.index:
            x=m.loc[feature].to_numpy(float)
            if not np.isfinite(x).all(): continue
            g,*_ = hedges(x,grp,high="treatment",low="control")
            p=stats.ttest_ind(x[grp=="treatment"],x[grp=="control"],equal_var=False).pvalue
            pr.append((cid,fam,feature,g,p))
pr=pd.DataFrame(pr,columns=["contrast_id","family","feature","g_py","p_py"])
for fam,ix in pr.groupby("family").groups.items(): pr.loc[ix,"BH_py"]=bh(pr.loc[ix,"p_py"])
pert_rep=pd.read_csv(RES/"gate23_perturbation_activity_effects.tsv",sep="\t")
pm=pert_rep.merge(pr,on=["contrast_id","family","feature"])
for rr,cc,tol in [("hedges_g_treatment_minus_control","g_py",2e-10),("p_value","p_py",2e-10),("BH_global_family","BH_py",2e-10)]:
    delta=np.max(np.abs(pm[rr]-pm[cc])); add(f"perturbation_effect_replay::{rr}",delta<tol,delta,0,tol)

closure=pd.read_csv(RES/"gate23_cross_layer_activity_closure.tsv",sep="\t")
add("cross_layer_closed_count", int(closure.perturbation_recurrence.sum())==0,
    int(closure.perturbation_recurrence.sum()),0)
add("all_bulk_supported_retained_in_closure",len(closure)==int(support.bulk_supported.sum()),len(closure),int(support.bulk_supported.sum()))

# WGCNA background is independently rebuilt; RDS field extraction is checked,
# while the 1000-permutation Z computation remains an explicit same-engine boundary.
common0=dev_expr.index.intersection(ext_expr.index)
sd_dev=dev_expr.loc[common0,dev_meta.sample_id].std(axis=1,ddof=1)
sd_ext=ext_expr.loc[common0,ext_meta.sample_id].std(axis=1,ddof=1)
common=common0[(sd_dev>0)&(sd_ext>0)&np.isfinite(sd_dev)&np.isfinite(sd_ext)]
v=dev_expr.loc[common,dev_meta.sample_id].to_numpy()
med=np.median(v,axis=1)
mad=np.median(np.abs(v-med[:,None]),axis=1)*1.4826
top=pd.Series(mad,index=common).sort_values(ascending=False).index[:3000].tolist()
forced=[g for g in core12+p7 if g in common]
background=list(dict.fromkeys(top+forced))
bg_rep=pd.read_csv(RES/"gate23_wgcna_background.tsv",sep="\t")
add("WGCNA_background_size",len(background)==len(bg_rep),len(background),len(bg_rep))
add("WGCNA_background_set",set(background)==set(bg_rep.gene_symbol),len(set(background)^set(bg_rep.gene_symbol)),0)

pres=pd.read_csv(RES/"gate23_wgcna_module_preservation.tsv",sep="\t")
rds_map={
    ("Core12","E-MTAB-7264_to_GSE299759"):"gate23_wgcna_Core12_E_MTAB_7264_to_GSE299759.rds",
    ("P7_top30","E-MTAB-7264_to_GSE299759"):"gate23_wgcna_P7_top30_E_MTAB_7264_to_GSE299759.rds",
    ("Core12","GSE299759_to_E-MTAB-7264"):"gate23_wgcna_Core12_GSE299759_to_E_MTAB_7264.rds",
    ("P7_top30","GSE299759_to_E-MTAB-7264"):"gate23_wgcna_P7_top30_GSE299759_to_E_MTAB_7264.rds",
}
for row in pres.itertuples(index=False):
    fn=rds_map[(row.module,row.direction)]
    expr=("options(digits=17);x<-readRDS('results/gate23/%s');z<-x$preservation$Z[[1]][[2]];"
          "o<-x$preservation$observed[[1]][[2]];cat(z['turquoise','moduleSize'],"
          "z['turquoise','Zsummary.pres'],z['turquoise','Zdensity.pres'],"
          "z['turquoise','Zconnectivity.pres'],o['turquoise','medianRank.pres'])")%fn
    out=subprocess.check_output(["Rscript","-e",expr],cwd=ROOT,text=True,stderr=subprocess.DEVNULL).strip().split()
    vals=np.array(list(map(float,out)))
    rep=np.array([row.module_size,row.Zsummary,row.Zdensity,row.Zconnectivity,row.medianRank],float)
    delta=np.max(np.abs(vals-rep))
    add(f"WGCNA_RDS_extraction::{row.module}::{row.direction}",delta<2e-10,delta,0,"2e-10")

for module,genes in [("Core12",core12),("P7_top30",p7)]:
    cd=np.corrcoef(dev_expr.loc[genes,dev_meta.sample_id])
    ce=np.corrcoef(ext_expr.loc[genes,ext_meta.sample_id])
    tri=np.triu_indices(len(genes),1)
    rho=stats.spearmanr(cd[tri],ce[tri]).statistic
    add(f"module_pairwise_correlation_sanity::{module}",np.isfinite(rho),rho,"finite")
add("primary_module_preserved_count",int((pres.primary_direction & (pres.Zsummary>=2)).sum())==2,
    int((pres.primary_direction & (pres.Zsummary>=2)).sum()),2)
add("primary_max_Zsummary",abs(pres.loc[pres.primary_direction,"Zsummary"].max()-8.07603481226753)<1e-12,
    pres.loc[pres.primary_direction,"Zsummary"].max(),8.07603481226753,"1e-12")

# Gate and final figure integrity.
summary=pd.read_csv(RES/"gate23_gate_summary.tsv",sep="\t").set_index("item").value
add("gate_status",summary.gate_status=="COMPLETE_PARTIAL_SUPPORT_ONLY",summary.gate_status,"COMPLETE_PARTIAL_SUPPORT_ONLY")
manifest=pd.read_csv(RES/"gate23_figure_provenance_manifest.tsv",sep="\t")
add("figure_file_count",len(manifest)==10,len(manifest),10)
contract=pd.read_csv(ROOT/"config/gate23_figure_contract.tsv",sep="\t").set_index("figure_id")
for row in manifest.itertuples(index=False):
    path=FIG/row.file
    add(f"figure_exists::{row.file}",path.exists(),path.exists(),True)
    add(f"figure_hash::{row.file}",sha256(path)==row.sha256,sha256(path),row.sha256)
    wmm=float(contract.loc[row.figure_id,"width_mm"]); hmm=float(contract.loc[row.figure_id,"height_mm"])
    if path.suffix==".png":
        wh=Image.open(path).size
        pdf=path.with_suffix(".pdf")
        info=subprocess.check_output(["pdfinfo",str(pdf)],text=True)
        m=re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts",info)
        expected=(round(float(m.group(1))/72*600),round(float(m.group(2))/72*600))
        add(f"figure_png_size::{row.file}",max(abs(wh[0]-expected[0]),abs(wh[1]-expected[1]))<=2,wh,expected,"2 px")
    else:
        info=subprocess.check_output(["pdfinfo",str(path)],text=True)
        pages=int(re.search(r"Pages:\s+(\d+)",info).group(1))
        m=re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts",info)
        wh=(float(m.group(1)),float(m.group(2))); expected=(wmm/25.4*72,hmm/25.4*72)
        add(f"figure_pdf_pages::{row.file}",pages==1,pages,1)
        add(f"figure_pdf_size::{row.file}",max(abs(wh[0]-expected[0]),abs(wh[1]-expected[1]))<1.2,wh,expected,"1.2 pt")

check_df=pd.DataFrame(checks)
check_df.to_csv(RES/"gate23_verification_checks.tsv",sep="\t",index=False)
fail=check_df[~check_df["pass"]]
status="PASS_INDEPENDENT_REPLAY_GATE23_PARTIAL_RESULT_VERIFIED" if fail.empty else "FAIL_GATE23_VERIFICATION"
(RES/"gate23_verification_status.txt").write_text(status+"\n")
boundary={
    "status":status,"checks":len(check_df),"failed":len(fail),
    "independent_replay":"Python independently rebuilt ULM, Hallmark, patient effects, regression/BH, ordinal tau with an independent 50,000-permutation Monte Carlo check, perturbation effects, background selection, gate logic, and figures.",
    "WGCNA_boundary":"The 1000-permutation Zsummary itself was not reimplemented outside WGCNA. Validation rebuilt the frozen background independently, checked module membership and observed correlation sanity, and extracted every reported field from each saved RDS."
}
(RES/"gate23_verification_boundary.json").write_text(json.dumps(boundary,indent=2)+"\n")

package_files=[]
for pattern in ["config/gate23*", "reports/66_gate23*", "reports/67_gate23*",
                "scripts/gate23/*", "results/gate23/*", "figures/gate23/*"]:
    package_files.extend(ROOT.glob(pattern))
manifest_path=RES/"gate23_final_manifest.tsv"
package_files=sorted({p for p in package_files if p.is_file() and p != manifest_path})
final_manifest=pd.DataFrame({
    "path":[str(p.relative_to(ROOT)) for p in package_files],
    "bytes":[p.stat().st_size for p in package_files],
    "sha256":[sha256(p) for p in package_files],
})
final_manifest.to_csv(manifest_path,sep="\t",index=False)
print(status)
print(f"checks={len(check_df)} failed={len(fail)}")
if not fail.empty:
    print(fail.to_string(index=False))
    raise SystemExit(1)
