#!/usr/bin/env python3
"""Independent Python verification of Gate 22 directions, effects, logic, and artifacts."""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats


ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results/gate22"
FIG = ROOT / "figures/gate22"
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
          "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def add(rows, name, observed, expected, tol=0.0, detail=""):
    if isinstance(observed, (float, np.floating)) or isinstance(expected, (float, np.floating)):
        passed = bool(np.isfinite(observed) and np.isfinite(expected) and abs(float(observed)-float(expected)) <= tol)
    else:
        passed = observed == expected
    rows.append(dict(check=name, pass_=passed, observed=observed, expected=expected, tolerance=tol, detail=detail))


def bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p)+1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.minimum(ranked, 1)
    return out


def hedges_g(x0, x1):
    x0, x1 = np.asarray(x0,float), np.asarray(x1,float)
    n0,n1=len(x0),len(x1); df=n0+n1-2
    sp=np.sqrt(((n0-1)*np.var(x0,ddof=1)+(n1-1)*np.var(x1,ddof=1))/df)
    return (1-3/(4*df-1))*(np.mean(x1)-np.mean(x0))/sp


def weighted_es(ranks, genes):
    s = ranks.dropna().sort_values(ascending=False, kind="mergesort")
    hit = s.index.isin(set(genes))
    nh, nm = hit.sum(), (~hit).sum()
    if nh == 0 or nm == 0:
        return np.nan
    weights = np.abs(s.to_numpy())
    hit_norm = weights[hit].sum()
    running = np.cumsum(np.where(hit, weights / hit_norm, -1 / nm))
    mx, mn = running.max(), running.min()
    return mx if abs(mx) >= abs(mn) else mn


def pdf_size_mm(path):
    out = subprocess.check_output(["pdfinfo", str(path)], text=True)
    line = next(x for x in out.splitlines() if x.startswith("Page size:"))
    p = line.split()
    return float(p[2])*25.4/72, float(p[4])*25.4/72


def read_expr(ds):
    return pd.read_csv(RES/f"gate22_{ds}_normalized_log_expression.tsv.gz",sep="\t",index_col=0)


def main():
    rows=[]
    meta=pd.read_csv(ROOT/"config/gate22_sample_lock.tsv",sep="\t")
    de=pd.read_csv(RES/"gate22_all_contrast_limma.tsv.gz",sep="\t")
    enrich=pd.read_csv(RES/"gate22_disease_query_enrichment.tsv",sep="\t")
    primary=pd.read_csv(RES/"gate22_contrast_primary_summary.tsv",sep="\t")
    core_test=pd.read_csv(RES/"gate22_core12_direction_tests.tsv",sep="\t")
    target=pd.read_csv(RES/"gate22_target_manipulation_qc.tsv",sep="\t")
    repq=pd.read_csv(RES/"gate22_replicate_qc.tsv",sep="\t")
    effects=pd.read_csv(RES/"gate22_core12_hedges_g.tsv",sep="\t")
    query=pd.read_csv(ROOT/"results/gate13/gate13_frozen_disease_query.tsv",sep="\t")
    pathways={k:g.gene_symbol.tolist() for k,g in query.groupby("query_arm")}
    expr={ds:read_expr(ds) for ds in ["GSE156565","GSE248490","GSE289237","GSE261434"]}
    add(rows,"sample_lock_n",len(meta),33)
    add(rows,"de_contrast_n",de.contrast_id.nunique(),8)

    contrast_specs={
      "GSE156565_HIF1A":("GSE156565",None,"siNC","siHIF1A"),
      "GSE156565_EPAS1":("GSE156565",None,"siNC","siEPAS1"),
      "GSE248490_SIRT1":("GSE248490",None,"shFirefly","shSIRT1"),
      "GSE289237_HMGA2":("GSE289237",None,"scrambled_control","HMGA2_OE"),
      "GSE261434_L2975":("GSE261434","L2975","DMSO","enasidenib"),
      "GSE261434_SW1353":("GSE261434","SW1353","DMSO","enasidenib")}

    mean_diffs={}
    for cid,(ds,line,ctrl,trt) in contrast_specs.items():
        md=meta.loc[meta.dataset.eq(ds)].copy()
        if line is not None: md=md.loc[md.cell_line.eq(line)]
        cids=md.loc[md.condition.eq(ctrl),"sample_id"].tolist(); tids=md.loc[md.condition.eq(trt),"sample_id"].tolist()
        diff=expr[ds][tids].mean(axis=1)-expr[ds][cids].mean(axis=1)
        mean_diffs[cid]=diff
        rde=de.loc[de.contrast_id.eq(cid)].set_index("gene_symbol")
        common=rde.index.intersection(diff.index)
        delta=np.abs(rde.loc[common,"logFC"]-diff.loc[common])
        if ds=="GSE156565":
            add(rows,f"{cid}_all_gene_logFC_max_delta",delta.max(),0.0,1e-10)
        else:
            # limma-voom coefficients use precision weights; unweighted means should agree in rank/direction, not exactly.
            corr=np.corrcoef(rde.loc[common,"logFC"],diff.loc[common])[0,1]
            add(rows,f"{cid}_weighted_vs_unweighted_logFC_correlation_ge_0999",corr>=.999,True)
            add(rows,f"{cid}_weighted_vs_unweighted_median_abs_delta_le_0005",delta.median()<=.005,True)

        # Independently reconstruct control-standardized Core12 score and Hedges g.
        genes=[g for g in CORE12 if g in expr[ds].index]
        cm=expr[ds].loc[genes,cids].mean(axis=1); cs=expr[ds].loc[genes,cids].std(axis=1,ddof=1)
        genes=[g for g in genes if np.isfinite(cs[g]) and cs[g]>0]
        scores=expr[ds].loc[genes,cids+tids].sub(cm.loc[genes],axis=0).div(cs.loc[genes],axis=0).mean(axis=0)
        g=hedges_g(scores.loc[cids],scores.loc[tids])
        reported=effects.loc[effects.contrast_id.eq(cid),"hedges_g_treatment_minus_control"].iloc[0]
        add(rows,f"{cid}_core12_hedges_g",g,reported,1e-10)

    mean_diffs["GSE261434_pooled"]=(mean_diffs["GSE261434_L2975"]+mean_diffs["GSE261434_SW1353"])/2
    mean_diffs["GSE261434_interaction"]=mean_diffs["GSE261434_SW1353"]-mean_diffs["GSE261434_L2975"]
    for cid in ["GSE261434_pooled","GSE261434_interaction"]:
        rde=de.loc[de.contrast_id.eq(cid)].set_index("gene_symbol"); diff=mean_diffs[cid]
        common=rde.index.intersection(diff.index)
        delta=np.abs(rde.loc[common,"logFC"]-diff.loc[common])
        corr=np.corrcoef(rde.loc[common,"logFC"],diff.loc[common])[0,1]
        add(rows,f"{cid}_weighted_vs_unweighted_logFC_correlation_ge_0999",corr>=.999,True)
        add(rows,f"{cid}_weighted_vs_unweighted_median_abs_delta_le_0005",delta.median()<=.005,True)

    # Replicate QC from independently read normalized matrices.
    for ds in expr:
        md=meta.loc[meta.dataset.eq(ds)].copy()
        md["qc_group"]=(md.cell_line+"_"+md.condition) if ds=="GSE261434" else md.condition
        for group,g in md.groupby("qc_group",sort=False):
            c=expr[ds][g.sample_id].corr().to_numpy(); observed=np.min(c[np.tril_indices_from(c,k=-1)])
            expected=repq.loc[(repq.dataset.eq(ds))&(repq.group.eq(group)),"min_pairwise_pearson"].iloc[0]
            add(rows,f"{ds}_{group}_replicate_min_r",observed,expected,1e-12)

    # BH family and primary pass logic.
    ok=enrich.nominal_p.notna()
    adjusted=bh(enrich.loc[ok,"nominal_p"])
    add(rows,"disease_enrichment_global_BH_max_delta",np.max(np.abs(adjusted-enrich.loc[ok,"global_BH"])),0.0,1e-12)
    for _,r in enrich.loc[enrich.NES.notna()].iterrows():
        ranks=de.loc[de.contrast_id.eq(r.contrast_id)].set_index("gene_symbol")["moderated_t"]
        es=weighted_es(ranks,pathways[r.query_arm])
        add(rows,f"{r.contrast_id}_{r.query_arm}_weighted_ES_sign",int(np.sign(es)),int(np.sign(r.NES)))
    for _,r in primary.iterrows():
        d=enrich.loc[enrich.contrast_id.eq(r.contrast_id)]
        expected=bool(d.coverage_pass.all() and d.direction_correct.all() and (d.nominal_p<.05).all() and (d.global_BH<.10).all())
        add(rows,f"{r.contrast_id}_primary_pass_logic",bool(r.contrast_pass),expected)

    # Target and Core12 direction summaries.
    for _,r in target.iterrows():
        diff=mean_diffs[r.contrast_id].get(r.target,np.nan)
        tol=1e-10 if r.contrast_id.startswith("GSE156565") else .02
        add(rows,f"{r.contrast_id}_{r.target}_target_logFC",diff,r.logFC,tol,
            "RNA-seq comparison is unweighted mean versus voom-weighted limma coefficient" if tol>.001 else "")
        add(rows,f"{r.contrast_id}_{r.target}_target_direction",int(np.sign(diff)),int(r.expected_sign))
    for _,r in core_test.iterrows():
        vals=mean_diffs[r.contrast_id].reindex(CORE12).dropna()
        direction_n=int((np.sign(vals)==int(r.expected_sign)).sum())
        add(rows,f"{r.contrast_id}_core_measured_n",len(vals),int(r.measured_n))
        add(rows,f"{r.contrast_id}_core_direction_n",direction_n,int(r.direction_correct_n))
        tol=1e-10 if r.contrast_id.startswith("GSE156565") else .02
        add(rows,f"{r.contrast_id}_core_median_logFC",float(vals.median()),float(r.median_logFC),tol,
            "RNA-seq comparison is unweighted mean versus voom-weighted limma coefficient" if tol>.001 else "")

    # Figure integrity and exact contract dimensions.
    fm=pd.read_csv(RES/"gate22_figure_provenance_manifest.tsv",sep="\t")
    for _,r in fm.iterrows():
        p=FIG/f"{r.file_stem}.{r.format}"
        add(rows,f"figure_exists_{p.name}",p.exists(),True)
        add(rows,f"figure_sha256_{p.name}",sha256(p),r.sha256)
        add(rows,f"figure_nontrivial_{p.name}",p.stat().st_size>10000,True)
        if r.format=="pdf":
            w,h=pdf_size_mm(p)
            add(rows,f"figure_width_{p.name}",w,float(r.width_mm),.5)
            add(rows,f"figure_height_{p.name}",h,float(r.height_mm),.5)

    status=(RES/"gate22_status.txt").read_text().strip()
    expected_status="COMPLETE_REAL_PERTURBATION_PANEL_SUPPORTED" if primary.contrast_pass.sum()>=2 else "COMPLETE_REAL_PERTURBATION_PANEL_NOT_SUPPORTED"
    add(rows,"gate_status",status,expected_status)
    audit=pd.DataFrame(rows).rename(columns={"pass_":"pass"})
    audit.to_csv(RES/"gate22_independent_replay_audit.tsv",sep="\t",index=False)
    verified=bool(audit["pass"].all())
    vstatus="PASS_INDEPENDENT_REPLAY_GATE22_NEGATIVE_RESULT_VERIFIED" if verified else "FAIL_INDEPENDENT_REPLAY"
    (RES/"gate22_verified_status.txt").write_text(vstatus+"\n")
    (RES/"gate22_verification_environment.json").write_text(json.dumps({"python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__},indent=2)+"\n")

    manifest_paths=sorted([p for p in RES.iterdir() if p.is_file() and p.name!="gate22_output_manifest.tsv"]+
      [p for p in FIG.iterdir() if p.is_file()]+[ROOT/"config/gate22_perturbation_lock.tsv",ROOT/"config/gate22_sample_lock.tsv",
      ROOT/"config/gate22_figure_contract.tsv",ROOT/"config/gate22_preregistration_fingerprints.tsv",
      ROOT/"reports/64_gate22_disease_matched_perturbation_preregistration.md",ROOT/"scripts/gate22/00_audit_and_prepare_assets.py",
      ROOT/"reports/65_gate22_disease_matched_perturbation_results.md",
      ROOT/"scripts/gate22/01_run_gate22_real_perturbation.R",ROOT/"scripts/gate22/02_verify_gate22.py"],key=lambda p:str(p.relative_to(ROOT)))
    pd.DataFrame([{"file":str(p.relative_to(ROOT)),"bytes":p.stat().st_size,"sha256":sha256(p)} for p in manifest_paths]).to_csv(RES/"gate22_output_manifest.tsv",sep="\t",index=False)
    print(vstatus); print(f"checks={len(audit)} passed={audit['pass'].sum()} failed={(~audit['pass']).sum()}")
    if not verified:
        print(audit.loc[~audit["pass"]].to_string(index=False)); raise SystemExit(1)


if __name__=="__main__":
    main()
