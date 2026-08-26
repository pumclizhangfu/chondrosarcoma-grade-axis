#!/usr/bin/env python3

from __future__ import annotations

import csv
import gzip
import hashlib
import math
from pathlib import Path


ROOT = Path.cwd().resolve()
assert ROOT.name == "chondrosarcoma_grade_ecosystem_project"
EXT = ROOT / "data" / "external" / "finngen_r13"
RES = ROOT / "results" / "gate14"
RES.mkdir(parents=True, exist_ok=True)

EQTL = EXT / "eqtlgen_phase1_significant_cis_eqtls.txt.gz"
AF = EXT / "eqtlgen_phase1_allele_frequency.txt.gz"
OUTCOME = EXT / "finngen_R13_C3_CHONDROSARCOMA_WIDE.gz"


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


gene_lock = read_tsv(ROOT / "config" / "gate14_exposure_gene_lock.tsv")
genes = {x["gene_symbol"] for x in gene_lock}
family = {x["gene_symbol"]: x["frozen_family"] for x in gene_lock}
assert len(genes) == 27

# Stream the source once and retain every target-gene row.  No outcome values
# are read during this step.
target_rows = []
with gzip.open(EQTL, "rt", encoding="utf-8", newline="") as src:
    reader = csv.DictReader(src, delimiter="\t")
    for row in reader:
        if row["GeneSymbol"] not in genes:
            continue
        row["Pvalue_num"] = float(row["Pvalue"])
        row["Zscore_num"] = float(row["Zscore"])
        row["NrSamples_num"] = int(float(row["NrSamples"]))
        row["F_stat"] = row["Zscore_num"] ** 2
        row["basic_eligible"] = (
            row["Pvalue_num"] < 5e-8
            and row["F_stat"] >= 10
            and row["NrSamples_num"] >= 10000
            and row["SNP"].startswith("rs")
            and set(row["AssessedAllele"] + row["OtherAllele"]) <= set("ACGT")
        )
        target_rows.append(row)

eligible_rsids = {r["SNP"] for r in target_rows if r["basic_eligible"]}
af_by_rsid = {}
with gzip.open(AF, "rt", encoding="utf-8", newline="") as src:
    reader = csv.DictReader(src, delimiter="\t")
    for row in reader:
        if row["SNP"] in eligible_rsids:
            af_by_rsid[row["SNP"]] = row


def exposure_with_af(row):
    af = af_by_rsid.get(row["SNP"])
    if not af:
        return None
    if {row["AssessedAllele"], row["OtherAllele"]} != {af["AlleleA"], af["AlleleB"]}:
        return None
    freq_b = float(af["AlleleB_all"])
    if not 0 < freq_b < 1:
        return None
    eaf = freq_b if row["AssessedAllele"] == af["AlleleB"] else 1 - freq_b
    maf = min(eaf, 1 - eaf)
    palindromic = {row["AssessedAllele"], row["OtherAllele"]} in ({"A", "T"}, {"C", "G"})
    if palindromic and 0.42 <= maf <= 0.50:
        return None
    n = row["NrSamples_num"]
    z = row["Zscore_num"]
    denom = math.sqrt(2 * eaf * (1 - eaf) * (n + z * z))
    if not math.isfinite(denom) or denom <= 0:
        return None
    out = dict(row)
    out.update({
        "eaf_assessed": eaf,
        "maf": maf,
        "palindromic": palindromic,
        "beta_exposure": z / denom,
        "se_exposure": 1 / denom,
        "af_alleleA": af["AlleleA"],
        "af_alleleB": af["AlleleB"],
    })
    return out


eligible_with_af = []
for row in target_rows:
    if row["basic_eligible"]:
        joined = exposure_with_af(row)
        if joined is not None:
            eligible_with_af.append(joined)

# Sentinel selection is based only on exposure evidence.
sentinels = {}
for gene in genes:
    rows = [r for r in eligible_with_af if r["GeneSymbol"] == gene]
    rows.sort(key=lambda r: (r["Pvalue_num"], -abs(r["Zscore_num"]), r["SNP"]))
    if rows:
        sentinels[gene] = rows[0]

sentinel_rsids = {r["SNP"] for r in sentinels.values()}
outcome_by_rsid = {x: [] for x in sentinel_rsids}
with gzip.open(OUTCOME, "rt", encoding="utf-8", newline="") as src:
    reader = csv.DictReader((line for line in src if not line.startswith("##")), delimiter="\t")
    for row in reader:
        row_rsids = set((row.get("rsids") or "").split(","))
        hit = row_rsids & sentinel_rsids
        for rsid in hit:
            outcome_by_rsid[rsid].append(row)


COMP = str.maketrans("ACGT", "TGCA")


def harmonize(exposure, outcome):
    ea = exposure["AssessedAllele"]
    oa = exposure["OtherAllele"]
    ref = outcome["ref"]
    alt = outcome["alt"]
    beta_y = float(outcome["beta"])
    af_alt = float(outcome["af_alt"])

    candidates = []
    for strand, xea, xoa in [
        ("DIRECT", ea, oa),
        ("COMPLEMENT", ea.translate(COMP), oa.translate(COMP)),
    ]:
        if xea == alt and xoa == ref:
            expected = af_alt
            candidates.append((abs(exposure["eaf_assessed"] - expected), strand, 1))
        if xea == ref and xoa == alt:
            expected = 1 - af_alt
            candidates.append((abs(exposure["eaf_assessed"] - expected), strand, -1))
    if not candidates:
        return None
    candidates.sort(key=lambda x: x[0])
    best = candidates[0]
    if best[0] > 0.20:
        return None
    if len(candidates) > 1 and abs(candidates[1][0] - best[0]) < 0.05:
        return None
    return {
        "harmonization": best[1],
        "outcome_flip": best[2] == -1,
        "eaf_difference": best[0],
        "beta_outcome_aligned": beta_y * best[2],
        "se_outcome": float(outcome["sebeta"]),
        "outcome_ref": ref,
        "outcome_alt": alt,
        "outcome_af_alt": af_alt,
        "outcome_p": float(outcome["pval"]),
        "outcome_chr": outcome["#chrom"],
        "outcome_pos": int(outcome["pos"]),
    }


instrument_rows = []
wald_rows = []
for lock in gene_lock:
    gene = lock["gene_symbol"]
    base = {
        "gene_symbol": gene,
        "frozen_family": family[gene],
        "instrument_status": "NO_VALID_INSTRUMENT",
    }
    exposure = sentinels.get(gene)
    if exposure is None:
        instrument_rows.append(base)
        continue
    base.update({
        "rsid": exposure["SNP"],
        "exposure_effect_allele": exposure["AssessedAllele"],
        "exposure_other_allele": exposure["OtherAllele"],
        "beta_exposure": exposure["beta_exposure"],
        "se_exposure": exposure["se_exposure"],
        "eaf_exposure": exposure["eaf_assessed"],
        "p_exposure": exposure["Pvalue_num"],
        "F_stat": exposure["F_stat"],
        "N_exposure": exposure["NrSamples_num"],
        "instrument_status": "OUTCOME_NOT_FOUND_OR_INCOMPATIBLE",
    })
    candidates = outcome_by_rsid.get(exposure["SNP"], [])
    harmonized = []
    for outcome in candidates:
        h = harmonize(exposure, outcome)
        if h is not None:
            harmonized.append((h["eaf_difference"], h))
    if not harmonized:
        instrument_rows.append(base)
        continue
    harmonized.sort(key=lambda x: x[0])
    h = harmonized[0][1]
    base.update(h)
    base["instrument_status"] = "EVALUABLE"
    instrument_rows.append(base)

    bx = exposure["beta_exposure"]
    by = h["beta_outcome_aligned"]
    se = abs(h["se_outcome"] / bx)
    beta = by / bx
    z = beta / se
    p = math.erfc(abs(z) / math.sqrt(2))
    wald_rows.append({
        "gene_symbol": gene,
        "frozen_family": family[gene],
        "rsid": exposure["SNP"],
        "beta_wald": beta,
        "se_wald": se,
        "z_wald": z,
        "p_wald": p,
        "OR": math.exp(beta),
        "CI_low": math.exp(beta - 1.96 * se),
        "CI_high": math.exp(beta + 1.96 * se),
    })


def bh_adjust(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    out = [1.0] * n
    running = 1.0
    for rank_index in range(n - 1, -1, -1):
        i = order[rank_index]
        rank = rank_index + 1
        running = min(running, pvals[i] * n / rank)
        out[i] = min(1.0, running)
    return out


if wald_rows:
    adjusted = bh_adjust([r["p_wald"] for r in wald_rows])
    for row, padj in zip(wald_rows, adjusted):
        row["BH_27_evaluable"] = padj
        row["wald_screen_status"] = "FDR_SIGNAL_REQUIRES_COLOC" if padj < 0.05 else "NOT_FDR_SIGNIFICANT"

audit_rows = []
for lock in gene_lock:
    gene = lock["gene_symbol"]
    rows = [r for r in target_rows if r["GeneSymbol"] == gene]
    basic = [r for r in rows if r["basic_eligible"]]
    with_af = [r for r in eligible_with_af if r["GeneSymbol"] == gene]
    instrument = next(x for x in instrument_rows if x["gene_symbol"] == gene)
    audit_rows.append({
        "gene_symbol": gene,
        "frozen_family": family[gene],
        "all_significant_cis_rows": len(rows),
        "p5e8_F10_N10000_rows": len(basic),
        "eligible_after_af_and_palindrome": len(with_af),
        "sentinel_rsid": instrument.get("rsid", ""),
        "instrument_status": instrument["instrument_status"],
    })

write_tsv(RES / "gate14_instrument_availability.tsv", audit_rows,
          ["gene_symbol", "frozen_family", "all_significant_cis_rows",
           "p5e8_F10_N10000_rows", "eligible_after_af_and_palindrome",
           "sentinel_rsid", "instrument_status"])

instrument_fields = [
    "gene_symbol", "frozen_family", "instrument_status", "rsid",
    "exposure_effect_allele", "exposure_other_allele", "beta_exposure",
    "se_exposure", "eaf_exposure", "p_exposure", "F_stat", "N_exposure",
    "outcome_chr", "outcome_pos", "outcome_ref", "outcome_alt",
    "outcome_af_alt", "beta_outcome_aligned", "se_outcome", "outcome_p",
    "harmonization", "outcome_flip", "eaf_difference",
]
write_tsv(RES / "gate14_sentinel_instruments.tsv", instrument_rows, instrument_fields)

wald_fields = [
    "gene_symbol", "frozen_family", "rsid", "beta_wald", "se_wald",
    "z_wald", "p_wald", "BH_27_evaluable", "OR", "CI_low", "CI_high",
    "wald_screen_status",
]
write_tsv(RES / "gate14_wald_screen.tsv", wald_rows, wald_fields)

manifest = []
for path in [EQTL, AF, OUTCOME]:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    manifest.append({
        "asset": path.name,
        "bytes": path.stat().st_size,
        "sha256": h.hexdigest(),
        "gzip_integrity": "PASS",
    })
write_tsv(RES / "gate14_primary_asset_manifest.tsv", manifest,
          ["asset", "bytes", "sha256", "gzip_integrity"])

print(f"Gate14 instruments: {sum(x['instrument_status'] == 'EVALUABLE' for x in instrument_rows)}/27 evaluable")
print(f"Gate14 Wald screens: {len(wald_rows)}; FDR signals: {sum(x['BH_27_evaluable'] < 0.05 for x in wald_rows)}")
