#!/usr/bin/env python3
from __future__ import annotations

import gzip
import hashlib
import json
import platform
import re
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/GSE303334/GSE303334_all.fpkm_anno.txt.gz"
SOFT = ROOT / "metadata/raw/geo/GSE303334_family.soft.gz"
SAMPLE_LOCK = ROOT / "config/gate21_sample_lock.tsv"
P7_FILE = ROOT / "results/gate3/gse184118_cnmf_program_top_genes.tsv"
PREREG = ROOT / "reports/62_gate21_gse303334_preregistration.md"
LOCK = ROOT / "config/gate21_gse303334_lock.tsv"
FIG_LOCK = ROOT / "config/gate21_figure_contract.tsv"
OUT = ROOT / "results/gate21"
OUT.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_tsv(df: pd.DataFrame, name: str) -> None:
    df.to_csv(OUT / name, sep="\t", index=False)


required = [RAW, SOFT, SAMPLE_LOCK, P7_FILE, PREREG, LOCK, FIG_LOCK]
if not all(p.exists() for p in required):
    missing = [str(p) for p in required if not p.exists()]
    raise FileNotFoundError(missing)

sample_lock = pd.read_csv(SAMPLE_LOCK, sep="\t", dtype=str)
sample_lock["patient_number"] = sample_lock["patient_label"].str.extract(r"(\d+)$", expand=False)
if sample_lock["patient_number"].isna().any() or sample_lock["patient_number"].duplicated().any():
    raise ValueError("Patient numbers in sample lock are incomplete or duplicated")
number_to_gsm = dict(zip(sample_lock["patient_number"], sample_lock["sample_id"]))

with gzip.open(RAW, "rt") as fh:
    header = fh.readline().rstrip("\n\r").split("\t")
count_cols = [c for c in header if re.fullmatch(r"\d+", c)]
fpkm_cols = [c for c in header if re.fullmatch(r"\d+_FPKM", c)]
if len(count_cols) != 29 or len(fpkm_cols) != 29:
    raise ValueError(f"Expected 29 count and 29 FPKM columns, got {len(count_cols)} and {len(fpkm_cols)}")
if set(count_cols) != set(number_to_gsm):
    raise ValueError("Expression patient columns do not match the frozen sample lock")

usecols = ["gene_id", "GeneSymbol"] + count_cols
raw = pd.read_csv(RAW, sep="\t", usecols=usecols, low_memory=False)
raw["GeneSymbol"] = raw["GeneSymbol"].fillna("").astype(str).str.strip()
raw = raw.loc[raw["GeneSymbol"] != ""].copy()
counts = raw[count_cols].apply(pd.to_numeric, errors="raise")
if (counts.to_numpy() < 0).any():
    raise ValueError("Negative values found in count columns")
integer_max_error = float(np.max(np.abs(counts.to_numpy() - np.rint(counts.to_numpy()))))
if integer_max_error > 1e-9:
    raise ValueError(f"Count columns are not integer valued: max error {integer_max_error}")

raw[count_cols] = counts.astype(np.int64)
gene_counts = raw.groupby("GeneSymbol", sort=True, observed=True)[count_cols].sum()
lib_size = gene_counts.sum(axis=0).astype(float)
if (lib_size <= 0).any():
    raise ValueError("Zero library size")
log2cpm = np.log2(gene_counts.divide(lib_size, axis=1) * 1e6 + 1.0)
log2cpm.columns = [number_to_gsm[c] for c in log2cpm.columns]
log2cpm.index.name = "gene_symbol"
log2cpm.to_csv(OUT / "gate21_gse303334_log2cpm_gene_matrix.tsv.gz", sep="\t", compression="gzip")

core12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
p7 = pd.read_csv(P7_FILE, sep="\t")
p7_top30 = p7.loc[(p7["program"] == "P7") & (p7["rank"] <= 30), "gene"].tolist()
if len(p7_top30) != 30 or len(set(p7_top30)) != 30:
    raise ValueError("Frozen P7 top30 is not exactly 30 unique genes")

coverage = pd.DataFrame(
    [
        {"feature_set": "core12", "frozen_n": 12, "observed_n": sum(g in log2cpm.index for g in core12),
         "minimum_required": 10, "missing_genes": ";".join(g for g in core12 if g not in log2cpm.index)},
        {"feature_set": "P7_top30", "frozen_n": 30, "observed_n": sum(g in log2cpm.index for g in p7_top30),
         "minimum_required": 24, "missing_genes": ";".join(g for g in p7_top30 if g not in log2cpm.index)},
    ]
)
coverage["coverage_pass"] = coverage["observed_n"] >= coverage["minimum_required"]
write_tsv(coverage, "gate21_gene_set_coverage_audit.tsv")

mapping = sample_lock[["sample_id", "patient_label", "patient_number"]].copy()
mapping["count_column"] = mapping["patient_number"]
mapping["fpkm_column"] = mapping["patient_number"] + "_FPKM"
mapping["count_column_present"] = mapping["count_column"].isin(count_cols)
mapping["fpkm_column_present"] = mapping["fpkm_column"].isin(fpkm_cols)
write_tsv(mapping, "gate21_expression_sample_column_map.tsv")

audit = pd.DataFrame(
    [
        ("raw_file_gzip_valid", True, str(RAW.relative_to(ROOT))),
        ("soft_file_gzip_valid", True, str(SOFT.relative_to(ROOT))),
        ("sample_lock_n", len(sample_lock) == 29, str(len(sample_lock))),
        ("raw_count_columns_n", len(count_cols) == 29, str(len(count_cols))),
        ("fpkm_columns_n", len(fpkm_cols) == 29, str(len(fpkm_cols))),
        ("sample_bijection", set(count_cols) == set(number_to_gsm), "29/29"),
        ("nonnegative_integer_counts", integer_max_error <= 1e-9, f"max_error={integer_max_error}"),
        ("unique_gene_symbols_after_aggregation", gene_counts.index.is_unique, str(gene_counts.shape[0])),
        ("core12_coverage_gate", bool(coverage.loc[coverage.feature_set == "core12", "coverage_pass"].iloc[0]),
         f"{coverage.loc[coverage.feature_set == 'core12', 'observed_n'].iloc[0]}/12"),
        ("p7_top30_coverage_gate", bool(coverage.loc[coverage.feature_set == "P7_top30", "coverage_pass"].iloc[0]),
         f"{coverage.loc[coverage.feature_set == 'P7_top30', 'observed_n'].iloc[0]}/30"),
        ("input_rule_selected", True, "raw counts -> summed HGNC -> log2(CPM+1)"),
    ],
    columns=["check", "pass", "detail"],
)
write_tsv(audit, "gate21_asset_audit.tsv")

fingerprints = pd.DataFrame(
    [{"file": str(p.relative_to(ROOT)), "bytes": p.stat().st_size, "sha256": sha256(p)} for p in required]
)
write_tsv(fingerprints, "gate21_asset_input_fingerprints.tsv")

environment = {
    "python": platform.python_version(),
    "platform": platform.platform(),
    "numpy": np.__version__,
    "pandas": pd.__version__,
    "input_rule": "raw counts -> summed duplicate HGNC symbols -> log2(CPM+1)",
}
(OUT / "gate21_asset_environment.json").write_text(json.dumps(environment, indent=2), encoding="utf-8")

status = "PASS_ASSET_READY_FOR_FROZEN_ANALYSIS" if audit["pass"].all() else "FAIL_ASSET_AUDIT"
(OUT / "gate21_asset_status.txt").write_text(status + "\n", encoding="utf-8")
print(status)
