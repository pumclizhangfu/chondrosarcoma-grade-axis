#!/usr/bin/env python3
"""Audit Gate 22 repository assets and create label-blind gene matrices."""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import platform
import re
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "gate22"
RES.mkdir(parents=True, exist_ok=True)

CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L",
          "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_matrix(matrix: pd.DataFrame, name: str):
    matrix = matrix.sort_index()
    matrix.index.name = "gene_symbol"
    matrix.reset_index().to_csv(RES / name, sep="\t", index=False, compression="gzip")


def sum_symbols(values: pd.DataFrame, symbols: pd.Series) -> pd.DataFrame:
    d = values.copy()
    d.insert(0, "gene_symbol", symbols.astype(str).str.strip().to_numpy())
    d = d.loc[d["gene_symbol"].ne("") & d["gene_symbol"].ne("nan")]
    return d.groupby("gene_symbol", sort=True).sum(numeric_only=True)


def parse_series_matrix(path: Path) -> pd.DataFrame:
    lines = []
    active = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                active = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if active:
                lines.append(line)
    if not lines:
        raise ValueError("No series matrix table found")
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", quotechar='"')


def assert_integer_nonnegative(frame: pd.DataFrame, label: str):
    x = frame.to_numpy(dtype=float)
    if not np.isfinite(x).all() or (x < 0).any() or np.max(np.abs(x - np.rint(x))) > 1e-10:
        raise ValueError(f"{label} is not a nonnegative integer count matrix")


def main():
    sample_lock = pd.read_csv(ROOT / "config/gate22_sample_lock.tsv", sep="\t")
    disease = pd.read_csv(ROOT / "results/gate13/gate13_frozen_disease_query.tsv", sep="\t")
    g3_up = disease.loc[disease["query_arm"] == "G3_up", "gene_symbol"].tolist()
    g3_down = disease.loc[disease["query_arm"] == "G3_down", "gene_symbol"].tolist()
    hallmark_lines = [x.rstrip("\n").split("\t") for x in (ROOT / "config/msigdb_hallmark_v2026.1.Hs.symbols.gmt").open()]
    hallmark = {x[0]: x[2:] for x in hallmark_lines}

    raw_files = {
        "GSE156565_RAW": ROOT / "data/raw/perturbations/GSE156565_RAW.tar",
        "GSE156565_matrix": ROOT / "data/raw/perturbations/GSE156565/GSE156565_series_matrix.txt.gz",
        "GSE248490": ROOT / "data/raw/perturbations/GSE248490_shSIRT1vsshCtrl.complete.txt.gz",
        "GSE289237": ROOT / "data/raw/perturbations/GSE289237_Expression_HMGA2.txt.gz",
        "GSE261434": ROOT / "data/raw/perturbations/GSE261434/GSE261434_counts_enasidenib_vs_control_GEO_2024.xlsx",
        "GSE156565_SOFT": ROOT / "metadata/raw/geo/GSE156565_family.soft.gz",
        "GSE248490_SOFT": ROOT / "metadata/raw/geo/GSE248490_family.soft.gz",
        "GSE289237_SOFT": ROOT / "metadata/raw/geo/GSE289237_family.soft.gz",
        "GSE261434_SOFT": ROOT / "metadata/raw/geo/GSE261434_family.soft.gz",
    }
    for path in raw_files.values():
        if not path.exists() or path.stat().st_size == 0:
            raise FileNotFoundError(path)

    # GSE156565 official processed transcript-cluster matrix -> locked same-platform HGNC map.
    x156 = parse_series_matrix(raw_files["GSE156565_matrix"])
    x156 = x156.rename(columns={x156.columns[0]: "PROBEID"})
    map156 = pd.read_csv(ROOT / "results/gate4/emtab7264_transcript_to_unambiguous_symbol.tsv", sep="\t")
    x156["PROBEID"] = x156["PROBEID"].astype(str)
    map156["PROBEID"] = map156["PROBEID"].astype(str)
    x156 = x156.merge(map156[["PROBEID", "SYMBOL"]], on="PROBEID", how="inner", validate="one_to_one")
    cols156 = sample_lock.loc[sample_lock["dataset"] == "GSE156565", "sample_id"].tolist()
    if cols156 != [c for c in x156.columns if c.startswith("GSM")]:
        raise ValueError("GSE156565 sample order/mapping mismatch")
    m156 = x156.groupby("SYMBOL", sort=True)[cols156].median()
    m156.index.name = "gene_symbol"
    write_matrix(m156, "gate22_GSE156565_processed_gene_matrix.tsv.gz")

    # GSE248490 released count and normalized columns; select exact integer raw counts.
    x248 = pd.read_csv(raw_files["GSE248490"], sep="\t")
    count248 = ["Ctrl_1", "Ctrl_2", "Ctrl_3", "sh_1", "sh_2", "sh_3"]
    assert_integer_nonnegative(x248[count248], "GSE248490 raw columns")
    symbols248 = x248["Id"].astype(str).str.extract(r"^(.*)_ENSG", expand=False)
    map248_names = dict(zip(count248, sample_lock.loc[sample_lock["dataset"] == "GSE248490", "sample_id"]))
    m248 = sum_symbols(x248[count248].rename(columns=map248_names), symbols248)
    write_matrix(m248, "gate22_GSE248490_raw_gene_counts.tsv.gz")

    # GSE289237 released integer read counts and explicit symbols.
    x289 = pd.read_csv(raw_files["GSE289237"], sep="\t")
    count289 = [c for c in x289.columns if c.endswith(":read count")]
    if len(count289) != 6:
        raise ValueError("GSE289237 expected six read-count columns")
    assert_integer_nonnegative(x289[count289], "GSE289237 raw columns")
    map289_names = dict(zip(count289, sample_lock.loc[sample_lock["dataset"] == "GSE289237", "sample_id"]))
    m289 = sum_symbols(x289[count289].rename(columns=map289_names), x289["gene_id"])
    write_matrix(m289, "gate22_GSE289237_raw_gene_counts.tsv.gz")

    # GSE261434 official xlsx integer counts; map Ensembl release 116 to unambiguous HGNC.
    x261 = pd.read_excel(raw_files["GSE261434"], sheet_name="counts_Enasidenib_vs_Control_GE")
    x261 = x261.rename(columns={x261.columns[0]: "ensembl_gene_id"})
    count261 = x261.columns[1:].tolist()
    if len(count261) != 12:
        raise ValueError("GSE261434 expected twelve count columns")
    assert_integer_nonnegative(x261[count261], "GSE261434 raw columns")
    ref = pd.read_csv(ROOT / "data/reference/ensembl_release116_hsapiens_gene_hgnc.tsv", sep="\t", dtype=str)
    ref = ref.rename(columns={"Gene stable ID": "ensembl_gene_id", "HGNC symbol": "gene_symbol"})
    ref = ref.dropna(subset=["gene_symbol"])
    symbol_n = ref.groupby("ensembl_gene_id")["gene_symbol"].nunique()
    ref = ref.loc[ref["ensembl_gene_id"].isin(symbol_n.index[symbol_n == 1]), ["ensembl_gene_id", "gene_symbol"]].drop_duplicates()
    x261["ensembl_gene_id"] = x261["ensembl_gene_id"].astype(str).str.replace(r"\..*$", "", regex=True)
    x261 = x261.merge(ref, on="ensembl_gene_id", how="inner", validate="many_to_one")
    expected261 = sample_lock.loc[sample_lock["dataset"] == "GSE261434", "sample_id"].tolist()
    map261_names = dict(zip(count261, expected261))
    m261 = sum_symbols(x261[count261].rename(columns=map261_names), x261["gene_symbol"])
    write_matrix(m261, "gate22_GSE261434_raw_gene_counts.tsv.gz")

    matrices = {"GSE156565": m156, "GSE248490": m248, "GSE289237": m289, "GSE261434": m261}
    audit_rows = []
    audit_rows.append(("sample_lock_total", len(sample_lock) == 33, len(sample_lock), 33))
    for ds, expected in {"GSE156565": 9, "GSE248490": 6, "GSE289237": 6, "GSE261434": 12}.items():
        matrix = matrices[ds]
        locked = sample_lock.loc[sample_lock["dataset"] == ds, "sample_id"].tolist()
        audit_rows.extend([
            (f"{ds}_sample_count", matrix.shape[1] == expected, matrix.shape[1], expected),
            (f"{ds}_sample_bijection", list(matrix.columns) == locked, ";".join(matrix.columns), ";".join(locked)),
            (f"{ds}_unique_gene_symbols", matrix.index.is_unique, matrix.shape[0], "unique"),
            (f"{ds}_finite_nonnegative", np.isfinite(matrix.to_numpy()).all() and (matrix.to_numpy() >= 0).all(), True, True),
        ])
    audit = pd.DataFrame(audit_rows, columns=["check", "pass", "observed", "expected"])
    audit.to_csv(RES / "gate22_asset_audit.tsv", sep="\t", index=False)

    coverage_rows = []
    sets = {"core12": CORE12, "G3_up": g3_up, "G3_down": g3_down,
            "HALLMARK_HYPOXIA": hallmark["HALLMARK_HYPOXIA"],
            "HALLMARK_E2F_TARGETS": hallmark["HALLMARK_E2F_TARGETS"],
            "HALLMARK_G2M_CHECKPOINT": hallmark["HALLMARK_G2M_CHECKPOINT"]}
    for ds, matrix in matrices.items():
        for name, genes in sets.items():
            present = [g for g in genes if g in matrix.index]
            minimum = 12 if name == "core12" else max(20, int(np.ceil(0.8 * len(genes))))
            coverage_rows.append({"dataset": ds, "feature_set": name, "frozen_n": len(genes),
                                  "observed_n": len(present), "minimum_required": minimum,
                                  "coverage_pass": len(present) >= minimum,
                                  "missing_genes": ";".join(g for g in genes if g not in matrix.index)})
    pd.DataFrame(coverage_rows).to_csv(RES / "gate22_gene_set_coverage_audit.tsv", sep="\t", index=False)

    fingerprints = pd.DataFrame([{"asset": key, "file": str(path.relative_to(ROOT)),
                                  "bytes": path.stat().st_size, "sha256": sha256(path)}
                                 for key, path in raw_files.items()])
    fingerprints.to_csv(RES / "gate22_asset_input_fingerprints.tsv", sep="\t", index=False)

    env = {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__}
    (RES / "gate22_asset_environment.json").write_text(json.dumps(env, indent=2) + "\n")
    all_coverage = pd.DataFrame(coverage_rows).query("feature_set in ['core12','G3_up','G3_down']")["coverage_pass"].all()
    status = "PASS_ASSET_READY_FOR_FROZEN_ANALYSIS" if audit["pass"].all() and all_coverage else "FAIL_ASSET_GATE"
    (RES / "gate22_asset_status.txt").write_text(status + "\n")
    print(status)
    print(audit.to_string(index=False))
    print(pd.DataFrame(coverage_rows).query("feature_set in ['core12','G3_up','G3_down']").to_string(index=False))
    if status.startswith("FAIL"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
