#!/usr/bin/env python3
"""Convert the GSE184118 nested 10x archives into an unfiltered AnnData object.

This is a Gate-1 ingestion and pre-QC script. It calculates descriptive QC
metrics but deliberately does not remove cells or infer grades/cell types.

Requirements available in the local system Python:
  anndata, numpy, pandas, scipy, h5py, matplotlib
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.metadata
import io
import os
import shutil
import sys
import tarfile
import tempfile
from collections import Counter
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "data" / "raw" / "GSE184118" / "GSE184118_RAW.tar"
SAMPLE_MAP = ROOT / "config" / "sample_unit_map.tsv"
OUTDIR = ROOT / "data" / "interim" / "GSE184118"
RESULTS = ROOT / "results" / "gate1"
FIGURES = RESULTS / "figures"
OUT_H5AD = OUTDIR / "GSE184118_raw_prefilter.h5ad"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_sample_metadata() -> dict[str, dict[str, str]]:
    with SAMPLE_MAP.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    result = {
        row["repository_sample_id"]: row
        for row in rows
        if row["dataset"] == "GSE184118"
    }
    if len(result) != 11:
        raise ValueError(f"Expected 11 GSE184118 metadata rows, found {len(result)}")
    return result


def safe_member_name(name: str) -> str:
    normalized = Path(name)
    if normalized.is_absolute() or ".." in normalized.parts:
        raise ValueError(f"Unsafe archive member: {name}")
    return normalized.name


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")


def find_10x_files(directory: Path) -> tuple[Path, Path, Path]:
    files = [path for path in directory.rglob("*") if path.is_file()]

    def match(stems: tuple[str, ...]) -> Path:
        candidates = []
        for path in files:
            name = path.name.lower()
            plain = name[:-3] if name.endswith(".gz") else name
            if any(plain == stem for stem in stems):
                candidates.append(path)
        if len(candidates) != 1:
            raise ValueError(f"Expected one of {stems}, found {candidates}")
        return candidates[0]

    matrix = match(("matrix.mtx",))
    barcodes = match(("barcodes.tsv",))
    features = match(("features.tsv", "genes.tsv"))
    return matrix, barcodes, features


def read_features(path: Path) -> pd.DataFrame:
    rows: list[list[str]] = []
    with open_text(path) as handle:
        for line in handle:
            rows.append(line.rstrip("\n").split("\t"))
    width = max(len(row) for row in rows)
    if width == 2:
        columns = ["gene_id", "gene_symbol"]
    elif width >= 3:
        columns = ["gene_id", "gene_symbol", "feature_type"] + [
            f"feature_field_{i}" for i in range(4, width + 1)
        ]
    else:
        columns = ["gene_symbol"]
    padded = [row + [""] * (width - len(row)) for row in rows]
    frame = pd.DataFrame(padded, columns=columns[:width])
    if "gene_id" not in frame:
        frame["gene_id"] = frame["gene_symbol"]
    if "gene_symbol" not in frame:
        frame["gene_symbol"] = frame["gene_id"]
    frame.index = pd.Index(frame["gene_symbol"].astype(str), name="gene")
    return frame


def read_barcodes(path: Path) -> list[str]:
    with open_text(path) as handle:
        return [line.strip().split("\t")[0] for line in handle if line.strip()]


def copy_inner_files(inner_archive: Path, directory: Path) -> None:
    with tarfile.open(inner_archive, "r:gz") as inner:
        wanted = []
        for member in inner.getmembers():
            base = safe_member_name(member.name).lower()
            plain = base[:-3] if base.endswith(".gz") else base
            if plain in {"matrix.mtx", "barcodes.tsv", "features.tsv", "genes.tsv"}:
                wanted.append(member)
        for member in wanted:
            source = inner.extractfile(member)
            if source is None:
                raise ValueError(f"Could not read {member.name}")
            target = directory / safe_member_name(member.name)
            with target.open("wb") as output:
                shutil.copyfileobj(source, output)


def load_sample(
    outer: tarfile.TarFile,
    member: tarfile.TarInfo,
    sample_meta: dict[str, dict[str, str]],
) -> tuple[ad.AnnData, dict[str, object]]:
    member_base = safe_member_name(member.name)
    sample_match = next((sample for sample in sample_meta if member_base.startswith(sample)), None)
    if sample_match is None:
        raise ValueError(f"No sample metadata for archive member {member.name}")
    meta = sample_meta[sample_match]

    with tempfile.TemporaryDirectory(prefix=f"{sample_match}_", dir=os.environ.get("TMPDIR")) as temp_name:
        temp = Path(temp_name)
        inner_path = temp / safe_member_name(member.name)
        source = outer.extractfile(member)
        if source is None:
            raise ValueError(f"Could not extract {member.name}")
        with inner_path.open("wb") as output:
            shutil.copyfileobj(source, output)
        copy_inner_files(inner_path, temp)
        matrix_path, barcodes_path, features_path = find_10x_files(temp)

        matrix = mmread(matrix_path)
        if not sparse.issparse(matrix):
            matrix = sparse.coo_matrix(matrix)
        matrix = matrix.T.tocsr().astype(np.int32)
        barcodes = read_barcodes(barcodes_path)
        features = read_features(features_path)

    if matrix.shape != (len(barcodes), len(features)):
        raise ValueError(
            f"{sample_match}: matrix {matrix.shape} != barcodes/features "
            f"({len(barcodes)}, {len(features)})"
        )
    if matrix.nnz and (matrix.data < 0).any():
        raise ValueError(f"{sample_match}: negative values in a raw count matrix")
    if matrix.nnz and not np.allclose(matrix.data, np.rint(matrix.data)):
        raise ValueError(f"{sample_match}: non-integer values in a raw count matrix")

    obs_names = pd.Index([f"{sample_match}:{barcode}" for barcode in barcodes], name="cell_id")
    obs = pd.DataFrame(index=obs_names)
    obs["cell_barcode_original"] = barcodes
    obs["sample_id"] = sample_match
    obs["sample_label"] = meta["sample_label"]
    obs["patient_id"] = meta["patient_or_case_id"]
    obs["histology"] = meta["histology"]
    obs["grade_raw"] = meta["grade_raw"]
    obs["grade_canonical"] = meta["grade_canonical"]
    obs["anatomical_site"] = meta["anatomical_site"]
    obs["sex"] = meta["sex"]
    obs["age"] = meta["age"]
    obs["strict_conventional_central"] = (
        meta["histology"] == "conventional central chondrosarcoma"
    )

    var = features.copy()
    adata = ad.AnnData(X=matrix, obs=obs, var=var)
    adata.var_names_make_unique(join="-")
    adata.var["mt"] = adata.var["gene_symbol"].astype(str).str.upper().str.startswith("MT-").to_numpy()
    adata.var["ribo"] = adata.var["gene_symbol"].astype(str).str.upper().str.match(r"^RP[SL]").to_numpy()

    total_counts = np.asarray(matrix.sum(axis=1)).ravel()
    n_genes = matrix.getnnz(axis=1)
    mt_counts = np.asarray(matrix[:, adata.var["mt"].to_numpy()].sum(axis=1)).ravel()
    ribo_counts = np.asarray(matrix[:, adata.var["ribo"].to_numpy()].sum(axis=1)).ravel()
    with np.errstate(divide="ignore", invalid="ignore"):
        pct_mt = np.divide(mt_counts * 100.0, total_counts, out=np.zeros_like(mt_counts, dtype=float), where=total_counts > 0)
        pct_ribo = np.divide(ribo_counts * 100.0, total_counts, out=np.zeros_like(ribo_counts, dtype=float), where=total_counts > 0)
    adata.obs["total_counts"] = total_counts
    adata.obs["n_genes_by_counts"] = n_genes
    adata.obs["total_counts_mt"] = mt_counts
    adata.obs["pct_counts_mt"] = pct_mt
    adata.obs["pct_counts_ribo"] = pct_ribo

    feature_digest = hashlib.sha256(
        "\n".join(
            f"{gene_id}\t{symbol}"
            for gene_id, symbol in zip(var["gene_id"].astype(str), var["gene_symbol"].astype(str))
        ).encode("utf-8")
    ).hexdigest()
    audit = {
        "sample_id": sample_match,
        "sample_label": meta["sample_label"],
        "inner_archive": member.name,
        "cells": adata.n_obs,
        "features": adata.n_vars,
        "nonzero_entries": matrix.nnz,
        "feature_sha256": feature_digest,
    }
    return adata, audit


def q(values: pd.Series, probability: float) -> float:
    return float(values.quantile(probability))


def sample_summary(adata: ad.AnnData) -> pd.DataFrame:
    rows = []
    for sample, obs in adata.obs.groupby("sample_id", observed=True, sort=False):
        rows.append(
            {
                "sample_id": sample,
                "sample_label": obs["sample_label"].iloc[0],
                "histology": obs["histology"].iloc[0],
                "grade_raw": obs["grade_raw"].iloc[0],
                "strict_conventional_central": bool(obs["strict_conventional_central"].iloc[0]),
                "cells_prefilter": len(obs),
                "total_counts_q05": q(obs["total_counts"], 0.05),
                "total_counts_median": q(obs["total_counts"], 0.50),
                "total_counts_q95": q(obs["total_counts"], 0.95),
                "n_genes_q05": q(obs["n_genes_by_counts"], 0.05),
                "n_genes_median": q(obs["n_genes_by_counts"], 0.50),
                "n_genes_q95": q(obs["n_genes_by_counts"], 0.95),
                "pct_mt_q05": q(obs["pct_counts_mt"], 0.05),
                "pct_mt_median": q(obs["pct_counts_mt"], 0.50),
                "pct_mt_q95": q(obs["pct_counts_mt"], 0.95),
                "cells_n_genes_lt_200": int((obs["n_genes_by_counts"] < 200).sum()),
                "cells_pct_mt_gt_20": int((obs["pct_counts_mt"] > 20).sum()),
            }
        )
    return pd.DataFrame(rows)


def plot_prefilter_qc(adata: ad.AnnData, sample_order: list[str]) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    metrics = [
        ("n_genes_by_counts", "Detected genes"),
        ("total_counts", "Total UMI counts"),
        ("pct_counts_mt", "Mitochondrial counts (%)"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(11, 11), constrained_layout=True)
    for axis, (metric, label) in zip(axes, metrics):
        values = [
            adata.obs.loc[adata.obs["sample_id"] == sample, metric].to_numpy()
            for sample in sample_order
        ]
        violin = axis.violinplot(values, showmedians=True, showextrema=False)
        for body in violin["bodies"]:
            body.set_facecolor("#4C78A8")
            body.set_edgecolor("#2F4B7C")
            body.set_alpha(0.75)
        violin["cmedians"].set_color("#D62728")
        axis.set_ylabel(label)
        axis.set_xticks(range(1, len(sample_order) + 1), sample_order, rotation=45, ha="right")
        axis.grid(axis="y", color="#DDDDDD", linewidth=0.6)
        axis.spines[["top", "right"]].set_visible(False)
    axes[0].set_title("GSE184118 pre-filter single-cell QC by patient/sample")
    fig.savefig(FIGURES / "GSE184118_prefilter_QC_violin.png", dpi=300)
    fig.savefig(FIGURES / "GSE184118_prefilter_QC_violin.pdf")
    plt.close(fig)


def write_gate_checks(
    adata: ad.AnnData,
    audits: list[dict[str, object]],
    sample_meta: dict[str, dict[str, str]],
) -> pd.DataFrame:
    feature_hashes = Counter(str(row["feature_sha256"]) for row in audits)
    checks = [
        ("outer archive byte size", ARCHIVE.stat().st_size, 542883840),
        ("sample archives loaded", len(audits), 11),
        ("metadata samples represented", adata.obs["sample_id"].nunique(), 11),
        ("unique cell identifiers", adata.obs_names.is_unique, True),
        ("single shared feature definition", len(feature_hashes), 1),
        ("strict conventional-central samples", int(adata.obs.loc[:, ["sample_id", "strict_conventional_central"]].drop_duplicates()["strict_conventional_central"].sum()), 6),
        ("negative counts detected", bool(adata.X.nnz and (adata.X.data < 0).any()), False),
        ("all expected sample IDs", set(adata.obs["sample_id"].unique()) == set(sample_meta), True),
    ]
    frame = pd.DataFrame(checks, columns=["check", "observed", "expected"])
    frame["status"] = np.where(
        frame["observed"].astype(str) == frame["expected"].astype(str), "PASS", "FAIL"
    )
    return frame


def main() -> None:
    if not ARCHIVE.exists():
        raise FileNotFoundError(ARCHIVE)
    if ARCHIVE.stat().st_size != 542883840:
        raise RuntimeError(
            f"Incomplete archive: {ARCHIVE.stat().st_size} bytes; expected 542883840"
        )
    OUTDIR.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    sample_meta = load_sample_metadata()

    adatas: list[ad.AnnData] = []
    audits: list[dict[str, object]] = []
    with tarfile.open(ARCHIVE, "r:") as outer:
        members = [
            member
            for member in outer.getmembers()
            if member.isfile() and member.name.endswith(".tar.gz")
        ]
        for member in sorted(members, key=lambda item: item.name):
            print(f"Loading {member.name}", flush=True)
            sample, audit = load_sample(outer, member, sample_meta)
            adatas.append(sample)
            audits.append(audit)

    if len(adatas) != 11:
        raise RuntimeError(f"Expected 11 sample matrices, found {len(adatas)}")
    combined = ad.concat(
        adatas,
        axis=0,
        join="inner",
        merge="same",
        index_unique=None,
    )
    combined.X = combined.X.tocsr().astype(np.int32)
    combined.obs["sample_id"] = pd.Categorical(
        combined.obs["sample_id"], categories=[row["sample_id"] for row in audits], ordered=True
    )
    combined.strings_to_categoricals()
    combined.uns["dataset"] = "GSE184118"
    combined.uns["matrix_state"] = "raw filtered-cell 10x matrices; no additional cell filtering"
    combined.uns["archive_sha256"] = sha256(ARCHIVE)
    combined.uns["processing_history"] = [
        "Loaded each GEO-supplied filtered_feature_bc_matrix",
        "Prefixed cell barcodes with GSM accession",
        "Attached patient/sample metadata from the frozen Gate-0 sample map",
        "Calculated descriptive total-count, detected-gene, mitochondrial and ribosomal QC metrics",
        "No cells or genes removed",
    ]
    combined.uns["versions"] = {
        "python": sys.version,
        "anndata": importlib.metadata.version("anndata"),
        "numpy": importlib.metadata.version("numpy"),
        "pandas": importlib.metadata.version("pandas"),
        "scipy": importlib.metadata.version("scipy"),
    }

    pd.DataFrame(audits).to_csv(
        RESULTS / "gse184118_matrix_audit.tsv", sep="\t", index=False
    )
    summary = sample_summary(combined)
    summary.to_csv(RESULTS / "gse184118_pre_qc_sample_summary.tsv", sep="\t", index=False)
    checks = write_gate_checks(combined, audits, sample_meta)
    checks.to_csv(RESULTS / "gse184118_pre_qc_gate.tsv", sep="\t", index=False)
    if (checks["status"] == "FAIL").any():
        raise RuntimeError(f"Gate checks failed:\n{checks.loc[checks['status'] == 'FAIL']}")

    plot_prefilter_qc(combined, [row["sample_id"] for row in audits])
    combined.write_h5ad(OUT_H5AD, compression="gzip", compression_opts=4)
    print(
        f"Wrote {OUT_H5AD}: {combined.n_obs} cells x {combined.n_vars} features; "
        f"{combined.X.nnz} non-zero counts",
        flush=True,
    )


if __name__ == "__main__":
    main()
