#!/usr/bin/env python3
from __future__ import annotations

import gzip
import tarfile
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "results" / "wave31_reference_cartilage"
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
CARTILAGE = ["COL2A1", "ACAN", "SOX9", "COMP", "MATN3", "COL9A1", "COL9A2"]


def load_sets() -> dict[str, list[str]]:
    p7 = pd.read_csv(ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv", sep="\t")
    p7_genes = p7.loc[(p7.program == "P7") & (p7["rank"] <= 30), "gene"].tolist()
    weights = pd.read_csv(ROOT / "results" / "gate20" / "gate20_frozen_rank_score_weights.tsv", sep="\t")
    model30 = weights.gene_symbol.tolist()
    hallmark = {}
    with (ROOT / "config" / "msigdb_hallmark_v2026.1.Hs.symbols.gmt").open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            hallmark[fields[0]] = fields[2:]
    e2f = [gene for gene in hallmark["HALLMARK_E2F_TARGETS"] if gene not in model30]
    g2m = [gene for gene in hallmark["HALLMARK_G2M_CHECKPOINT"] if gene not in model30]
    if len(p7_genes) != 30 or len(model30) != 30 or set(e2f) & set(model30) or set(g2m) & set(model30):
        raise RuntimeError("Frozen gene-set construction failed")
    return {
        "Core12": CORE12,
        "P7_top30": p7_genes,
        "model30": model30,
        "overlapfree_E2F": e2f,
        "overlapfree_G2M": g2m,
        "cartilage_context": CARTILAGE,
    }


def count_gzip_lines(path: Path) -> int:
    count = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for count, _ in enumerate(handle, start=1):
            pass
    return count


def read_features(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=None, compression="gzip", names=["ensembl_id", "gene_symbol", "feature_type"])


def read_mtx_dimensions(path: Path) -> tuple[int, int, int]:
    with gzip.open(path, "rt", encoding="utf-8", errors="strict") as handle:
        for line in handle:
            if not line.startswith("%"):
                rows, columns, nonzero = (int(value) for value in line.split())
                return rows, columns, nonzero
    raise RuntimeError(f"No Matrix Market dimensions found in {path}")


def expected_files(accession: str) -> pd.DataFrame:
    table = pd.read_csv(RAW / accession / "filelist.txt", sep="\t")
    return table.loc[table["#Archive/File"].eq("File"), ["Name", "Size", "Type"]].rename(
        columns={"Name": "file_name", "Size": "expected_bytes", "Type": "file_type"}
    )


def file_integrity(accession: str, directory: Path, wanted: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for item in wanted.itertuples(index=False):
        path = directory / item.file_name
        observed = path.stat().st_size if path.exists() else -1
        rows.append(
            {
                "accession": accession,
                "file_name": item.file_name,
                "file_type": item.file_type,
                "expected_bytes": int(item.expected_bytes),
                "observed_bytes": int(observed),
                "size_match": observed == int(item.expected_bytes),
            }
        )
    return pd.DataFrame(rows)


def coverage_rows(accession: str, sample_accession: str, symbols: set[str], gene_sets: dict[str, list[str]]) -> list[dict[str, object]]:
    thresholds = {"Core12": 10, "P7_top30": 24, "model30": 27}
    rows = []
    for name, genes in gene_sets.items():
        observed = [gene for gene in genes if gene in symbols]
        minimum = thresholds.get(name, int(0.8 * len(genes) + 0.999999)) if name != "cartilage_context" else len(genes)
        rows.append(
            {
                "accession": accession,
                "sample_accession": sample_accession,
                "gene_set": name,
                "requested": len(genes),
                "observed": len(observed),
                "minimum_required": minimum,
                "missing_genes": ";".join(gene for gene in genes if gene not in symbols),
                "coverage_pass": len(observed) >= minimum,
            }
        )
    return rows


def audit_gse255460(gene_sets: dict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    expected = expected_files("GSE255460")
    wanted_fb = expected.loc[expected.file_name.str.contains(r"_(?:barcodes|features)\.tsv\.gz$")].copy()
    wanted_mtx = expected.loc[expected.file_name.str.endswith("_matrix.mtx.gz")].copy()
    directory = RAW / "GSE255460" / "features_barcodes"
    matrix_directory = RAW / "GSE255460" / "matrices"
    integrity = pd.concat(
        [
            file_integrity("GSE255460", directory, wanted_fb),
            file_integrity("GSE255460", matrix_directory, wanted_mtx),
        ],
        ignore_index=True,
    )
    if len(integrity) != 57 or not integrity.size_match.all():
        missing = integrity.loc[~integrity.size_match, ["file_name", "expected_bytes", "observed_bytes"]]
        raise RuntimeError(f"GSE255460 feature/barcode files incomplete:\n{missing.to_string(index=False)}")

    sample_audit = pd.read_csv(OUT / "wave31_gse255460_sample_audit.tsv", sep="\t")
    author_metadata = pd.read_csv(RAW / "GSE255460" / "GSE255460_metadata.csv.gz")
    aggregate_path = RAW / "GSE255460" / "GSE255460_sc_counts.txt.tar.gz"
    with tarfile.open(aggregate_path, "r:gz") as archive:
        member = archive.extractfile("sc_counts.txt")
        if member is None:
            raise RuntimeError("sc_counts.txt is absent from the GSE255460 aggregate count archive")
        aggregate_cells = member.readline().decode("utf-8").rstrip("\n").split("\t")
    normalized_metadata_cells = author_metadata["X"].str.replace("-", ".", regex=False).tolist()
    normalized_metadata_cells = ["X" + cell if cell[0].isdigit() else cell for cell in normalized_metadata_cells]
    aggregate_header_matches_metadata = (
        len(aggregate_cells) == 135896
        and len(set(aggregate_cells)) == 135896
        and set(aggregate_cells) == set(normalized_metadata_cells)
    )
    matrix_rows = []
    coverage = []
    for sample in sample_audit.itertuples(index=False):
        feature_path = next(directory.glob(f"{sample.sample_accession}_*features.tsv.gz"))
        barcode_path = next(directory.glob(f"{sample.sample_accession}_*barcodes.tsv.gz"))
        features = read_features(feature_path)
        with gzip.open(barcode_path, "rt", encoding="utf-8") as handle:
            raw_barcodes = [line.rstrip("\n") for line in handle]
        metadata_barcodes = author_metadata.loc[
            author_metadata.new_ID.eq(sample.source_sample_id), "X"
        ].str.split(".", n=1).str[1].tolist()
        metadata_barcode_set = set(metadata_barcodes)
        raw_barcode_set = set(raw_barcodes)
        matrix_rows.append(
            {
                "accession": "GSE255460",
                "sample_accession": sample.sample_accession,
                "source_sample_id": sample.source_sample_id,
                "feature_rows": len(features),
                "unique_gene_symbols": features.gene_symbol.nunique(),
                "raw_barcode_rows": len(raw_barcodes),
                "author_annotated_cells": int(sample.author_annotated_cells),
                "metadata_barcodes_found_in_raw": len(metadata_barcode_set & raw_barcode_set),
                "metadata_barcodes_subset_raw": metadata_barcode_set <= raw_barcode_set,
                "aggregate_header_matches_all_metadata": aggregate_header_matches_metadata,
            }
        )
        coverage.extend(coverage_rows("GSE255460", sample.sample_accession, set(features.gene_symbol.dropna()), gene_sets))
    return integrity, pd.DataFrame(matrix_rows), pd.DataFrame(coverage)


def audit_gse267139(gene_sets: dict[str, list[str]]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    expected = expected_files("GSE267139")
    directory = RAW / "GSE267139" / "matrices"
    integrity = file_integrity("GSE267139", directory, expected)
    if len(integrity) != 75 or not integrity.size_match.all():
        missing = integrity.loc[~integrity.size_match, ["file_name", "expected_bytes", "observed_bytes"]]
        raise RuntimeError(f"GSE267139 matrix bundles incomplete:\n{missing.to_string(index=False)}")

    sample_audit = pd.read_csv(OUT / "wave31_gse267139_sample_audit.tsv", sep="\t")
    matrix_rows = []
    coverage = []
    for sample in sample_audit.itertuples(index=False):
        feature_path = next(directory.glob(f"{sample.sample_accession}_*features.tsv.gz"))
        barcode_path = next(directory.glob(f"{sample.sample_accession}_*barcodes.tsv.gz"))
        matrix_path = next(directory.glob(f"{sample.sample_accession}_*matrix.mtx.gz"))
        features = read_features(feature_path)
        n_barcodes = count_gzip_lines(barcode_path)
        mtx_rows, mtx_columns, nonzero = read_mtx_dimensions(matrix_path)
        matrix_rows.append(
            {
                "accession": "GSE267139",
                "sample_accession": sample.sample_accession,
                "source_class": sample.source_class,
                "feature_rows": len(features),
                "unique_gene_symbols": features.gene_symbol.nunique(),
                "barcode_rows": n_barcodes,
                "matrix_rows": mtx_rows,
                "matrix_columns": mtx_columns,
                "matrix_nonzero_entries": nonzero,
                "dimension_match": mtx_rows == len(features) and mtx_columns == n_barcodes,
            }
        )
        coverage.extend(coverage_rows("GSE267139", sample.sample_accession, set(features.gene_symbol.dropna()), gene_sets))
    return integrity, pd.DataFrame(matrix_rows), pd.DataFrame(coverage)


def main() -> None:
    gene_sets = load_sets()
    i255, m255, c255 = audit_gse255460(gene_sets)
    i267, m267, c267 = audit_gse267139(gene_sets)
    integrity = pd.concat([i255, i267], ignore_index=True)
    matrices = pd.concat([m255, m267], ignore_index=True, sort=False)
    coverage = pd.concat([c255, c267], ignore_index=True)
    integrity.to_csv(OUT / "wave31_expression_file_integrity.tsv", sep="\t", index=False)
    matrices.to_csv(OUT / "wave31_matrix_dimension_and_barcode_audit.tsv", sep="\t", index=False)
    coverage.to_csv(OUT / "wave31_frozen_gene_set_coverage.tsv", sep="\t", index=False)

    checks = pd.DataFrame(
        [
            {"check": "all_132_downloaded_files_match_GEO_size", "observed": int(integrity.size_match.sum()), "expected": len(integrity), "pass": bool(integrity.size_match.all())},
            {"check": "all_GSE255460_metadata_barcodes_are_raw_subsets", "observed": int(m255.metadata_barcodes_subset_raw.sum()), "expected": len(m255), "pass": bool(m255.metadata_barcodes_subset_raw.all())},
            {"check": "GSE255460_aggregate_header_matches_author_metadata", "observed": int(m255.aggregate_header_matches_all_metadata.sum()), "expected": len(m255), "pass": bool(m255.aggregate_header_matches_all_metadata.all())},
            {"check": "all_GSE267139_matrix_dimensions_match", "observed": int(m267.dimension_match.sum()), "expected": len(m267), "pass": bool(m267.dimension_match.all())},
            {"check": "all_frozen_gene_set_coverage_gates_pass", "observed": int(coverage.coverage_pass.sum()), "expected": len(coverage), "pass": bool(coverage.coverage_pass.all())},
            {"check": "GSE255460_author_filtered_cells", "observed": int(m255.author_annotated_cells.sum()), "expected": 135896, "pass": int(m255.author_annotated_cells.sum()) == 135896},
            {"check": "GSE267139_total_cells", "observed": int(m267.barcode_rows.sum()), "expected": int(m267.matrix_columns.sum()), "pass": int(m267.barcode_rows.sum()) == int(m267.matrix_columns.sum())},
        ]
    )
    checks.to_csv(OUT / "wave31_expression_asset_gate.tsv", sep="\t", index=False)
    if not checks["pass"].all():
        raise RuntimeError("Wave31 expression asset gate failed")
    print("WAVE31_EXPRESSION_ASSET_GATE_PASS")
    print(checks.to_string(index=False))
    print("\nCoverage minima by accession/gene set")
    print(coverage.groupby(["accession", "gene_set"])["observed"].min().to_string())


if __name__ == "__main__":
    main()
