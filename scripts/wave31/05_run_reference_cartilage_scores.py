#!/usr/bin/env python3
from __future__ import annotations

import gzip
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from numba import njit
from scipy.io import mmread
from scipy.sparse import coo_matrix, csc_matrix, csr_matrix
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "results" / "wave31_reference_cartilage"
SEED = 31255460
N_NULL = 1000
NULL_BATCH = 25
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
CARTILAGE = ["COL2A1", "ACAN", "SOX9", "COMP", "MATN3", "COL9A1", "COL9A2"]


@njit(cache=False)
def rank_delta_from_csc(indptr: np.ndarray, data: np.ndarray, n_genes: int) -> tuple[np.ndarray, np.ndarray]:
    delta = np.empty(data.shape[0], dtype=np.float64)
    base = np.empty(indptr.shape[0] - 1, dtype=np.float64)
    for column in range(indptr.shape[0] - 1):
        start = indptr[column]
        end = indptr[column + 1]
        nnz = end - start
        zero_count = n_genes - nnz
        zero_centered_rank = -nnz / (2.0 * n_genes)
        base[column] = zero_centered_rank
        if nnz == 0:
            continue
        values = data[start:end]
        order = np.argsort(values)
        position = 0
        while position < nnz:
            run_end = position + 1
            value = values[order[position]]
            while run_end < nnz and values[order[run_end]] == value:
                run_end += 1
            average_nonzero_rank = ((position + 1) + run_end) / 2.0
            full_rank = zero_count + average_nonzero_rank
            centered = (full_rank - 0.5) / n_genes - 0.5
            for k in range(position, run_end):
                delta[start + order[k]] = centered - zero_centered_rank
            position = run_end
    return delta, base


@njit(cache=False)
def corrected_target_ranks_from_csc(
    indptr: np.ndarray,
    indices: np.ndarray,
    data: np.ndarray,
    target_mask: np.ndarray,
    corrected_values: np.ndarray,
    n_genes: int,
) -> np.ndarray:
    n_targets, n_cells = corrected_values.shape
    output = np.empty((n_targets, n_cells), dtype=np.float64)
    for column in range(n_cells):
        start = indptr[column]
        end = indptr[column + 1]
        background_count = 0
        for position in range(start, end):
            if not target_mask[indices[position]]:
                background_count += 1
        corrected_positive_count = 0
        for target_index in range(n_targets):
            if corrected_values[target_index, column] > 0:
                corrected_positive_count += 1
        nonzero_count = background_count + corrected_positive_count
        values = np.empty(nonzero_count, dtype=np.float64)
        cursor = 0
        for position in range(start, end):
            if not target_mask[indices[position]]:
                values[cursor] = data[position]
                cursor += 1
        for target_index in range(n_targets):
            value = corrected_values[target_index, column]
            if value > 0:
                values[cursor] = value
                cursor += 1
        values.sort()
        zero_count = n_genes - nonzero_count
        zero_centered = -nonzero_count / (2.0 * n_genes)
        for target_index in range(n_targets):
            value = corrected_values[target_index, column]
            if value == 0:
                output[target_index, column] = zero_centered
            else:
                left = np.searchsorted(values, value, side="left")
                right = np.searchsorted(values, value, side="right")
                average_nonzero_rank = ((left + 1) + right) / 2.0
                full_rank = zero_count + average_nonzero_rank
                output[target_index, column] = (full_rank - 0.5) / n_genes - 0.5
    return output


def load_gene_sets() -> tuple[dict[str, list[str]], pd.DataFrame]:
    p7 = pd.read_csv(ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv", sep="\t")
    p7_genes = p7.loc[(p7.program.eq("P7")) & (p7["rank"] <= 30), "gene"].tolist()
    weights = pd.read_csv(ROOT / "results" / "gate20" / "gate20_frozen_rank_score_weights.tsv", sep="\t")
    model30 = weights.gene_symbol.tolist()
    hallmark: dict[str, list[str]] = {}
    with (ROOT / "config" / "msigdb_hallmark_v2026.1.Hs.symbols.gmt").open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            hallmark[fields[0]] = fields[2:]
    sets = {
        "core12_score": CORE12,
        "p7_top30_score": p7_genes,
        "overlapfree_e2f_score": [gene for gene in hallmark["HALLMARK_E2F_TARGETS"] if gene not in model30],
        "overlapfree_g2m_score": [gene for gene in hallmark["HALLMARK_G2M_CHECKPOINT"] if gene not in model30],
        "cartilage_context_score": CARTILAGE,
    }
    if any(set(sets[name]) & set(model30) for name in ("overlapfree_e2f_score", "overlapfree_g2m_score")):
        raise RuntimeError("Overlap-free Hallmark construction failed")
    return sets, weights


def feature_path(accession: str, sample_accession: str) -> Path:
    directory = RAW / accession / ("features_barcodes" if accession == "GSE255460" else "matrices")
    paths = list(directory.glob(f"{sample_accession}_*features.tsv.gz"))
    if len(paths) != 1:
        raise RuntimeError(f"Expected one feature file for {sample_accession}, found {len(paths)}")
    return paths[0]


def barcode_path(accession: str, sample_accession: str) -> Path:
    directory = RAW / accession / ("features_barcodes" if accession == "GSE255460" else "matrices")
    paths = list(directory.glob(f"{sample_accession}_*barcodes.tsv.gz"))
    if len(paths) != 1:
        raise RuntimeError(f"Expected one barcode file for {sample_accession}, found {len(paths)}")
    return paths[0]


def matrix_path(accession: str, sample_accession: str) -> Path:
    directory = RAW / accession / "matrices"
    paths = list(directory.glob(f"{sample_accession}_*matrix.mtx.gz"))
    if len(paths) != 1:
        raise RuntimeError(f"Expected one matrix file for {sample_accession}, found {len(paths)}")
    return paths[0]


def read_features(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=None, compression="gzip", names=["ensembl_id", "gene_symbol", "feature_type"])


def common_universe(accession: str, samples: pd.DataFrame) -> list[str]:
    shared: set[str] | None = None
    rows = []
    for sample_accession in samples.sample_accession:
        features = read_features(feature_path(accession, sample_accession))
        symbols = set(features.loc[features.feature_type.eq("Gene Expression"), "gene_symbol"].dropna())
        shared = symbols if shared is None else shared & symbols
        rows.append({"accession": accession, "sample_accession": sample_accession, "unique_gene_symbols": len(symbols)})
    if shared is None:
        raise RuntimeError(f"No samples for {accession}")
    universe = sorted(shared)
    pd.DataFrame(rows).assign(common_universe_size=len(universe)).to_csv(
        OUT / f"wave31_{accession.lower()}_rank_universe_audit.tsv", sep="\t", index=False
    )
    return universe


def read_barcodes(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle]


def collapse_to_common(matrix: coo_matrix, features: pd.DataFrame, universe: list[str]) -> csc_matrix:
    lookup = {gene: index for index, gene in enumerate(universe)}
    mapped = np.array([lookup.get(gene, -1) for gene in features.gene_symbol], dtype=np.int64)
    matrix = matrix.tocoo()
    new_rows = mapped[matrix.row]
    keep = new_rows >= 0
    collapsed = coo_matrix(
        (matrix.data[keep], (new_rows[keep], matrix.col[keep])),
        shape=(len(universe), matrix.shape[1]),
    ).tocsc()
    collapsed.sum_duplicates()
    collapsed.eliminate_zeros()
    return collapsed


def load_matrix(
    accession: str,
    sample: pd.Series,
    universe: list[str],
    author_metadata: pd.DataFrame | None,
) -> tuple[csc_matrix, pd.DataFrame]:
    sample_accession = sample.sample_accession
    features = read_features(feature_path(accession, sample_accession))
    barcodes = read_barcodes(barcode_path(accession, sample_accession))
    with gzip.open(matrix_path(accession, sample_accession), "rb") as handle:
        raw_matrix = mmread(handle).tocoo()
    matrix = collapse_to_common(raw_matrix, features, universe)
    if matrix.shape[1] != len(barcodes):
        raise RuntimeError(f"Barcode/matrix column mismatch for {sample_accession}")

    if accession == "GSE255460":
        assert author_metadata is not None
        cells = author_metadata.loc[author_metadata.new_ID.eq(sample.source_sample_id)].copy()
        cells["raw_barcode"] = cells.X.str.split(".", n=1).str[1]
        barcode_lookup = {barcode: index for index, barcode in enumerate(barcodes)}
        columns = np.array([barcode_lookup.get(barcode, -1) for barcode in cells.raw_barcode], dtype=np.int64)
        if np.any(columns < 0) or len(set(columns.tolist())) != len(columns):
            raise RuntimeError(f"Metadata-to-raw barcode mapping failed for {sample_accession}")
        matrix = matrix[:, columns]
        cells = cells.reset_index(names="metadata_global_index")
        cells["sample_accession"] = sample_accession
        cells["source_sample_id"] = sample.source_sample_id
        cells["donor_id"] = sample.donor_id
        cells["condition"] = sample.condition
        cells["cartilage_region"] = sample.cartilage_region
        cells = cells.rename(columns={"X": "cell_id"})
        return matrix, cells

    cells = pd.DataFrame(
        {
            "cell_id": [f"{sample_accession}:{barcode}" for barcode in barcodes],
            "sample_accession": sample_accession,
            "source_class": sample.source_class,
            "protocol_arm": sample.protocol_arm,
            "state_or_week": sample.state_or_week,
            "replicate_label": sample.replicate_label,
        }
    )
    return matrix, cells


def matched_sets(
    universe: list[str],
    sums: np.ndarray,
    detections: np.ndarray,
    n_cells: int,
    target_sets: dict[str, list[str]],
    excluded: set[str],
) -> tuple[dict[str, list[list[str]]], pd.DataFrame]:
    stats = pd.DataFrame(
        {
            "gene": universe,
            "mean_count": sums / n_cells,
            "detection_fraction": detections / n_cells,
        }
    )
    for source, destination in [("mean_count", "mean_bin"), ("detection_fraction", "detection_bin")]:
        percentile = stats[source].rank(method="average", pct=True).to_numpy()
        stats[destination] = np.minimum((percentile * 10).astype(int), 9)
    by_bin: dict[tuple[int, int], list[str]] = {}
    for key, group in stats.loc[~stats.gene.isin(excluded)].groupby(["mean_bin", "detection_bin"]):
        by_bin[(int(key[0]), int(key[1]))] = sorted(group.gene.tolist())
    stat_lookup = stats.set_index("gene")
    rng = np.random.default_rng(SEED)
    all_sets: dict[str, list[list[str]]] = {}
    membership_rows = []
    for target_name, target_genes in target_sets.items():
        generated = []
        for null_id in range(1, N_NULL + 1):
            chosen: list[str] = []
            for target_gene in target_genes:
                row = stat_lookup.loc[target_gene]
                candidates = [gene for gene in by_bin[(int(row.mean_bin), int(row.detection_bin))] if gene not in chosen]
                if not candidates:
                    raise RuntimeError(f"No matched-null candidate for {target_name}:{target_gene}")
                chosen.append(str(rng.choice(candidates)))
            generated.append(chosen)
            for target_gene, matched_gene in zip(target_genes, chosen):
                membership_rows.append(
                    {
                        "target_set": target_name,
                        "null_id": null_id,
                        "target_gene": target_gene,
                        "matched_gene": matched_gene,
                        "mean_bin": int(stat_lookup.loc[target_gene, "mean_bin"]),
                        "detection_bin": int(stat_lookup.loc[target_gene, "detection_bin"]),
                    }
                )
        all_sets[target_name] = generated
    return all_sets, pd.DataFrame(membership_rows)


def verify_gse255460_aggregate(
    universe: list[str],
    target_genes: list[str],
    sparse_target_counts: dict[str, np.ndarray],
    author_metadata: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    normalized_cells = author_metadata.X.str.replace("-", ".", regex=False).tolist()
    normalized_cells = ["X" + cell if cell[0].isdigit() else cell for cell in normalized_cells]
    path = RAW / "GSE255460" / "GSE255460_sc_counts.txt.tar.gz"
    results = []
    found: set[str] = set()
    aggregate_counts: dict[str, np.ndarray] = {}
    with tarfile.open(path, "r:gz") as archive:
        member = archive.extractfile("sc_counts.txt")
        if member is None:
            raise RuntimeError("Missing sc_counts.txt")
        header = member.readline().decode("utf-8").rstrip("\n").split("\t")
        if header != normalized_cells:
            raise RuntimeError("Aggregate count columns no longer match metadata order")
        target_lookup = set(target_genes)
        for line in member:
            tab = line.find(b"\t")
            if tab < 0:
                continue
            gene = line[:tab].decode("utf-8")
            if gene not in target_lookup:
                continue
            observed = np.fromstring(line[tab + 1 :], sep="\t", dtype=np.int64)
            expected = sparse_target_counts[gene]
            exact = observed.shape == expected.shape and np.array_equal(observed, expected)
            if observed.shape == expected.shape:
                difference = observed - expected
                different = difference != 0
                affected_samples = ";".join(sorted(author_metadata.loc[different, "new_ID"].unique()))
                n_different = int(different.sum())
                minimum_difference = int(difference.min())
                maximum_difference = int(difference.max())
                sum_aggregate = int(observed.sum())
                sum_sparse = int(expected.sum())
            else:
                affected_samples = "SHAPE_MISMATCH"
                n_different = -1
                minimum_difference = np.nan
                maximum_difference = np.nan
                sum_aggregate = int(observed.sum())
                sum_sparse = int(expected.sum())
            results.append(
                {
                    "gene": gene,
                    "n_cells": len(observed),
                    "n_different_cells": n_different,
                    "minimum_aggregate_minus_sparse": minimum_difference,
                    "maximum_aggregate_minus_sparse": maximum_difference,
                    "sum_aggregate": sum_aggregate,
                    "sum_sparse": sum_sparse,
                    "affected_source_samples": affected_samples,
                    "exact_count_identity": exact,
                }
            )
            found.add(gene)
            aggregate_counts[gene] = observed.astype(np.int32)
    missing = sorted(set(target_genes) - found)
    if missing:
        raise RuntimeError(f"Frozen genes missing from aggregate count verification: {missing}")
    audit = pd.DataFrame(results).sort_values("gene")
    audit.to_csv(OUT / "wave31_gse255460_sparse_aggregate_count_identity_debug.tsv", sep="\t", index=False)
    return audit, aggregate_counts


def compute_scores(
    matrix: csc_matrix,
    universe: list[str],
    gene_sets: dict[str, list[str]],
    weights: pd.DataFrame,
) -> tuple[pd.DataFrame, csc_matrix, np.ndarray]:
    delta_data, base = rank_delta_from_csc(matrix.indptr.astype(np.int64), matrix.data.astype(np.float64), len(universe))
    delta = csc_matrix((delta_data, matrix.indices.copy(), matrix.indptr.copy()), shape=matrix.shape)
    lookup = {gene: index for index, gene in enumerate(universe)}
    scores = {}
    for name, genes in gene_sets.items():
        rows = [lookup[gene] for gene in genes]
        scores[name] = np.asarray(delta[rows, :].sum(axis=0)).ravel() / len(rows) + base
    model_rows = [lookup[gene] for gene in weights.gene_symbol]
    model_weights = weights.standardized_logit_weight.to_numpy(dtype=float)
    denominator = np.abs(model_weights).sum()
    scores["model30_rank_score"] = (
        np.asarray(delta[model_rows, :].T.dot(model_weights)).ravel() / denominator
        + base * model_weights.sum() / denominator
    )
    return pd.DataFrame(scores), delta, base


def compute_aggregate_sensitivity_scores(
    matrix: csc_matrix,
    universe: list[str],
    target_gene_union: list[str],
    corrected_values: np.ndarray,
    gene_sets: dict[str, list[str]],
    weights: pd.DataFrame,
) -> pd.DataFrame:
    lookup = {gene: index for index, gene in enumerate(universe)}
    target_lookup = {gene: index for index, gene in enumerate(target_gene_union)}
    target_rows = np.array([lookup[gene] for gene in target_gene_union], dtype=np.int64)
    target_mask = np.zeros(len(universe), dtype=np.bool_)
    target_mask[target_rows] = True
    ranks = corrected_target_ranks_from_csc(
        matrix.indptr.astype(np.int64),
        matrix.indices.astype(np.int64),
        matrix.data.astype(np.float64),
        target_mask,
        corrected_values.astype(np.float64),
        len(universe),
    )
    output = {}
    for name, genes in gene_sets.items():
        output[f"{name}_aggregate_sensitivity"] = ranks[[target_lookup[gene] for gene in genes], :].mean(axis=0)
    model_weights = weights.standardized_logit_weight.to_numpy(dtype=float)
    denominator = np.abs(model_weights).sum()
    output["model30_rank_score_aggregate_sensitivity"] = (
        model_weights @ ranks[[target_lookup[gene] for gene in weights.gene_symbol], :]
    ) / denominator
    return pd.DataFrame(output)


def null_summaries(
    accession: str,
    sample_accession: str,
    cells: pd.DataFrame,
    delta: csc_matrix,
    base: np.ndarray,
    universe: list[str],
    generated_sets: dict[str, list[list[str]]],
) -> pd.DataFrame:
    lookup = {gene: index for index, gene in enumerate(universe)}
    rows_out = []
    for target_name, sets in generated_sets.items():
        set_size = len(sets[0])
        for start in range(0, len(sets), NULL_BATCH):
            batch = sets[start : start + NULL_BATCH]
            row_indices = np.repeat(np.arange(len(batch)), set_size)
            column_indices = np.array([lookup[gene] for genes in batch for gene in genes], dtype=int)
            incidence = csr_matrix(
                (np.full(len(column_indices), 1.0 / set_size), (row_indices, column_indices)),
                shape=(len(batch), len(universe)),
            )
            score_block = incidence.dot(delta).toarray()
            score_block += base[None, :]
            sample_medians = np.median(score_block, axis=1)
            if accession == "GSE255460":
                for celltype in sorted(cells.celltype.unique()):
                    mask = cells.celltype.eq(celltype).to_numpy()
                    medians = np.median(score_block[:, mask], axis=1)
                    for local_index, (median, sample_median) in enumerate(zip(medians, sample_medians)):
                        rows_out.append(
                            {
                                "accession": accession,
                                "sample_accession": sample_accession,
                                "celltype_or_state": celltype,
                                "target_set": target_name,
                                "null_id": start + local_index + 1,
                                "null_median_score": median,
                                "null_within_sample_delta": median - sample_median,
                            }
                        )
            else:
                for local_index, median in enumerate(sample_medians):
                    rows_out.append(
                        {
                            "accession": accession,
                            "sample_accession": sample_accession,
                            "celltype_or_state": "sample_all_cells",
                            "target_set": target_name,
                            "null_id": start + local_index + 1,
                            "null_median_score": median,
                            "null_within_sample_delta": np.nan,
                        }
                    )
    return pd.DataFrame(rows_out)


def run_accession(
    accession: str,
    samples: pd.DataFrame,
    universe: list[str],
    gene_sets: dict[str, list[str]],
    weights: pd.DataFrame,
    author_metadata: pd.DataFrame | None,
) -> None:
    accession_evaluable = True
    failure_reason = ""
    universe_set = set(universe)
    effective_gene_sets = {name: [gene for gene in genes if gene in universe_set] for name, genes in gene_sets.items()}
    coverage_rows = []
    for name, requested_genes in gene_sets.items():
        observed = effective_gene_sets[name]
        minimum = len(requested_genes) if name in {"core12_score", "p7_top30_score", "cartilage_context_score"} else int(np.ceil(0.8 * len(requested_genes)))
        coverage_rows.append(
            {
                "accession": accession,
                "gene_set": name,
                "requested": len(requested_genes),
                "common_universe_observed": len(observed),
                "minimum_required": minimum,
                "missing_from_common_universe": ";".join(gene for gene in requested_genes if gene not in universe_set),
                "coverage_pass": len(observed) >= minimum,
            }
        )
    effective_coverage = pd.DataFrame(coverage_rows)
    effective_coverage.to_csv(OUT / f"wave31_{accession.lower()}_effective_score_coverage.tsv", sep="\t", index=False)
    if not effective_coverage.coverage_pass.all() or not set(weights.gene_symbol) <= universe_set:
        raise RuntimeError(f"Frozen target coverage failed in the {accession} common rank universe")
    target_gene_union = sorted(set().union(*effective_gene_sets.values(), set(weights.gene_symbol)))
    sums = np.zeros(len(universe), dtype=np.float64)
    detections = np.zeros(len(universe), dtype=np.int64)
    n_cells = 0
    sparse_target_counts = (
        {gene: np.zeros(len(author_metadata), dtype=np.int32) for gene in target_gene_union}
        if accession == "GSE255460" and author_metadata is not None
        else None
    )
    lookup = {gene: index for index, gene in enumerate(universe)}

    for _, sample in samples.iterrows():
        matrix, cells = load_matrix(accession, sample, universe, author_metadata)
        sums += np.asarray(matrix.sum(axis=1)).ravel()
        detections += matrix.getnnz(axis=1)
        n_cells += matrix.shape[1]
        if sparse_target_counts is not None:
            positions = cells.metadata_global_index.to_numpy(dtype=int)
            selected = matrix[[lookup[gene] for gene in target_gene_union], :].toarray().astype(np.int32)
            for gene_index, gene in enumerate(target_gene_union):
                sparse_target_counts[gene][positions] = selected[gene_index]

    aggregate_counts: dict[str, np.ndarray] | None = None
    if accession == "GSE255460":
        assert author_metadata is not None and sparse_target_counts is not None
        aggregate_audit, aggregate_counts = verify_gse255460_aggregate(universe, target_gene_union, sparse_target_counts, author_metadata)
        aggregate_audit.to_csv(OUT / "wave31_gse255460_sparse_aggregate_count_identity.tsv", sep="\t", index=False)
        sparse_target_counts = None

    excluded = set(target_gene_union)
    target_sets = {"Core12": effective_gene_sets["core12_score"], "P7_top30": effective_gene_sets["p7_top30_score"]}
    generated_sets, membership = matched_sets(universe, sums, detections, n_cells, target_sets, excluded)
    membership.insert(0, "accession", accession)
    membership.to_csv(OUT / f"wave31_{accession.lower()}_matched_null_membership.tsv.gz", sep="\t", index=False, compression="gzip")
    gene_stats = pd.DataFrame(
        {"accession": accession, "gene": universe, "sum_counts": sums, "detected_cells": detections, "n_cells": n_cells}
    )
    gene_stats.to_csv(OUT / f"wave31_{accession.lower()}_gene_detection_stats.tsv.gz", sep="\t", index=False, compression="gzip")

    score_frames = []
    null_frames = []
    for _, sample in samples.iterrows():
        matrix, cells = load_matrix(accession, sample, universe, author_metadata)
        scores, delta, base = compute_scores(matrix, universe, effective_gene_sets, weights)
        if accession == "GSE255460":
            assert aggregate_counts is not None
            positions = cells.metadata_global_index.to_numpy(dtype=int)
            corrected_values = np.vstack([aggregate_counts[gene][positions] for gene in target_gene_union])
            sensitivity_scores = compute_aggregate_sensitivity_scores(
                matrix, universe, target_gene_union, corrected_values, effective_gene_sets, weights
            )
            scores = pd.concat([scores, sensitivity_scores], axis=1)
        combined = pd.concat([cells.reset_index(drop=True), scores], axis=1)
        score_frames.append(combined)
        null_frames.append(null_summaries(accession, sample.sample_accession, cells, delta, base, universe, generated_sets))
        print(f"SCORED {accession} {sample.sample_accession} cells={matrix.shape[1]}", flush=True)
    cell_scores = pd.concat(score_frames, ignore_index=True)
    null_summary = pd.concat(null_frames, ignore_index=True)
    if accession == "GSE255460":
        sensitivity_rows = []
        main_scores = list(effective_gene_sets) + ["model30_rank_score"]
        grouped = cell_scores.groupby(["sample_accession", "celltype"], observed=True)
        for score in main_scores:
            sensitivity = f"{score}_aggregate_sensitivity"
            cell_difference = (cell_scores[score] - cell_scores[sensitivity]).abs()
            group_medians = grouped[[score, sensitivity]].median()
            maximum_group_difference = float((group_medians[score] - group_medians[sensitivity]).abs().max())
            rho = float(spearmanr(cell_scores[score], cell_scores[sensitivity]).statistic)
            maximum_cell_difference = float(cell_difference.max())
            sensitivity_rows.append(
                {
                    "score": score,
                    "spearman_rho": rho,
                    "maximum_absolute_cell_difference": maximum_cell_difference,
                    "maximum_absolute_sample_celltype_median_difference": maximum_group_difference,
                    "rho_gate_ge_0.999": rho >= 0.999,
                    "cell_difference_gate_le_0.01": maximum_cell_difference <= 0.01,
                    "group_median_gate_le_0.005": maximum_group_difference <= 0.005,
                }
            )
        sensitivity_gate = pd.DataFrame(sensitivity_rows)
        sensitivity_gate["all_gates_pass"] = sensitivity_gate[
            ["rho_gate_ge_0.999", "cell_difference_gate_le_0.01", "group_median_gate_le_0.005"]
        ].all(axis=1)
        sensitivity_gate.to_csv(OUT / "wave31_gse255460_count_version_sensitivity_gate.tsv", sep="\t", index=False)
        if not sensitivity_gate.all_gates_pass.all():
            accession_evaluable = False
            failure_reason = "Pre-frozen count-version robustness gate failed; adult mapping is technically unresolved"
    cell_scores.to_csv(OUT / f"wave31_{accession.lower()}_cell_scores.tsv.gz", sep="\t", index=False, compression="gzip")
    null_summary.to_csv(OUT / f"wave31_{accession.lower()}_matched_null_summaries.tsv.gz", sep="\t", index=False, compression="gzip")
    status = {
        "accession": accession,
        "status": "FROZEN_SCORES_COMPLETE" if accession_evaluable else "TECHNICALLY_UNRESOLVED_COUNT_VERSION",
        "evaluable": accession_evaluable,
        "failure_reason": failure_reason,
        "n_samples": int(len(samples)),
        "n_cells": int(len(cell_scores)),
        "rank_universe_size": int(len(universe)),
        "n_null_sets_per_target": N_NULL,
        "score_columns": list(effective_gene_sets) + ["model30_rank_score"],
    }
    (OUT / f"wave31_{accession.lower()}_score_status.json").write_text(json.dumps(status, indent=2) + "\n")
    if not accession_evaluable:
        print(f"{accession} TECHNICALLY_UNRESOLVED_COUNT_VERSION; continuing independent accession", flush=True)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    gate = pd.read_csv(OUT / "wave31_expression_asset_gate.tsv", sep="\t")
    if not gate["pass"].astype(bool).all():
        raise RuntimeError("Expression asset gate is not fully passed")
    gene_sets, weights = load_gene_sets()
    samples255 = pd.read_csv(OUT / "wave31_gse255460_sample_audit.tsv", sep="\t")
    samples267 = pd.read_csv(OUT / "wave31_gse267139_sample_audit.tsv", sep="\t")
    author_metadata = pd.read_csv(RAW / "GSE255460" / "GSE255460_metadata.csv.gz")
    universe255 = common_universe("GSE255460", samples255)
    universe267 = common_universe("GSE267139", samples267)
    run_accession("GSE255460", samples255, universe255, gene_sets, weights, author_metadata)
    run_accession("GSE267139", samples267, universe267, gene_sets, weights, None)
    print("WAVE31_REFERENCE_CARTILAGE_FROZEN_SCORES_COMPLETE")


if __name__ == "__main__":
    main()
