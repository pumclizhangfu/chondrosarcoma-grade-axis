#!/usr/bin/env python3
from __future__ import annotations

import csv
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "GSE104782"
OUT = ROOT / "results" / "wave32_gse104782"

FILES = {
    "counts": RAW / "GSE104782_allcells_UMI_count.txt.gz",
    "barcodes": RAW / "GSE104782_all_processed_data_barcode.txt.gz",
    "clusters": RAW / "GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx",
}
EXPECTED_SHA256 = {
    "counts": "544d03f5165cb1c50a413a120110494c2076dd775ae237c916827118023b014f",
    "barcodes": "bcbb698a10df6efbee8eb5256699b775a9706e9204769e2a620676d6a1468f73",
    "clusters": "2e0b31c40637e1dab36553a1f3bb9abc93d97acf416e49e379a9be623483098c",
}
EXPECTED_STATES = {"EC", "RegC", "ProC", "preHTC", "FC", "HTC", "HomC"}
CORE12 = ["ASPM", "CCNA2", "CDCA8", "CENPE", "CENPF", "CKAP2L", "DEPDC1", "KIF20A", "NUSAP1", "PLK1", "SGO1", "TOP2A"]
CARTILAGE = ["COL2A1", "ACAN", "SOX9", "COMP", "MATN3", "COL9A1", "COL9A2"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def frozen_sets() -> dict[str, list[str]]:
    p7_table = pd.read_csv(ROOT / "results" / "gate3" / "gse184118_cnmf_program_top_genes.tsv", sep="\t")
    p7 = p7_table.loc[(p7_table.program == "P7") & (p7_table["rank"] <= 30), "gene"].tolist()
    weights = pd.read_csv(ROOT / "results" / "gate20" / "gate20_frozen_rank_score_weights.tsv", sep="\t")
    model30 = weights.gene_symbol.tolist()
    hallmark: dict[str, list[str]] = {}
    with (ROOT / "config" / "msigdb_hallmark_v2026.1.Hs.symbols.gmt").open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            hallmark[fields[0]] = fields[2:]
    return {
        "core12_score": CORE12,
        "p7_top30_score": p7,
        "model30_rank_score": model30,
        "overlapfree_e2f_score": [gene for gene in hallmark["HALLMARK_E2F_TARGETS"] if gene not in model30],
        "overlapfree_g2m_score": [gene for gene in hallmark["HALLMARK_G2M_CHECKPOINT"] if gene not in model30],
        "cartilage_context_score": CARTILAGE,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    manifest_rows = []
    for role, path in FILES.items():
        observed_sha = sha256(path)
        manifest_rows.append(
            {
                "accession": "GSE104782",
                "asset_role": role,
                "local_path": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": observed_sha,
                "expected_sha256": EXPECTED_SHA256[role],
                "sha256_pass": observed_sha == EXPECTED_SHA256[role],
            }
        )
    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(OUT / "wave32_asset_manifest.tsv", sep="\t", index=False)

    workbook = pd.read_excel(FILES["clusters"], sheet_name="Sheet1")
    barcode = pd.read_csv(FILES["barcodes"], sep="\t")
    with gzip.open(FILES["counts"], "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        genes = [row[0] for row in reader]
    matrix_cells = header[1:]
    if not workbook.Cell.is_unique or not barcode.cell.is_unique:
        raise RuntimeError("Workbook or barcode cell identifiers are not unique")

    barcode_by_cell = barcode.set_index("cell", verify_integrity=True)
    joined = pd.DataFrame(
        {
            "position": range(len(matrix_cells)),
            "matrix_cell": matrix_cells,
            "workbook_cell": workbook.Cell.tolist(),
            "author_cluster": workbook.Cluster.tolist(),
        }
    )
    joined["matrix_workbook_exact_order"] = joined.matrix_cell.eq(joined.workbook_cell)
    joined["processed_file"] = joined.matrix_cell.map(barcode_by_cell.processed_file)
    joined["barcode"] = joined.matrix_cell.map(barcode_by_cell.barcode)
    joined["author_filtered"] = joined.author_cluster.notna()
    joined["patient"] = joined.matrix_cell.str.extract(r"^(OA\d+)_", expand=False)
    joined["stage"] = joined.matrix_cell.str.extract(r"_(S\d+)\.", expand=False)
    joined.to_csv(OUT / "wave32_cell_join_audit.tsv.gz", sep="\t", index=False, compression="gzip")

    filtered = joined.loc[joined.author_filtered].copy()
    patient_state_counts = (
        filtered.groupby(["patient", "author_cluster"], as_index=False, observed=True)
        .size()
        .rename(columns={"size": "n_author_filtered_cells"})
    )
    patient_state_counts["state_evaluable_ge10"] = patient_state_counts.n_author_filtered_cells >= 10
    patient_state_counts.to_csv(OUT / "wave32_patient_state_cell_counts.tsv", sep="\t", index=False)

    evaluable_rows = []
    for patient, frame in patient_state_counts.groupby("patient", sort=True):
        proc_cells = int(frame.loc[frame.author_cluster.eq("ProC"), "n_author_filtered_cells"].sum())
        other_evaluable = int(
            ((frame.author_cluster.ne("ProC")) & (frame.n_author_filtered_cells >= 10)).sum()
        )
        evaluable_rows.append(
            {
                "patient": patient,
                "proc_cells": proc_cells,
                "n_other_states_ge10": other_evaluable,
                "primary_evaluable": proc_cells >= 10 and other_evaluable >= 2,
            }
        )
    patient_evaluable = pd.DataFrame(evaluable_rows)
    patient_evaluable.to_csv(OUT / "wave32_primary_patient_evaluability.tsv", sep="\t", index=False)

    gene_universe = set(genes)
    coverage_rows = []
    for score, requested in frozen_sets().items():
        observed = [gene for gene in requested if gene in gene_universe]
        if score in {"core12_score", "p7_top30_score", "cartilage_context_score"}:
            minimum = len(requested) if score != "core12_score" else 10
            if score == "p7_top30_score":
                minimum = 24
        elif score == "model30_rank_score":
            minimum = 27
        else:
            minimum = int(-(-8 * len(requested) // 10))
        coverage_rows.append(
            {
                "score": score,
                "requested_genes": len(requested),
                "observed_genes": len(observed),
                "minimum_required": minimum,
                "missing_genes": ";".join(gene for gene in requested if gene not in gene_universe),
                "coverage_pass": len(observed) >= minimum,
            }
        )
    coverage = pd.DataFrame(coverage_rows)
    coverage.to_csv(OUT / "wave32_frozen_gene_coverage.tsv", sep="\t", index=False)

    checks = [
        ("all_asset_hashes_exact", bool(manifest.sha256_pass.all()), True),
        ("workbook_rows", len(workbook), 1600),
        ("barcode_rows", len(barcode), 1600),
        ("matrix_cell_columns", len(matrix_cells), 1600),
        ("matrix_gene_rows", len(genes), 24153),
        ("matrix_gene_symbols_unique", len(set(genes)) == len(genes), True),
        ("matrix_workbook_cell_ids_exact_order", bool(joined.matrix_workbook_exact_order.all()), True),
        ("barcode_cell_ids_unique", bool(barcode.cell.is_unique), True),
        ("matrix_barcode_cell_id_sets_exact", set(matrix_cells) == set(barcode.cell), True),
        ("barcode_metadata_exact_join_complete", bool(joined.processed_file.notna().all() and joined.barcode.notna().all()), True),
        ("author_filtered_cells", int(joined.author_filtered.sum()), 1464),
        ("author_excluded_cells", int((~joined.author_filtered).sum()), 136),
        ("author_state_set_exact", set(filtered.author_cluster) == EXPECTED_STATES, True),
        ("patient_count", filtered.patient.nunique(), 10),
        ("processed_library_count", barcode.processed_file.nunique(), 34),
        ("all_frozen_coverage_gates", bool(coverage.coverage_pass.all()), True),
        ("primary_evaluable_patients_ge6", int(patient_evaluable.primary_evaluable.sum()) >= 6, True),
    ]
    gate = pd.DataFrame(
        [
            {
                "check": check,
                "observed": observed,
                "expected": expected,
                "pass": observed == expected,
            }
            for check, observed, expected in checks
        ]
    )
    gate.to_csv(OUT / "wave32_asset_gate.tsv", sep="\t", index=False)
    status = {
        "status": "WAVE32_ASSET_GATE_PASS" if gate["pass"].all() else "WAVE32_ASSET_GATE_FAIL",
        "n_gate_checks": int(len(gate)),
        "n_gate_pass": int(gate["pass"].sum()),
        "n_author_filtered_cells": int(joined.author_filtered.sum()),
        "n_patients": int(filtered.patient.nunique()),
        "n_author_states": int(filtered.author_cluster.nunique()),
        "n_primary_evaluable_patients": int(patient_evaluable.primary_evaluable.sum()),
    }
    (OUT / "wave32_asset_status.json").write_text(json.dumps(status, indent=2) + "\n")
    if not gate["pass"].all():
        raise RuntimeError("Wave32 asset gate failed: " + ", ".join(gate.loc[~gate["pass"], "check"]))
    print(
        "WAVE32_ASSET_GATE_PASS "
        f"cells={status['n_author_filtered_cells']} patients={status['n_patients']} "
        f"states={status['n_author_states']} primary_evaluable={status['n_primary_evaluable_patients']}"
    )


if __name__ == "__main__":
    main()
