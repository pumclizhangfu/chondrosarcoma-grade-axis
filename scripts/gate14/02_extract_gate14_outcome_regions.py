#!/usr/bin/env python3
"""Extract untruncated FinnGen rows for Gate 14 evaluable gene windows.

The FinnGen file is streamed once. Rows are duplicated deliberately when two
frozen gene windows overlap, because each gene is a separate coloc hypothesis.
"""

from __future__ import annotations

import csv
import gzip
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
ANNOTATION = ROOT / "results/gate14/gate14_frozen_gene_annotation.tsv"
INSTRUMENTS = ROOT / "results/gate14/gate14_sentinel_instruments.tsv"
FINNGEN = (
    ROOT
    / "data/external/finngen_r13/finngen_R13_C3_CHONDROSARCOMA_WIDE.gz"
)
OUTPUT = ROOT / "results/gate14/gate14_finngen_evaluable_gene_regions.tsv.gz"
COUNTS = ROOT / "results/gate14/gate14_finngen_region_counts.tsv"


def read_evaluable_genes() -> list[dict[str, str]]:
    with INSTRUMENTS.open(newline="") as handle:
        statuses = {
            row["gene_symbol"]: row["instrument_status"]
            for row in csv.DictReader(handle, delimiter="\t")
        }

    genes: list[dict[str, str]] = []
    with ANNOTATION.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if statuses.get(row["gene_symbol"]) != "EVALUABLE":
                continue
            row["chr"] = row["chr"].removeprefix("chr")
            genes.append(row)
    if not genes:
        raise RuntimeError("No evaluable frozen genes were found")
    return genes


def main() -> None:
    genes = read_evaluable_genes()
    by_chr: dict[str, list[dict[str, str]]] = defaultdict(list)
    for gene in genes:
        by_chr[gene["chr"]].append(gene)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    counts = {gene["gene_symbol"]: 0 for gene in genes}

    with gzip.open(FINNGEN, "rt", newline="") as source, gzip.open(
        OUTPUT, "wt", newline=""
    ) as destination:
        reader = csv.DictReader(source, delimiter="\t")
        if reader.fieldnames is None:
            raise RuntimeError("FinnGen file has no header")
        reader.fieldnames[0] = reader.fieldnames[0].lstrip("#")
        output_fields = ["gene_symbol", *reader.fieldnames]
        writer = csv.DictWriter(
            destination,
            fieldnames=output_fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()

        for row in reader:
            chrom = row["chrom"].removeprefix("chr")
            candidates = by_chr.get(chrom)
            if not candidates:
                continue
            position = int(row["pos"])
            for gene in candidates:
                if (
                    int(gene["window_start_grch38"])
                    <= position
                    <= int(gene["window_end_grch38"])
                ):
                    writer.writerow({"gene_symbol": gene["gene_symbol"], **row})
                    counts[gene["gene_symbol"]] += 1

    with COUNTS.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "gene_symbol",
                "chr",
                "window_start_grch38",
                "window_end_grch38",
                "n_untruncated_finngen_variants",
            ]
        )
        for gene in genes:
            writer.writerow(
                [
                    gene["gene_symbol"],
                    gene["chr"],
                    gene["window_start_grch38"],
                    gene["window_end_grch38"],
                    counts[gene["gene_symbol"]],
                ]
            )

    print(f"Extracted {sum(counts.values()):,} gene-tagged rows for {len(genes)} genes")
    for gene in genes:
        print(f"{gene['gene_symbol']}\t{counts[gene['gene_symbol']]:,}")


if __name__ == "__main__":
    main()
