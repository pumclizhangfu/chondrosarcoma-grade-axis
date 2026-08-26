#!/usr/bin/env python3
"""Freeze the E-MTAB-7264 four-modality core and extract its CEL files."""

from __future__ import annotations

import argparse
import hashlib
import re
import zipfile
from pathlib import Path

import pandas as pd


ACCESSIONS = ("E-MTAB-7264", "E-MTAB-7263", "E-MTAB-7265", "E-MTAB-8213")
GRADE_COL = "Characteristics[tumor grading]"
PATIENT_COL = "Characteristics[patientid]"


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def read_sdrf(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def compact_join(values: pd.Series) -> str:
    return ";".join(dict.fromkeys(value.strip() for value in values if value.strip()))


def normalize_patient_group(raw_value: str, source_name: str) -> tuple[str, int]:
    tokens = sorted({token.strip() for token in raw_value.split(",") if token.strip()})
    if not tokens:
        tokens = [source_name]
    return "|".join(tokens), len(tokens)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--extract-dir", type=Path, required=True)
    args = parser.parse_args()

    root = args.project_root.resolve()
    metadata_dir = root / "metadata" / "raw" / "arrayexpress"
    result_dir = root / "results" / "gate4"
    result_dir.mkdir(parents=True, exist_ok=True)
    args.extract_dir.mkdir(parents=True, exist_ok=True)

    sdrfs = {accession: read_sdrf(metadata_dir / f"{accession}.sdrf.txt") for accession in ACCESSIONS}
    source_sets = {accession: set(frame["Source Name"]) for accession, frame in sdrfs.items()}
    core_sources = set.intersection(*source_sets.values())
    if len(core_sources) != 102:
        raise RuntimeError(f"Expected 102 four-modality Source Names, recovered {len(core_sources)}")

    mrna = sdrfs["E-MTAB-7264"].copy()
    if mrna["Source Name"].duplicated().any() or mrna["Array Data File"].duplicated().any():
        raise RuntimeError("E-MTAB-7264 Source Names and CEL filenames must be unique")
    core = mrna[mrna["Source Name"].isin(core_sources)].copy()
    core[GRADE_COL] = core[GRADE_COL].str.strip()
    expected_counts = {"G2": 39, "G3": 17, "G1": 17, "dedifferentiated": 16, "benign": 8, "N/A": 5}
    observed_counts = core[GRADE_COL].value_counts().to_dict()
    if observed_counts != expected_counts:
        raise RuntimeError(f"Unexpected core grade counts: {observed_counts}")

    core["sample_id"] = core["Source Name"]
    core["center"] = (
        core["Source Name"].str.extract(r"^([A-Za-z]+)", expand=False).fillna("unknown").str.upper()
    )
    core["development_endpoint"] = core[GRADE_COL].isin(["G2", "G3"])
    core["grade_binary"] = core[GRADE_COL].where(core["development_endpoint"], "")
    patient_groups = [normalize_patient_group(raw, source) for raw, source in zip(core[PATIENT_COL], core["Source Name"])]
    core["resampling_group"] = [item[0] for item in patient_groups]
    core["patient_token_count"] = [item[1] for item in patient_groups]

    # If patient tokens ever occur in multiple rows, the connected group must be indivisible.
    token_to_rows: dict[str, set[str]] = {}
    for source, raw in zip(core["Source Name"], core[PATIENT_COL]):
        tokens = {token.strip() for token in raw.split(",") if token.strip()} or {source}
        for token in tokens:
            token_to_rows.setdefault(token, set()).add(source)
    overlaps = {token: rows for token, rows in token_to_rows.items() if len(rows) > 1}
    if overlaps:
        raise RuntimeError(f"Patient-token overlap requires connected-component handling: {overlaps}")

    modality_specs = {
        "E-MTAB-7263": ("Assay Name", "Array Data File"),
        "E-MTAB-7265": ("Assay Name", "Comment[ENA_RUN]"),
        "E-MTAB-8213": ("Assay Name", "Array Data Matrix File"),
    }
    for accession, (assay_col, file_col) in modality_specs.items():
        other = sdrfs[accession]
        grouped = other[other["Source Name"].isin(core_sources)].groupby("Source Name", sort=False)
        lookup = grouped.agg({assay_col: compact_join, file_col: compact_join}).reset_index()
        lookup = lookup.rename(
            columns={assay_col: f"{accession}_assay", file_col: f"{accession}_data_file"}
        )
        core = core.merge(lookup, on="Source Name", how="left", validate="one_to_one")

    archive_dir = root / "data" / "raw" / "E-MTAB-7264"
    archives = sorted(archive_dir.glob("E-MTAB-7264.raw.*.zip"))
    if len(archives) != 8:
        raise RuntimeError(f"Expected 8 raw archives, found {len(archives)}")

    member_index: dict[str, tuple[Path, str, int, int, int]] = {}
    archive_rows = []
    for archive in archives:
        with zipfile.ZipFile(archive) as handle:
            bad_member = handle.testzip()
            if bad_member is not None:
                raise RuntimeError(f"CRC failure in {archive}: {bad_member}")
            for info in handle.infolist():
                basename = Path(info.filename).name
                if not basename:
                    continue
                if basename in member_index:
                    raise RuntimeError(f"Duplicate archive member basename: {basename}")
                member_index[basename] = (archive, info.filename, info.CRC, info.file_size, info.compress_size)
        archive_rows.append(
            {
                "archive": archive.name,
                "bytes": archive.stat().st_size,
                "sha256": sha256_file(archive),
            }
        )

    manifest_rows = []
    for _, row in core.sort_values("sample_id").iterrows():
        cel_name = row["Array Data File"]
        if cel_name not in member_index:
            raise RuntimeError(f"CEL file absent from raw archives: {cel_name}")
        archive, member, crc, size, compressed_size = member_index[cel_name]
        target = args.extract_dir / cel_name
        with zipfile.ZipFile(archive) as handle, handle.open(member) as source, target.open("wb") as sink:
            while chunk := source.read(8 * 1024 * 1024):
                sink.write(chunk)
        if target.stat().st_size != size:
            raise RuntimeError(f"Extracted size mismatch for {cel_name}")
        manifest_rows.append(
            {
                "sample_id": row["sample_id"],
                "cel_file": cel_name,
                "archive": archive.name,
                "archive_member": member,
                "crc32": f"{crc:08x}",
                "uncompressed_bytes": size,
                "compressed_bytes": compressed_size,
                "extracted_path": str(target),
            }
        )

    output_columns = [
        "sample_id",
        "Source Name",
        "center",
        GRADE_COL,
        "grade_binary",
        "development_endpoint",
        PATIENT_COL,
        "resampling_group",
        "patient_token_count",
        "Assay Name",
        "Array Data File",
        "E-MTAB-7263_assay",
        "E-MTAB-7263_data_file",
        "E-MTAB-7265_assay",
        "E-MTAB-7265_data_file",
        "E-MTAB-8213_assay",
        "E-MTAB-8213_data_file",
        "Characteristics[os.delay]",
        "Characteristics[event death]",
        "Characteristics[idh1.aamut]",
        "Characteristics[idh2.aamut]",
        "Characteristics[col2a1]",
        "Characteristics[tp53]",
        "Characteristics[cdkn2a.copynumber]",
    ]
    core.sort_values("sample_id")[output_columns].to_csv(
        result_dir / "emtab7264_four_modal_core_sample_map.tsv", sep="\t", index=False
    )
    pd.DataFrame(manifest_rows).to_csv(
        result_dir / "emtab7264_core_cel_manifest.tsv", sep="\t", index=False
    )
    pd.DataFrame(archive_rows).to_csv(
        result_dir / "emtab7264_raw_archive_checksums.tsv", sep="\t", index=False
    )

    summary_rows = [
        {"metric": "four_modal_core_samples", "value": len(core)},
        {"metric": "development_G2", "value": int((core[GRADE_COL] == "G2").sum())},
        {"metric": "development_G3", "value": int((core[GRADE_COL] == "G3").sum())},
        {"metric": "development_total", "value": int(core["development_endpoint"].sum())},
        {"metric": "compound_patientid_development", "value": int(((core["patient_token_count"] > 1) & core["development_endpoint"]).sum())},
        {"metric": "patient_token_overlap_rows", "value": 0},
        {"metric": "cel_files_extracted", "value": len(manifest_rows)},
        {"metric": "cel_uncompressed_bytes", "value": sum(row["uncompressed_bytes"] for row in manifest_rows)},
    ]
    pd.DataFrame(summary_rows).to_csv(result_dir / "gate4_sample_reconstruction_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summary_rows).to_string(index=False))


if __name__ == "__main__":
    main()
