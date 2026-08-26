#!/usr/bin/env python3
from __future__ import annotations

import csv
import gzip
import hashlib
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "results" / "wave31_reference_cartilage"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_soft(accession: str) -> tuple[dict[str, list[str]], list[dict[str, object]]]:
    path = RAW / accession / f"{accession}_family.soft.gz"
    series: dict[str, list[str]] = defaultdict(list)
    samples: list[dict[str, object]] = []
    current: dict[str, object] | None = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.startswith("^SAMPLE = "):
                if current is not None:
                    samples.append(current)
                current = {"sample_accession": line.split(" = ", 1)[1], "characteristics": [], "supplementary_files": []}
                continue
            if line.startswith("^PLATFORM = "):
                if current is not None:
                    samples.append(current)
                    current = None
                continue
            if line.startswith("^SERIES = "):
                continue
            if not line.startswith("!") or " = " not in line:
                continue
            key, value = line[1:].split(" = ", 1)
            if current is None:
                if key.startswith("Series_"):
                    series[key].append(value)
                continue
            if key == "Sample_characteristics_ch1":
                current["characteristics"].append(value)
            elif key.startswith("Sample_supplementary_file"):
                current["supplementary_files"].append(value)
            elif key in {
                "Sample_title",
                "Sample_description",
                "Sample_source_name_ch1",
                "Sample_treatment_protocol_ch1",
                "Sample_library_strategy",
                "Sample_instrument_model",
            }:
                current[key.removeprefix("Sample_").lower()] = value
    if current is not None:
        samples.append(current)
    return dict(series), samples


def parse_filelist(accession: str) -> pd.DataFrame:
    path = RAW / accession / "filelist.txt"
    table = pd.read_csv(path, sep="\t")
    return table.rename(columns={"#Archive/File": "record_type", "Name": "file_name", "Size": "size_bytes", "Type": "file_type"})


def audit_gse255460() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    _, samples = read_soft("GSE255460")
    meta_path = RAW / "GSE255460" / "GSE255460_metadata.csv.gz"
    metadata = pd.read_csv(meta_path)
    counts = (
        metadata.groupby(["new_ID", "ID", "trait", "group"], dropna=False)
        .size()
        .rename("author_annotated_cells")
        .reset_index()
    )
    rows = []
    for sample in samples:
        title = str(sample.get("title", ""))
        description = str(sample.get("description", ""))
        is_control = description.startswith("C")
        donor = description if is_control else description.split("-", 1)[0]
        condition = "non-OA control" if is_control else "OA"
        region = "Control" if is_control else ("NWB" if "Condition_NWB" in title else "WB" if "Condition_WB" in title else "UNRESOLVED")
        rows.append(
            {
                "accession": "GSE255460",
                "sample_accession": sample["sample_accession"],
                "sample_title": title,
                "source_sample_id": description,
                "donor_id": donor,
                "condition": condition,
                "cartilage_region": region,
                "n_supplementary_files": len(sample["supplementary_files"]),
            }
        )
    sample_audit = pd.DataFrame(rows).merge(counts, left_on="source_sample_id", right_on="new_ID", how="left", validate="one_to_one")
    sample_audit = sample_audit.rename(columns={"ID": "author_internal_ID"}).drop(columns=["new_ID", "trait", "group"])
    sample_audit["metadata_match"] = sample_audit["author_annotated_cells"].notna()

    celltypes = (
        metadata.groupby(["new_ID", "ID", "trait", "group", "celltype"], dropna=False)
        .size()
        .rename("n_cells")
        .reset_index()
        .rename(columns={"new_ID": "source_sample_id", "ID": "author_internal_ID", "trait": "condition_source", "group": "region_source"})
    )
    summary = pd.DataFrame(
        [
            {"audit_field": "n_cells", "value": len(metadata)},
            {"audit_field": "n_samples", "value": metadata["ID"].nunique()},
            {"audit_field": "n_non_oa_donors", "value": sample_audit.loc[sample_audit.condition == "non-OA control", "donor_id"].nunique()},
            {"audit_field": "n_oa_donors", "value": sample_audit.loc[sample_audit.condition == "OA", "donor_id"].nunique()},
            {"audit_field": "n_author_celltypes", "value": metadata["celltype"].nunique()},
            {"audit_field": "all_19_samples_metadata_matched", "value": bool(len(sample_audit) == 19 and sample_audit.metadata_match.all())},
        ]
    )
    return sample_audit, celltypes, summary


def classify_gse267139(title: str) -> tuple[str, str, str, str]:
    if title.startswith("E59"):
        compartment = "epiphysis" if "epiphysis" in title.lower() else "growth_plate"
        return "fetal_E59", "fetal", compartment, "not_applicable"
    weeks = [int(x) for x in re.findall(r"(\d+) weeks", title)]
    total_weeks = sum(weeks) if "followed by BMP4" in title else weeks[0]
    arm = "TGFB3_to_BMP4" if "followed by BMP4" in title else "TGFB3"
    replicate_match = re.search(r"_(\d+)$", title)
    replicate = replicate_match.group(1) if replicate_match else "1_only"
    return "hPSC_derived", arm, f"week_{total_weeks:02d}", replicate


def audit_gse267139() -> tuple[pd.DataFrame, pd.DataFrame]:
    _, samples = read_soft("GSE267139")
    filelist = parse_filelist("GSE267139")
    file_rows = filelist.loc[filelist.record_type == "File"].copy()
    rows = []
    for sample in samples:
        title = str(sample.get("title", ""))
        source_class, protocol_arm, state_or_week, replicate = classify_gse267139(title)
        gsm = str(sample["sample_accession"])
        matched = file_rows.loc[file_rows.file_name.str.startswith(gsm + "_")]
        rows.append(
            {
                "accession": "GSE267139",
                "sample_accession": gsm,
                "sample_title": title,
                "source_class": source_class,
                "protocol_arm": protocol_arm,
                "state_or_week": state_or_week,
                "replicate_label": replicate,
                "source_name": sample.get("source_name_ch1", ""),
                "n_matrix_bundle_files": len(matched),
                "matrix_bundle_bytes": int(matched.size_bytes.sum()),
            }
        )
    audit = pd.DataFrame(rows)
    summary = pd.DataFrame(
        [
            {"audit_field": "n_samples", "value": len(audit)},
            {"audit_field": "n_hpsc_preparations", "value": int((audit.source_class == "hPSC_derived").sum())},
            {"audit_field": "n_fetal_compartments", "value": int((audit.source_class == "fetal_E59").sum())},
            {"audit_field": "n_explicit_fetal_donors", "value": 1},
            {"audit_field": "all_samples_have_three_matrix_files", "value": bool((audit.n_matrix_bundle_files == 3).all())},
            {"audit_field": "total_individual_bundle_bytes", "value": int(audit.matrix_bundle_bytes.sum())},
            {"audit_field": "author_cell_annotation_file_present", "value": False},
        ]
    )
    return audit, summary


def write_manifest() -> None:
    rows = []
    for accession, names in {
        "GSE255460": ["GSE255460_family.soft.gz", "GSE255460_metadata.csv.gz", "filelist.txt"],
        "GSE267139": ["GSE267139_family.soft.gz", "filelist.txt"],
    }.items():
        for name in names:
            path = RAW / accession / name
            rows.append(
                {
                    "accession": accession,
                    "local_path": str(path.relative_to(ROOT)),
                    "size_bytes": path.stat().st_size,
                    "sha256": sha256(path),
                    "asset_role": "metadata_only",
                }
            )
    pd.DataFrame(rows).to_csv(OUT / "wave31_metadata_asset_manifest.tsv", sep="\t", index=False, quoting=csv.QUOTE_MINIMAL)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    g255_samples, g255_celltypes, g255_summary = audit_gse255460()
    g267_samples, g267_summary = audit_gse267139()
    g255_samples.to_csv(OUT / "wave31_gse255460_sample_audit.tsv", sep="\t", index=False)
    g255_celltypes.to_csv(OUT / "wave31_gse255460_celltype_counts.tsv", sep="\t", index=False)
    g255_summary.to_csv(OUT / "wave31_gse255460_metadata_summary.tsv", sep="\t", index=False)
    g267_samples.to_csv(OUT / "wave31_gse267139_sample_audit.tsv", sep="\t", index=False)
    g267_summary.to_csv(OUT / "wave31_gse267139_metadata_summary.tsv", sep="\t", index=False)
    write_manifest()
    if len(g255_samples) != 19 or not g255_samples.metadata_match.all():
        raise RuntimeError("GSE255460 sample-to-cell-metadata mapping did not resolve all 19 samples")
    if len(g267_samples) != 25 or not (g267_samples.n_matrix_bundle_files == 3).all():
        raise RuntimeError("GSE267139 sample-to-matrix-file mapping did not resolve all 25 samples")
    print("WAVE31_METADATA_AUDIT_PASS")
    print(g255_summary.to_string(index=False))
    print(g267_summary.to_string(index=False))


if __name__ == "__main__":
    main()
