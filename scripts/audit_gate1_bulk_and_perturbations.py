#!/usr/bin/env python3
"""Integrity and sample-identity audits for development and perturbation archives."""

from __future__ import annotations

import csv
import gzip
import tarfile
import zipfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "gate1"


def write_checks(name: str, checks: list[tuple[str, object, object]]) -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / name
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["check", "observed", "expected", "status"])
        for label, observed, expected in checks:
            writer.writerow(
                [label, observed, expected, "PASS" if str(observed) == str(expected) else "FAIL"]
            )
    failed = [item for item in checks if str(item[1]) != str(item[2])]
    if failed:
        raise RuntimeError(f"{name} failed: {failed}")


def audit_emtab7264() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    archive_dir = ROOT / "data" / "raw" / "E-MTAB-7264"
    archives = [archive_dir / f"E-MTAB-7264.raw.{index}.zip" for index in range(1, 9)]
    sdrf = ROOT / "metadata" / "raw" / "arrayexpress" / "E-MTAB-7264.sdrf.txt"
    with sdrf.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected = {Path(row["Array Data File"].strip()).name for row in rows}
    actual_members: list[str] = []
    bad_members: list[str] = []
    part_rows: list[dict[str, object]] = []
    for archive in archives:
        with zipfile.ZipFile(archive) as zf:
            bad_member = zf.testzip()
            if bad_member:
                bad_members.append(f"{archive.name}:{bad_member}")
            part_cels = [
                Path(name).name
                for name in zf.namelist()
                if Path(name).name.upper().endswith(".CEL")
            ]
            actual_members.extend(part_cels)
            part_rows.append(
                {
                    "archive": archive.name,
                    "observed_bytes": archive.stat().st_size,
                    "cel_members": len(part_cels),
                    "crc_status": "PASS" if bad_member is None else f"FAIL:{bad_member}",
                }
            )
    actual = set(actual_members)
    part_path = RESULTS / "emtab7264_archive_parts.tsv"
    with part_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["archive", "observed_bytes", "cel_members", "crc_status"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(part_rows)
    grade_counts: dict[str, int] = {}
    for row in rows:
        grade = row["Characteristics[tumor grading]"].strip() or "<blank>"
        grade_counts[grade] = grade_counts.get(grade, 0) + 1
    checks = [
        ("raw archive parts", len([path for path in archives if path.exists()]), 8),
        ("combined archive byte size", sum(path.stat().st_size for path in archives), 1477768921),
        ("zip CRC test bad members", ";".join(bad_members) or "NONE", "NONE"),
        ("SDRF rows", len(rows), 164),
        ("CEL members", len(actual_members), 164),
        ("unique CEL names", len(actual), 164),
        ("duplicate CEL names", len(actual_members) - len(actual), 0),
        ("CEL names exactly match SDRF", actual == expected, True),
        ("G2 samples", grade_counts.get("G2", 0), 39),
        ("G3 samples", grade_counts.get("G3", 0), 17),
    ]
    write_checks("emtab7264_raw_archive_audit.tsv", checks)


def audit_count_matrix(path: Path, expected_header: list[str], output: str) -> None:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        feature_count = 0
        negative = 0
        noninteger = 0
        for row in reader:
            feature_count += 1
            for raw in row[1 : 1 + len(expected_header)]:
                try:
                    value = int(raw)
                except ValueError:
                    noninteger += 1
                    continue
                negative += int(value < 0)
    checks = [
        ("raw count columns", header[1 : 1 + len(expected_header)] == expected_header, True),
        ("raw count sample number", len(expected_header), 6),
        ("features greater than 1000", feature_count > 1000, True),
        ("negative count values", negative, 0),
        ("non-integer count values", noninteger, 0),
    ]
    write_checks(output, checks)


def audit_gse156565() -> None:
    archive = ROOT / "data" / "raw" / "perturbations" / "GSE156565_RAW.tar"
    with tarfile.open(archive, "r:") as tf:
        members = [Path(member.name).name for member in tf.getmembers() if member.isfile()]
    cel_members = [name for name in members if ".CEL" in name.upper()]
    checks = [
        ("archive byte size", archive.stat().st_size, 65239040),
        ("CEL members", len(cel_members), 9),
        ("GSM-prefixed CEL members", sum(name.startswith("GSM") for name in cel_members), 9),
    ]
    write_checks("gse156565_raw_archive_audit.tsv", checks)


def main() -> None:
    audit_emtab7264()
    audit_gse156565()
    audit_count_matrix(
        ROOT / "data" / "raw" / "perturbations" / "GSE248490_shSIRT1vsshCtrl.complete.txt.gz",
        ["Ctrl_1", "Ctrl_2", "Ctrl_3", "sh_1", "sh_2", "sh_3"],
        "gse248490_count_matrix_audit.tsv",
    )
    audit_count_matrix(
        ROOT / "data" / "raw" / "perturbations" / "GSE289237_Expression_HMGA2.txt.gz",
        [
            "NC1:read count",
            "NC2:read count",
            "NC3:read count",
            "OE1:read count",
            "OE2:read count",
            "OE3:read count",
        ],
        "gse289237_count_matrix_audit.tsv",
    )
    print("PASS: E-MTAB-7264 and three perturbation datasets passed Gate-1 file audits")


if __name__ == "__main__":
    main()
