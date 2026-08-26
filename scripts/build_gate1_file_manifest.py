#!/usr/bin/env python3
"""Create a file-level Gate-1 manifest with sizes and SHA-256 hashes."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DOWNLOADS = ROOT / "config" / "gate1_downloads.tsv"
OUTPUT = ROOT / "results" / "gate1" / "gate1_file_manifest.tsv"


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def main() -> None:
    with DOWNLOADS.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    output_rows = []
    for row in rows:
        path = ROOT / row["local_path"]
        if path.is_file():
            observed_bytes = path.stat().st_size
            sha = digest(path)
            if row["remote_bytes"]:
                status = "PASS" if observed_bytes == int(row["remote_bytes"]) else "SIZE_MISMATCH"
            else:
                status = "PRESENT_UNSIZED"
        elif path.is_dir():
            observed_bytes = sum(item.stat().st_size for item in path.rglob("*") if item.is_file())
            sha = "DIRECTORY; see Gate-0 raw_metadata_sha256.tsv"
            status = "PRESENT_DIRECTORY"
        else:
            observed_bytes = ""
            sha = ""
            status = row["status"].upper()
        output_rows.append(
            {
                **row,
                "observed_bytes": observed_bytes,
                "sha256": sha,
                "verification_status": status,
            }
        )
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    columns = list(rows[0]) + ["observed_bytes", "sha256", "verification_status"]
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
