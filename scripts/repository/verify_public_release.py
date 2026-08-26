#!/usr/bin/env python3
"""Validate public-release integrity, data boundaries and exact model replay."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "MANIFEST_SHA256.tsv"
MAX_FILE_BYTES = 50 * 1024 * 1024
PROHIBITED_SUFFIXES = {".cel", ".idat", ".h5ad", ".loom", ".bam", ".cram", ".fastq"}
PATH_PATTERNS = [re.compile(r"/Users/"), re.compile(r"/home/")]
CREDENTIAL_PATTERNS = [
    re.compile(r"sk-[A-Za-z0-9_-]{20,}"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"AKIA[0-9A-Z]{16}"),
    re.compile(r"BEGIN .*PRIVATE KEY"),
]
TEXT_SUFFIXES = {
    ".cfg", ".cff", ".conf", ".csv", ".json", ".md", ".py", ".r", ".rmd",
    ".sh", ".tex", ".tsv", ".txt", ".xml", ".yml", ".yaml",
}


def sha256(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def files() -> list[Path]:
    return sorted(
        path for path in ROOT.rglob("*")
        if path.is_file() and ".git" not in path.relative_to(ROOT).parts
    )


def verify_manifest() -> list[str]:
    if not MANIFEST.exists():
        return ["MANIFEST_SHA256.tsv is missing"]
    errors = []
    lines = MANIFEST.read_text(encoding="utf-8").splitlines()[1:]
    for line in lines:
        expected, expected_size, relative = line.split("\t", 2)
        path = ROOT / relative
        if not path.exists():
            errors.append(f"manifest missing file: {relative}")
        elif path.stat().st_size != int(expected_size):
            errors.append(f"manifest size mismatch: {relative}")
        elif sha256(path) != expected:
            errors.append(f"manifest hash mismatch: {relative}")
    return errors


def main() -> None:
    required = [
        ROOT / "README.md",
        ROOT / "CITATION.cff",
        ROOT / "config/gate5_113_workflow_registry.tsv",
        ROOT / "reproducibility/replay_frozen_external_model.py",
        ROOT / "results/gate5_final_model_freeze/gate5_frozen_pca5_ridge_parameters.npz",
        ROOT / "results/gate6/gate6_external_30gene_zscore.tsv.gz",
    ]
    errors = [f"required file missing: {path.relative_to(ROOT)}" for path in required if not path.exists()]
    scanned_text = 0
    for path in files():
        relative = path.relative_to(ROOT)
        if path.stat().st_size > MAX_FILE_BYTES:
            errors.append(f"file exceeds 50 MiB: {relative}")
        lower_name = path.name.lower()
        if path.suffix.lower() in PROHIBITED_SUFFIXES or lower_name.endswith(".fastq.gz"):
            errors.append(f"prohibited raw-data file: {relative}")
        if path == Path(__file__).resolve():
            continue
        if path.suffix.lower() not in TEXT_SUFFIXES and path.name not in {"Makefile", "VERSION"}:
            continue
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        scanned_text += 1
        for pattern in PATH_PATTERNS + CREDENTIAL_PATTERNS:
            if pattern.search(text):
                errors.append(f"forbidden text pattern {pattern.pattern!r}: {relative}")

    errors.extend(verify_manifest())
    replay = subprocess.run(
        [sys.executable, str(ROOT / "reproducibility/replay_frozen_external_model.py")],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    if replay.returncode != 0:
        errors.append("frozen external-model replay failed")

    report = {
        "status": "PASS" if not errors else "FAIL",
        "files": len(files()),
        "text_files_scanned": scanned_text,
        "manifest_entries": max(0, len(MANIFEST.read_text(encoding="utf-8").splitlines()) - 1) if MANIFEST.exists() else 0,
        "external_model_replay_returncode": replay.returncode,
        "errors": errors,
    }
    print(json.dumps(report, indent=2))
    if errors:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
