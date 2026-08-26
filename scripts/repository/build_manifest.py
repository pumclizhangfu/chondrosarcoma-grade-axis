#!/usr/bin/env python3
"""Build a deterministic SHA-256 manifest for the public repository."""

from __future__ import annotations

import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "MANIFEST_SHA256.tsv"


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def included(path: Path) -> bool:
    relative = path.relative_to(ROOT)
    return path.is_file() and path != OUTPUT and ".git" not in relative.parts


def main() -> None:
    rows = []
    for path in sorted(path for path in ROOT.rglob("*") if included(path)):
        rows.append((digest(path), path.stat().st_size, path.relative_to(ROOT).as_posix()))
    content = "sha256\tbytes\tpath\n" + "\n".join(
        f"{sha}\t{size}\t{relative}" for sha, size, relative in rows
    ) + "\n"
    OUTPUT.write_text(content, encoding="utf-8")
    print(f"Wrote {len(rows)} entries to {OUTPUT}")


if __name__ == "__main__":
    main()

