#!/usr/bin/env python3
"""Mechanically renumber Vancouver citations and references by first appearance.

The script changes citation numbers and bibliography order only. Every listed
reference must already have at least one provenance-marked citation.
"""

from __future__ import annotations

import hashlib
import os
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "manuscript/main_manuscript_v1.md"
AUDIT_WAVE = os.environ.get("INTEGRITY_AUDIT_WAVE", "wave29")
OUT = ROOT / f"results/manuscript_final_integrity_{AUDIT_WAVE}"


def sha256(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def main() -> None:
    original = MANUSCRIPT.read_text()
    body, references = original.split("\n## References\n", 1)

    ref_matches = list(re.finditer(r"(?m)^(\d+)\.\s+(.+)$", references))
    ref_by_old = {int(match.group(1)): match.group(2) for match in ref_matches}
    reference_count = len(ref_by_old)
    assert set(ref_by_old) == set(range(1, reference_count + 1)), "Reference list is not contiguous"

    citation_pattern = re.compile(r"\[(\d+)\](?=<!--ref:)")
    old_in_order = [int(value) for value in citation_pattern.findall(body)]
    first_appearance: list[int] = []
    for old_number in old_in_order:
        if old_number not in first_appearance:
            first_appearance.append(old_number)
    assert set(first_appearance) == set(ref_by_old), (
        f"Citation/reference mismatch after repair: cited={len(first_appearance)}, refs={len(ref_by_old)}"
    )

    old_to_new = {old: new for new, old in enumerate(first_appearance, start=1)}
    new_body = citation_pattern.sub(
        lambda match: f"[{old_to_new[int(match.group(1))]}]", body
    )
    new_references = "\n".join(
        f"{new}. {ref_by_old[old]}"
        for new, old in enumerate(first_appearance, start=1)
    )
    revised = new_body + "\n## References\n\n" + new_references + "\n"

    new_citations = [int(value) for value in citation_pattern.findall(new_body)]
    seen: list[int] = []
    for number in new_citations:
        if number not in seen:
            seen.append(number)
    assert seen == list(range(1, reference_count + 1)), "Vancouver first-appearance order is not sequential"
    assert len(re.findall(r"(?m)^\d+\.\s+", new_references)) == reference_count

    MANUSCRIPT.write_text(revised)
    OUT.mkdir(parents=True, exist_ok=True)
    rows = ["old_number\tnew_number\tdoi"]
    for old, new in sorted(old_to_new.items(), key=lambda item: item[1]):
        doi_match = re.search(r"doi:(\S+)$", ref_by_old[old], flags=re.I)
        rows.append(f"{old}\t{new}\t{doi_match.group(1).rstrip('.') if doi_match else ''}")
    (OUT / f"{AUDIT_WAVE}_reference_renumber_map.tsv").write_text("\n".join(rows) + "\n")
    (OUT / f"{AUDIT_WAVE}_reference_renumber_fingerprints.tsv").write_text(
        "state\tsha256\n"
        f"before\t{sha256(original)}\n"
        f"after\t{sha256(revised)}\n"
    )
    print(
        {
            "references": reference_count,
            "first_appearance_sequential": True,
            "before_sha256": sha256(original),
            "after_sha256": sha256(revised),
        }
    )


if __name__ == "__main__":
    main()
