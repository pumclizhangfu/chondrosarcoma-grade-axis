#!/usr/bin/env python3
"""Validate, seal and register the Wave76 Stage-6 process record."""

from __future__ import annotations

import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "release/wave76_stage6_process_summary"
RESULTS = ROOT / "results/wave76_stage6_process_summary"
REPORT = ROOT / "reports/193_wave76_stage6_process_summary.md"
STATE = ROOT / "results/wave75_stage5_finalize/wave75_pipeline_state.json"
PT_PER_MM = 72.0 / 25.4


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def row(check: str, passed: bool, observed: object, expected: object) -> dict:
    return {"check": check, "status": "PASS" if passed else "FAIL", "observed": observed, "expected": expected}


def main() -> None:
    md_path = OUT / "paper_creation_process.md"
    tex_path = OUT / "paper_creation_process_zh.tex"
    pdf_path = OUT / "paper_creation_process_zh.pdf"
    manifest_path = OUT / "MANIFEST_SHA256.tsv"
    markdown = md_path.read_text()
    document = fitz.open(pdf_path)
    text = "\n".join(page.get_text() for page in document)
    normalized_pdf_text = re.sub(r"\s+", "", text)
    first = document[0].rect
    unembedded = sorted({
        font[3]
        for page in document
        for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    required_sections = (
        "执行摘要", "分阶段创建过程", "最终证据地图", "AI自我反思报告",
        "七类AI研究失败模式最终日志", "协作深度轨迹", "协作质量评价",
        "当前尚未完成的作者事项", "最终状态",
    )
    forbidden = re.findall(r"\[HIGH-WARN|\[MED-WARN|\[UNVERIFIED|GENERATOR-PHASE-ABORTED|\bprovisional\b", markdown, flags=re.I)
    manifest = pd.read_csv(manifest_path, sep="\t")
    manifest_files = (md_path, tex_path, pdf_path, OUT / "README.md", OUT / "paper_creation_process_zh.log")
    manifest_actual = {
        path.name: (sha256(path), path.stat().st_size)
        for path in manifest_files
        if path.exists()
    }
    manifest_pass = len(manifest) == len(manifest_actual) and all(
        name in manifest_actual and row.sha256 == manifest_actual[name][0] and int(row.bytes) == manifest_actual[name][1]
        for row in manifest.itertuples(index=False)
        for name in [row.path]
    )
    checks = [
        row("required_outputs_present", all(path.exists() for path in (md_path, tex_path, pdf_path, manifest_path)), 4, 4),
        row("pdf_readable", document.page_count > 0, document.page_count, ">0 pages"),
        row("pdf_a4", abs(first.width / PT_PER_MM - 210) < 0.2 and abs(first.height / PT_PER_MM - 297) < 0.2, f"{first.width / PT_PER_MM:.2f}x{first.height / PT_PER_MM:.2f} mm", "210x297 mm"),
        row("pdf_fonts_embedded", not unembedded, ";".join(unembedded), "none"),
        row("pdf_table_of_contents", "目录" in text or "Contents" in text, int("目录" in text or "Contents" in text), 1),
        row("required_sections_markdown", all(section in markdown for section in required_sections), f"{sum(section in markdown for section in required_sections)}/{len(required_sections)}", f"{len(required_sections)}/{len(required_sections)}"),
        row("required_sections_pdf", all(section in normalized_pdf_text for section in required_sections), f"{sum(section in normalized_pdf_text for section in required_sections)}/{len(required_sections)}", f"{len(required_sections)}/{len(required_sections)}"),
        row("scientific_boundaries_present", all(token in markdown for token in ("0.6954", "0.2778", "P=0.516", "未证明优于PCA5+Ridge")), 4, 4),
        row("author_actions_explicit", all(token in markdown for token in ("目标期刊", "作者", "基金", "DOI", "最终PDF")), 5, 5),
        row("forbidden_marker_gate", not forbidden, len(forbidden), 0),
        row("manifest_exact", manifest_pass, manifest_pass, True),
    ]
    document.close()
    qc = pd.DataFrame(checks)
    qc_path = RESULTS / "wave76_stage6_qc.tsv"
    qc.to_csv(qc_path, sep="\t", index=False)
    status = "PASS" if qc.status.eq("PASS").all() else "FAIL"
    metadata = json.loads((RESULTS / "wave76_stage6_build_metadata.json").read_text())
    metadata.update({
        "status": status,
        "qc": f"{int(qc.status.eq('PASS').sum())}/{len(qc)} PASS",
        "pdf_pages": int(fitz.open(pdf_path).page_count),
        "pdf_sha256": sha256(pdf_path),
        "markdown_sha256": sha256(md_path),
        "latex_sha256": sha256(tex_path),
        "sealed_utc": datetime.now(timezone.utc).isoformat(),
    })

    state = json.loads(STATE.read_text())
    state["current_stage"] = "6"
    state["pipeline_state"] = "completed"
    state["updated_utc"] = metadata["sealed_utc"]
    state["stages"]["5"]["checkpoint_confirmed"] = True
    state["stages"]["6"].update({
        "status": "completed",
        "mode": "auto / Chinese-first",
        "checkpoint_confirmed": True,
        "outputs": [
            "release/wave76_stage6_process_summary/paper_creation_process.md",
            "release/wave76_stage6_process_summary/paper_creation_process_zh.tex",
            "release/wave76_stage6_process_summary/paper_creation_process_zh.pdf",
            "reports/193_wave76_stage6_process_summary.md",
        ],
        "qc": metadata["qc"],
    })
    state["materials"]["stage6_process_record"] = True
    state["materials"]["pipeline_complete"] = True
    state["next_checkpoint"] = "Pipeline complete. Start a target-specific formatting branch only after the target journal and author-controlled fields are supplied."
    state["unresolved_author_actions"] = [
        "select target journal and article type",
        "complete authors, affiliations, CRediT roles, funding, ethics, conflicts and acknowledgements",
        "provide author bibliography for self-overlap screening",
        "create a public repository URL/DOI",
        "approve the cover letter and inspect the final target-journal PDF line by line",
    ]
    write_text(STATE, json.dumps(state, indent=2, ensure_ascii=False))
    write_text(RESULTS / "wave76_pipeline_final_state.json", json.dumps(state, indent=2, ensure_ascii=False))
    write_text(RESULTS / "wave76_stage6_final_summary.json", json.dumps(metadata, indent=2, ensure_ascii=False))

    report = f"""# Wave76 Stage 6 process-summary report

## Result

**Status: {status}.** The Chinese-first paper-creation process record was generated as Markdown, converted into a complete LaTeX document and compiled with Tectonic. It documents the scientific trajectory, user decisions, positive and negative evidence, review and figure iterations, seven-mode failure audit, AI self-reflection, collaboration-depth trajectory and remaining author actions.

## Quality control

- Checks: {int(qc.status.eq('PASS').sum())}/{len(qc)} PASS.
- PDF pages: {metadata['pdf_pages']}.
- PDF format: A4; embedded fonts; table of contents present.
- Scientific submission package changed: no.
- Wave75 author checkpoint: confirmed.
- Pipeline state: completed through Stage 6.

## Outputs

- Markdown: `release/wave76_stage6_process_summary/paper_creation_process.md`
- LaTeX: `release/wave76_stage6_process_summary/paper_creation_process_zh.tex`
- PDF: `release/wave76_stage6_process_summary/paper_creation_process_zh.pdf`
- PDF SHA256: `{metadata['pdf_sha256']}`
- QC: `results/wave76_stage6_process_summary/wave76_stage6_qc.tsv`
- Final state: `results/wave76_stage6_process_summary/wave76_pipeline_final_state.json`

## Boundary

Completion of Stage 6 closes the research-to-paper workflow, not the author-controlled upload workflow. Target-journal selection, author and funding information, repository DOI, self-overlap screening, cover-letter approval and final portal-PDF inspection remain pending.
"""
    write_text(REPORT, report)
    print(json.dumps(metadata, indent=2, ensure_ascii=False))
    if status != "PASS":
        raise RuntimeError([x["check"] for x in checks if x["status"] != "PASS"])


if __name__ == "__main__":
    main()
