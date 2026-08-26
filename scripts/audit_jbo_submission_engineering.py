#!/usr/bin/env python3
"""Audit the production figures and manuscript for JBO submission engineering.

Scientific/production failures stop release. Author-controlled placeholders do not
fail the audit; they produce CONDITIONAL_GO until completed before upload.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
FIGDIR = ROOT / "figures/jbo_final"
OUT = ROOT / "results/jbo_submission_audit"
OUT.mkdir(parents=True, exist_ok=True)
PT_PER_MM = 72 / 25.4
EXPECTED_HEIGHTS = {1: 192, 2: 169, 3: 190, 4: 145, 5: 198, 6: 141, 7: 203}

checks: list[dict[str, object]] = []


def add(check_id: str, description: str, passed: bool, detail: object) -> None:
    checks.append({
        "check_id": check_id,
        "description": description,
        "status": "PASS" if passed else "FAIL",
        "detail": str(detail),
    })


def page_mm(path: Path) -> tuple[float, float]:
    with fitz.open(path) as doc:
        page = doc[0]
        return page.rect.width / PT_PER_MM, page.rect.height / PT_PER_MM


def text_sizes(path: Path) -> list[float]:
    sizes: list[float] = []
    with fitz.open(path) as doc:
        for page in doc:
            for block in page.get_text("dict").get("blocks", []):
                for line in block.get("lines", []):
                    for span in line.get("spans", []):
                        if span.get("text", "").strip():
                            sizes.append(float(span["size"]))
    return sizes


def page_text(path: Path) -> str:
    with fitz.open(path) as doc:
        return "\n".join(page.get_text() for page in doc)


def font_types(path: Path) -> set[str]:
    found: set[str] = set()
    with fitz.open(path) as doc:
        for page_no in range(len(doc)):
            for font in doc.get_page_fonts(page_no, full=True):
                found.add(str(font[2]))
    return found


# Seven final composites: existence, exact size, readable text and embedded fonts.
for number, expected_height in EXPECTED_HEIGHTS.items():
    pdf = FIGDIR / f"Figure_{number}_175mm.pdf"
    png = FIGDIR / f"Figure_{number}_175mm.png"
    add(f"FIG{number}_FILES", f"Figure {number} production PDF and 600-dpi preview exist",
        pdf.is_file() and png.is_file(), f"pdf={pdf.is_file()}; png={png.is_file()}")
    if not pdf.is_file():
        continue
    width, height = page_mm(pdf)
    add(f"FIG{number}_SIZE", f"Figure {number} is exactly 175 x {expected_height} mm",
        abs(width - 175) <= 0.05 and abs(height - expected_height) <= 0.05,
        f"{width:.3f} x {height:.3f} mm")
    sizes = text_sizes(pdf)
    minimum = min(sizes) if sizes else 0
    add(f"FIG{number}_TEXT", f"Figure {number} actual text is at least 6.5 pt",
        bool(sizes) and minimum >= 6.49, f"min={minimum:.3f} pt; spans={len(sizes)}")
    types = font_types(pdf)
    add(f"FIG{number}_FONTS", f"Figure {number} uses embedded non-Type3 fonts",
        bool(types) and "Type3" not in types and "n/a" not in types,
        sorted(types))


# Every panel must be a final-size vector source mapped back to its registered Gate source.
manifest_path = FIGDIR / "jbo_175mm_assembly_manifest.tsv"
manifest = pd.read_csv(manifest_path, sep="\t")
add("MANIFEST_33", "Assembly manifest contains all 33 production panels",
    len(manifest) == 33 and manifest[["figure", "panel"]].drop_duplicates().shape[0] == 33,
    f"rows={len(manifest)}; unique={manifest[['figure', 'panel']].drop_duplicates().shape[0]}")
production_missing = [x for x in manifest["production_source"] if not (ROOT / x).is_file()]
registered_missing = [x for x in manifest["registered_gate_source"] if not (ROOT / x).exists()]
add("PRODUCTION_SOURCES", "All 33 production panel PDFs exist",
    not production_missing, production_missing or "33/33")
add("REGISTERED_SOURCES", "All 33 production panels map to existing frozen Gate sources",
    not registered_missing, registered_missing or "33/33")
add("PANELS_FINAL_SIZE", "All production panels are already at their target physical size",
    manifest["source_is_final_size"].astype(str).str.lower().eq("true").all() and
    ((manifest["source_width_mm"] - manifest["target_width_mm"]).abs() <= 0.05).all() and
    ((manifest["source_height_mm"] - manifest["target_height_mm"]).abs() <= 0.05).all(),
    f"final_size={manifest['source_is_final_size'].astype(str).str.lower().eq('true').sum()}/33")


# Reviewer-named panel semantics and artifact removal.
panel = FIGDIR / "panels"
fig1d = page_text(panel / "Figure_1_D.pdf")
fig1f = page_text(panel / "Figure_1_F.pdf")
fig3b = page_text(panel / "Figure_3_B.pdf")
fig3d = page_text(panel / "Figure_3_D.pdf")
fig6c = page_text(panel / "Figure_6_C.pdf")
add("FIG1D_TEXT", "Figure 1D identifies the frozen 30-gene localization score",
    "Frozen 30-gene localization score" in fig1d and "core12" not in fig1d, fig1d.strip())
add("FIG1F_TEXT", "Figure 1F shows 30-gene/P7 overlap before core12 definition",
    "30-gene model overlap" in fig1f and "P7 intersection defines core12" in fig1f,
    fig1f.strip())
add("FIG3B_THRESHOLD", "Figure 3B shows frozen-threshold sensitivity and specificity",
    all(x in fig3b for x in ("Sensitivity  5/18 = 0.278", "Specificity  26/29 = 0.897")),
    "sensitivity/specifity labels present")
add("FIG3D_POSTHOC", "Figure 3D is explicitly labeled post-hoc rank sensitivity",
    "Post-hoc within-sample rank sensitivity" in fig3d, fig3d.strip())
fig5_text = "\n".join(page_text(panel / f"Figure_5_{x}.pdf") for x in "ACE")
add("FIG5_NO_PROTOTYPE_FOOTER", "Figure 5A/C/E contain no prototype audit footer",
    "Visual prototype" not in fig5_text and "prototype" not in fig5_text.lower(),
    "A/C/E clean")
add("FIG6C_COMPACT_FDR", "Figure 6C reports 0/14 centrally without repeated cell footers",
    "0/14" in fig6c and "both: no" not in fig6c.lower(), "0/14 present; repeated footer absent")


# Manuscript, abstract and assignment semantics.
manuscript = (ROOT / "manuscript/main_manuscript_v1.md").read_text(encoding="utf-8")
bilingual = (ROOT / "manuscript/bilingual_abstract_v1.md").read_text(encoding="utf-8")
assignment = pd.read_csv(ROOT / "results/manuscript/figure_assignment.tsv", sep="\t")
english = bilingual.split("## English abstract", 1)[1].split("---", 1)[0].split("**Keywords:**", 1)[0]
english = re.sub(r"\*\*[^*]+:\*\*", "", english)
words = re.findall(r"\b[A-Za-z0-9]+(?:[–-][A-Za-z0-9]+)*\b", english)
add("ABSTRACT_LIMIT", "English structured abstract is at most 250 words",
    len(words) <= 250, f"{len(words)} words")
add("ABSTRACT_SENSITIVITY", "Abstract states frozen-threshold sensitivity 0.278",
    "frozen-threshold sensitivity 0.278" in manuscript and
    "frozen-threshold sensitivity 0.278" in bilingual, "main and bilingual versions")
add("COMPETING_STUDY", "The 2026 competing study is cited and novelty is bounded",
    "10.3390/ijms27125307" in manuscript and
    "not first use of these public datasets" in manuscript,
    "Ayhan et al. 2026 plus explicit novelty boundary")
add("MICROENVIRONMENT_RESTRAINT", "Conclusion describes inferred composition rather than change",
    "microenvironmental change" not in manuscript.lower() and
    "directional differences in inferred composition" in manuscript,
    "restrained conclusion present")
main = assignment[assignment["location"] == "Main"]
msg_d = main.loc[(main["item"] == "Figure 1") & (main["panel"] == "D"), "manuscript_message"].iat[0]
msg_f = main.loc[(main["item"] == "Figure 1") & (main["panel"] == "F"), "manuscript_message"].iat[0]
add("ASSIGNMENT_FIG1", "Figure assignment preserves corrected Figure 1D/F provenance",
    "30-gene" in msg_d and "core12" not in msg_d.lower() and
    "30-gene" in msg_f and "P7" in msg_f and "define core12" in msg_f,
    f"D={msg_d}; F={msg_f}")


# Explicitly enumerate author-controlled placeholders without fabricating their values.
placeholder_pattern = re.compile(
    r"\[[^\]\n]*(?:AUTHOR|AFFILIATION|NAME|TO BE COMPLETED|TO BE VERIFIED|"
    r"CONFIRMATION REQUIRED|FUNDING AGENCY|REPOSITORY URL/DOI)[^\]\n]*\]",
    flags=re.IGNORECASE,
)
placeholders = sorted(set(placeholder_pattern.findall(manuscript)))
(OUT / "submission_placeholders.txt").write_text("\n".join(placeholders) + "\n", encoding="utf-8")

audit = pd.DataFrame(checks)
audit.to_csv(OUT / "jbo_submission_engineering_audit.tsv", sep="\t", index=False)
failed = int((audit["status"] == "FAIL").sum())
if failed:
    release_status = "FAIL"
elif placeholders:
    release_status = "CONDITIONAL_GO"
else:
    release_status = "GO"
summary = {
    "checks": len(audit),
    "passed": int((audit["status"] == "PASS").sum()),
    "failed": failed,
    "author_controlled_placeholders": len(placeholders),
    "release_status": release_status,
    "interpretation": (
        "Production and scientific checks passed; author-controlled submission fields remain."
        if release_status == "CONDITIONAL_GO" else
        "All production and submission checks passed." if release_status == "GO" else
        "One or more production/scientific checks failed."
    ),
}
(OUT / "jbo_submission_engineering_audit.json").write_text(
    json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
)
print(audit.to_string(index=False))
print(json.dumps(summary, indent=2, ensure_ascii=False))
if failed:
    raise SystemExit(1)
