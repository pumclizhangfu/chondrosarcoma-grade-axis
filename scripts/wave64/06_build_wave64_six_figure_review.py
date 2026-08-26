#!/usr/bin/env python3
"""Assemble the approved Wave64 six-main-figure review set.

The operation is display-preserving: Figures 1, 2, 4, 5 and 6 are exact
copies of their audited sources, and Figure 3 is the user-approved Wave64 v2
candidate. No analysis, panel geometry, palette or statistical annotation is
recomputed here.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
from pathlib import Path

import fitz
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures" / "jtm_main_figures_wave64_candidate"
RESULTS = ROOT / "results" / "wave64_six_figure_release"
PT_PER_MM = 72.0 / 25.4

PDF_SOURCES = {
    1: ROOT / "figures/jtm_main_figure1_wave52/Figure_1_170x225mm_JTM_wave52_five_panel_v1.pdf",
    2: ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_2_170x225mm_JTM_wave63c_evidence_hierarchy_v1.pdf",
    3: ROOT / "figures/jtm_main_figure3_wave64_chrome_candidate/Figure_3_170x225mm_JTM_wave64_CHROME_candidate_v2.pdf",
    4: ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_4_170x225mm_JTM_wave63c_evidence_hierarchy_v1.pdf",
    5: ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_5_170x225mm_JTM_wave63c_evidence_hierarchy_v1.pdf",
    6: ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_6_170x225mm_JTM_wave63c_evidence_hierarchy_v1.pdf",
}

RASTER_SOURCES = {
    1: {
        ".png": ROOT / "figures/jtm_main_figure1_wave52/Figure_1_170x225mm_JTM_wave52_five_panel_v1.png",
        ".tiff": ROOT / "figures/jtm_main_figure1_wave52/Figure_1_170x225mm_JTM_wave52_five_panel_v1.tiff",
        ".gray.png": ROOT / "figures/jtm_main_figure1_wave52/Figure_1_wave52_grayscale_check.png",
    },
    2: {
        ".png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_2_170x225mm_JTM_wave63c_evidence_hierarchy_v1.png",
        ".tiff": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_2_170x225mm_JTM_wave63c_evidence_hierarchy_v1.tiff",
        ".gray.png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_2_wave63c_grayscale_check.png",
    },
    3: {
        ".png": ROOT / "figures/jtm_main_figure3_wave64_chrome_candidate/Figure_3_170x225mm_JTM_wave64_CHROME_candidate_v2.png",
        ".tiff": ROOT / "figures/jtm_main_figure3_wave64_chrome_candidate/Figure_3_170x225mm_JTM_wave64_CHROME_candidate_v2.tiff",
        ".gray.png": ROOT / "figures/jtm_main_figure3_wave64_chrome_candidate/Figure_3_wave64_CHROME_candidate_grayscale_check.png",
    },
    4: {
        ".png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_4_170x225mm_JTM_wave63c_evidence_hierarchy_v1.png",
        ".tiff": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_4_170x225mm_JTM_wave63c_evidence_hierarchy_v1.tiff",
        ".gray.png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_4_wave63c_grayscale_check.png",
    },
    5: {
        ".png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_5_170x225mm_JTM_wave63c_evidence_hierarchy_v1.png",
        ".tiff": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_5_170x225mm_JTM_wave63c_evidence_hierarchy_v1.tiff",
        ".gray.png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_5_wave63c_grayscale_check.png",
    },
    6: {
        ".png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_6_170x225mm_JTM_wave63c_evidence_hierarchy_v1.png",
        ".tiff": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_6_170x225mm_JTM_wave63c_evidence_hierarchy_v1.tiff",
        ".gray.png": ROOT / "figures/jtm_main_figures_wave63c_candidate/Figure_6_wave63c_grayscale_check.png",
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def destination(figure: int, suffix: str) -> Path:
    if suffix == ".gray.png":
        return OUT / f"Figure_{figure}_wave64_candidate_grayscale_check.png"
    return OUT / f"Figure_{figure}_170x225mm_JTM_wave64_candidate_v1{suffix}"


def audit_pdf(figure: int, pdf: Path) -> dict[str, object]:
    document = fitz.open(pdf)
    page = document[0]
    rect = page.rect
    spans = [
        span
        for block in page.get_text("dict")["blocks"]
        for line in block.get("lines", [])
        for span in line.get("spans", [])
    ]
    outside = [
        span for span in spans
        if span["bbox"][0] < -0.2
        or span["bbox"][1] < -0.2
        or span["bbox"][2] > rect.width + 0.2
        or span["bbox"][3] > rect.height + 0.2
    ]
    text = page.get_text()
    unembedded = sorted({
        font[3] for font in page.get_fonts(full=True)
        if font[0] == 0 or font[2] in {"Type1", "MMType1"}
    })
    minimum = min(span["size"] for span in spans if span.get("text", "").strip())
    expected_letters = "ABCDEF"[: 6 if figure == 6 else 5]
    forbidden = re.findall(r"\bprovisional\b|[\u2715\u2716\u274c]", text, flags=re.I)
    row = {
        "figure": figure,
        "single_page": document.page_count == 1,
        "width_mm": rect.width / PT_PER_MM,
        "height_mm": rect.height / PT_PER_MM,
        "dimension_pass": abs(rect.width / PT_PER_MM - 170.0) < 0.05 and abs(rect.height / PT_PER_MM - 225.0) < 0.05,
        "panel_letters_present": all(letter in text for letter in expected_letters),
        "out_of_bounds_text_count": len(outside),
        "unembedded_fonts": ";".join(unembedded),
        "minimum_text_pt": minimum,
        "minimum_text_pass": minimum >= (2.5 if figure in {1, 2} else 3.8),
        "forbidden_marker_count": len(forbidden),
        "pdf_sha256": sha256(pdf),
    }
    document.close()
    return row


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    manifest_rows: list[dict[str, object]] = []
    pdf_outputs: list[Path] = []

    for figure, source in PDF_SOURCES.items():
        if not source.exists():
            raise FileNotFoundError(source)
        target = destination(figure, ".pdf")
        shutil.copy2(source, target)
        pdf_outputs.append(target)
        manifest_rows.append({
            "figure": figure,
            "format": "pdf",
            "source": str(source.relative_to(ROOT)),
            "destination": str(target.relative_to(ROOT)),
            "source_sha256": sha256(source),
            "destination_sha256": sha256(target),
            "byte_identical": sha256(source) == sha256(target),
        })

        for suffix, raster_source in RASTER_SOURCES[figure].items():
            if not raster_source.exists():
                raise FileNotFoundError(raster_source)
            raster_target = destination(figure, suffix)
            shutil.copy2(raster_source, raster_target)
            manifest_rows.append({
                "figure": figure,
                "format": suffix.lstrip("."),
                "source": str(raster_source.relative_to(ROOT)),
                "destination": str(raster_target.relative_to(ROOT)),
                "source_sha256": sha256(raster_source),
                "destination_sha256": sha256(raster_target),
                "byte_identical": sha256(raster_source) == sha256(raster_target),
            })

    review = fitz.open()
    for pdf in pdf_outputs:
        source_doc = fitz.open(pdf)
        review.insert_pdf(source_doc)
        source_doc.close()
    review_path = OUT / "JTM_Main_Figures_1_to_6_wave64_candidate_review_copy.pdf"
    review.save(review_path, garbage=4, deflate=True)
    review.close()

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(RESULTS / "wave64_six_figure_source_manifest.tsv", sep="\t", index=False)
    qc = pd.DataFrame([audit_pdf(figure, pdf) for figure, pdf in zip(range(1, 7), pdf_outputs)])
    qc.to_csv(RESULTS / "wave64_six_figure_qc.tsv", sep="\t", index=False)

    pass_mask = (
        qc["single_page"]
        & qc["dimension_pass"]
        & qc["panel_letters_present"]
        & qc["out_of_bounds_text_count"].eq(0)
        & qc["unembedded_fonts"].fillna("").eq("")
        & qc["minimum_text_pass"]
        & qc["forbidden_marker_count"].eq(0)
    )
    if not manifest["byte_identical"].all() or not pass_mask.all():
        raise RuntimeError({
            "manifest_failures": manifest.loc[~manifest["byte_identical"]].to_dict(orient="records"),
            "qc_failures": qc.loc[~pass_mask].to_dict(orient="records"),
        })

    metadata = {
        "status": "WAVE64_SIX_FIGURE_CANDIDATE_COMPLETE",
        "statistics_refit": False,
        "palette_changed": False,
        "panel_grammar_changed": False,
        "figure3_source": str(PDF_SOURCES[3].relative_to(ROOT)),
        "figure3_replacement": "confusion matrix replaced by same-patient model30-versus-CHROME scatter",
        "evidence_boundary": "same-patient cross-omic convergence; not an independent cohort or independent validation",
        "review_copy": str(review_path.relative_to(ROOT)),
        "review_copy_sha256": sha256(review_path),
        "all_source_copies_byte_identical": True,
    }
    (RESULTS / "wave64_six_figure_build_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(review_path)
    print(qc.to_string(index=False))


if __name__ == "__main__":
    main()
