#!/usr/bin/env python3
"""Build the frozen Gate-0 cohort/sample manifests from audited public metadata.

Run from the project root with a Python environment containing the dependencies
listed in ``environment/requirements.txt``:

    python3 scripts/build_gate0_manifests.py

The script deliberately separates discovery, model-development, locked external,
spatial-concordance, and perturbational-support roles.  It does not download any
expression matrix and it never uses the external cohort for feature selection.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import re
from collections import Counter, defaultdict
from pathlib import Path

from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "metadata" / "raw"
CONFIG = ROOT / "config"
AUDIT = ROOT / "results" / "audit"

SAMPLE_COLUMNS = [
    "dataset",
    "modality",
    "repository_sample_id",
    "sample_label",
    "patient_or_case_id",
    "histology",
    "grade_raw",
    "grade_canonical",
    "anatomical_site",
    "sex",
    "age",
    "tissue_region",
    "segment_label",
    "biological_unit",
    "primary_role",
    "include_primary_contrast",
    "exclusion_reason",
    "available_mrna",
    "available_mirna",
    "available_methylation",
    "available_cna_snp",
    "access_status",
    "provenance",
]


def clean(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    return "" if text in {"", "N/A", "NA", "not available"} else text


def truth(value: bool) -> str:
    return "TRUE" if value else "FALSE"


def empty_row() -> dict[str, str]:
    return {column: "" for column in SAMPLE_COLUMNS}


def parse_geo_soft(path: Path) -> list[dict[str, object]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        text = handle.read()
    samples: list[dict[str, object]] = []
    for block in re.split(r"(?=\^SAMPLE = )", text)[1:]:
        accession_match = re.search(r"^\^SAMPLE = (.+)$", block, re.MULTILINE)
        if not accession_match:
            continue
        accession = clean(accession_match.group(1))
        fields: dict[str, list[str]] = defaultdict(list)
        for key, value in re.findall(r"^!(Sample_[^=]+) = (.*)$", block, re.MULTILINE):
            fields[key.strip()].append(clean(value))
        characteristics: dict[str, str] = {}
        for item in fields.get("Sample_characteristics_ch1", []):
            if ":" in item:
                key, value = item.split(":", 1)
                characteristics[key.strip().lower()] = clean(value)
        samples.append(
            {
                "accession": accession,
                "title": fields.get("Sample_title", [accession])[0],
                "source": fields.get("Sample_source_name_ch1", [""])[0],
                "characteristics": characteristics,
            }
        )
    return samples


def geo_rows(dataset: str) -> list[dict[str, str]]:
    path = RAW / "geo" / f"{dataset}_family.soft.gz"
    samples = parse_geo_soft(path)
    rows: list[dict[str, str]] = []
    for sample in samples:
        row = empty_row()
        c = sample["characteristics"]
        assert isinstance(c, dict)
        row.update(
            dataset=dataset,
            repository_sample_id=str(sample["accession"]),
            sample_label=str(sample["title"]),
            patient_or_case_id=str(sample["title"]),
            anatomical_site=c.get("anatomical site", ""),
            sex=c.get("patient gender", ""),
            age=c.get("patient age", ""),
            access_status="open",
            provenance=f"metadata/raw/geo/{path.name}",
        )

        if dataset == "GSE184118":
            histology = c.get("tumor type", "")
            grade = c.get("tumor grade", "")
            grade_map = {"low": "low", "medium": "intermediate", "high": "high"}
            strict_central = histology.lower() == "conventional central chondrosarcoma"
            row.update(
                modality="single-cell RNA-seq",
                histology=histology,
                grade_raw=grade,
                grade_canonical=grade_map.get(grade.lower(), grade),
                tissue_region=c.get("tissue", ""),
                biological_unit=str(sample["title"]),
                primary_role="single-cell state discovery",
                include_primary_contrast="FALSE",
                exclusion_reason=(
                    "state discovery only; too few patient-level conventional-central grade strata"
                    if strict_central
                    else "off-target histology/reference; context only"
                ),
            )
        elif dataset == "GSE299759":
            histology = c.get("disease", "")
            grade = c.get("grade", "")
            include = histology == "Con. Central CS" and grade in {"2", "3"}
            row.update(
                modality="bulk RNA-seq",
                histology=histology,
                grade_raw=grade,
                grade_canonical=f"G{grade}" if grade in {"2", "3"} else grade,
                tissue_region=c.get("cell type", ""),
                biological_unit=str(sample["title"]),
                primary_role="locked external evaluation",
                include_primary_contrast=truth(include),
                exclusion_reason=(
                    "" if include else "not an unequivocal conventional-central G2/G3 specimen"
                ),
            )
        elif dataset in {"GSE156565", "GSE248490", "GSE289237"}:
            perturbation = (
                c.get("treatment")
                or c.get("genotype")
                or re.sub(r"\s+rep\d+$", "", str(sample["title"]), flags=re.IGNORECASE)
            )
            row.update(
                modality="cell-line transcriptome perturbation",
                patient_or_case_id="SW1353",
                histology="chondrosarcoma cell line",
                tissue_region="in vitro",
                segment_label=perturbation,
                biological_unit=str(sample["accession"]),
                primary_role="orthogonal perturbational support",
                include_primary_contrast="FALSE",
                exclusion_reason="activate only if the frozen patient-derived program overlaps this target axis",
            )
        else:
            grade = c.get("grade", c.get("tumor grade", ""))
            row.update(
                modality="bulk expression microarray",
                histology=c.get("disease", c.get("tumor type", "chondrosarcoma/enchondroma context")),
                grade_raw=grade,
                grade_canonical=grade,
                biological_unit=str(sample["title"]),
                primary_role="secondary context only",
                include_primary_contrast="FALSE",
                exclusion_reason="insufficient locked G2/G3 metadata or no G3 representation",
            )
        rows.append(row)
    return rows


def read_sdrf(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def arrayexpress_rows() -> tuple[list[dict[str, str]], dict[str, set[str]]]:
    paths = {
        "methylation": RAW / "arrayexpress" / "E-MTAB-7263.sdrf.txt",
        "mrna": RAW / "arrayexpress" / "E-MTAB-7264.sdrf.txt",
        "mirna": RAW / "arrayexpress" / "E-MTAB-7265.sdrf.txt",
        "cna_snp": RAW / "arrayexpress" / "E-MTAB-8213.sdrf.txt",
    }
    records = {name: read_sdrf(path) for name, path in paths.items()}
    available = {
        name: {clean(row.get("Source Name")) for row in table if clean(row.get("Source Name"))}
        for name, table in records.items()
    }

    rows: list[dict[str, str]] = []
    for item in records["mrna"]:
        source = clean(item.get("Source Name"))
        # Preserve an explicit repository value of "N/A" so that it is not
        # conflated with the 62 truly blank grade fields.
        grade = str(item.get("Characteristics[tumor grading]", "")).strip()
        patient = clean(item.get("Characteristics[patientid]")) or source
        include = grade in {"G2", "G3"}
        row = empty_row()
        row.update(
            dataset="E-MTAB-7264_core_with_7263_7265_8213",
            modality="paired bulk mRNA/methylation/miRNA/CNA-SNP",
            repository_sample_id=clean(item.get("Assay Name")) or source,
            sample_label=source,
            patient_or_case_id=patient,
            histology=clean(item.get("Characteristics[disease]")),
            grade_raw=grade,
            grade_canonical=grade,
            biological_unit=source,
            primary_role="model development and targeted multi-omics",
            include_primary_contrast=truth(include),
            exclusion_reason=("" if include else "outside pre-specified G2-versus-G3 development contrast"),
            available_mrna=truth(source in available["mrna"]),
            available_mirna=truth(source in available["mirna"]),
            available_methylation=truth(source in available["methylation"]),
            available_cna_snp=truth(source in available["cna_snp"]),
            access_status="open",
            provenance="metadata/raw/arrayexpress/E-MTAB-7264.sdrf.txt",
        )
        rows.append(row)
    return rows, available


def hra_rows() -> list[dict[str, str]]:
    # Double-entered from Supplementary Table S1 of the HMGA2 study and checked
    # against the article's stated HRA009334 cohort composition.
    patients = [
        ("NCHS1", "adjacent non-tumor", "low grade/G1", "left humerus", "M", "24"),
        ("NCHS2", "adjacent non-tumor", "low grade/G1", "pelvis", "M", "48"),
        ("ECH1", "enchondroma", "benign", "right humerus", "F", "55"),
        ("ECH2", "enchondroma", "benign", "left humerus", "F", "58"),
        ("LCHS1", "chondrosarcoma", "low grade/G1", "left humerus", "M", "24"),
        ("LCHS2", "chondrosarcoma", "low grade/G1", "left ilium", "F", "58"),
        ("LCHS3", "chondrosarcoma", "low grade/G2", "right femur", "M", "62"),
        ("HCHS1", "mesenchymal chondrosarcoma", "high grade/mesenchymal", "pelvis", "M", "48"),
        ("HCHS2", "mesenchymal chondrosarcoma", "high grade/mesenchymal", "rib", "M", "21"),
        ("HCHS3", "dedifferentiated chondrosarcoma", "high grade/dedifferentiated", "pelvis", "F", "60"),
    ]
    rows: list[dict[str, str]] = []
    for sample, histology, grade, site, sex, age in patients:
        row = empty_row()
        row.update(
            dataset="HRA009334",
            modality="single-cell RNA-seq",
            repository_sample_id=sample,
            sample_label=sample,
            patient_or_case_id=sample,
            histology=histology,
            grade_raw=grade,
            grade_canonical=grade,
            anatomical_site=site,
            sex=sex,
            age=age,
            tissue_region="tumor/adjacent as labelled",
            biological_unit=sample,
            primary_role="cross-histology single-cell context",
            include_primary_contrast="FALSE",
            exclusion_reason="high-grade arm is mesenchymal/dedifferentiated, not conventional-central G3",
            access_status="controlled or access-unverified",
            provenance="HMGA2 article Supplementary Table S1; accession HRA009334",
        )
        rows.append(row)
    return rows


def geomx_rows() -> tuple[list[dict[str, str]], dict[str, int]]:
    path = RAW / "geomx" / "normalized raw chondrosarcoma.xlsx"
    workbook = load_workbook(path, read_only=True, data_only=True)
    matrix = workbook["TargetCountMatrix"]
    region_row = next(matrix.iter_rows(min_row=1, max_row=1, values_only=True))
    name_row = next(matrix.iter_rows(min_row=2, max_row=2, values_only=True))
    region_by_display = {
        clean(name): clean(region) for region, name in zip(region_row[1:], name_row[1:])
    }

    segment_sheet = workbook["SegmentProperties"]
    records = segment_sheet.iter_rows(values_only=True)
    header = [clean(value) for value in next(records)]
    rows: list[dict[str, str]] = []
    roi_keys: set[tuple[str, str]] = set()
    slide_keys: set[str] = set()
    regions: Counter[str] = Counter()
    for values in records:
        item = dict(zip(header, values))
        display = clean(item.get("SegmentDisplayName"))
        slide = clean(item.get("SlideName"))
        roi = clean(item.get("ROILabel"))
        segment = clean(item.get("SegmentLabel"))
        region = region_by_display.get(display, "")
        row = empty_row()
        row.update(
            dataset="GeoMx_sarcoma_manuscript",
            modality="GeoMx DSP Cancer Transcriptome Atlas targeted panel",
            repository_sample_id=display,
            sample_label=f"{slide}_ROI{roi}",
            patient_or_case_id=slide,
            histology="chondrosarcoma",
            tissue_region=region,
            segment_label=segment,
            biological_unit=slide,
            primary_role="within-case spatial concordance",
            include_primary_contrast="FALSE",
            exclusion_reason="no verified grade field; not whole-transcriptome; AOIs are nested within four cases",
            access_status="open",
            provenance="metadata/raw/geomx/normalized raw chondrosarcoma.xlsx",
        )
        rows.append(row)
        roi_keys.add((slide, roi))
        slide_keys.add(slide)
        regions[region] += 1
    target_count = workbook["TargetProperties"].max_row - 1
    stats = {
        "cases": len(slide_keys),
        "rois": len(roi_keys),
        "aois": len(rows),
        "tumor_aois": regions["tumor"],
        "peritumor_aois": regions["peritumor"],
        "targets": target_count,
    }
    return rows, stats


def write_tsv(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_data_manifest() -> None:
    columns = [
        "accession",
        "modality",
        "released_units",
        "strict_analysis_units",
        "verified_groups",
        "frozen_role",
        "access",
        "gate_status",
        "critical_limit",
        "source_url",
    ]
    rows = [
        {
            "accession": "GSE184118",
            "modality": "scRNA-seq",
            "released_units": "11 patients/samples",
            "strict_analysis_units": "6 conventional-central cases",
            "verified_groups": "central: low 3, intermediate 1, high 2; plus peripheral 1, DDCS 1, enchondroma 1, COS 1, fetal femur 1",
            "frozen_role": "state discovery only",
            "access": "open",
            "gate_status": "CONDITIONAL_PASS",
            "critical_limit": "cannot support patient-level conventional-central grade inference",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184118",
        },
        {
            "accession": "HRA009334",
            "modality": "scRNA-seq",
            "released_units": "10 patients/samples",
            "strict_analysis_units": "0 independent conventional-central G3 validation cases verified",
            "verified_groups": "adjacent 2, enchondroma 2, low-grade CHS 3, mesenchymal CHS 2, DDCS 1",
            "frozen_role": "cross-histology context only",
            "access": "controlled or access-unverified",
            "gate_status": "CONDITIONAL_PASS",
            "critical_limit": "high-grade arm is mesenchymal/dedifferentiated, not conventional-central G3",
            "source_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC13186804/",
        },
        {
            "accession": "E-MTAB-7264 + 7263 + 7265 + 8213",
            "modality": "mRNA + methylation + miRNA + CNA/SNP",
            "released_units": "164 mRNA rows",
            "strict_analysis_units": "102 core rows with a recorded grade field and four-modality pairing (97 labeled + 5 explicit N/A); primary G2/G3 n=56",
            "verified_groups": "G1 17, G2 39, G3 17, DDCS 16, benign 8, explicit N/A 5; plus 62 blank-grade extra rows",
            "frozen_role": "development cohort and targeted multi-omics",
            "access": "open",
            "gate_status": "PASS",
            "critical_limit": "CN002 methylation grade field is malformed; mRNA SDRF is canonical grade source",
            "source_url": "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-7264",
        },
        {
            "accession": "GSE299759",
            "modality": "bulk RNA-seq",
            "released_units": "54 tumors",
            "strict_analysis_units": "47 conventional-central G2/G3 tumors",
            "verified_groups": "G2 29, G3 18, ACT 3, DDCS 3, phalanx grade N/A 1",
            "frozen_role": "locked external evaluation",
            "access": "open",
            "gate_status": "PASS",
            "critical_limit": "phalanx N/A sample excluded; no feature selection/tuning/thresholding allowed",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299759",
        },
        {
            "accession": "GeoMx sarcoma-manuscript repository",
            "modality": "GeoMx DSP CTA targeted panel",
            "released_units": "4 cases; 68 ROIs; 141 AOIs; 1965 targets",
            "strict_analysis_units": "patient-aware tumor/peritumor AOIs",
            "verified_groups": "tumor 30 AOIs; peritumor 111 AOIs",
            "frozen_role": "within-case spatial concordance",
            "access": "open",
            "gate_status": "CONDITIONAL_PASS",
            "critical_limit": "not WTA; no verified grade; assay-specific QC required",
            "source_url": "https://github.com/obsidiantx/sarcoma-manuscript",
        },
        {
            "accession": "GSE156565",
            "modality": "SW1353 expression microarray perturbation",
            "released_units": "9",
            "strict_analysis_units": "siNC 3; siHIF1A 3; siEPAS1 3",
            "verified_groups": "HIF-1A and HIF-2A loss-of-function",
            "frozen_role": "orthogonal perturbational support",
            "access": "open",
            "gate_status": "PASS_IF_AXIS_SELECTED",
            "critical_limit": "cell-line support is not patient validation",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156565",
        },
        {
            "accession": "GSE248490",
            "modality": "SW1353 RNA-seq perturbation",
            "released_units": "6",
            "strict_analysis_units": "shFirefly 3; shSIRT1 3",
            "verified_groups": "SIRT1 loss-of-function",
            "frozen_role": "orthogonal perturbational support",
            "access": "open",
            "gate_status": "PASS_IF_AXIS_SELECTED",
            "critical_limit": "cell-line support is not patient validation",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248490",
        },
        {
            "accession": "GSE289237",
            "modality": "SW1353 RNA-seq perturbation",
            "released_units": "6",
            "strict_analysis_units": "control 3; HMGA2 overexpression 3",
            "verified_groups": "HMGA2 gain-of-function",
            "frozen_role": "orthogonal perturbational support",
            "access": "open",
            "gate_status": "PASS_IF_AXIS_SELECTED",
            "critical_limit": "cell-line support is not patient validation",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289237",
        },
        {
            "accession": "GSE12475",
            "modality": "bulk expression microarray",
            "released_units": "17 chondrosarcoma biopsies",
            "strict_analysis_units": "0 for G2/G3 model until grade metadata are recovered",
            "verified_groups": "grade absent from GEO SOFT",
            "frozen_role": "secondary context only",
            "access": "open",
            "gate_status": "HOLD",
            "critical_limit": "no auditable grade field in repository metadata",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12475",
        },
        {
            "accession": "GSE30835",
            "modality": "bulk expression microarray",
            "released_units": "27 tumors",
            "strict_analysis_units": "0 for G2/G3 model",
            "verified_groups": "enchondroma and mainly grade I/II chondrosarcoma; no G3",
            "frozen_role": "benign-to-low-grade/IDH context only",
            "access": "open",
            "gate_status": "CONTEXT_ONLY",
            "critical_limit": "cannot evaluate G2/G3 discrimination",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30835",
        },
    ]
    write_tsv(CONFIG / "data_manifest.tsv", rows, columns)


def write_cohort_lock() -> None:
    columns = [
        "cohort",
        "frozen_role",
        "primary_contrast",
        "allowed_uses",
        "forbidden_uses",
        "release_condition",
    ]
    rows = [
        {
            "cohort": "GSE184118",
            "frozen_role": "discovery",
            "primary_contrast": "none",
            "allowed_uses": "cell-state discovery; patient-aware pseudobulk; leave-one-patient-out state stability; program derivation",
            "forbidden_uses": "cell-level grade p-values; direct grade classifier; treating cells as independent samples",
            "release_condition": "program must be stable across patient resampling and map to bulk",
        },
        {
            "cohort": "HRA009334",
            "frozen_role": "context",
            "primary_contrast": "none",
            "allowed_uses": "cross-histology malignant/TME context; direction-only concordance",
            "forbidden_uses": "claiming conventional-central G2/G3 validation",
            "release_condition": "access obtained and raw histologies verified",
        },
        {
            "cohort": "E-MTAB four-modality core",
            "frozen_role": "development",
            "primary_contrast": "G2 (n=39) versus G3 (n=17)",
            "allowed_uses": "bulk transportability; nested feature selection; 113-pipeline benchmarking; calibration; targeted multi-omics",
            "forbidden_uses": "reporting resubstitution performance; outcome-guided feature filtering before resampling; patient leakage",
            "release_condition": "all preprocessing and feature selection occur inside inner folds; primary pipeline pre-specified",
        },
        {
            "cohort": "GSE299759",
            "frozen_role": "locked external evaluation",
            "primary_contrast": "G2 (n=29) versus G3 (n=18)",
            "allowed_uses": "one-time final discrimination, calibration and sensitivity evaluation",
            "forbidden_uses": "feature selection; algorithm choice; hyperparameter tuning; threshold selection; joint ComBat; model revision after viewing labels",
            "release_condition": "development pipeline frozen and cryptographic output hash recorded before external labels are evaluated",
        },
        {
            "cohort": "GeoMx four-case CTA",
            "frozen_role": "spatial concordance",
            "primary_contrast": "within-case tumor versus peritumor/state localization",
            "allowed_uses": "patient-aware spatial score localization; mixed model with case random effect; descriptive ROI maps",
            "forbidden_uses": "grade inference; WTA claims; treating 141 AOIs as 141 independent patients",
            "release_condition": "CTA-specific QC and target detectability rules frozen",
        },
        {
            "cohort": "GSE156565/GSE248490/GSE289237",
            "frozen_role": "perturbational support",
            "primary_contrast": "target perturbation versus matched control",
            "allowed_uses": "GSEA/score-direction test for the final frozen program",
            "forbidden_uses": "choosing the program because it fits a perturbation dataset; causal claims in patients",
            "release_condition": "dataset activated only when its target belongs to the independently frozen axis",
        },
    ]
    write_tsv(CONFIG / "cohort_lock.tsv", rows, columns)


def checks(
    gse184: list[dict[str, str]],
    gse299: list[dict[str, str]],
    e_mtab: list[dict[str, str]],
    available: dict[str, set[str]],
    geomx: dict[str, int],
    perturbation_rows: dict[str, list[dict[str, str]]],
) -> None:
    strict184 = [
        row for row in gse184 if row["histology"] == "conventional central chondrosarcoma"
    ]
    grades184 = Counter(row["grade_canonical"] for row in strict184)
    annotated = [row for row in e_mtab if row["grade_raw"]]
    g2g3 = [row for row in e_mtab if row["grade_raw"] in {"G2", "G3"}]
    paired = [
        row
        for row in annotated
        if all(
            row[column] == "TRUE"
            for column in (
                "available_mrna",
                "available_mirna",
                "available_methylation",
                "available_cna_snp",
            )
        )
    ]
    grade299 = Counter(row["grade_canonical"] for row in gse299)
    observed = {
        "GSE184118 total": len(gse184),
        "GSE184118 strict central": len(strict184),
        "GSE184118 central low/intermediate/high": f"{grades184['low']}/{grades184['intermediate']}/{grades184['high']}",
        "E-MTAB mRNA rows": len(e_mtab),
        "E-MTAB recorded-grade core": len(annotated),
        "E-MTAB core four-way paired": len(paired),
        "E-MTAB G2/G3": f"{sum(r['grade_raw']=='G2' for r in g2g3)}/{sum(r['grade_raw']=='G3' for r in g2g3)}",
        "GSE299759 total": len(gse299),
        "GSE299759 G2/G3": f"{grade299['G2']}/{grade299['G3']}",
        "GeoMx cases/ROIs/AOIs": f"{geomx['cases']}/{geomx['rois']}/{geomx['aois']}",
        "GeoMx tumor/peritumor AOIs": f"{geomx['tumor_aois']}/{geomx['peritumor_aois']}",
        "GeoMx targets": geomx["targets"],
        "GSE156565 samples": len(perturbation_rows["GSE156565"]),
        "GSE248490 samples": len(perturbation_rows["GSE248490"]),
        "GSE289237 samples": len(perturbation_rows["GSE289237"]),
    }
    expected = {
        "GSE184118 total": 11,
        "GSE184118 strict central": 6,
        "GSE184118 central low/intermediate/high": "3/1/2",
        "E-MTAB mRNA rows": 164,
        "E-MTAB recorded-grade core": 102,
        "E-MTAB core four-way paired": 102,
        "E-MTAB G2/G3": "39/17",
        "GSE299759 total": 54,
        "GSE299759 G2/G3": "29/18",
        "GeoMx cases/ROIs/AOIs": "4/68/141",
        "GeoMx tumor/peritumor AOIs": "30/111",
        "GeoMx targets": 1965,
        "GSE156565 samples": 9,
        "GSE248490 samples": 6,
        "GSE289237 samples": 6,
    }
    rows = []
    for item, value in observed.items():
        status = "PASS" if str(value) == str(expected[item]) else "FAIL"
        rows.append(
            {"check": item, "observed": str(value), "expected": str(expected[item]), "status": status}
        )
    write_tsv(AUDIT / "gate0_checks.tsv", rows, ["check", "observed", "expected", "status"])
    failed = [row for row in rows if row["status"] == "FAIL"]
    if failed:
        raise RuntimeError(f"Gate-0 validation failed: {failed}")


def write_checksums() -> None:
    rows = []
    for path in sorted(RAW.rglob("*")):
        if not path.is_file():
            continue
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        rows.append(
            {
                "sha256": digest.hexdigest(),
                "bytes": str(path.stat().st_size),
                "path": str(path.relative_to(ROOT)),
            }
        )
    write_tsv(AUDIT / "raw_metadata_sha256.tsv", rows, ["sha256", "bytes", "path"])


def main() -> None:
    CONFIG.mkdir(parents=True, exist_ok=True)
    AUDIT.mkdir(parents=True, exist_ok=True)

    gse184 = geo_rows("GSE184118")
    gse299 = geo_rows("GSE299759")
    perturbations = {
        dataset: geo_rows(dataset) for dataset in ("GSE156565", "GSE248490", "GSE289237")
    }
    secondary = geo_rows("GSE12475") + geo_rows("GSE30835")
    e_mtab, available = arrayexpress_rows()
    hra = hra_rows()
    geomx, geomx_stats = geomx_rows()

    all_rows = (
        gse184
        + hra
        + e_mtab
        + gse299
        + geomx
        + perturbations["GSE156565"]
        + perturbations["GSE248490"]
        + perturbations["GSE289237"]
        + secondary
    )
    write_tsv(CONFIG / "sample_unit_map.tsv", all_rows, SAMPLE_COLUMNS)
    write_data_manifest()
    write_cohort_lock()
    checks(gse184, gse299, e_mtab, available, geomx_stats, perturbations)
    write_checksums()
    print(f"Wrote {len(all_rows)} sample/AOI rows; all Gate-0 assertions passed.")


if __name__ == "__main__":
    main()
