#!/usr/bin/env python3
"""Verify manuscript DOI metadata against Crossref and PubMed.

Writes machine-readable Phase 5 citation metadata. The script does not edit the
manuscript. Network calls are read-only and use authoritative public APIs.
"""

from __future__ import annotations

import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / os.environ.get("REFERENCE_AUDIT_MANUSCRIPT", "manuscript/main_manuscript_v1.md")
OUT_PREFIX = os.environ.get("REFERENCE_AUDIT_OUT_PREFIX", "results/manuscript/phase5_reference_metadata")
OUT_JSON = ROOT / f"{OUT_PREFIX}.json"
OUT_TSV = ROOT / f"{OUT_PREFIX}.tsv"
USER_AGENT = "chondrosarcoma-manuscript-reference-audit/1.0"


def fetch_json(url: str, timeout: int = 30) -> dict:
    last_error = None
    for attempt in range(3):
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return json.load(response)
        except Exception as exc:
            last_error = exc
            time.sleep(0.5 * (attempt + 1))
    raise last_error


def fetch_text(url: str, timeout: int = 60) -> str:
    last_error = None
    for attempt in range(3):
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return response.read().decode("utf-8")
        except Exception as exc:
            last_error = exc
            time.sleep(0.5 * (attempt + 1))
    raise last_error


def parse_references(text: str) -> list[dict]:
    reference_text = text.split("\n## References\n", 1)[1]
    matches = list(re.finditer(r"(?m)^(\d+)\.\s+(.+)$", reference_text))
    records = []
    for match in matches:
        number = int(match.group(1))
        raw = match.group(2).strip()
        doi_match = re.search(r"doi:(\S+)$", raw, flags=re.I)
        doi = doi_match.group(1).rstrip(".") if doi_match else ""
        records.append({"number": number, "raw": raw, "doi": doi})
    return records


def crossref_record(doi: str) -> dict:
    encoded = urllib.parse.quote(doi, safe="")
    payload = fetch_json(f"https://api.crossref.org/works/{encoded}")
    message = payload["message"]
    published = message.get("published-print") or message.get("published-online") or message.get("issued") or {}
    date_parts = published.get("date-parts", [[]])
    year = date_parts[0][0] if date_parts and date_parts[0] else None
    return {
        "doi": message.get("DOI", doi),
        "title": (message.get("title") or [""])[0],
        "journal": (message.get("container-title") or [""])[0],
        "year": year,
        "volume": message.get("volume", ""),
        "issue": message.get("issue", ""),
        "page": message.get("page", ""),
        "article_number": message.get("article-number", ""),
        "authors": [
            {
                "family": author.get("family", ""),
                "given": author.get("given", ""),
            }
            for author in message.get("author", [])
        ],
        "type": message.get("type", ""),
        "relation": message.get("relation", {}),
        "update_to": message.get("update-to", []),
        "is_referenced_by_count": message.get("is-referenced-by-count"),
        "url": message.get("URL", ""),
    }


def pubmed_id_map(dois: list[str]) -> dict[str, dict]:
    params = urllib.parse.urlencode({"ids": ",".join(dois), "format": "json", "showaiid": "yes"})
    payload = fetch_json(f"https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?{params}")
    mapping = {}
    for record in payload.get("records", []):
        doi = record.get("doi", "").lower()
        if doi:
            mapping[doi] = record
    return mapping


def pubmed_details(pmids: list[str]) -> dict[str, dict]:
    if not pmids:
        return {}
    params = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"})
    xml_text = fetch_text(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{params}")
    root = ET.fromstring(xml_text)
    output: dict[str, dict] = {}
    for article in root.findall(".//PubmedArticle"):
        pmid = article.findtext(".//MedlineCitation/PMID", default="")
        journal = article.find(".//Article/Journal")
        journal_issue = journal.find("JournalIssue") if journal is not None else None
        pub_date = journal_issue.find("PubDate") if journal_issue is not None else None
        year = pub_date.findtext("Year", default="") if pub_date is not None else ""
        if not year and pub_date is not None:
            medline_date = pub_date.findtext("MedlineDate", default="")
            year_match = re.search(r"\b(19|20)\d{2}\b", medline_date)
            year = year_match.group(0) if year_match else ""
        authors = []
        for author in article.findall(".//Article/AuthorList/Author"):
            collective = author.findtext("CollectiveName", default="")
            if collective:
                authors.append({"collective": collective})
            else:
                authors.append(
                    {
                        "last": author.findtext("LastName", default=""),
                        "initials": author.findtext("Initials", default=""),
                    }
                )
        publication_types = [node.text or "" for node in article.findall(".//PublicationTypeList/PublicationType")]
        corrections = []
        for node in article.findall(".//CommentsCorrectionsList/CommentsCorrections"):
            corrections.append(
                {
                    "ref_type": node.attrib.get("RefType", ""),
                    "ref_source": node.findtext("RefSource", default=""),
                    "ref_pmid": node.findtext("PMID", default=""),
                }
            )
        doi = ""
        for article_id in article.findall(".//PubmedData/ArticleIdList/ArticleId"):
            if article_id.attrib.get("IdType") == "doi":
                doi = article_id.text or ""
        output[pmid] = {
            "pmid": pmid,
            "doi": doi,
            "title": "".join(article.find(".//ArticleTitle").itertext()) if article.find(".//ArticleTitle") is not None else "",
            "journal_iso": journal.findtext("ISOAbbreviation", default="") if journal is not None else "",
            "journal_title": journal.findtext("Title", default="") if journal is not None else "",
            "year": year,
            "volume": journal_issue.findtext("Volume", default="") if journal_issue is not None else "",
            "issue": journal_issue.findtext("Issue", default="") if journal_issue is not None else "",
            "pages": article.findtext(".//Article/Pagination/MedlinePgn", default=""),
            "authors": authors,
            "publication_types": publication_types,
            "comments_corrections": corrections,
        }
    return output


def main() -> None:
    references = parse_references(MANUSCRIPT.read_text())
    crossref = {}
    failures = []
    for reference in references:
        doi = reference["doi"]
        if not doi:
            failures.append({"number": reference["number"], "stage": "doi_missing"})
            continue
        try:
            crossref[doi.lower()] = crossref_record(doi)
        except Exception as exc:  # audit records failures rather than masking them
            failures.append({"number": reference["number"], "stage": "crossref", "error": repr(exc)})
        time.sleep(0.05)

    doi_list = [reference["doi"] for reference in references if reference["doi"]]
    try:
        id_map = pubmed_id_map(doi_list)
    except Exception as exc:
        id_map = {}
        failures.append({"stage": "pubmed_idconv", "error": repr(exc)})
    pmids = sorted({str(record.get("pmid", "")) for record in id_map.values() if record.get("pmid")})
    try:
        pubmed = pubmed_details(pmids)
    except Exception as exc:
        pubmed = {}
        failures.append({"stage": "pubmed_efetch", "error": repr(exc)})

    rows = []
    for reference in references:
        doi_key = reference["doi"].lower()
        id_record = id_map.get(doi_key, {})
        pmid = str(id_record.get("pmid", ""))
        cr = crossref.get(doi_key, {})
        pm = pubmed.get(pmid, {})
        retraction_flags = []
        for publication_type in pm.get("publication_types", []):
            if "retract" in publication_type.lower() or "expression of concern" in publication_type.lower():
                retraction_flags.append(f"publication_type:{publication_type}")
        for correction in pm.get("comments_corrections", []):
            if "retract" in correction.get("ref_type", "").lower() or "expression" in correction.get("ref_type", "").lower():
                retraction_flags.append(f"comments_corrections:{correction['ref_type']}")
        for update in cr.get("update_to", []):
            update_type = str(update.get("type", "")).lower()
            update_label = str(update.get("label", "")).lower()
            if any(term in f"{update_type} {update_label}" for term in ("retract", "withdraw", "expression of concern")):
                retraction_flags.append(f"crossref_update:{update.get('type') or update.get('label')}")
        rows.append(
            {
                **reference,
                "crossref_found": bool(cr),
                "crossref": cr,
                "pmid": pmid,
                "pmcid": id_record.get("pmcid", ""),
                "pubmed_found": bool(pm),
                "pubmed": pm,
                "retraction_flags": retraction_flags,
            }
        )

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps({"records": rows, "failures": failures}, indent=2, ensure_ascii=False) + "\n")
    headers = [
        "number",
        "doi",
        "crossref_found",
        "pubmed_found",
        "pmid",
        "pmcid",
        "title",
        "journal_iso",
        "year",
        "volume",
        "issue",
        "pages",
        "retraction_flags",
    ]
    lines = ["\t".join(headers)]
    for row in rows:
        pm = row["pubmed"]
        cr = row["crossref"]
        values = {
            "number": row["number"],
            "doi": row["doi"],
            "crossref_found": row["crossref_found"],
            "pubmed_found": row["pubmed_found"],
            "pmid": row["pmid"],
            "pmcid": row["pmcid"],
            "title": pm.get("title") or cr.get("title", ""),
            "journal_iso": pm.get("journal_iso") or cr.get("journal", ""),
            "year": pm.get("year") or cr.get("year", ""),
            "volume": pm.get("volume") or cr.get("volume", ""),
            "issue": pm.get("issue") or cr.get("issue", ""),
            "pages": pm.get("pages") or cr.get("page") or cr.get("article_number", ""),
            "retraction_flags": "|".join(row["retraction_flags"]),
        }
        lines.append("\t".join(str(values[header]).replace("\t", " ").replace("\n", " ") for header in headers))
    OUT_TSV.write_text("\n".join(lines) + "\n")
    print(json.dumps({"references": len(rows), "crossref_found": sum(row["crossref_found"] for row in rows), "pubmed_found": sum(row["pubmed_found"] for row in rows), "retraction_flagged": sum(bool(row["retraction_flags"]) for row in rows), "failures": failures}, ensure_ascii=False))


if __name__ == "__main__":
    main()
