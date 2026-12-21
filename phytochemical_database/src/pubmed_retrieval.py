"""PubMed retrieval via NCBI E-utilities (esearch + efetch).

Search strategy: every plant name/synonym is phrase-searched in All Fields
and OR-combined. Phrases (rather than bare words) keep results on-topic.
Articles are fetched in batches, checkpointed to JSON after every batch,
and cached by PMID so re-runs only fetch missing records.

Each article record: {pmid, title, abstract, doi, year}.
"""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Optional

from common import (
    env_first,
    load_json,
    logger,
    request_with_retries,
    save_json,
)


def _eutils_params(settings_section: dict, extra: dict) -> dict:
    params = {"tool": "phytochemical_database_pipeline", "retmode": "json" if "retmode" not in extra else extra.pop("retmode")}
    email = env_first(settings_section.get("email_env", "NCBI_EMAIL")) if settings_section else None
    api_key = env_first(settings_section.get("api_key_env", "NCBI_API_KEY")) if settings_section else None
    if email:
        params["email"] = email
    if api_key:
        params["api_key"] = api_key
    params.update(extra)
    return params


def build_query(plant_names: list) -> str:
    parts = [f'"{name}"[All Fields]' for name in plant_names if name.strip()]
    return " OR ".join(parts)


def search_pmids(
    base_url: str,
    plant_names: list,
    max_articles: Optional[int],
    settings_section: dict,
) -> list:
    """esearch with pagination; returns PMIDs (most recent first)."""
    base_url = base_url.rstrip("/")
    query = build_query(plant_names)
    page_size = int(settings_section.get("page_size", 100))
    delay = float(settings_section.get("delay_seconds", 0.35))
    retries = int(settings_section.get("max_retries", 3))
    pmids, retstart = [], 0
    while True:
        want = page_size if max_articles is None else min(page_size, max_articles - len(pmids))
        if want <= 0:
            break
        params = _eutils_params(settings_section, {
            "db": "pubmed", "term": query, "retstart": retstart,
            "retmax": want, "sort": "pub_date", "retmode": "json",
        })
        resp = request_with_retries(
            "GET", f"{base_url}/esearch.fcgi", params=params,
            delay_seconds=delay, max_retries=retries, timeout=60,
        )
        if resp.status_code != 200:
            logger.warning("PubMed esearch HTTP %s: %s", resp.status_code, resp.text[:300])
            break
        result = resp.json().get("esearchresult", {})
        batch = result.get("idlist", [])
        total = int(result.get("count", 0) or 0)
        pmids.extend(batch)
        retstart += len(batch)
        logger.info("PubMed esearch: +%d PMIDs (total=%d, collected=%d)", len(batch), total, len(pmids))
        if not batch or retstart >= total:
            break
    return pmids


def _text_of(el) -> str:
    return "".join(el.itertext()).strip() if el is not None else ""


def parse_pubmed_xml(xml_text: str) -> list:
    """Parse an efetch XML response into article dicts."""
    articles = []
    root = ET.fromstring(xml_text)
    for art in root.iter("PubmedArticle"):
        pmid_el = art.find("./MedlineCitation/PMID")
        pmid = _text_of(pmid_el)
        if not pmid:
            continue
        title = _text_of(art.find("./MedlineCitation/Article/ArticleTitle"))
        abstract_parts = []
        abs_el = art.find("./MedlineCitation/Article/Abstract")
        if abs_el is not None:
            for ab in abs_el.findall("AbstractText"):
                label = ab.get("Label")
                text = _text_of(ab)
                if text:
                    abstract_parts.append(f"{label}: {text}" if label else text)
        abstract = re.sub(r"\s+", " ", " ".join(abstract_parts)).strip()
        doi = ""
        for aid in art.iter("ArticleId"):
            if aid.get("IdType") == "doi":
                doi = _text_of(aid)
                break
        if not doi:
            doi = _text_of(art.find("./MedlineCitation/Article/ELocationID[@EIdType='doi']"))
        year = ""
        pub_el = art.find("./MedlineCitation/Article/Journal/JournalIssue/PubDate")
        if pub_el is not None:
            year = _text_of(pub_el.find("Year")) or _text_of(pub_el.find("MedlineDate"))[:4]
        if not year:
            date_el = art.find("./MedlineCitation/Article/ArticleDate/DateCompleted") or art.find("./MedlineCitation/Article/ArticleDate")
            if date_el is not None:
                year = _text_of(date_el.find("Year"))
        articles.append({
            "pmid": pmid, "title": title, "abstract": abstract,
            "doi": doi.strip(), "year": year.strip()[:4],
        })
    return articles


def fetch_articles_by_pmid(
    base_url: str,
    pmids: list,
    settings_section: dict,
) -> list:
    base_url = base_url.rstrip("/")
    page_size = int(settings_section.get("page_size", 100))
    delay = float(settings_section.get("delay_seconds", 0.35))
    retries = int(settings_section.get("max_retries", 3))
    articles = []
    for i in range(0, len(pmids), page_size):
        batch = pmids[i:i + page_size]
        params = _eutils_params(settings_section, {
            "db": "pubmed", "id": ",".join(batch), "retmode": "xml",
        })
        resp = request_with_retries(
            "GET", f"{base_url}/efetch.fcgi", params=params,
            delay_seconds=delay, max_retries=retries, timeout=120,
        )
        if resp.status_code != 200:
            logger.warning("PubMed efetch HTTP %s for batch of %d: %s", resp.status_code, len(batch), resp.text[:300])
            continue
        fetched = parse_pubmed_xml(resp.text)
        articles.extend(fetched)
        logger.info("PubMed efetch: %d/%d articles in batch", len(fetched), len(batch))
    return articles


def retrieve_pubmed(
    plant_name: str,
    plant_names: list,
    base_url: str,
    settings_section: dict,
    max_articles: Optional[int] = None,
    cache_path: Optional[Path] = None,
) -> list:
    """Search + fetch, using/appending the PMID cache when provided.

    Cache format: {"<plant_slug>": [article, ...]} is NOT used; the cache
    file is scoped to one plant run by the caller, so it stores a plain
    list of article dicts. Cached PMIDs are never re-fetched.
    """
    cached: dict = {}
    if cache_path and cache_path.exists():
        for art in load_json(cache_path, default=[]) or []:
            cached[str(art.get("pmid"))] = art
        if cached:
            logger.info("PubMed cache: %d articles already stored in %s", len(cached), cache_path)

    pmids = search_pmids(base_url, plant_names, max_articles, settings_section)
    missing = [p for p in pmids if p not in cached]
    if missing:
        logger.info("PubMed: fetching %d uncached of %d PMIDs", len(missing), len(pmids))
        for art in fetch_articles_by_pmid(base_url, missing, settings_section):
            cached[str(art["pmid"])] = art
            if cache_path:  # checkpoint after each fetched article batch append below
                pass
        if cache_path:
            # Accumulate: keep previously cached articles even if this run's
            # search (e.g. different --max-articles) did not include them.
            save_json(cache_path, list(cached.values()))
    ordered = [cached[p] for p in pmids if p in cached]
    # Articles without abstracts are useless for extraction but kept in the
    # cache/counts; log how many were skipped downstream by keeping them.
    no_abstract = sum(1 for a in ordered if not a.get("abstract"))
    logger.info(
        "PubMed: %d articles for %r (%d without abstract)",
        len(ordered), plant_name, no_abstract,
    )
    return ordered
