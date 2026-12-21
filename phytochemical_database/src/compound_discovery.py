"""Cheap discovery of NEW compounds in PubMed abstracts (no paid LLM).

Cascade (cheapest first, each step filters the next):
  1. Europe PMC Annotations API (free, no key): chemicals already tagged in
     each article (surface form + normalized name + ChEBI URI), batched by
     PMID. This replaces "LLM reads every abstract" with a lookup.
  2. Keep only chemicals whose normalized name is NOT already known for
     this plant (not in IMPPAT/COCONUT records, their synonyms, the
     existing CSV compound names, or prior extractions). Abbreviations are
     expanded via "Full Name (ABBR)" definitions found in the text.
  3. Verify the name occurs verbatim in title/abstract, drop lab
     reagents/solvents via a stoplist, then assign an application ONLY when
     a sentence containing the compound also contains an application
     keyword (same conservative mapping as the heuristic extractor).
     Candidates without such a sentence are recorded as
     "candidates_without_application" for later (optional) LLM review —
     they never become associations.

Output records use the standard extraction format, with
extraction_method="europepmc_annotations+keyword_heuristic", so they flow
through the existing PubChem resolution and integration stages unchanged.
An optional local Ollama model remains available via the extraction stage
for users who want LLM confirmation on the small discovered subset.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Optional

from common import JsonCache, logger, request_with_retries
from compound_normalization import normalize_name_key
from phytochemical_extraction import (
    _APPLICATION_KEYWORDS,
    _EXPERIMENTAL_CUES,
    _sentences,
    _validate,
)

# Common lab reagents/solvents/buffers Europe PMC tags as "Chemicals";
# these are assay conditions, not phytochemicals under study.
_REAGENT_STOPLIST = {
    normalize_name_key(x) for x in [
        "DMSO", "dimethyl sulfoxide", "PBS", "phosphate-buffered saline",
        "saline", "ethanol", "methanol", "water", "distilled water",
        "chloroform", "acetone", "hexane", "petroleum ether", "tween",
        "tween 20", "triton x-100", "sodium chloride", "hydrochloric acid",
        "sodium hydroxide", "acetic acid", "formaldehyde", "glutaraldehyde",
        "agarose", "gelatin", "bovine serum albumin", "fetal bovine serum",
        "penicillin", "streptomycin", "trypsin", "paraformaldehyde",
        "kbr", "nacl", "kcl", "cacl2", "mgso4", "h2o2", "hydrogen peroxide",
        "tris", "edta", "sds", "bradford reagent", "mtt",
    ]
}

_ABBR_DEF_RE = re.compile(r"([A-Za-z][A-Za-z0-9\- ]{2,80}?)\s*\(([A-Z][A-Za-z0-9\-]{1,9})\)")

# Generic chemical classes / elements tagged by Europe PMC — not specific
# phytochemicals, so they never become "new compound" associations.
_GENERIC_CLASS_STOPLIST = {
    normalize_name_key(x) for x in [
        "lipid", "lipids", "flavonoid", "flavonoids", "carotenoid", "carotenoids",
        "alkaloid", "alkaloids", "terpene", "terpenes", "terpenoid", "terpenoids",
        "steroid", "steroids", "glycoside", "glycosides", "polyphenol", "polyphenols",
        "tannin", "tannins", "saponin", "saponins", "polysaccharide", "polysaccharides",
        "amino acid", "amino acids", "mineral", "minerals", "oxygen", "hydrogen",
        "carbon", "oxide", "peroxide", "chlorophyll", "lactone", "thiol",
        "phenylpropanoid", "phenylpropanoids", "jasmonates", "sterol", "sterols",
    ]
}

# Verbs/nouns that must sit between the compound name and the application
# keyword for a relation to count (co-occurrence in a sentence is not enough:
# "improved glutathione and ascorbate redox states" next to "antioxidant
# activity" does not attribute that activity to glutathione).
_RELATION_CUES = (
    "activity", "activities", "effect", "effects", "induced", "induces",
    "inhibited", "inhibits", "exhibited", "showed", "demonstrated",
    "mediated", "protect", "enhanced", "suppressed", "scaveng",
    "investigated", "evaluated", "studied", "tested", "treatment",
    "administered", "ameliorat", "prevented", "reduced", "is a", "was a",
    "action of", "potential of",
)


def _has_application_relation(sentence: str, needles: set, keyword_pat: str, is_title: bool = False) -> bool:
    """Stronger-than-co-occurrence attribution check for one sentence."""
    low = sentence.lower()
    for needle in needles:
        if not needle:
            continue
        name_pat = r"\b" + re.escape(needle) + r"\b"
        # "activity/effect of <compound>" construction anywhere in sentence.
        if re.search(r"\b(activity|activities|effect|effects|action|potential)\s+(of|by)\s+" + name_pat, low):
            return True
        for m in re.finditer(name_pat, low):
            window = low[m.end(): m.end() + 110]
            kw = re.search(keyword_pat, window)
            if kw and any(cue in window[:kw.start() + 1] for cue in _RELATION_CUES):
                return True
            if is_title and re.search(keyword_pat, low):
                return True
    return False


def fetch_europepmc_chemicals(
    base_url: str,
    pmids: list,
    cfg: dict,
    cache: Optional[JsonCache] = None,
) -> dict:
    """{pmid: [{exact, name, uri}]} for type=Chemicals annotations only."""
    base_url = base_url.rstrip("/")
    delay = float(cfg.get("delay_seconds", 0.2))
    retries = int(cfg.get("max_retries", 3))
    batch_size = min(int(cfg.get("batch_size", 8)), 8)  # API hard limit: 8 articleIds
    out: dict = {}
    missing = []
    for pmid in dict.fromkeys(str(p) for p in pmids if p):  # dedupe, keep order
        if cache is not None and str(pmid) in cache:
            out[str(pmid)] = cache.get(str(pmid))
        else:
            missing.append(str(pmid))
    for i in range(0, len(missing), batch_size):
        batch = missing[i:i + batch_size]
        article_ids = ",".join(f"MED:{p}" for p in batch)
        resp = request_with_retries(
            "GET",
            f"{base_url}/annotationsByArticleIds",
            params={"articleIds": article_ids, "format": "JSON"},
            delay_seconds=delay, max_retries=retries, timeout=120,
            headers={"Accept": "application/json",
                     "User-Agent": "phytochemical-database-pipeline/1.0"},
        )
        if resp.status_code != 200:
            logger.warning("Europe PMC annotations HTTP %s (batch of %d): %s",
                           resp.status_code, len(batch), resp.text[:200])
            continue
        by_pmid = {}
        for entry in resp.json() or []:
            pmid = str(entry.get("extId", ""))
            chems = []
            seen = set()
            for ann in entry.get("annotations", []) or []:
                if ann.get("type") != "Chemicals":
                    continue
                tags = ann.get("tags") or []
                name = (tags[0].get("name") if tags else "") or ann.get("exact", "")
                uri = (tags[0].get("uri") if tags else "") or ""
                key = normalize_name_key(name)
                if not key or key in seen:
                    continue
                seen.add(key)
                chems.append({"exact": ann.get("exact", ""), "name": name, "uri": uri})
            by_pmid[pmid] = chems
        for pmid in batch:
            chems = by_pmid.get(pmid, [])
            out[pmid] = chems
            if cache is not None:
                cache.set(pmid, chems)
        logger.info("Europe PMC annotations: batch of %d PMIDs done", len(batch))
    return out


def _abbreviation_map(text: str) -> dict:
    """'withaferin A (WA)' -> {'wa': 'withaferin A'} (normalized keys)."""
    mapping = {}
    for m in _ABBR_DEF_RE.finditer(text or ""):
        full, abbr = m.group(1).strip(), m.group(2).strip()
        # Take the last noun-phrase-ish tail of the match as the full name.
        tail = full.split(",")[-1].strip()
        mapping[abbr.lower()] = tail
    return mapping


def build_known_keys(records: list, extra_names: Optional[list] = None) -> set:
    keys = set()
    for rec in records or []:
        for name in [rec.get("compound_name", ""), *(rec.get("synonyms") or [])]:
            k = normalize_name_key(name)
            if k:
                keys.add(k)
    for name in extra_names or []:
        k = normalize_name_key(name)
        if k:
            keys.add(k)
    return keys


def discover_new_compounds(
    articles: list,
    known_records: list,
    known_names: list,
    europepmc_cfg: dict,
    cache_path: Optional[Path] = None,
) -> dict:
    """Run the cascade over articles. Returns
    {"associations": [...extraction-format records...],
     "candidates_without_application": [...], "articles_scanned": n}
    """
    plant_keys_note = "plant names are excluded by the caller via known_names"
    known_keys = build_known_keys(known_records, known_names)
    cache = JsonCache(cache_path) if cache_path else None
    pmids = [a.get("pmid", "") for a in articles if a.get("pmid")]
    chems_by_pmid = fetch_europepmc_chemicals(
        europepmc_cfg.get("base_url", "https://www.ebi.ac.uk/europepmc/annotations_api"),
        pmids, europepmc_cfg, cache=cache,
    )
    associations, without_app = [], []
    seen_assoc = set()
    for article in articles:
        pmid = article.get("pmid", "")
        title = article.get("title", "")
        abstract = article.get("abstract", "")
        if not abstract:
            continue
        text = f"{title} {abstract}"
        low_text = text.lower()
        abbr_map = _abbreviation_map(text)
        sentences = _sentences(text)
        for chem in chems_by_pmid.get(str(pmid), []):
            norm_name = normalize_name_key(chem["name"])
            exact = chem.get("exact", "")
            # Expand abbreviations: "WA" -> defined full name.
            display = chem["name"]
            if normalize_name_key(exact) != norm_name and exact.strip().lower() in abbr_map:
                display = abbr_map[exact.strip().lower()]
            elif norm_name in abbr_map and len(norm_name) <= 10:
                display = abbr_map[norm_name]
            display_key = normalize_name_key(display)
            #Filters: already known? reagent? plant itself? trivially short?
            if display_key in known_keys or norm_name in known_keys:
                continue
            if display_key in _REAGENT_STOPLIST or norm_name in _REAGENT_STOPLIST:
                continue
            if display_key in _GENERIC_CLASS_STOPLIST or norm_name in _GENERIC_CLASS_STOPLIST:
                continue
            if len(display_key) < 4:
                continue
            if display.lower() not in low_text and exact.lower() not in low_text:
                continue  # not verbatim in this article — do not trust it
            # Application: keyword in a sentence that mentions the compound
            # (by full name or defined abbreviation).
            needles = {display.lower(), exact.lower()}
            if exact.strip():
                needles.add(exact.strip().lower())
            found = []
            for sent in sentences:
                low = sent.lower()
                if not any(re.search(r"\b" + re.escape(n) + r"\b", low) for n in needles if n):
                    continue
                is_title_sent = sent == title.strip()
                for pat, label in _APPLICATION_KEYWORDS:
                    if re.search(pat, low) and _has_application_relation(sent, needles, pat, is_title=is_title_sent):
                        found.append({
                            "chemical_name": display,
                            "application": label,
                            "evidence": sent,
                            "evidence_type": (
                                "Experimentally investigated"
                                if any(c in low for c in _EXPERIMENTAL_CUES)
                                else "Background mention"
                            ),
                        })
            if not found:
                without_app.append({
                    "pmid": pmid, "doi": article.get("doi", ""),
                    "chemical_name": display, "chebi_uri": chem.get("uri", ""),
                    "note": plant_keys_note,
                })
                continue
            for rec in _validate(found, article, "europepmc_annotations+keyword_heuristic"):
                key = (normalize_name_key(rec["chemical_name"]), rec["application"].lower(), pmid)
                if key in seen_assoc:
                    continue
                seen_assoc.add(key)
                associations.append(rec)
    logger.info(
        "Discovery: %d new-compound associations, %d candidates without a "
        "keyword application (kept only in the checkpoint list)",
        len(associations), len(without_app),
    )
    return {
        "associations": associations,
        "candidates_without_application": without_app,
        "articles_scanned": len(articles),
        "note": plant_keys_note,
    }
