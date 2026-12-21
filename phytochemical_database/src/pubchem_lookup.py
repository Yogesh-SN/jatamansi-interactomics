"""PubChem PUG REST identifier resolution.

Rules implemented (per spec: never trust the first hit blindly):
1. If a trusted InChIKey is known (COCONUT/IMPPAT), resolve CID by InChIKey
   first — that is an exact-structure lookup, not a name search.
2. Otherwise search by name. Zero CIDs -> not_found (blank CID).
3. Exactly one CID -> accept, but verify against the CID's synonym list and
   record whether our name was found among its synonyms. If a known
   molecular formula conflicts with PubChem's, downgrade to ambiguous.
4. Multiple CIDs -> fetch synonyms for each candidate (capped); accept only
   if exactly one candidate has our normalized name among its synonyms.
   Otherwise ambiguous: CID left blank and recorded for manual review.
   This is what protects against stereoisomers / salts / near-namesakes.
5. Everything is cached (JSON checkpoint) and rate-limited.
"""
from __future__ import annotations

import urllib.parse
from pathlib import Path
from typing import Optional

import requests

from common import JsonCache, logger, request_with_retries
from compound_normalization import normalize_name_key

_MAX_CID_CANDIDATES = 10


def _get_json(url: str, cfg: dict):
    resp = request_with_retries(
        "GET", url,
        delay_seconds=float(cfg.get("delay_seconds", 0.25)),
        max_retries=int(cfg.get("max_retries", 3)),
        timeout=60,
        headers={"User-Agent": cfg.get("user_agent", "phytochemical-database-pipeline/1.0"),
                 "Accept": "application/json"},
    )
    if resp.status_code == 404:
        return None, 404
    if resp.status_code != 200:
        return None, resp.status_code
    try:
        return resp.json(), 200
    except ValueError:
        return None, resp.status_code


def _cids_by_name(base: str, name: str, cfg: dict) -> list:
    quoted = urllib.parse.quote(name, safe="")
    data, status = _get_json(f"{base}/compound/name/{quoted}/cids/JSON", cfg)
    if status == 404 or not data:
        return []
    return [int(c) for c in data.get("IdentifierList", {}).get("CID", [])]


def _cids_by_inchikey(base: str, inchikey: str, cfg: dict) -> list:
    quoted = urllib.parse.quote(inchikey, safe="")
    data, status = _get_json(f"{base}/compound/inchikey/{quoted}/cids/JSON", cfg)
    if status == 404 or not data:
        return []
    return [int(c) for c in data.get("IdentifierList", {}).get("CID", [])]


def _properties(base: str, cid: int, cfg: dict) -> dict:
    data, _ = _get_json(
        f"{base}/compound/cid/{cid}/property/MolecularFormula,InChIKey,IUPACName/JSON", cfg
    )
    if data:
        props = data.get("PropertyTable", {}).get("Properties", [])
        if props:
            return props[0]
    return {}


def _synonyms(base: str, cid: int, cfg: dict) -> list:
    data, _ = _get_json(f"{base}/compound/cid/{cid}/synonyms/JSON", cfg)
    if data:
        return data.get("InformationList", {}).get("Information", [{}])[0].get("Synonym", []) if data.get("InformationList") else []
    return []


def _result(status, cid=None, formula="", inchikey="", note="", candidates=None, via="", iupac_name=""):
    return {
        "status": status,  # matched | ambiguous | not_found | unresolved
        "pubchem_id": str(cid) if cid else "",
        "formula": formula or "",
        "inchikey": inchikey or "",
        "iupac_name": iupac_name or "",
        "candidates": candidates or ([str(cid)] if cid else []),
        "note": note,
        "via": via,
    }


def resolve_one(
    base: str,
    name: str,
    inchikey: str = "",
    known_formula: str = "",
    cfg: Optional[dict] = None,
) -> dict:
    cfg = cfg or {}
    base = base.rstrip("/")
    name_key = normalize_name_key(name)

    # --- 1. Exact InChIKey resolution -------------------------------------
    if inchikey:
        cids = _cids_by_inchikey(base, inchikey, cfg)
        if len(cids) == 1:
            props = _properties(base, cids[0], cfg)
            return _result(
                "matched", cids[0],
                formula=props.get("MolecularFormula", known_formula or ""),
                inchikey=props.get("InChIKey", inchikey), iupac_name=props.get("IUPACName", ""),
                note="Resolved by exact InChIKey.", via="inchikey",
            )
        if len(cids) > 1:
            # Same InChIKey can map to several CIDs (e.g. different
            # deposited forms). Disambiguate by exact synonym if possible.
            exact = []
            if name:
                for cid in cids[:_MAX_CID_CANDIDATES]:
                    syns = _synonyms(base, cid, cfg)
                    if any(normalize_name_key(s) == name_key for s in syns):
                        exact.append(cid)
            if len(exact) == 1:
                props = _properties(base, exact[0], cfg)
                return _result(
                    "matched", exact[0],
                    formula=props.get("MolecularFormula", known_formula or ""),
                    inchikey=props.get("InChIKey", inchikey), iupac_name=props.get("IUPACName", ""),
                    note=f"InChIKey maps to {len(cids)} CIDs; one verified by exact synonym match.",
                    via="inchikey",
                )
            logger.warning("InChIKey %s maps to %d CIDs %s (%d exact-synonym matches); marking %r ambiguous",
                           inchikey, len(cids), cids, len(exact), name)
            return _result("ambiguous", note=f"InChIKey maps to multiple CIDs: {cids}",
                           candidates=[str(c) for c in cids], via="inchikey")
        logger.info("InChIKey %s for %r not in PubChem; falling back to name search", inchikey, name)

    # --- 2. Name search ----------------------------------------------------
    if not name:
        return _result("unresolved", note="No chemical name available.")
    cids = _cids_by_name(base, name, cfg)
    if not cids:
        return _result("not_found", note="No PubChem CID for this name.")
    if len(cids) == 1:
        cid = cids[0]
        props = _properties(base, cid, cfg)
        formula = props.get("MolecularFormula", "")
        if known_formula and formula and known_formula != formula:
            logger.warning(
                "Formula conflict for %r: source=%s PubChem(CID %s)=%s; "
                "marking ambiguous (possible salt/stereoisomer mismatch)",
                name, known_formula, cid, formula,
            )
            return _result("ambiguous", note=f"Formula conflict source={known_formula} pubchem={formula}",
                           candidates=[str(cid)], via="name")
        syns = _synonyms(base, cid, cfg)
        verified = any(normalize_name_key(s) == name_key for s in syns)
        return _result(
            "matched", cid, formula=formula,
            inchikey=props.get("InChIKey", ""), iupac_name=props.get("IUPACName", ""),
            note=("Single CID; name verified in PubChem synonyms." if verified
                  else "Single CID from name search; name not in returned synonym list (list may be truncated)."),
            via="name",
        )
    # Multiple candidates: require exactly one exact-synonym match.
    exact = []
    for cid in cids[:_MAX_CID_CANDIDATES]:
        syns = _synonyms(base, cid, cfg)
        if any(normalize_name_key(s) == name_key for s in syns):
            exact.append(cid)
    if len(exact) == 1:
        cid = exact[0]
        props = _properties(base, cid, cfg)
        formula = props.get("MolecularFormula", "")
        if known_formula and formula and known_formula != formula:
            return _result("ambiguous", note=f"Formula conflict source={known_formula} pubchem={formula}",
                           candidates=[str(c) for c in cids], via="name")
        return _result(
            "matched", cid, formula=formula,
            inchikey=props.get("InChIKey", ""), iupac_name=props.get("IUPACName", ""),
            note=f"One of {len(cids)} name candidates verified by exact synonym match.",
            via="name",
        )
    logger.warning("Ambiguous PubChem match for %r: CIDs=%s exact-synonym-matches=%s",
                   name, cids, exact)
    return _result(
        "ambiguous",
        note=f"{len(cids)} PubChem candidates, {len(exact)} exact-synonym matches; manual review required.",
        candidates=[str(c) for c in cids], via="name",
    )


def resolve_compounds(
    base_url: str,
    cfg: dict,
    compounds: list,
    cache_path: Path,
    max_resolve: Optional[int] = None,
) -> dict:
    """Resolve a list of {name, inchikey, formula} dicts with caching.

    Cache key: 'ik:<InChIKey>' when an InChIKey is known, else
    'name:<normalized name>'. Returns {cache_key: resolution} for everything
    resolved so far (including cached entries). ``max_resolve`` caps the
    number of NEW lookups this run (for small test runs); InChIKey-known
    compounds are resolved first.
    """
    cache = JsonCache(cache_path)
    ordered = sorted(compounds, key=lambda c: 0 if (c.get("inchikey") or "").strip() else 1)
    new_lookups = 0
    results = {}
    for comp in ordered:
        name = (comp.get("name") or "").strip()
        inchikey = (comp.get("inchikey") or "").strip()
        formula = (comp.get("formula") or "").strip()
        key = f"ik:{inchikey.upper()}" if inchikey else f"name:{normalize_name_key(name)}"
        if key in cache:
            results[key] = cache.get(key)
            continue
        if max_resolve is not None and new_lookups >= max_resolve:
            logger.info("PubChem lookup cap (%d new) reached; %r left for a later run", max_resolve, name)
            break
        if not name and not inchikey:
            continue
        try:
            res = resolve_one(base_url, name, inchikey=inchikey, known_formula=formula, cfg=cfg)
        except Exception as exc:
            logger.warning("PubChem resolution failed for %r (%s); left unresolved", name, exc)
            res = _result("unresolved", note=f"Request failed: {exc}")
        res["queried_name"] = name
        cache.set(key, res)
        results[key] = res
        new_lookups += 1
        logger.info("PubChem %r -> %s %s (%s)", name, res["status"], res["pubchem_id"], res["note"])
    return results
