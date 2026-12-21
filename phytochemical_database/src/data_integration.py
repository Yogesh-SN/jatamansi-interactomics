"""Integration of IMPPAT + COCONUT + literature extractions into CSV rows.

Identity matching (union-find over source records), in priority order:
  1. same non-blank InChIKey
  2. same confidently-resolved PubChem CID
  3. same normalized chemical name — ONLY when neither record has a
     conflicting identifier (different InChIKeys, or different CIDs, block a
     name-only merge; this prevents collapsing stereoisomers/salts that happen
     to share a common name).

Literature associations are attached afterwards using the same guards (via
the compound's resolved CID/InChIKey or normalized name). A literature
compound matching no source entity becomes its own entity — literature
records are never discarded just because PubChem/IMPPAT/COCONUT lack them.

Output rows: one per entity, except entities with literature associations
get one row per distinct (application, DOI) association. Compounds with no
literature application keep blank Application/DOI.
"""
from __future__ import annotations

from collections import defaultdict

from compound_normalization import clean_application, display_name, normalize_name_key

SOURCE_PRIORITY = {"COCONUT": 0, "IMPPAT": 1, "PubMed": 2}


class _UnionFind:
    def __init__(self, n):
        self.parent = list(range(n))

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[max(ra, rb)] = min(ra, rb)


def _pubchem_for(name: str, inchikey: str, pubchem_results: dict):
    """(resolution, cache_key) for a compound, or (None, '')."""
    if inchikey:
        key = f"ik:{inchikey.upper()}"
        if key in pubchem_results:
            return pubchem_results[key], key
    key = f"name:{normalize_name_key(name)}"
    if key in pubchem_results:
        return pubchem_results[key], key
    return None, ""


def _enrich(record: dict, pubchem_results: dict) -> dict:
    """Attach resolved PubChem CID / InChIKey / formula to a source record."""
    res, _ = _pubchem_for(record.get("compound_name", ""), record.get("inchikey", ""), pubchem_results)
    enriched = dict(record)
    enriched["_pubchem_status"] = ""
    enriched["_pubchem_formula"] = ""
    enriched["_pubchem_iupac"] = ""
    enriched["_pubchem_inchikey"] = ""
    if res:
        enriched["_pubchem_status"] = res.get("status", "")
        enriched["_pubchem_formula"] = res.get("formula", "")
        enriched["_pubchem_iupac"] = res.get("iupac_name", "")
        if res.get("status") == "matched":
            enriched["_pubchem_inchikey"] = res.get("inchikey", "")
        if res.get("status") == "matched":
            if not enriched.get("pubchem_id"):
                enriched["pubchem_id"] = res.get("pubchem_id", "")
            if not enriched.get("inchikey"):
                enriched["inchikey"] = res.get("inchikey", "")
    return enriched


def _conflicts(a: dict, b: dict) -> bool:
    ik_a, ik_b = (a.get("inchikey") or "").upper(), (b.get("inchikey") or "").upper()
    if ik_a and ik_b and ik_a != ik_b:
        return True
    cid_a, cid_b = str(a.get("pubchem_id") or ""), str(b.get("pubchem_id") or "")
    if cid_a and cid_b and cid_a != cid_b:
        return True
    return False


def build_entities(source_records: list, pubchem_results: dict) -> list:
    # Keep nameless records (e.g. COCONUT variants with name=None): they still
    # carry an InChIKey/identifier and must not be silently discarded.
    records = [
        _enrich(r, pubchem_results) for r in source_records
        if r.get("compound_name") or r.get("inchikey") or r.get("source_id")
    ]
    uf = _UnionFind(len(records))

    def union_by(key_fn, guard_name_merge=False):
        groups = defaultdict(list)
        for i, rec in enumerate(records):
            k = key_fn(rec)
            if k:
                groups[k].append(i)
        for idxs in groups.values():
            for pos in range(1, len(idxs)):
                a, b = records[idxs[0]], records[idxs[pos]]
                if guard_name_merge and _conflicts(a, b):
                    continue
                uf.union(idxs[0], idxs[pos])

    union_by(lambda r: (r.get("inchikey") or "").upper() or None)
    union_by(lambda r: str(r.get("pubchem_id") or "") or None)
    union_by(lambda r: normalize_name_key(r.get("compound_name", "")), guard_name_merge=True)

    clusters = defaultdict(list)
    for i, rec in enumerate(records):
        clusters[uf.find(i)].append(rec)
    return [_entity_from_cluster(members) for members in clusters.values()]


def _entity_from_cluster(members: list) -> dict:
    members_sorted = sorted(members, key=lambda r: SOURCE_PRIORITY.get(r.get("source", ""), 9))
    # Display name: prefer a mixed-case (non-shouted) name from the best source.
    display = ""
    for rec in members_sorted:
        cand = rec.get("compound_name", "")
        if cand and not cand.isupper():
            display = cand
            break
    if not display:
        # Fallbacks for nameless records (real source data, never invented):
        # shortest COCONUT synonym, else the IUPAC name.
        syns = [s for rec in members_sorted for s in (rec.get("synonyms") or []) if s]
        short_syns = [s for s in syns if len(s) <= 60]
        if short_syns:
            display = min(short_syns, key=len)
    if not display:
        for rec in members_sorted:
            if rec.get("iupac_name"):
                display = rec["iupac_name"]
                break
    if not display:
        # Last resort for records with no name at all in the source
        # (22 such COCONUT variants for Withania): PubChem's IUPAC name,
        # obtained during identifier resolution. Real data, not invented.
        for rec in members_sorted:
            if rec.get("_pubchem_iupac"):
                display = rec["_pubchem_iupac"]
                break
    if not display:
        display = members_sorted[0].get("compound_name", "")
    # Formula priority: PubChem (when the entity has a matched CID whose
    # InChIKey agrees or is the entity's), then COCONUT (InChI-derived), IMPPAT.
    formula = ""
    for rec in members_sorted:
        if rec.get("_pubchem_status") == "matched" and rec.get("_pubchem_formula"):
            formula = rec["_pubchem_formula"]
            break
    if not formula:
        for rec in members_sorted:
            if rec.get("formula"):
                formula = rec["formula"]
                break
    inchikey = ""
    # Prefer the PubChem-canonical InChIKey for a matched CID: sources can
    # disagree on the stereo block for the same CID (observed: IMPPAT's
    # beta-Sitosterol IK ...-OAIXMFQSA-N vs PubChem/COCONUT ...-VJSFXXLFSA-N
    # for CID 222284). PubChem is the arbiter for its own CID.
    for rec in members_sorted:
        if rec.get("_pubchem_inchikey"):
            inchikey = rec["_pubchem_inchikey"].upper()
            break
    if not inchikey:
        for rec in members_sorted:
            if rec.get("inchikey"):
                inchikey = rec["inchikey"].upper()
                break
    def joined_ids(source, match_pubchem=False):
        ids = []
        for rec in members:
            if source and rec.get("source") == source and rec.get("source_id"):
                if rec["source_id"] not in ids:
                    ids.append(rec["source_id"])
        return "; ".join(ids)
    pubchem_ids, seen = [], set()
    for rec in members:
        cid = str(rec.get("pubchem_id") or "")
        # Only keep CIDs that PubChem resolution actually matched (protects
        # against a stale/wrong CID in a source file).
        if cid and cid not in seen and rec.get("_pubchem_status") in {"matched", ""}:
            # If resolution said ambiguous/not_found for this record, the
            # enriched pubchem_id would be untouched source data; only trust
            # it when no resolution exists at all.
            if rec.get("_pubchem_status") == "ambiguous":
                continue
            seen.add(cid)
            pubchem_ids.append(cid)
    return {
        "molecule_name": display_name(display),
        "name_keys": {k for k in (normalize_name_key(r.get("compound_name", "")) for r in members) if k},
        "formula": formula,
        "inchikey": inchikey,
        "impatt_id": joined_ids("IMPPAT"),
        "coconut_id": joined_ids("COCONUT"),
        "pubchem_id": pubchem_ids[0] if pubchem_ids else "",
        "sources": sorted({r.get("source", "") for r in members if r.get("source")}),
        "associations": [],  # filled from literature: {application, doi, pmid, evidence,...}
    }


def attach_literature(entities: list, extractions: list, pubchem_results: dict) -> list:
    """Attach each literature association to a matching entity, or create a
    literature-only entity. Returns the (possibly extended) entity list."""
    by_inchikey, by_cid, by_namekey = {}, {}, {}
    for ent in entities:
        if ent["inchikey"]:
            by_inchikey.setdefault(ent["inchikey"].upper(), ent)
        if ent["pubchem_id"]:
            by_cid.setdefault(str(ent["pubchem_id"]), ent)
        for nk in ent["name_keys"]:
            by_namekey.setdefault(nk, ent)

    for ext in extractions:
        name = ext.get("chemical_name", "")
        res, _ = _pubchem_for(name, "", pubchem_results)
        cid = res.get("pubchem_id", "") if res and res.get("status") == "matched" else ""
        ikey = res.get("inchikey", "") if res and res.get("status") == "matched" else ""
        formula = res.get("formula", "") if res and res.get("status") == "matched" else ""
        target = None
        if ikey and ikey.upper() in by_inchikey:
            target = by_inchikey[ikey.upper()]
        elif cid and str(cid) in by_cid:
            target = by_cid[str(cid)]
        else:
            cand = by_namekey.get(normalize_name_key(name))
            if cand is not None:
                # Block name-only attachment across conflicting identifiers.
                if not (ikey and cand["inchikey"] and ikey.upper() != cand["inchikey"].upper()):
                    if not (cid and cand["pubchem_id"] and str(cid) != str(cand["pubchem_id"])):
                        target = cand
        if target is None:
            target = {
                "molecule_name": display_name(name),
                "name_keys": {normalize_name_key(name)},
                "formula": formula,
                "inchikey": ikey.upper() if ikey else "",
                "impatt_id": "", "coconut_id": "",
                "pubchem_id": str(cid) if cid else "",
                "sources": ["PubMed"],
                "associations": [],
            }
            entities.append(target)
            if target["inchikey"]:
                by_inchikey[target["inchikey"]] = target
            if target["pubchem_id"]:
                by_cid[target["pubchem_id"]] = target
            by_namekey.setdefault(normalize_name_key(name), target)
        if "PubMed" not in target["sources"]:
            target["sources"].append("PubMed")
        assoc = {
            "application": clean_application(ext.get("application", "")),
            "doi": (ext.get("doi") or "").strip(),
            "pmid": ext.get("pmid", ""),
            "evidence": ext.get("evidence", ""),
            "evidence_type": ext.get("evidence_type", ""),
            "extraction_method": ext.get("extraction_method", ""),
        }
        if assoc not in target["associations"]:
            target["associations"].append(assoc)
        if cid and not target["pubchem_id"]:
            target["pubchem_id"] = str(cid)
        if ikey and not target["inchikey"]:
            target["inchikey"] = ikey.upper()
        if formula and not target["formula"]:
            target["formula"] = formula
    return entities


def entities_to_rows(plant_name: str, entities: list) -> list:
    rows = []
    for ent in entities:
        base = {
            "Plant Name": plant_name,
            "Molecule Name": ent["molecule_name"],
            "Formula": ent["formula"],
            "InChi Key": ent["inchikey"],
            "IMPPAT ID": ent["impatt_id"],
            "COCONUT ID": ent["coconut_id"],
            "PubChem ID": ent["pubchem_id"],
        }
        if ent["associations"]:
            seen = set()
            for assoc in sorted(ent["associations"], key=lambda a: (a["application"].lower(), a["doi"])):
                key = (assoc["application"].lower(), assoc["doi"])
                if key in seen:
                    continue
                seen.add(key)
                rows.append({**base, "Application": assoc["application"], "DOI": assoc["doi"]})
        else:
            rows.append({**base, "Application": "", "DOI": ""})
    rows.sort(key=lambda r: r["Molecule Name"].lower())
    return rows


def integrate(
    plant_name: str,
    impatt_records: list,
    coconut_records: list,
    extractions: list,
    pubchem_results: dict,
) -> tuple:
    """Returns (rows, entities, summary_counts)."""
    entities = build_entities(list(impatt_records) + list(coconut_records), pubchem_results)
    matched_entities_before_lit = len(entities)
    entities = attach_literature(entities, extractions, pubchem_results)
    rows = entities_to_rows(plant_name, entities)
    # How many source records merged with a record from another source?
    merged = sum(1 for e in entities if len(e["sources"]) > 1 and any(
        s in {"IMPPAT", "COCONUT"} for s in e["sources"]))
    unresolved = sum(
        1 for r in pubchem_results.values()
        if r.get("status") in {"not_found", "ambiguous", "unresolved"}
    )
    summary = {
        "plant_name": plant_name,
        "impatt_records": len(impatt_records),
        "coconut_records": len(coconut_records),
        "literature_associations": len(extractions),
        "literature_articles_with_extractions": len({e.get("pmid") for e in extractions}),
        "source_entities": matched_entities_before_lit,
        "unique_compounds_total": len(entities),
        "multi_source_entities": merged,
        "output_rows": len(rows),
        "pubchem_resolved_total": len(pubchem_results),
        "pubchem_matched": sum(1 for r in pubchem_results.values() if r.get("status") == "matched"),
        "pubchem_unresolved_or_ambiguous": unresolved,
        "compounds_with_inchikey": sum(1 for e in entities if e["inchikey"]),
        "compounds_with_pubchem_cid": sum(1 for e in entities if e["pubchem_id"]),
        "compounds_with_impatt_id": sum(1 for e in entities if e["impatt_id"]),
        "compounds_with_coconut_id": sum(1 for e in entities if e["coconut_id"]),
    }
    return rows, entities, summary
