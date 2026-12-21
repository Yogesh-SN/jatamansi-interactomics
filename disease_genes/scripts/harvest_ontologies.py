#!/usr/bin/env python3
"""Ontology harvest for epilepsy/seizure disease keywords (Mondo-spine).

Downloads pinned-source OBO releases (Mondo, Human Phenotype Ontology,
Disease Ontology) from OBO Foundry PURLs, resolves a curated seed list by
exact label/synonym match in Mondo, expands Mondo descendants of the
resolved disease seeds and HP descendants of 'seizure', crosswalks
identifiers from Mondo xrefs (EFO/DOID/MeSH/ICD10/UMLS/OMIM/ORDO), and
adds Disease Ontology synonyms via DOID xrefs (ID-based, never label-merged).

Outputs (under disease_genes/data/output/):
  disease_keywords.csv               one row per (concept, term), curated export
  ontology_harvest_candidates.csv    one row per candidate concept (QA)
  ontology_harvest_review_queue.csv  unresolved/ambiguous seeds, xref gaps
  ontology_harvest_summary.md        counts, seed resolution, caveats

Stdlib only. Re-run:  python3 disease_genes/scripts/harvest_ontologies.py
(use --refresh to re-download ontologies; cached files are reused otherwise)
"""

import argparse
import csv
import re
import sys
import urllib.request
from collections import defaultdict, deque
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CACHE = ROOT / "data" / "raw" / "ontologies"
DEFAULT_OUT = ROOT / "data" / "output"

ONTOLOGY_URLS = {
    "mondo": "https://purl.obolibrary.org/obo/mondo.obo",
    "hp": "https://purl.obolibrary.org/obo/hp.obo",
    "doid": "https://purl.obolibrary.org/obo/doid.obo",
}

# --- Curated seed list (confirmed 2026-12-22) -------------------------------
CORE_SEEDS = [
    "epilepsy",
    "temporal lobe epilepsy",
    "mesial temporal lobe epilepsy",
    "drug-resistant epilepsy",
]
STAGE_SEEDS = [
    "seizure",
    "epileptic seizure",
    "recurrent seizures",
    "status epilepticus",
    "febrile seizures",
]
SYNDROME_SEEDS = [
    "Dravet syndrome",
    "Lennox-Gastaut syndrome",
    "juvenile myoclonic epilepsy",
    "childhood absence epilepsy",
    "infantile epileptic spasms syndrome",
]
PATHOLOGY_SEEDS = ["hippocampal sclerosis"]
ETIOLOGY_SEEDS = [
    "tuberous sclerosis complex",
    "traumatic brain injury",
    "stroke",
]
HP_SEED = "seizure"
# Seeds with no distinct Mondo node, mapped to the nearest Mondo concept;
# the seed phrase itself is added as a related_synonym row (manual_curated).
SEED_ALIASES = {
    "mesial temporal lobe epilepsy": "MONDO:0005115",  # temporal lobe epilepsy (MTLE-HS is a narrower subtype, MONDO:0020476)
    "drug-resistant epilepsy": "MONDO:0005027",        # epilepsy (no distinct Mondo node)
    "stroke": "MONDO:0005098",                          # stroke disorder
}
# Process/phenotype/pathology phrases that are not disease ontology nodes
# (phrase, category, tier, note); exported as flagged manual rows.
MANUAL_KEYWORDS = [
    ("epileptogenesis", "search_keyword_only", "2_seizure_stage", "Process leading to epilepsy; not a disease node"),
    ("seizure susceptibility", "search_keyword_only", "2_seizure_stage", "Phenotype/process term from draft pipeline; not a disease node"),
    ("spontaneous recurrent seizures", "search_keyword_only", "2_seizure_stage", "Chronic-epilepsy phenotype phrase; not a disease node"),
    ("recurrent seizures", "search_keyword_only", "2_seizure_stage", "No exact Mondo/HP node found in this release; covered here as a manual keyword"),
    ("hippocampal sclerosis", "pathology", "1_core", "No standalone Mondo disease node (nearest: MONDO:0020476 mesial temporal lobe epilepsy with hippocampal sclerosis); associated pathology/search anchor"),
]

STAGE_LABELS = {
    "seizure", "epileptic seizure", "recurrent seizures", "seizure disorder",
    "status epilepticus", "febrile seizure", "febrile seizures",
}

SCOPE_TO_TERM_TYPE = {
    "EXACT": "exact_synonym",
    "BROAD": "broad_synonym",
    "NARROW": "narrow_synonym",
    "RELATED": "related_synonym",
}


def norm(text):
    text = text.lower().replace("-", " ").replace("\u2013", " ").replace("\u2014", " ")
    text = re.sub(r"[^a-z0-9 ]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def download(url, dest, refresh):
    if dest.exists() and dest.stat().st_size > 0 and not refresh:
        print(f"cached: {dest} ({dest.stat().st_size:,} bytes)")
        return
    print(f"downloading {url} -> {dest}")
    req = urllib.request.Request(url, headers={"User-Agent": "jatamansi-interactomics/1.0"})
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    with urllib.request.urlopen(req, timeout=300) as resp, open(tmp, "wb") as fh:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
    tmp.rename(dest)
    print(f"  done: {dest.stat().st_size:,} bytes")


def parse_obo(path):
    """Minimal OBO [Term] parser -> (header dict, {id: term dict})."""
    header, terms = {}, {}
    current = None

    def flush():
        if current and current.get("id"):
            terms[current["id"]] = current

    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("[Term]"):
                flush()
                current = {"synonyms": [], "xrefs": [], "parents": []}
                continue
            if line.startswith("["):
                flush()
                current = None
                continue
            if current is None:
                if ":" in line:
                    k, v = line.split(":", 1)
                    header[k.strip()] = v.strip()
                continue
            if ":" not in line:
                continue
            key, val = line.split(":", 1)
            key, val = key.strip(), val.strip()
            if key == "id":
                current["id"] = val.split()[0]
            elif key == "name":
                current["name"] = val
            elif key == "alt_id":
                current.setdefault("alt_ids", []).append(val.split()[0])
            elif key == "is_obsolete":
                current["obsolete"] = val.lower() == "true"
            elif key == "is_a":
                current["parents"].append(val.split()[0])
            elif key == "xref":
                current["xrefs"].append(val.split()[0])
            elif key == "synonym":
                m = re.match(r'"((?:[^"\\]|\\.)*)"\s*(\w+)?', val)
                if m:
                    text = m.group(1).replace("\\\\", "\x00").replace('\\"', '"').replace("\x00", "\\")
                    current["synonyms"].append((text, (m.group(2) or "RELATED").upper()))
    flush()
    return header, terms


def build_children(terms):
    children = defaultdict(list)
    for tid, term in terms.items():
        if term.get("obsolete"):
            continue
        for parent in term["parents"]:
            children[parent].append(tid)
    return children


def descendants(root_id, children, terms):
    seen, queue = set(), deque(children.get(root_id, []))
    while queue:
        node = queue.popleft()
        if node in seen or terms.get(node, {}).get("obsolete"):
            continue
        seen.add(node)
        queue.extend(children.get(node, []))
    return seen


def ancestors(root_id, terms, levels=2):
    seen, frontier = set(), {root_id}
    for _ in range(levels):
        nxt = set()
        for node in frontier:
            for parent in terms.get(node, {}).get("parents", []):
                if parent in terms and not terms[parent].get("obsolete") and parent not in seen:
                    seen.add(parent)
                    nxt.add(parent)
        frontier = nxt
    return seen


def xref_map(term):
    """First xref per known prefix -> {prefix: local_id}."""
    out = {}
    known = ("EFO", "DOID", "MESH", "ICD10CM", "ICD10", "HP", "UMLS", "OMIM", "ORDO", "NCIT")
    for xref in term.get("xrefs", []):
        m = re.match(r"^([A-Za-z0-9]+):(.+)$", xref)
        if m and m.group(1).upper() in known and m.group(1).upper() not in out:
            out[m.group(1).upper()] = m.group(2)
    if "ICD10CM" in out:
        out.setdefault("ICD10", out["ICD10CM"])
    return out


def resolve_seeds(seeds, terms, ontology_name, aliases=None):
    """Exact preferred-label, else exact-synonym resolution. Returns
    ({seed: id}, review_rows, resolution_rows)."""
    by_name, by_syn = defaultdict(set), defaultdict(set)
    for tid, term in terms.items():
        if term.get("obsolete") or not term.get("name"):
            continue
        by_name[norm(term["name"])].add(tid)
        for text, _scope in term["synonyms"]:
            by_syn[norm(text)].add(tid)
    resolved, review, report = {}, [], []
    for seed in seeds:
        key = norm(seed)
        pref, syn = by_name.get(key, set()), by_syn.get(key, set())
        if len(pref) == 1:
            tid = next(iter(pref))
            resolved[seed] = tid
            report.append((seed, tid, terms[tid]["name"], "preferred_label"))
        elif len(syn) == 1:
            tid = next(iter(syn))
            resolved[seed] = tid
            report.append((seed, tid, terms[tid]["name"], "exact_synonym"))
        elif aliases and seed in aliases and aliases[seed] in terms \
                and not terms[aliases[seed]].get("obsolete"):
            # Curated nearest-concept alias wins over an ambiguous synonym hit.
            tid = aliases[seed]
            resolved[seed] = tid
            report.append((seed, tid, terms[tid]["name"], "alias_nearest_concept"))
        elif pref or syn:
            cands = sorted(pref | syn)
            report.append((seed, "", "", f"ambiguous: {'; '.join(cands)}"))
            review.append({
                "issue": "ambiguous_seed_match",
                "item": seed,
                "detail": f"{ontology_name} candidates: " + "; ".join(
                    f"{c} ({terms[c]['name']})" for c in cands if c in terms),
                "action": "adjudicate manually before inclusion",
            })
        else:
            report.append((seed, "", "", "unresolved"))
            review.append({
                "issue": "unresolved_seed",
                "item": seed,
                "detail": f"no exact label/synonym match in {ontology_name}",
                "action": "keep as manual keyword or add synonym alias after review",
            })
    return resolved, review, report


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE)
    ap.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--refresh", action="store_true", help="re-download ontologies")
    args = ap.parse_args()
    args.cache_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    paths = {}
    for name, url in ONTOLOGY_URLS.items():
        dest = args.cache_dir / f"{name}.obo"
        download(url, dest, args.refresh)
        paths[name] = dest

    mondo_hdr, mondo_all = parse_obo(paths["mondo"])
    hp_hdr, hp_all = parse_obo(paths["hp"])
    do_hdr, doid_all = parse_obo(paths["doid"])
    # Ontology files embed imported terms from other ontologies (e.g. Mondo
    # contains HP classes); restrict each to its own ID prefix so concepts
    # are never double-counted or resolved to a foreign node.
    mondo = {k: v for k, v in mondo_all.items() if k.startswith("MONDO:")}
    hp = {k: v for k, v in hp_all.items() if k.startswith("HP:")}
    doid_terms = {k: v for k, v in doid_all.items() if k.startswith("DOID:")}
    releases = {
        "Mondo": mondo_hdr.get("data-version") or mondo_hdr.get("date") or "unknown",
        "Human Phenotype Ontology": hp_hdr.get("data-version") or hp_hdr.get("date") or "unknown",
        "Disease Ontology": do_hdr.get("data-version") or do_hdr.get("date") or "unknown",
    }
    print("releases:", releases)
    mondo_children = build_children(mondo)
    hp_children = build_children(hp)

    review = []
    all_seeds = CORE_SEEDS + STAGE_SEEDS + SYNDROME_SEEDS + PATHOLOGY_SEEDS + ETIOLOGY_SEEDS
    mondo_resolved, mondo_review, mondo_report = resolve_seeds(
        all_seeds, mondo, "Mondo", aliases=SEED_ALIASES)
    alias_phrases_by_target = defaultdict(list)
    for seed, tid, _label, method in mondo_report:
        if method == "alias_nearest_concept":
            alias_phrases_by_target[tid].append(seed)
    review.extend(mondo_review)
    hp_resolved, hp_review, hp_report = resolve_seeds([HP_SEED], hp, "HP")
    review.extend(hp_review)

    def seeds_of(seed_list):
        return {mondo_resolved[s]: s for s in seed_list if s in mondo_resolved}

    core_ids = seeds_of(CORE_SEEDS)
    stage_ids = seeds_of(STAGE_SEEDS)
    syndrome_ids = seeds_of(SYNDROME_SEEDS)
    pathology_ids = seeds_of(PATHOLOGY_SEEDS)
    etiology_ids = seeds_of(ETIOLOGY_SEEDS)
    expansion_roots = set(core_ids) | set(stage_ids) | set(syndrome_ids)
    included_mondo = set(expansion_roots) | set(pathology_ids) | set(etiology_ids)
    for root in expansion_roots:
        included_mondo |= descendants(root, mondo_children, mondo)
    included_mondo = {t for t in included_mondo
                      if t in mondo and not mondo[t].get("obsolete") and mondo[t].get("name")}

    epilepsy_root = mondo_resolved.get("epilepsy")
    ctx_ancestors = ancestors(epilepsy_root, mondo) if epilepsy_root else set()

    hp_seizure = hp_resolved.get(HP_SEED)
    included_hp = set()
    if hp_seizure:
        included_hp = {hp_seizure} | descendants(hp_seizure, hp_children, hp)
        included_hp = {t for t in included_hp
                       if t in hp and not hp[t].get("obsolete") and hp[t].get("name")}

    def classify_mondo(tid):
        """(category, tier, notes)"""
        label_norm = norm(mondo[tid]["name"])
        if tid in etiology_ids:
            return "etiology", "3_reserve", f"seed: {etiology_ids[tid]} (causes epilepsy; reserve list)"
        if tid in pathology_ids:
            return "pathology", "1_core", f"seed: {pathology_ids[tid]} (associated pathology/search anchor)"
        if label_norm in STAGE_LABELS or "status epilepticus" in label_norm:
            return "seizure_stage", "2_seizure_stage", "seizure event/stage term"
        if tid in core_ids:
            return "core_disease", "1_core", f"seed: {core_ids[tid]}"
        if tid in syndrome_ids:
            return "core_disease", "3_reserve", f"seed syndrome: {syndrome_ids[tid]} (pending feasibility scoring)"
        if tid in stage_ids:
            return "seizure_stage", "2_seizure_stage", f"seed: {stage_ids[tid]}"
        return "core_disease", "3_reserve", "Mondo descendant of epilepsy/roots (pending feasibility scoring)"

    keyword_rows, candidate_rows = [], []
    term_rank = {"preferred": 0, "exact_synonym": 1, "broad_synonym": 2,
                 "narrow_synonym": 3, "related_synonym": 4, "manual_keyword": 5}

    def add_concept(concept_key, label, category, tier, notes, ids, terms_with_types,
                    source_ontology, source_release, match_method):
        seen_norm = set()
        n = 0
        for text, ttype, src_ont, src_rel, method in terms_with_types:
            if norm(text) in seen_norm:
                continue
            seen_norm.add(norm(text))
            keyword_rows.append({
                "concept_key": concept_key, "disease_label": label,
                "category": category, "tier": tier,
                "mondo_id": ids.get("MONDO", ""), "efo_id": ids.get("EFO", ""),
                "doid": ids.get("DOID", ""), "mesh_id": ids.get("MESH", ""),
                "icd10": ids.get("ICD10", ""), "hp_id": ids.get("HP", ""),
                "umls_cui": ids.get("UMLS", ""),
                "term": text, "term_type": ttype,
                "source_ontology": src_ont, "source_release": src_rel,
                "match_method": method, "notes": notes,
            })
            n += 1
        candidate_rows.append({
            "concept_key": concept_key, "disease_label": label,
            "category": category, "tier": tier,
            "disposition": "include_in_keywords",
            "mondo_id": ids.get("MONDO", ""), "efo_id": ids.get("EFO", ""),
            "doid": ids.get("DOID", ""), "mesh_id": ids.get("MESH", ""),
            "icd10": ids.get("ICD10", ""), "hp_id": ids.get("HP", ""),
            "umls_cui": ids.get("UMLS", ""),
            "match_method": match_method, "n_terms": n, "notes": notes,
        })
        return n

    missing_doid = 0
    for tid in sorted(included_mondo, key=lambda t: mondo[t]["name"].lower()):
        term = mondo[tid]
        category, tier, notes = classify_mondo(tid)
        xm = xref_map(term)
        ids = {"MONDO": tid.removeprefix("MONDO:"), "EFO": xm.get("EFO", ""),
               "DOID": xm.get("DOID", ""), "MESH": xm.get("MESH", ""),
               "ICD10": xm.get("ICD10", ""), "HP": xm.get("HP", ""),
               "UMLS": xm.get("UMLS", "")}
        match_method = "seed" if tid in expansion_roots or tid in pathology_ids or tid in etiology_ids else "descendant"
        tlist = [(term["name"], "preferred", "Mondo", releases["Mondo"], match_method)]
        for text, scope in term["synonyms"]:
            tlist.append((text, SCOPE_TO_TERM_TYPE.get(scope, "related_synonym"),
                          "Mondo", releases["Mondo"], match_method))
        for phrase in alias_phrases_by_target.get(tid, []):
            tlist.append((phrase, "related_synonym", "manual_curated",
                          "curated 2026-12-22", "seed_alias"))
        # Disease Ontology synonyms via DOID xref (ID-based only).
        if ids["DOID"]:
            do_key = "DOID:" + ids["DOID"]
            do_term = doid_terms.get(do_key)
            if do_term and not do_term.get("obsolete"):
                for text, scope in do_term["synonyms"]:
                    if scope == "EXACT":
                        tlist.append((text, "exact_synonym", "Disease Ontology",
                                      releases["Disease Ontology"], "xref_doid"))
            else:
                missing_doid += 1
                review.append({
                    "issue": "doid_xref_not_in_doid_obo",
                    "item": tid,
                    "detail": f"Mondo xref {do_key} not found (non-obsolete) in downloaded doid.obo",
                    "action": "check DO release/xref; low priority",
                })
        add_concept(tid, term["name"], category, tier, notes, ids, tlist,
                    "Mondo", releases["Mondo"], match_method)

    for tid in sorted(ctx_ancestors):
        term = mondo[tid]
        candidate_rows.append({
            "concept_key": tid, "disease_label": term.get("name", ""),
            "category": "ancestor_context", "tier": "excluded",
            "disposition": "excluded_context_only",
            "mondo_id": tid.removeprefix("MONDO:"), "efo_id": "", "doid": "",
            "mesh_id": "", "icd10": "", "hp_id": "", "umls_cui": "",
            "match_method": "ancestor", "n_terms": 0,
            "notes": "ancestor of epilepsy (context only, not a search keyword)",
        })

    for tid in sorted(included_hp, key=lambda t: hp[t]["name"].lower()):
        term = hp[tid]
        mm = "seed" if tid == hp_seizure else "descendant"
        ids = {"HP": tid.removeprefix("HP:")}
        tlist = [(term["name"], "preferred", "Human Phenotype Ontology",
                  releases["Human Phenotype Ontology"], mm)]
        for text, scope in term["synonyms"]:
            tlist.append((text, SCOPE_TO_TERM_TYPE.get(scope, "related_synonym"),
                          "Human Phenotype Ontology",
                          releases["Human Phenotype Ontology"], mm))
        add_concept(tid, term["name"], "phenotype", "2_seizure_stage",
                    "HP seizure phenotype (symptom/semiology, not a disease)",
                    ids, tlist, "Human Phenotype Ontology",
                    releases["Human Phenotype Ontology"], mm)

    for phrase, category, tier, note in MANUAL_KEYWORDS:
        slug = re.sub(r"[^a-z0-9]+", "_", phrase.lower()).strip("_")
        add_concept(f"MANUAL:{slug}", phrase, category, tier, note,
                    {}, [(phrase, "manual_keyword", "manual_curated", "2026-12-22", "manual_seed")],
                    "manual_curated", "2026-12-22", "manual_seed")

    tier_order = {"1_core": 0, "2_seizure_stage": 1, "3_reserve": 2}
    keyword_rows.sort(key=lambda r: (tier_order.get(r["tier"], 9), r["category"],
                                     r["disease_label"].lower(),
                                     term_rank.get(r["term_type"], 9), r["term"].lower()))
    candidate_rows.sort(key=lambda r: (tier_order.get(r["tier"], 9), r["category"],
                                       r["disease_label"].lower()))

    kw_fields = ["concept_key", "disease_label", "category", "tier", "mondo_id",
                 "efo_id", "doid", "mesh_id", "icd10", "hp_id", "umls_cui",
                 "term", "term_type", "source_ontology", "source_release",
                 "match_method", "notes"]
    cand_fields = ["concept_key", "disease_label", "category", "tier", "disposition",
                   "mondo_id", "efo_id", "doid", "mesh_id", "icd10", "hp_id",
                   "umls_cui", "match_method", "n_terms", "notes"]
    rev_fields = ["issue", "item", "detail", "action"]

    with open(args.output_dir / "disease_keywords.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=kw_fields)
        w.writeheader(); w.writerows(keyword_rows)
    with open(args.output_dir / "ontology_harvest_candidates.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cand_fields)
        w.writeheader(); w.writerows(candidate_rows)
    with open(args.output_dir / "ontology_harvest_review_queue.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=rev_fields)
        w.writeheader(); w.writerows(review)

    from collections import Counter
    cat_counts = Counter(r["category"] for r in candidate_rows if r["disposition"] == "include_in_keywords")
    tier_counts = Counter(r["tier"] for r in candidate_rows if r["disposition"] == "include_in_keywords")
    src_counts = Counter(r["source_ontology"] for r in keyword_rows)

    lines = [
        "# Ontology harvest summary (auto-generated)",
        "",
        f"Script: `disease_genes/scripts/harvest_ontologies.py` — Mondo-spine harvest, exact-match seeds, descendants, DOID-xref synonyms.",
        "",
        "## Ontology releases",
        "",
    ] + [f"- {k}: {v}" for k, v in releases.items()] + [
        "",
        "## Seed resolution (Mondo)",
        "",
        "| Seed | Resolved ID | Label | Method |",
        "|---|---|---|---|",
    ] + [f"| {s} | {i} | {l} | {m} |" for s, i, l, m in mondo_report] + [
        "",
        "## Seed resolution (HP)",
        "",
        "| Seed | Resolved ID | Label | Method |",
        "|---|---|---|---|",
    ] + [f"| {s} | {i} | {l} | {m} |" for s, i, l, m in hp_report] + [
        "",
        "## Counts",
        "",
        f"- Keyword rows (disease_keywords.csv): {len(keyword_rows)}",
        f"- Included concepts: {sum(cat_counts.values())} "
        f"(+ {len(ctx_ancestors)} ancestor-context rows in candidates file)",
        f"- Review-queue rows: {len(review)} (incl. {missing_doid} DOID-xref gaps)",
        "",
        "By category: " + "; ".join(f"{k}={v}" for k, v in sorted(cat_counts.items())),
        "",
        "By tier: " + "; ".join(f"{k}={v}" for k, v in sorted(tier_counts.items())),
        "",
        "Keyword rows by source: " + "; ".join(f"{k}={v}" for k, v in sorted(src_counts.items())),
        "",
        "## Caveats",
        "",
        "- MeSH/ICD10/UMLS/OMIM/ORDO/EFO IDs are taken from Mondo xrefs; MeSH entry terms are not yet harvested (deferred to PubMed-query building).",
        "- Tier is provisional: 1_core = seeds/anchors, 2_seizure_stage = seizure-stage + HP phenotypes, 3_reserve = descendants/etiologies pending GEO/PubMed feasibility scoring.",
        "- Concepts are merged only by Mondo ID / DOID xref, never by label similarity. Ambiguous/unresolved seeds are in the review queue, not guessed.",
    ]
    unresolved_mondo = [s for s, _i, _l, m in mondo_report if m == "unresolved"]
    if unresolved_mondo:
        lines.append(
            "- Mondo-unresolved seeds in this release: "
            + ", ".join(unresolved_mondo)
            + ". Where applicable these are covered as HP phenotypes (HP 'seizure' subtree/exact synonyms) or manual keyword rows; see review queue.")
    (args.output_dir / "ontology_harvest_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"\nkeyword rows: {len(keyword_rows)}; concepts: {sum(cat_counts.values())}; "
          f"review queue: {len(review)}")
    print("by category:", dict(sorted(cat_counts.items())))
    print("by tier:", dict(sorted(tier_counts.items())))
    print("by source:", dict(sorted(src_counts.items())))
    print("Mondo seed resolution:")
    for row in mondo_report:
        print(" ", row)
    print("HP seed resolution:", hp_report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
