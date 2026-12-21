#!/usr/bin/env python3
"""Plant phytochemical database pipeline.

Usage (from this directory, using the project venv at ../.venv):
    python main.py --plant "Withania somnifera"
    python main.py --plant "Withania somnifera" --stage coconut
    python main.py --plant "Withania somnifera" --max-articles 20
    python main.py --plant "Withania somnifera" --impatt-file data/raw/impatt/export.csv

Stages (--stage): all | impatt | coconut | pubmed | extract | pubchem | integrate
Each stage writes a checkpoint JSON under data/processed/<plant_slug>/ and
later stages reuse checkpoints, so any single source can be refreshed
without re-running the whole pipeline. The PubChem cache lives at
data/processed/cache_pubchem.json and is shared across plants/runs.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from common import (  # noqa: E402
    OUTPUT_DIR,
    PROCESSED_DIR,
    get_synonyms,
    load_json,
    load_settings,
    logger,
    plant_dir,
    plant_slug,
    save_json,
    setup_logging,
)
from coconut_retrieval import retrieve_coconut  # noqa: E402
from compound_discovery import discover_new_compounds  # noqa: E402
from data_integration import integrate  # noqa: E402
from export_csv import write_csv, write_review_file, write_summary  # noqa: E402
from impatt_retrieval import retrieve_impatt  # noqa: E402
from phytochemical_extraction import build_candidate_names, extract_for_articles  # noqa: E402
from pubchem_lookup import resolve_compounds  # noqa: E402
from pubmed_retrieval import retrieve_pubmed  # noqa: E402


def _collect_pubchem_targets(impatt_records, coconut_records, extractions, discovered=None):
    """Unique compounds needing PubChem resolution: every chemical name from
    every source. InChIKey-bearing records are resolved first (see
    pubchem_lookup.resolve_compounds ordering)."""
    from compound_normalization import normalize_name_key

    lit_keys = {normalize_name_key(e.get("chemical_name", "")) for e in (extractions or [])}
    lit_keys |= {normalize_name_key(e.get("chemical_name", "")) for e in (discovered or [])}
    targets, seen = [], set()
    # Literature compounds first (stable sort): with a --max-pubchem cap the
    # compounds that carry DOI associations get resolved before the rest.
    source_recs = sorted(
        list(impatt_records or []) + list(coconut_records or []),
        key=lambda r: 0 if normalize_name_key(r.get("compound_name", "")) in lit_keys else 1,
    )
    for rec in source_recs:
        key = (rec.get("inchikey") or "").upper() or (rec.get("compound_name") or "").lower()
        if key and key not in seen:
            seen.add(key)
            targets.append({
                "name": rec.get("compound_name", ""),
                "inchikey": rec.get("inchikey", ""),
                "formula": rec.get("formula", ""),
            })
    for ext in list(extractions or []) + list(discovered or []):
        name = ext.get("chemical_name", "")
        key = ("name", name.lower())
        if name and key not in seen:
            seen.add(key)
            targets.append({"name": name, "inchikey": "", "formula": ""})
    return targets


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Plant phytochemical database pipeline")
    parser.add_argument("--plant", required=True, help='Scientific name, e.g. "Withania somnifera"')
    parser.add_argument("--stage", default="all",
                        choices=["all", "impatt", "coconut", "pubmed", "extract", "discover", "pubchem", "integrate"],
                        help="Run one stage (default: all). 'discover' = free Europe PMC cascade for NEW compounds not already known")
    parser.add_argument("--synonyms", default="",
                        help="Extra comma-separated scientific synonyms for this plant")
    parser.add_argument("--max-articles", type=int, default=None,
                        help="Cap on PubMed articles (use a small number for test runs)")
    parser.add_argument("--impatt-file", default=None,
                        help="Local IMPPAT CSV/Excel export to import")
    parser.add_argument("--impatt-assume-plant", action="store_true",
                        help="Accept an IMPPAT file with no plant column as already filtered to --plant")
    parser.add_argument("--impatt-local-only", action="store_true",
                        help="Use only IMPPAT bulk TSVs already in data/raw/impatt/ (no download)")
    parser.add_argument("--coconut-file", default=None,
                        help="Local COCONUT CSV to import instead of the API")
    parser.add_argument("--max-pubchem", type=int, default=None,
                        help="Cap on NEW PubChem lookups this run (test runs; cache makes later runs cheap)")
    parser.add_argument("--skip-pubchem", action="store_true",
                        help="Skip PubChem resolution (uses only the existing cache)")
    parser.add_argument("--reextract", action="store_true",
                        help="Discard previous extraction checkpoint (e.g. heuristic results) before extracting")
    parser.add_argument("--output", default=None, help="Output CSV path")
    args = parser.parse_args(argv)

    settings = load_settings()
    slug = plant_slug(args.plant)
    pdir = plant_dir(args.plant)
    setup_logging(pdir / "pipeline.log")
    cli_synonyms = [s.strip() for s in args.synonyms.split(",") if s.strip()]
    plant_names = get_synonyms(settings, args.plant, cli_synonyms)
    logger.info("Plant: %r (search names: %s)", args.plant, plant_names)
    logger.info("Stage: %s | checkpoint dir: %s", args.stage, pdir)

    ck = {
        "impatt": pdir / "impatt_records.json",
        "coconut": pdir / "coconut_records.json",
        "pubmed": pdir / "pubmed_articles.json",
        "extractions": pdir / "extractions.json",
        "evidence": pdir / "evidence.json",
        "discovered": pdir / "discovered_compounds.json",
        "europepmc_cache": pdir / "europepmc_cache.json",
        "pubchem": PROCESSED_DIR / "cache_pubchem.json",
    }
    want = lambda s: args.stage == "all" or args.stage == s  # noqa: E731

    # ---- IMPPAT -----------------------------------------------------------
    impatt_records = load_json(ck["impatt"], default=[]) or []
    if want("impatt"):
        impatt_cfg = settings.get("impatt", {})
        impatt_records = retrieve_impatt(
            args.plant, plant_names,
            impatt_file=Path(args.impatt_file) if args.impatt_file else None,
            assume_plant_if_missing=args.impatt_assume_plant,
            allow_download=not args.impatt_local_only,
            base_url=impatt_cfg.get("base_url", "https://cb.imsc.res.in/imppat"),
        )
        save_json(ck["impatt"], impatt_records)
    logger.info("IMPPAT records: %d", len(impatt_records))

    # ---- COCONUT ----------------------------------------------------------
    coconut_records = load_json(ck["coconut"], default=[]) or []
    if want("coconut"):
        cfg = settings.get("coconut", {})
        coconut_records = retrieve_coconut(
            args.plant, plant_names,
            base_url=cfg.get("base_url", "https://coconut.naturalproducts.net"),
            page_size=int(cfg.get("page_size", 100)),
            delay_seconds=float(cfg.get("delay_seconds", 0.30)),
            max_retries=int(cfg.get("max_retries", 3)),
            local_file=Path(args.coconut_file) if args.coconut_file else None,
        )
        save_json(ck["coconut"], coconut_records)
    logger.info("COCONUT records: %d", len(coconut_records))

    # ---- PubMed -----------------------------------------------------------
    articles = load_json(ck["pubmed"], default=[]) or []
    if want("pubmed"):
        cfg = settings.get("pubmed", {})
        articles = retrieve_pubmed(
            args.plant, plant_names,
            base_url=cfg.get("base_url", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"),
            settings_section=cfg,
            max_articles=args.max_articles,
            cache_path=ck["pubmed"],
        )
        save_json(ck["pubmed"], articles)
    logger.info("PubMed articles: %d", len(articles))

    # ---- Literature extraction -------------------------------------------
    extractions = load_json(ck["extractions"], default=[]) or []
    if want("extract"):
        if args.reextract:
            for stale in (ck["extractions"], ck["evidence"]):
                stale.unlink(missing_ok=True)
            extractions = []
            logger.info("--reextract: cleared previous extraction checkpoint")
        candidates = build_candidate_names(impatt_records + coconut_records, plant_names)
        try:
            extractions = extract_for_articles(
                articles, args.plant, settings.get("llm", {}),
                candidates=candidates, checkpoint_path=ck["extractions"],
            )
        except RuntimeError as exc:
            logger.error("%s", exc)
            return 2
        # Evidence file: same associations with their supporting sentences.
        save_json(ck["evidence"], extractions)
    logger.info("Literature compound-application associations: %d", len(extractions))

    # ---- Discover NEW compounds (free Europe PMC cascade, no LLM) -------
    discovered = load_json(ck["discovered"], default={}) or {}
    discovered_associations = discovered.get("associations", []) if isinstance(discovered, dict) else []
    if want("discover"):
        known_names = list(plant_names) + [e.get("chemical_name", "") for e in extractions]
        discovered = discover_new_compounds(
            articles,
            known_records=list(impatt_records) + list(coconut_records),
            known_names=known_names,
            europepmc_cfg=settings.get("europepmc", {}),
            cache_path=ck["europepmc_cache"],
        )
        discovered_associations = discovered.get("associations", [])
        save_json(ck["discovered"], discovered)
    logger.info("Discovered NEW-compound associations: %d", len(discovered_associations))

    # ---- PubChem ----------------------------------------------------------
    pubchem_results = load_json(ck["pubchem"], default={}) or {}
    if want("pubchem") and not args.skip_pubchem:
        cfg = settings.get("pubchem", {})
        targets = _collect_pubchem_targets(impatt_records, coconut_records, extractions, discovered_associations)
        logger.info("PubChem: %d unique compounds to resolve", len(targets))
        pubchem_results = resolve_compounds(
            cfg.get("base_url", "https://pubchem.ncbi.nlm.nih.gov/rest/pug"),
            cfg, targets, ck["pubchem"], max_resolve=args.max_pubchem,
        )
    matched = sum(1 for r in pubchem_results.values() if r.get("status") == "matched")
    logger.info("PubChem cache: %d resolved (%d matched)", len(pubchem_results), matched)

    # ---- Integrate + export ----------------------------------------------
    if want("integrate"):
        rows, _entities, summary = integrate(
            args.plant, impatt_records, coconut_records,
            list(extractions) + list(discovered_associations), pubchem_results,
        )
        summary["discovered_new_compound_associations"] = len(discovered_associations)
        summary["discovered_candidates_without_application"] = len(
            discovered.get("candidates_without_application", []) if isinstance(discovered, dict) else []
        )
        summary["pubmed_articles_processed"] = len(articles)
        summary["pubmed_articles_with_abstract"] = sum(1 for a in articles if a.get("abstract"))
        output_path = Path(args.output) if args.output else OUTPUT_DIR / "phytochemical_database.csv"
        if args.stage != "all":
            # Per-plant runs for several plants should not clobber each other
            # unless the caller asked for the default path with stage=all.
            output_path = Path(args.output) if args.output else OUTPUT_DIR / f"phytochemical_database_{slug}.csv"
        write_csv(rows, output_path)
        write_summary(summary, pdir / "summary.json")
        write_review_file(pubchem_results, _entities, pdir / "pubchem_manual_review.json")
        save_json(ck["evidence"], extractions)  # provenance: evidence sentences kept alongside
        logger.info("Done. Output: %s", output_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
