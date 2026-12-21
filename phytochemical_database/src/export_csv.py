"""CSV export (exact required schema) and processing summaries."""
from __future__ import annotations

import csv
from pathlib import Path

from common import logger, save_json

CSV_HEADERS = [
    "Plant Name", "Molecule Name", "Formula", "InChi Key", "IMPPAT ID",
    "COCONUT ID", "PubChem ID", "Application", "DOI",
]


def write_csv(rows: list, output_path: Path) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_HEADERS, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({h: row.get(h, "") for h in CSV_HEADERS})
    logger.info("Wrote %d rows to %s", len(rows), output_path)
    return output_path


def write_summary(summary: dict, summary_path: Path) -> Path:
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    save_json(summary_path, summary)
    logger.info("Summary for %r:", summary.get("plant_name"))
    for key in [
        "impatt_records", "coconut_records", "literature_articles_with_extractions",
        "literature_associations", "source_entities", "unique_compounds_total",
        "multi_source_entities", "output_rows", "pubchem_matched",
        "pubchem_unresolved_or_ambiguous", "compounds_with_inchikey",
        "compounds_with_pubchem_cid",
    ]:
        if key in summary:
            logger.info("  %-42s %s", key, summary[key])
    return summary_path


def write_review_file(pubchem_results: dict, entities: list, review_path: Path) -> Path:
    """Ambiguous/unresolved PubChem matches -> manual-review list."""
    ambiguous = [
        {"queried_name": r.get("queried_name", ""), "status": r.get("status"),
         "candidates": r.get("candidates", []), "note": r.get("note", "")}
        for r in pubchem_results.values()
        if r.get("status") in {"ambiguous", "not_found", "unresolved"}
    ]
    save_json(review_path, {
        "ambiguous_or_unresolved_pubchem": ambiguous,
        "count": len(ambiguous),
    })
    logger.info("Manual-review list: %d compounds -> %s", len(ambiguous), review_path)
    return review_path
