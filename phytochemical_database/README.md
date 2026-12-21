# Plant Phytochemical Database Integration and Literature Mining

Builds a consolidated phytochemical CSV for one medicinal plant by
integrating **IMPPAT**, **COCONUT**, and **PubMed** literature,
resolving compounds through **PubChem PUG REST**, and (optionally)
extracting compound--application associations from abstracts with an
LLM.

Output columns (exact):
`Plant Name,Molecule Name,Formula,InChi Key,IMPPAT ID,COCONUT ID,PubChem ID,Application,DOI`

Missing values stay blank. Identifiers, formulas and applications are
never invented. SDF/structure work is intentionally **not** implemented
here.

## Verified data-source access (checked 2026-12-17)

  ----------------------------------------------------------------------------------------------------------
  Source                  What actually works                                        What this pipeline uses
  ----------------------- ---------------------------------------------------------- -----------------------
  COCONUT                 `POST https://coconut.naturalproducts.net/api/search` with Live `/api/search` per
                          `{"type":"tags","tagType":"organisms","query":"<name>"}`   plant (formula parsed
                          --- no auth, paginated, returns `identifier` (CNP...),     from the InChI string),
                          `name`, `standard_inchi_key`, `standard_inchi`, synonyms.  plus optional local-CSV
                          `/api/molecules/search` and `/api/organisms/search` return import
                          401 without a token. Bulk CSV ZIPs (CC0, \~200 MB) are on  (`--coconut-file`).
                          the Download page.                                         

  IMPPAT                  Official site is now **https://cb.imsc.res.in/imppat**     **Official bulk TSVs**:
                          (IMPPAT 3.0; the old `imppat.res.in` domain is NXDOMAIN).  downloaded once into
                          Its Download page publishes bulk TSVs under                `data/raw/impatt/` and
                          `/imppat/images/Batch_Download/`:                          joined (plant →
                          `Plant_Information_IMPPAT.tsv` (4,154 plants),             association → chemical)
                          `Chemical_Information_IMPPAT_Phytochemicals.tsv` (18,314   per plant;
                          compounds), `IMPPAT_Phytochemical_Plant_Association.tsv`   `--impatt-local-only`
                          (\~196k rows). License CC BY-NC-ND 4.0.                    forbids downloading. A
                                                                                     single-table user
                                                                                     CSV/XLSX export via
                                                                                     `--impatt-file` is
                                                                                     still supported.

  PubMed                  NCBI E-utilities `esearch`/`efetch` (XML) --- works,       Phrase search over
                          rate-limited.                                              plant name + synonyms;
                                                                                     checkpointed PMID
                                                                                     cache.

  PubChem                 PUG REST name/InChIKey → CID, synonyms, properties (5      InChIKey-first
                          req/s w/o key).                                            resolution, synonym
                                                                                     verification, ambiguous
                                                                                     ⇒ blank CID +
                                                                                     manual-review file.
  ----------------------------------------------------------------------------------------------------------

## Quick start

``` {.sourceCode .bash}
# from this directory, using the venv at ../.venv
python -m pip install -r requirements.txt   # one-off
cp .env.example .env                          # add LLM / NCBI keys as desired

# small test run: 15 PubMed articles, first 40 new PubChem lookups
python main.py --plant "Withania somnifera" --max-articles 15 --max-pubchem 40

# full run for one plant
python main.py --plant "Withania somnifera"

# another plant (output goes to data/output/phytochemical_database.csv;
# per-stage runs with --stage write phytochemical_database_<plant>.csv)
python main.py --plant "Ocimum tenuiflorum" --synonyms "Ocimum sanctum"
```

Run **individual stages**
(`--stage impatt|coconut|pubmed|extract|pubchem|integrate`) to refresh
one source without redoing everything. Each stage checkpoints to
`data/processed/<plant_slug>/` (`impatt_records.json`,
`coconut_records.json`, `pubmed_articles.json`, `extractions.json` +
`evidence.json`, `pubchem_manual_review.json`, `summary.json`,
`pipeline.log`). The PubChem cache (`data/processed/cache_pubchem.json`)
is shared across plants/runs, so re-runs are cheap.

## LLM extraction

Configured in `config/settings.yaml`
(`llm.provider: auto|openai|anthropic|ollama|heuristic|none`), keys only
from environment variables (`.env`). The LLM must return JSON records
`{chemical_name, application, evidence, evidence_type}`; the pipeline
then **verifies the evidence sentence occurs in the abstract**
(unverified records are dropped and logged), forces the DOI from article
metadata, and stores provenance (`extraction_method`, `pmid`) in
`extractions.json`/`evidence.json`.

If no LLM is configured/reachable and `llm.fallback_heuristic` is true,
a conservative heuristic runs instead: it only reports compounds already
known for the plant (IMPPAT/COCONUT) that appear verbatim in a sentence
containing an application keyword. Those records are labelled
`extraction_method: heuristic`. For extraction of compounds *not*
premised in IMPPAT/COCONUT (e.g. a paper studying a commercial
standard), configure an LLM provider.

## IMPPAT (bulk TSVs and file import)

Default (no flag needed): the `--stage impatt` run downloads the three
official IMPPAT 3.0 bulk TSVs from cb.imsc.res.in into
`data/raw/impatt/` (\~25 MB, once only), then joins Plant → Association
→ Chemical for the requested plant (matching scientific name or listed
synonyms). Records keep `IMPPAT3_PHYID…` IDs, standardised names,
InChIKeys, PubChem CIDs (the `CID_` prefix in the TSV is stripped) and a
representative plant part; formula is derived from the InChI (the
chemical TSV has no formula column). Use `--impatt-local-only` to forbid
downloading and use existing copies.

Verified on *Withania somnifera*: 79 phytochemicals; 51 merged with
COCONUT entities (e.g. Withaferin A now carries IMPPAT3_PHYID017104 +
CNP0331000.1 + CID 265237 on its literature rows).

Alternatively, override with your own single-table export:

``` {.sourceCode .bash}
python main.py --plant "Withania somnifera" --stage impatt \
  --impatt-file data/raw/impatt/withania_export.csv
```

Recognized columns (case/punctuation-insensitive aliases): plant name
(`Plant Name`, `scientificname`, ...), compound name (`Compound Name`,
`MoleculeName`, ...), IMPPAT ID (`IMPPAT ID`, `CompoundID`, ...),
`Formula`, `InChIKey`, `PubChem CID`. Rows are filtered to `--plant` (+
`--synonyms`). A compound-only file with no plant column requires
`--impatt-assume-plant` (explicitly asserting the file is already
restricted to that plant).

Same pattern for a local COCONUT bulk CSV: `--coconut-file`.

## Matching & quality rules

- Entities are merged by InChIKey → PubChem CID → normalized name, with
  a guard: a name-only merge never crosses conflicting InChIKeys/CIDs
  (stereoisomer & salt safety).
- PubChem: InChIKey lookup first; name search with single-CID acceptance
  (+ formula-conflict downgrade) or multi-CID exact-synonym
  disambiguation; anything uncertain ⇒ blank CID, listed in
  `pubchem_manual_review.json`.
- Literature rows: one row per compound--application--DOI association;
  non-literature compounds get one row with blank Application/DOI.
- `summary.json` reports counts per source, matched/multi-source
  entities, unique compounds, unresolved PubChem lookups and articles
  processed.

## Layout

    config/settings.yaml        data/raw/{impatt,coconut,pubmed}/   (inputs)
    data/processed/<plant>/     checkpoints, evidence, summary, review list
    data/output/                phytochemical_database.csv
    src/  impatt_retrieval.py  coconut_retrieval.py  pubmed_retrieval.py
          phytochemical_extraction.py  pubchem_lookup.py
          compound_normalization.py    data_integration.py  export_csv.py
          common.py  (shared: settings, logging, retries, JSON cache)
    main.py                     CLI orchestrator (--plant, --stage, ...)

(`src/common.py` is an addition to the requested layout, to avoid
duplicating retry/cache/logging helpers across modules. Folder/file
spelling `impatt` follows the requested structure; the database itself
is IMPPAT.)

## Scope exclusions

No SDF generation, SMILES→SDF, 3D structures, docking, MD, or
bioactivity prediction --- a separate later stage.
