# disease_genes — disease keyword ontology harvest

Stage 5 (first step): harvest epilepsy/seizure disease keywords from
ontologies with **Mondo as the spine**, for use in GEO/PubMed/Open Targets
queries in later steps. This is a keyword/development-stage output, not a
disease shortlist — provisional tiers await GEO/PubMed feasibility scoring.

## Method

Script: `scripts/harvest_ontologies.py` (Python stdlib only, no venv needed).

1. Downloads OBO releases from OBO Foundry PURLs into `data/raw/ontologies/`
   (gitignored, regenerable): **Mondo** `releases/2026-12-01`, **Human
   Phenotype Ontology** `hp/releases/2026-12-09`, **Disease Ontology**
   `releases/2026-11-30/doid.obo`. Each file is restricted to its own ID
   prefix — the files embed imported terms from other ontologies, which
   would otherwise double-count.
2. Resolves the confirmed seed list (core: epilepsy, temporal lobe
   epilepsy, mesial temporal lobe epilepsy, drug-resistant epilepsy;
   stage: seizure, epileptic seizure, recurrent seizures, status
   epilepticus, febrile seizures; syndromes: Dravet, Lennox–Gastaut,
   juvenile myoclonic epilepsy, childhood absence epilepsy, infantile
   epileptic spasms; pathology: hippocampal sclerosis; etiology:
   tuberous sclerosis complex, traumatic brain injury, stroke) by exact
   preferred-label, else exact-synonym match in Mondo; HP "seizure" seed
   resolved in HP.
3. Expands: all Mondo descendants of resolved core/stage/syndrome seeds,
   all HP descendants of seizure; etiology/pathology seeds included as
   single concepts (no subtree expansion).
4. Crosswalks IDs from Mondo xrefs (EFO, DOID, MeSH, ICD-10, UMLS, OMIM,
   ORDO) and adds Disease Ontology exact synonyms via DOID xref only.
   Concepts are merged by ID, never by label similarity.
5. Classifies each concept (`core_disease`, `seizure_stage`, `phenotype`,
   `pathology`, `etiology`, `search_keyword_only`) with a provisional tier:
   `1_core` (epilepsy, temporal lobe epilepsy, hippocampal sclerosis),
   `2_seizure_stage` (HP phenotypes + seizure-stage/manual terms),
   `3_reserve` (Mondo descendants and etiologies).

### Seed-resolution outcomes worth knowing

- `mesial temporal lobe epilepsy` and `drug-resistant epilepsy` have **no
  distinct Mondo node**: added as related-synonym rows under temporal lobe
  epilepsy (MONDO:0005115) and epilepsy (MONDO:0005027) via curated aliases.
  (Nearest narrower Mondo node for mesial TLE is MONDO:0020476, mesial
  temporal lobe epilepsy with hippocampal sclerosis.)
- `stroke` alias → MONDO:0005098 (stroke disorder).
- `seizure`, `epileptic seizure`, `status epilepticus`, `febrile seizures`
  have no non-obsolete Mondo node in this release (status epilepticus is
  obsolete in Mondo); they are covered by the HP seizure subtree / HP exact
  synonyms (e.g. HP:0002133 status epilepticus, "epileptic seizure" as exact
  synonym of HP:0001250, "Febrile seizures" exact synonym of HP:0002373).
- `hippocampal sclerosis`, `epileptogenesis`, `recurrent seizures`,
  `seizure susceptibility`, `spontaneous recurrent seizures` are manual
  keyword rows (`MANUAL:` concept keys, `source_ontology=manual_curated`),
  so curated terms stay distinguishable from ontology terms.
- Unresolved seeds and one DOID-xref gap (Dravet syndrome →
  DOID:0060171 not in current `doid.obo`) are listed in the review queue,
  not guessed.

## Outputs (`data/output/`)

| File | Contents |
|---|---|
| `disease_keywords.csv` | **Main deliverable.** One row per (concept, term): 2,654 rows, 711 concepts. Columns: `concept_key, disease_label, category, tier, mondo_id, efo_id, doid, mesh_id, icd10, hp_id, umls_cui, term, term_type, source_ontology, source_release, match_method, notes` (`term_type`: preferred / exact_synonym / broad_synonym / narrow_synonym / related_synonym / manual_keyword) |
| `ontology_harvest_candidates.csv` | One row per candidate concept (711 included + 2 ancestor-context rows) with crosswalk IDs and term counts |
| `ontology_harvest_review_queue.csv` | Unresolved seeds, DOID gaps (7 rows) |
| `ontology_harvest_summary.md` | Auto-generated counts, seed-resolution tables, caveats |

Counts: categories — core_disease 355, phenotype 347, etiology 3,
search_keyword_only 4, pathology 1, seizure_stage 1. Terms by source —
Mondo 1,670, HP 713, Disease Ontology 264, manual 7.

## Caveats

- **EFO coverage is sparse:** only 10 of 711 concepts carry an EFO xref in
  Mondo (73 carry MeSH). EFO IDs for shortlisted diseases must be resolved
  separately (EFO/OLS or Open Targets disease search) before GraphQL queries.
- MeSH/ICD-10/UMLS IDs come from Mondo xrefs; MeSH *entry terms* are not yet
  harvested (deferred to PubMed-query building).
- Tiers are provisional harvest priorities, **not** a final disease
  shortlist. Next step: GEO/PubMed feasibility scoring per concept, then
  mechanism/model keyword pass (neuroinflammation, pilocarpine, etc. —
  deliberately not part of this ontology harvest).

## Re-run

```bash
python3 disease_genes/scripts/harvest_ontologies.py            # uses cached OBOs
python3 disease_genes/scripts/harvest_ontologies.py --refresh  # re-download
```
