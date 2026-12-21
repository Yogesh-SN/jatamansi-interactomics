# Ontology harvest summary (auto-generated)

Script: `disease_genes/scripts/harvest_ontologies.py` — Mondo-spine harvest, exact-match seeds, descendants, DOID-xref synonyms.

## Ontology releases

- Mondo: releases/2026-12-01
- Human Phenotype Ontology: hp/releases/2026-12-09
- Disease Ontology: releases/2026-11-30/doid.obo

## Seed resolution (Mondo)

| Seed | Resolved ID | Label | Method |
|---|---|---|---|
| epilepsy | MONDO:0005027 | epilepsy | preferred_label |
| temporal lobe epilepsy | MONDO:0005115 | temporal lobe epilepsy | preferred_label |
| mesial temporal lobe epilepsy | MONDO:0005115 | temporal lobe epilepsy | alias_nearest_concept |
| drug-resistant epilepsy | MONDO:0005027 | epilepsy | alias_nearest_concept |
| seizure |  |  | unresolved |
| epileptic seizure |  |  | unresolved |
| recurrent seizures |  |  | unresolved |
| status epilepticus |  |  | unresolved |
| febrile seizures |  |  | unresolved |
| Dravet syndrome | MONDO:0100135 | Dravet syndrome | preferred_label |
| Lennox-Gastaut syndrome | MONDO:0016532 | Lennox-Gastaut syndrome | preferred_label |
| juvenile myoclonic epilepsy | MONDO:0009696 | juvenile myoclonic epilepsy | preferred_label |
| childhood absence epilepsy | MONDO:0010826 | childhood absence epilepsy | preferred_label |
| infantile epileptic spasms syndrome | MONDO:0018097 | infantile spasms | exact_synonym |
| hippocampal sclerosis |  |  | unresolved |
| tuberous sclerosis complex | MONDO:0001734 | tuberous sclerosis | exact_synonym |
| traumatic brain injury | MONDO:0858950 | traumatic brain injury | preferred_label |
| stroke | MONDO:0005098 | stroke disorder | alias_nearest_concept |

## Seed resolution (HP)

| Seed | Resolved ID | Label | Method |
|---|---|---|---|
| seizure | HP:0001250 | Seizure | preferred_label |

## Counts

- Keyword rows (disease_keywords.csv): 2654
- Included concepts: 711 (+ 2 ancestor-context rows in candidates file)
- Review-queue rows: 7 (incl. 1 DOID-xref gaps)

By category: core_disease=355; etiology=3; pathology=1; phenotype=347; search_keyword_only=4; seizure_stage=1

By tier: 1_core=3; 2_seizure_stage=352; 3_reserve=356

Keyword rows by source: Disease Ontology=264; Human Phenotype Ontology=713; Mondo=1670; manual_curated=7

## Caveats

- MeSH/ICD10/UMLS/OMIM/ORDO/EFO IDs are taken from Mondo xrefs; MeSH entry terms are not yet harvested (deferred to PubMed-query building).
- Tier is provisional: 1_core = seeds/anchors, 2_seizure_stage = seizure-stage + HP phenotypes, 3_reserve = descendants/etiologies pending GEO/PubMed feasibility scoring.
- Concepts are merged only by Mondo ID / DOID xref, never by label similarity. Ambiguous/unresolved seeds are in the review queue, not guessed.
- Mondo-unresolved seeds in this release: seizure, epileptic seizure, recurrent seizures, status epilepticus, febrile seizures, hippocampal sclerosis. Where applicable these are covered as HP phenotypes (HP 'seizure' subtree/exact synonyms) or manual keyword rows; see review queue.
