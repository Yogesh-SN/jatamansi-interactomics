#!/usr/bin/env python3
"""Fetch Ensembl gene chromosome/scaffold and biotype metadata via BioMart.

This is a provenance helper for the cached reference files (not run during the
analysis pipeline).  It writes ``<species>_assembly.tsv`` alongside the other
reference tables so symbol-to-stable-ID conversion can restrict ambiguous
symbol matches to the primary assembly (excluding alt/patch scaffolds).
"""
from __future__ import annotations

import urllib.parse
import urllib.request
from pathlib import Path

REF = Path(__file__).resolve().parent.parent / "data" / "raw" / "references"
URL = "https://www.ensembl.org/biomart/martservice"

DATASETS = {
    "human": "hsapiens_gene_ensembl",
    "mouse": "mmusculus_gene_ensembl",
    "rat": "rnorvegicus_gene_ensembl",
    "zebrafish": "drerio_gene_ensembl",
}


def query(dataset: str) -> str:
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="0" count="" datasetConfigVersion="0.6">
  <Dataset name="{dataset}" interface="default">
    <Attribute name="ensembl_gene_id"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="entrezgene_id"/>
    <Attribute name="chromosome_name"/>
    <Attribute name="gene_biotype"/>
  </Dataset>
</Query>"""
    full_url = URL + "?" + urllib.parse.urlencode({"query": xml})
    req = urllib.request.Request(full_url, headers={"User-Agent": "disease-genes-pipeline/1.0"})
    with urllib.request.urlopen(req, timeout=300) as resp:
        return resp.read().decode("utf-8")


def main():
    for species, dataset in DATASETS.items():
        print(f"[fetch] {species} ({dataset}) ...", flush=True)
        txt = query(dataset)
        if txt.lstrip().startswith("Query ERROR") or "<html" in txt[:200].lower():
            raise RuntimeError(f"BioMart error for {species}: {txt[:300]}")
        out = REF / f"{species}_assembly.tsv"
        out.write_text(txt, encoding="utf-8")
        print(f"  wrote {out.name}: {len(txt.splitlines())-1} rows", flush=True)


if __name__ == "__main__":
    main()
