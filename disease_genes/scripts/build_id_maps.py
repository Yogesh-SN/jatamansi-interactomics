#!/usr/bin/env python3
"""Convert every prepared study row ID to a species stable ID and human ortholog.

Outputs under ``disease_genes/data/processed/stage2``:
  id_map_all.tsv.gz         per-row stable-ID conversion + reliable human ortholog
  id_mapping_summary.csv    per-study counts by conversion/ortholog status
  id_mapping_issues.csv     up to N representative unmapped/ambiguous source IDs per study

Rules:
  * Human Ensembl IDs are used directly (validated against the human reference table).
  * Mouse/rat/zebrafish Ensembl IDs are validated against current Ensembl gene tables.
  * Source matrix symbols are converted to a species Ensembl stable ID only when
    the symbol maps uniquely; ambiguous symbols are flagged, never guessed.
  * GSE50079 (rat Rnor3.4 transcripts) is bridged through the archived release-69
    GTF gene ID (direct current ID if retained) or, if withdrawn, a unique old
    gene symbol -> current rat Ensembl ID.
  * GSE75120/GSE75402 RefSeq accessions are mapped via Ensembl/NCBI RefSeq-to-gene
    tables first, then via the UCSC rn5/rn6 refGene symbol bridge when needed.
  * GSE349370 MGP_DBA2J IDs use their audited Symbol annotation.
  * GSE272142 NONHSAG rows try unique Entrez, then unique symbol, bridge to human
    Ensembl stable ID.
  * GSE312492 Xenopus laevis symbols map via Xenbase model symbols -> unique
    XB-GENE-ID -> Xenbase XL10.1 human ortholog -> human Ensembl stable ID.
  * Human orthologs for non-human species require Ensembl BioMart ortholog_one2one
    with confidence 1 (or the documented Xenbase route for Xenopus).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
BASE = SCRIPT_DIR.parent
OUT = BASE / "data" / "processed" / "stage2"
MAPS_DIR = OUT / "maps"
sys.path.insert(0, str(SCRIPT_DIR))
import stage2_refs as s2  # noqa: E402


def blank_map():
    return {
        "species_stable_id": "",
        "conversion_method": "",
        "conversion_status": "unmapped",
        "conversion_note": "",
    }


def map_symbol(symbol: str, sym2ids: dict[str, set[str]], method: str):
    sym = str(symbol).strip() if symbol is not None else ""
    if not sym or sym.lower() in {"nan", "none", "-"}:
        return {**blank_map(), "conversion_note": "blank_symbol"}
    ids = sym2ids.get(sym, set())
    if len(ids) == 1:
        return {"species_stable_id": next(iter(ids)), "conversion_method": method,
                "conversion_status": "mapped", "conversion_note": ""}
    if len(ids) > 1:
        return {**blank_map(), "conversion_status": "ambiguous_symbol",
                "conversion_method": method,
                "conversion_note": f"symbol_maps_to_{len(ids)}_stable_ids"}
    return {**blank_map(), "conversion_status": "unmapped_symbol",
            "conversion_note": "symbol_not_in_current_stable_id_table"}


def map_ensembl(rid: str, valid_ids: set[str], method: str):
    eid = s2.norm_ensembl(rid)
    if eid is None:
        return None
    if eid in valid_ids:
        return {"species_stable_id": eid, "conversion_method": method,
                "conversion_status": "mapped", "conversion_note": ""}
    return {**blank_map(), "conversion_status": "unmapped_ensembl",
            "conversion_method": method,
            "conversion_note": "ensembl_id_not_in_current_reference"}


def convert_human_direct(ids, refs, annotation=None):
    out = []
    hvalid = refs["human_valid_ids"]
    for rid in ids:
        m = map_ensembl(rid, hvalid, "human_ensembl_self")
        out.append(m if m is not None else {**blank_map(), "conversion_status": "unmapped_id",
                                            "conversion_note": "not_ensembl_id"})
    return out


def convert_human_symbols(ids, refs):
    out = []
    sym2ids = refs["human_symbol2ids"]
    for rid in ids:
        out.append(map_symbol(rid, sym2ids, "human_symbol_to_ensembl"))
    return out


def convert_human_mixed(ids, refs, ann):
    out = []
    hvalid = refs["human_valid_ids"]
    sym2ids = refs["human_symbol2ids"]
    ent2ids = refs["human_entrez2ids"]
    ann = ann.reset_index(drop=True)
    for i, rid in enumerate(ids):
        m = map_ensembl(rid, hvalid, "human_ensembl_self")
        if m is not None and m["conversion_status"] == "mapped":
            out.append(m)
            continue
        # Non-Ensembl row: try unique Entrez bridge, then unique symbol bridge.
        ent = str(ann.loc[i, "source_entrez"]).strip() if ann is not None else ""
        if ent and ent.lower() not in {"nan", "none", "-"}:
            eids = ent2ids.get(ent, set())
            if len(eids) == 1:
                out.append({"species_stable_id": next(iter(eids)),
                            "conversion_method": "human_entrez_bridge",
                            "conversion_status": "mapped", "conversion_note": ""})
                continue
            if len(eids) > 1:
                out.append({"species_stable_id": "", "conversion_method": "human_entrez_bridge",
                            "conversion_status": "ambiguous_entrez",
                            "conversion_note": f"entrez_maps_to_{len(eids)}_stable_ids"})
                continue
        sym = str(ann.loc[i, "source_symbol"]).strip() if ann is not None else ""
        if sym and sym.lower() not in {"nan", "none", "-"}:
            sids = sym2ids.get(sym, set())
            if len(sids) == 1:
                out.append({"species_stable_id": next(iter(sids)),
                            "conversion_method": "human_symbol_bridge",
                            "conversion_status": "mapped", "conversion_note": ""})
                continue
            if len(sids) > 1:
                out.append({"species_stable_id": "", "conversion_method": "human_symbol_bridge",
                            "conversion_status": "ambiguous_symbol",
                            "conversion_note": f"symbol_maps_to_{len(sids)}_stable_ids"})
                continue
        out.append({"species_stable_id": "", "conversion_method": "none",
                    "conversion_status": "unmapped_non_ensembl_id",
                    "conversion_note": "no_unique_entrez_or_symbol_bridge"})
    return out


def convert_mouse_ensembl(ids, refs, annotation=None):
    out = []
    valid = refs["mouse_ids"]
    sym2ids = refs["mouse_symbol2ids"]
    ann = annotation.reset_index(drop=True) if annotation is not None else None
    for i, rid in enumerate(ids):
        m = map_ensembl(rid, valid, "mouse_ensembl_self")
        if m is not None and m["conversion_status"] == "mapped":
            out.append(m)
            continue
        if ann is not None:
            sym = str(ann.loc[i, "source_symbol"]).strip() if "source_symbol" in ann.columns else ""
            if sym and sym.lower() not in {"nan", "none", "-"}:
                sm = map_symbol(sym, sym2ids, "mouse_symbol_bridge")
                if sm["conversion_status"] == "mapped":
                    out.append(sm)
                    continue
                if m is not None:
                    out.append({**m, "conversion_note": m["conversion_note"] + ";symbol_fallback_failed"})
                    continue
                out.append(sm)
                continue
        if m is not None:
            out.append(m)
        else:
            out.append({**blank_map(), "conversion_status": "unmapped_id",
                        "conversion_note": "not_ensembl_id"})
    return out


def convert_mouse_symbols(ids, refs):
    out = []
    sym2ids = refs["mouse_symbol2ids"]
    for rid in ids:
        out.append(map_symbol(rid, sym2ids, "mouse_symbol_to_ensembl"))
    return out


def convert_mouse_entrez(ids, refs, ann):
    out = []
    ent2ids = refs["mouse_entrez2ids"]
    sym2ids = refs["mouse_symbol2ids"]
    ann = ann.reset_index(drop=True)
    for i, rid in enumerate(ids):
        ent = str(rid).strip()
        ids_e = ent2ids.get(ent, set())
        if len(ids_e) == 1:
            out.append({"species_stable_id": next(iter(ids_e)),
                        "conversion_method": "mouse_entrez_to_ensembl",
                        "conversion_status": "mapped", "conversion_note": ""})
            continue
        if len(ids_e) > 1:
            # symbol fallback can disambiguate? only if unique; record fallback
            sym = str(ann.loc[i, "source_symbol"]).strip() if "source_symbol" in ann.columns else ""
            sids = sym2ids.get(sym, set())
            if len(sids) == 1:
                out.append({"species_stable_id": next(iter(sids)),
                            "conversion_method": "mouse_symbol_bridge_after_ambiguous_entrez",
                            "conversion_status": "mapped", "conversion_note": ""})
            else:
                out.append({"species_stable_id": "", "conversion_method": "mouse_entrez_to_ensembl",
                            "conversion_status": "ambiguous_entrez",
                            "conversion_note": f"entrez_maps_to_{len(ids_e)}_stable_ids"})
            continue
        sym = str(ann.loc[i, "source_symbol"]).strip() if "source_symbol" in ann.columns else ""
        sm = map_symbol(sym, sym2ids, "mouse_symbol_bridge")
        out.append(sm)
    return out


def convert_mouse_symbol_annotation(ids, refs, ann):
    out = []
    sym2ids = refs["mouse_symbol2ids"]
    ann = ann.reset_index(drop=True)
    for i, rid in enumerate(ids):
        sym = str(ann.loc[i, "source_symbol"]).strip() if "source_symbol" in ann.columns else ""
        if not sym or sym.lower() in {"nan", "none", "-"}:
            out.append({**blank_map(), "conversion_status": "unmapped_symbol",
                        "conversion_method": "mouse_symbol_annotation",
                        "conversion_note": "blank_source_symbol"})
            continue
        out.append(map_symbol(sym, sym2ids, "mouse_symbol_annotation"))
    return out


def convert_rat_ensembl(ids, refs):
    out = []
    valid = refs["rat_ids"]
    for rid in ids:
        m = map_ensembl(rid, valid, "rat_ensembl_self")
        out.append(m if m is not None else {**blank_map(), "conversion_status": "unmapped_id",
                                             "conversion_note": "not_ensembl_id"})
    return out


def convert_rat_symbols(ids, refs):
    out = []
    sym2ids = refs["rat_symbol2ids"]
    for rid in ids:
        out.append(map_symbol(rid, sym2ids, "rat_symbol_to_ensembl"))
    return out


def convert_gse50079(ids, refs):
    out = []
    tx2g = refs["rnor34_tx2gene"]
    g2s = refs["rnor34_gene2sym"]
    rat_ids = refs["rat_ids"]
    sym2ids = refs["rat_symbol2ids"]
    for rid in ids:
        tid = str(rid).strip().split(".")[0]
        old_gene = tx2g.get(tid)
        if old_gene is None:
            out.append({**blank_map(), "conversion_method": "rnor34_transcript_to_gene",
                        "conversion_status": "unmapped_transcript",
                        "conversion_note": "transcript_not_in_Rnor34_release69_GTF"})
            continue
        if old_gene in rat_ids:
            out.append({"species_stable_id": old_gene,
                        "conversion_method": "rnor34_gene_id_retained_current",
                        "conversion_status": "mapped", "conversion_note": ""})
            continue
        sym = g2s.get(old_gene, "")
        if not sym:
            out.append({**blank_map(), "conversion_method": "rnor34_gene_symbol_to_current",
                        "conversion_status": "unmapped_old_gene",
                        "conversion_note": "old_gene_withdrawn_and_no_symbol"})
            continue
        cur = sym2ids.get(sym, set())
        if len(cur) == 1:
            out.append({"species_stable_id": next(iter(cur)),
                        "conversion_method": "rnor34_symbol_to_current",
                        "conversion_status": "mapped", "conversion_note": ""})
        elif len(cur) > 1:
            out.append({**blank_map(), "conversion_method": "rnor34_symbol_to_current",
                        "conversion_status": "ambiguous_symbol",
                        "conversion_note": f"old_symbol_{sym}_maps_to_{len(cur)}_current_ids"})
        else:
            out.append({**blank_map(), "conversion_method": "rnor34_symbol_to_current",
                        "conversion_status": "unmapped_old_gene",
                        "conversion_note": f"old_symbol_{sym}_not_in_current_rat_ids"})
    return out


def convert_rat_refseq(ids, refs):
    out = []
    direct = refs["rat_refseq2gene"]
    ucsc = refs["rat_refseq_ucsc_symbols"]
    sym2ids = refs["rat_symbol2ids"]
    for rid in ids:
        s = str(rid).strip()
        if s.upper() == "UNMAPPED":
            out.append({**blank_map(), "conversion_method": "rat_refseq_accession",
                        "conversion_status": "unmapped_refseq",
                        "conversion_note": "source_UNMAPPED_row"})
            continue
        m = re.search(r"ref\|([^|]+)\|", s)
        acc = m.group(1) if m else s
        acc = re.sub(r"\.\d+$", "", acc)
        d_ids = direct.get(acc, set())
        # Direct map also stores accession variants; try raw accession if needed.
        if len(d_ids) == 1:
            out.append({"species_stable_id": next(iter(d_ids)),
                        "conversion_method": "rat_refseq_direct",
                        "conversion_status": "mapped", "conversion_note": ""})
            continue
        if len(d_ids) > 1:
            out.append({**blank_map(), "conversion_method": "rat_refseq_direct",
                        "conversion_status": "ambiguous_refseq",
                        "conversion_note": f"refseq_maps_to_{len(d_ids)}_rat_ids"})
            continue
        syms = ucsc.get(acc, set())
        if len(syms) == 1:
            sym = next(iter(syms))
            cur = sym2ids.get(sym, set())
            if len(cur) == 1:
                out.append({"species_stable_id": next(iter(cur)),
                            "conversion_method": "rat_refseq_ucsc_symbol_bridge",
                            "conversion_status": "mapped", "conversion_note": ""})
                continue
            if len(cur) > 1:
                out.append({**blank_map(), "conversion_method": "rat_refseq_ucsc_symbol_bridge",
                            "conversion_status": "ambiguous_symbol",
                            "conversion_note": f"ucsc_symbol_{sym}_maps_to_{len(cur)}_rat_ids"})
                continue
            out.append({**blank_map(), "conversion_method": "rat_refseq_ucsc_symbol_bridge",
                        "conversion_status": "unmapped_refseq",
                        "conversion_note": f"ucsc_symbol_{sym}_not_in_current_rat_ids"})
            continue
        if len(syms) > 1:
            out.append({**blank_map(), "conversion_method": "rat_refseq_ucsc_symbol_bridge",
                        "conversion_status": "ambiguous_refseq",
                        "conversion_note": f"ucsc_refseq_maps_to_{len(syms)}_symbols"})
            continue
        out.append({**blank_map(), "conversion_method": "rat_refseq_direct",
                    "conversion_status": "unmapped_refseq",
                    "conversion_note": "no_direct_or_UCSC_refseq2gene_mapping"})
    return out


def convert_zebrafish(ids, refs):
    out = []
    ll2ens = refs["ll2ens"]
    zids = refs["zebrafish_ids"]
    for rid in ids:
        ll = str(rid).strip()
        ens = ll2ens.get(ll)
        if ens is None:
            out.append({**blank_map(), "conversion_method": "lawson_LL_to_ensembl",
                        "conversion_status": "unmapped_LL_id",
                        "conversion_note": "LL_id_not_in_Lawson_map"})
        elif ens in zids:
            out.append({"species_stable_id": ens,
                        "conversion_method": "lawson_LL_to_ensembl",
                        "conversion_status": "mapped", "conversion_note": ""})
        else:
            out.append({**blank_map(), "conversion_method": "lawson_LL_to_ensembl",
                        "conversion_status": "unmapped_ensembl",
                        "conversion_note": "Lawson_Ensembl_id_not_in_current_zebrafish_ids"})
    return out


def convert_xenopus(ids, refs):
    out = []
    sym2xb = refs["xenbase"]["sym2xb"]
    for rid in ids:
        sym = str(rid).strip()
        xbs = sym2xb.get(sym, set())
        if len(xbs) == 1:
            out.append({"species_stable_id": next(iter(xbs)),
                        "conversion_method": "xenbase_symbol_to_XB_gene",
                        "conversion_status": "mapped", "conversion_note": ""})
        elif len(xbs) > 1:
            out.append({**blank_map(), "conversion_method": "xenbase_symbol_to_XB_gene",
                        "conversion_status": "ambiguous_XB_mapping",
                        "conversion_note": f"symbol_maps_to_{len(xbs)}_XB_gene_ids"})
        else:
            out.append({**blank_map(), "conversion_method": "xenbase_symbol_to_XB_gene",
                        "conversion_status": "unmapped_XB_symbol",
                        "conversion_note": "symbol_not_in_Xenbase_model_map"})
    return out


def main():
    refs = s2.load_refs()
    dm = pd.read_csv(OUT / "design_manifest.csv", dtype=str)
    designs = dm.set_index("accession").to_dict("index")
    all_parts = []
    summaries = []
    issues = []
    MAPS_DIR.mkdir(parents=True, exist_ok=True)
    map_cols = [
        "original_gene_id", "species_stable_id", "conversion_method",
        "conversion_status", "conversion_note", "human_ortholog",
        "human_symbol", "ortholog_type", "ortholog_confidence",
        "ortholog_method", "ortholog_note",
    ]
    for gse, d in designs.items():
        organism = d["organism"]
        # Read only original gene ID from prepared count matrix.
        counts_path = OUT / "counts" / f"{gse}.tsv.gz"
        ids = pd.read_csv(counts_path, sep="\t", usecols=["original_gene_id"], dtype=str)["original_gene_id"].tolist()
        ann_path = OUT / "annotations" / f"{gse}.tsv.gz"
        ann = pd.read_csv(ann_path, sep="\t", dtype=str) if ann_path.exists() else None
        print(f"[map] {gse} {organism} rows={len(ids)}", flush=True)

        if organism == "Homo sapiens":
            if gse in {"GSE139914", "GSE310367"}:
                mp = convert_human_symbols(ids, refs)
            elif gse == "GSE272142":
                mp = convert_human_mixed(ids, refs, ann)
            else:
                mp = convert_human_direct(ids, refs, ann)
        elif organism == "Mus musculus":
            if gse in {"GSE112627", "GSE128573", "GSE169481", "GSE319769", "GSE328106"}:
                mp = convert_mouse_symbols(ids, refs)
            elif gse == "GSE246519":
                mp = convert_mouse_entrez(ids, refs, ann)
            elif gse == "GSE349370":
                mp = convert_mouse_symbol_annotation(ids, refs, ann)
            else:
                mp = convert_mouse_ensembl(ids, refs, ann)
        elif organism == "Rattus norvegicus":
            if gse == "GSE50079":
                mp = convert_gse50079(ids, refs)
            elif gse in {"GSE75120", "GSE75402"}:
                mp = convert_rat_refseq(ids, refs)
            elif gse == "GSE287823":
                mp = convert_rat_symbols(ids, refs)
            else:
                mp = convert_rat_ensembl(ids, refs)
        elif organism == "Danio rerio":
            mp = convert_zebrafish(ids, refs)
        elif organism == "Xenopus laevis":
            mp = convert_xenopus(ids, refs)
        else:
            raise ValueError(f"Unsupported organism {organism} for {gse}")

        rows = []
        n_conv = 0
        n_human = 0
        n_rel_human = 0
        for rid, cm in zip(ids, mp):
            stable = cm["species_stable_id"]
            conv_status = cm["conversion_status"]
            if conv_status == "mapped":
                n_conv += 1
                hm = s2.map_human_ortholog(refs, organism, stable,
                                           mapping_status=conv_status,
                                           xb_id=stable if organism == "Xenopus laevis" else "")
                # Human self has a human_ortholog by construction.
                if hm["human_ortholog"]:
                    n_human += 1
                if hm["ortholog_type"] in {"self", "ortholog_one2one", "xenbase_human_ortholog"} and hm["human_ortholog"]:
                    n_rel_human += 1
            else:
                hm = {
                    "human_ortholog": "", "human_symbol": "",
                    "ortholog_type": "", "ortholog_confidence": "",
                    "ortholog_method": "",
                    "ortholog_note": f"source_id_not_converted:{conv_status}",
                }
            rows.append({
                "accession": gse,
                "organism": organism,
                "original_gene_id": rid,
                "species_stable_id": stable,
                "conversion_method": cm["conversion_method"],
                "conversion_status": conv_status,
                "conversion_note": cm["conversion_note"],
                "human_ortholog": hm["human_ortholog"],
                "human_symbol": hm["human_symbol"],
                "ortholog_type": hm["ortholog_type"],
                "ortholog_confidence": hm["ortholog_confidence"],
                "ortholog_method": hm["ortholog_method"],
                "ortholog_note": hm["ortholog_note"],
            })
        df_map = pd.DataFrame(rows)
        df_map[map_cols].to_csv(MAPS_DIR / f"{gse}.tsv.gz", sep="\t", index=False,
                                compression="gzip")
        all_parts.append(df_map)
        conv_counts = df_map["conversion_status"].value_counts().to_dict()
        human_n = int((df_map["human_ortholog"] != "").sum())
        rel_n = int(df_map["human_ortholog"].ne("").sum())
        summary = {
            "accession": gse,
            "organism": organism,
            "n_rows": len(df_map),
            "n_converted_to_species_stable_id": n_conv,
            "n_conversion_mapped_status": conv_counts.get("mapped", 0),
            "n_species_ids_issued": df_map["species_stable_id"].ne("").sum(),
            "n_unique_species_ids": df_map.loc[df_map["species_stable_id"].ne(""), "species_stable_id"].nunique(),
            "n_with_any_human_ortholog": human_n,
            "n_with_reliable_human_ortholog_rowlevel": int((df_map["ortholog_type"].isin(["self", "ortholog_one2one", "xenbase_human_ortholog"]) & df_map["human_ortholog"].ne("")).sum()),
            "n_unique_human_orthologs": df_map.loc[df_map["human_ortholog"].ne(""), "human_ortholog"].nunique(),
            "conversion_status_counts": ";".join(f"{k}={v}" for k, v in sorted(conv_counts.items())),
        }
        summaries.append(summary)
        # issues examples
        bad = df_map[df_map["conversion_status"] != "mapped"]
        if len(bad):
            examples = ";".join(bad["original_gene_id"].astype(str).head(15).tolist())
            issues.append({"accession": gse, "issue_stage": "source_id_conversion",
                           "n_issue_rows": len(bad),
                           "status_counts": ";".join(f"{k}={v}" for k, v in sorted(bad["conversion_status"].value_counts().to_dict().items())),
                           "example_ids": examples})
        no_h = df_map[(df_map["conversion_status"] == "mapped") & (df_map["human_ortholog"] == "")]
        if len(no_h):
            examples = ";".join(no_h["original_gene_id"].astype(str).head(15).tolist())
            issues.append({"accession": gse, "issue_stage": "reliable_human_ortholog",
                           "n_issue_rows": len(no_h),
                           "status_counts": ";".join(f"{k}={v}" for k, v in sorted(no_h["ortholog_note"].value_counts().to_dict().items())),
                           "example_ids": examples})
        print(f"  converted={n_conv}/{len(ids)} converted_with_human={human_n} unique_human={summary['n_unique_human_orthologs']}", flush=True)

    combined = pd.concat(all_parts, ignore_index=True)
    combined.to_csv(OUT / "id_map_all.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(summaries).to_csv(OUT / "id_mapping_summary.csv", index=False)
    pd.DataFrame(issues).to_csv(OUT / "id_mapping_issues.csv", index=False)
    print(f"Wrote {len(combined)} mapping rows across {len(summaries)} studies")


if __name__ == "__main__":
    main()
