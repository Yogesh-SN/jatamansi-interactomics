"""Reference tables and stable-ID conversion helpers for disease-gene stage 2.

Reference files are cached under ``disease_genes/data/raw/references`` (gitignored;
see ``disease_genes/README.md`` for provenance and retrieval notes).  All cross-species
mappings here are keyed by stable Ensembl gene IDs; symbols are used only to convert
a source study's row label to a species stable Ensembl ID when the source matrix
did not provide one directly.  Ambiguous symbol/transcript conversions are never
guessed: they are flagged and left unresolved.

Reliability rule for non-human top-gene orthologs:
  * Ensembl BioMart ``Human homology type == ortholog_one2one`` AND
    ``Human orthology confidence == 1`` (high confidence).
  * Xenopus laevis (not in Ensembl release 116): Xenbase XL10.1
    ``GeneGenomeHumanOrtho`` gene-level human ortholog, converted to a human
    Ensembl stable ID via the Xenbase human Entrez ID (fallback: unique human
    symbol).  The source stable ID is the Xenbase ``XB-GENE-ID``.
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
BASE = SCRIPT_DIR.parent
REF_DIR = BASE / "data" / "raw" / "references"

_CACHE: dict[str, Any] | None = None

ENSEMBL_ID_RE = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?$")
# Mouse/rat/zebrafish/human Ensembl gene prefix -> organism name
PREFIX_TO_ORG = {
    "ENSG": "Homo sapiens",
    "ENSMUSG": "Mus musculus",
    "ENSRNOG": "Rattus norvegicus",
    "ENSDARG": "Danio rerio",
    "ENSXETG": "Xenopus tropicalis",
}


def norm_ensembl(x: Any) -> str | None:
    """Strip whitespace, quotes, and Ensembl version suffix; return None if not Ensembl-like."""
    if x is None or (isinstance(x, float) and pd.isna(x)):
        return None
    s = str(x).strip().strip('"').strip("'")
    if not ENSEMBL_ID_RE.match(s):
        return None
    return s.split(".")[0]


def _first_nonnull(values) -> str:
    for v in values:
        if v is not None and not (isinstance(v, float) and pd.isna(v)):
            s = str(v).strip()
            if s and s.lower() not in {"nan", "none"}:
                return s
    return ""


def _collapse_gene_table(path: Path, id_col: str, name_col: str, entrez_col: str | None = None,
                         extra_col: str | None = None) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str)
    for c in df.columns:
        df[c] = df[c].replace({"nan": pd.NA, "": pd.NA})
    rows = []
    for gid, sub in df.groupby(id_col, sort=False):
        row = {
            "stable_id": str(gid),
            "symbol": _first_nonnull(sub[name_col].tolist()),
        }
        if entrez_col and entrez_col in sub.columns:
            # A gene should have one Entrez; keep all unique clean values for audit.
            ev = sorted({_first_nonnull([v]) for v in sub[entrez_col].tolist()} - {""})
            row["entrez"] = ev[0] if len(ev) == 1 else ""
            row["entrez_all"] = ";".join(ev)
        else:
            row["entrez"] = ""
            row["entrez_all"] = ""
        if extra_col and extra_col in sub.columns:
            ev = sorted({_first_nonnull([v]) for v in sub[extra_col].tolist()} - {""})
            row["extra"] = ";".join(ev)
        rows.append(row)
    out = pd.DataFrame(rows)
    return out


def _build_symbol_map(gene_df: pd.DataFrame) -> dict[str, set[str]]:
    d: dict[str, set[str]] = {}
    for sid, sym in zip(gene_df["stable_id"], gene_df["symbol"]):
        if sym:
            d.setdefault(sym, set()).add(sid)
    return d


def _build_entrez_map(gene_df: pd.DataFrame) -> dict[str, set[str]]:
    d: dict[str, set[str]] = {}
    for sid, ent in zip(gene_df["stable_id"], gene_df["entrez"]):
        if ent:
            d.setdefault(str(ent), set()).add(sid)
    return d


def _load_primary_ids(ref_dir: Path, species: str) -> set[str]:
    """Return Ensembl IDs assigned to primary-assembly chromosomes only.

    Patch/haplotype scaffolds duplicate the symbols and Entrez IDs of genes on
    the primary chromosomes (e.g. AAAS on chr12 vs HG2554_PATCH).  Restricting
    symbol/Entrez conversion to the primary assembly prevents false ambiguity;
    direct stable-ID validation still uses the full Ensembl gene table.
    """
    p = ref_dir / f"{species}_assembly.tsv"
    if not p.exists():
        return set()
    df = pd.read_csv(p, sep="\t", dtype=str)
    idc = "Gene stable ID"
    cc = "Chromosome/scaffold name"
    if idc not in df.columns or cc not in df.columns:
        return set()
    if species == "human":
        pat = r"^(\d+|X|Y|MT)$"
    elif species == "mouse":
        pat = r"^(\d+|X|Y|MT)$"
    elif species == "rat":
        pat = r"^(\d+|X|Y|MT)$"
    elif species == "zebrafish":
        pat = r"^(\d+|MT)$"
    else:
        pat = r"^(\d+|X|Y|MT)$"
    mask = df[cc].fillna("").str.match(pat)
    return set(df.loc[mask, idc].dropna().astype(str))


def _load_homolog(path: Path, human_id2symbol: dict[str, str]) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, Any]]]:
    """Return (reliable one2one high-confidence map, audit map of all one2one)."""
    df = pd.read_csv(path, sep="\t", dtype=str)
    cols = list(df.columns)
    idc = cols[0]
    humc = [c for c in cols if "Human gene stable ID" in c][0]
    typec = [c for c in cols if "Human homology type" in c][0]
    confc = [c for c in cols if "Human orthology confidence" in c][0]
    reliable: dict[str, dict[str, str]] = {}
    audit: dict[str, dict[str, Any]] = {}
    for gid, hum, typ, conf in zip(df[idc], df[humc], df[typec], df[confc]):
        if not gid or not isinstance(gid, str):
            continue
        gid = gid.strip()
        if not isinstance(hum, str) or not hum.strip():
            continue
        hum = norm_ensembl(hum) or hum.strip()
        conf_s = str(conf).strip() if not pd.isna(conf) else ""
        typ_s = str(typ).strip() if not pd.isna(typ) else ""
        entry = {
            "human_ensembl": hum,
            "human_symbol": human_id2symbol.get(hum, ""),
            "orthology_type": typ_s,
            "orthology_confidence": conf_s,
        }
        if typ_s == "ortholog_one2one":
            # If duplicate rows disagree, flag ambiguity and never treat as reliable.
            prev = audit.get(gid)
            if prev and prev["human_ensembl"] != hum:
                prev["ambiguous_multiple_human"] = "1"
                audit[gid] = prev
                reliable.pop(gid, None)
            elif not prev:
                audit[gid] = entry
                if conf_s == "1":
                    reliable[gid] = entry
            elif prev.get("ambiguous_multiple_human"):
                reliable.pop(gid, None)
    return reliable, audit


def _load_rat_tx_refseq(ref_dir: Path) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """rat transcript->gene and RefSeq-accession->gene maps.

    Combines Ensembl BioMart RefSeq fields with the NCBI RefSeq feature table
    (mRatBN7.2) + NCBI rat gene_info Ensembl cross-references.  Accessions are
    indexed both versioned and version-stripped; values are sets so ambiguity is
    explicit.
    """
    tx2gene: dict[str, set[str]] = {}
    # Ensembl transcript -> gene
    tx = pd.read_csv(ref_dir / "rat_tx.tsv", sep="\t", dtype=str)
    for g, t in zip(tx["Gene stable ID"], tx["Transcript stable ID"]):
        if isinstance(g, str) and isinstance(t, str) and g and t:
            tx2gene.setdefault(t.strip(), set()).add(g.strip())

    refseq2gene: dict[str, set[str]] = {}
    for fname, col in [
        ("rat_tx.tsv", "RefSeq mRNA ID"),
        ("rat_tx_refseq_mrna_predicted.tsv", "RefSeq mRNA predicted ID"),
        ("rat_tx_refseq_ncrna.tsv", "RefSeq ncRNA ID"),
        ("rat_tx_refseq_ncrna_predicted.tsv", "RefSeq ncRNA predicted ID"),
    ]:
        p = ref_dir / fname
        if not p.exists():
            continue
        d = pd.read_csv(p, sep="\t", dtype=str)
        for g, acc in zip(d["Gene stable ID"], d[col]):
            if not isinstance(g, str) or not g:
                continue
            if not isinstance(acc, str) or not acc or acc.lower() == "nan":
                continue
            g = g.strip()
            acc = acc.strip()
            refseq2gene.setdefault(acc, set()).add(g)
            refseq2gene.setdefault(re.sub(r"\.\d+$", "", acc), set()).add(g)

    # NCBI feature table + gene_info (download provenance in README)
    ft_p = ref_dir / "rat_feature_table.txt.gz"
    gi_p = ref_dir / "rat_gene_info.gz"
    if ft_p.exists() and gi_p.exists():
        with gzip.open(gi_p, "rt") as fh:
            hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        gi = pd.read_csv(gi_p, sep="\t", dtype=str, skiprows=1, names=hdr)
        g2e: dict[str, set[str]] = {}
        for ent, xrefs in zip(gi["GeneID"], gi["dbXrefs"]):
            if not isinstance(xrefs, str):
                continue
            for m in re.finditer(r"Ensembl:(ENSRNOG\d+)", xrefs):
                g2e.setdefault(str(ent), set()).add(m.group(1))
        with gzip.open(ft_p, "rt") as fh:
            fhdr = fh.readline().lstrip("# ").rstrip("\n").split("\t")
        ft = pd.read_csv(ft_p, sep="\t", dtype=str, skiprows=1, names=fhdr)
        acc_cols = [c for c in ["product_accession", "non-redundant_refseq"] if c in ft.columns]
        for c in acc_cols:
            sub = ft[[c, "GeneID"]].dropna()
            for acc, ent in zip(sub[c], sub["GeneID"]):
                acc = str(acc).strip()
                ens_set = g2e.get(str(ent).strip(), set())
                if not acc or not ens_set:
                    continue
                for g in ens_set:
                    refseq2gene.setdefault(acc, set()).add(g)
                    refseq2gene.setdefault(re.sub(r"\.\d+$", "", acc), set()).add(g)
    return tx2gene, refseq2gene


def _load_rnor34_gtf(ref_dir: Path) -> tuple[dict[str, str], dict[str, str]]:
    """Parse the archived Ensembl release-69 RGSC3.4/Rnor_5.0 GTF.

    Returns transcript (version-stripped) -> gene (version-stripped) and
    gene -> gene_name maps for GSE50079 transcript IDs.
    """
    tx2gene: dict[str, str] = {}
    gene2sym: dict[str, str] = {}
    p = ref_dir / "Rnor34.69.gtf.gz"
    if not p.exists():
        return tx2gene, gene2sym
    with gzip.open(p, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            g = re.search(r'gene_id "([^"]+)"', parts[8])
            t = re.search(r'transcript_id "([^"]+)"', parts[8])
            if not g or not t:
                continue
            gid = g.group(1).split(".")[0]
            tid = t.group(1).split(".")[0]
            tx2gene[tid] = gid
            sn = re.search(r'gene_name "([^"]+)"', parts[8])
            if sn and gid not in gene2sym:
                gene2sym[gid] = sn.group(1).strip()
    return tx2gene, gene2sym


def _load_ucsc_rat_refseq_symbols(ref_dir: Path) -> dict[str, set[str]]:
    """Map version-stripped RefSeq accessions to gene symbols from UCSC rn5/rn6 refGene."""
    acc2sym: dict[str, set[str]] = {}
    for fname in ("rn5.refGene.txt.gz", "rn6.refGene.txt.gz"):
        p = ref_dir / fname
        if not p.exists():
            continue
        df = pd.read_csv(p, sep="\t", header=None, dtype=str)
        if df.shape[1] < 13:
            continue
        for acc, sym in zip(df.iloc[:, 1], df.iloc[:, 12]):
            if isinstance(acc, str) and isinstance(sym, str) and acc.strip() and sym.strip():
                acc2sym.setdefault(re.sub(r"\.\d+$", "", acc.strip()), set()).add(sym.strip())
    return acc2sym


def _load_xenbase(ref_dir: Path) -> dict[str, Any]:
    """Build Xenbase XL10.1 symbol/model -> XB gene -> human ortholog mapping."""
    mm = pd.read_csv(ref_dir / "xenbase_model_map.txt", sep="\t", dtype=str)
    ho = pd.read_csv(ref_dir / "xenbase_human_ortho_xl10_1.txt", sep="\t", header=None, dtype=str)
    if ho.shape[1] >= 13:
        ho = ho.iloc[:, :13]
        ho.columns = [
            "XB_GENE_ID", "SYMBOL", "GENEPAGE_ID", "TRANSCRIPT_ID", "ENTREZ",
            "MODEL_ID", "NCBI_GENE_ID", "DB_ID", "ASSEMBLY", "ENSEMBL",
            "HGNC_ID", "HUMAN_SYMBOL", "HUMAN_ENTREZ",
        ]
    else:  # pragma: no cover
        raise ValueError(f"Unexpected Xenbase ortholog table columns: {ho.shape}")
    for c in ho.columns:
        ho[c] = ho[c].replace({"nan": pd.NA, "": pd.NA})
    for c in mm.columns:
        mm[c] = mm[c].replace({"nan": pd.NA, "": pd.NA})

    # ho should have one row per XB gene; guard against duplicates with conflicting human fields.
    ho_groups: dict[str, list[dict[str, str]]] = {}
    for _, r in ho.iterrows():
        xb = r["XB_GENE_ID"]
        if not isinstance(xb, str) or not xb:
            continue
        ho_groups.setdefault(xb, []).append({
            "human_symbol": "" if pd.isna(r["HUMAN_SYMBOL"]) else str(r["HUMAN_SYMBOL"]).strip(),
            "human_entrez": "" if pd.isna(r["HUMAN_ENTREZ"]) else str(r["HUMAN_ENTREZ"]).strip(),
            "xb_symbol": "" if pd.isna(r["SYMBOL"]) else str(r["SYMBOL"]).strip(),
        })
    ho_by_xb: dict[str, dict[str, str]] = {}
    for xb, rows in ho_groups.items():
        hsym = sorted({x["human_symbol"] for x in rows if x["human_symbol"]})
        hent = sorted({x["human_entrez"] for x in rows if x["human_entrez"]})
        ho_by_xb[xb] = {
            "human_symbol": hsym[0] if len(hsym) == 1 and "|" not in hsym[0] else "",
            "human_entrez": hent[0] if len(hent) == 1 and "|" not in hent[0] else "",
            "all_human_symbols": ";".join(hsym),
            "all_human_entrez": ";".join(hent),
        }

    # Source symbols can appear in model map (many model IDs per XB gene) and/or ho table.
    sym2xb: dict[str, set[str]] = {}
    for sym, xb in zip(mm["GENE_SYMBOL"], mm["XB-GENE-ID"]):
        if isinstance(sym, str) and isinstance(xb, str) and sym and xb:
            sym2xb.setdefault(sym.strip(), set()).add(xb.strip())
    for xb, rows in ho_groups.items():
        for r in rows:
            sym = r["xb_symbol"]
            if sym:
                sym2xb.setdefault(sym, set()).add(xb)
    return {
        "ho_by_xb": ho_by_xb,
        "sym2xb": sym2xb,
        "mm": mm,
        "ho": ho,
    }


def _load_ll_lawson(ref_dir: Path, zebrafish_ids: set[str]) -> dict[str, str]:
    law_p = ref_dir / "lawson_v4_3_geneinformation.tab"
    if not law_p.exists():
        return {}
    law = pd.read_csv(law_p, sep="\t", dtype=str)
    # Column name in file
    idc = "LLgeneID"
    enc = "Ens99geneIDversion"
    if idc not in law.columns or enc not in law.columns:
        return {}
    out: dict[str, str] = {}
    for ll, ens in zip(law[idc], law[enc]):
        if not isinstance(ll, str) or not isinstance(ens, str):
            continue
        e = re.sub(r"\.\d+$", "", ens.strip())
        if e in zebrafish_ids:
            out[ll.strip()] = e
    return out


def load_refs(ref_dir: Path | None = None) -> dict[str, Any]:
    """Load and cache reference maps.  Raises a clear error if files are missing."""
    global _CACHE
    if _CACHE is not None and ref_dir is None:
        return _CACHE
    d = REF_DIR if ref_dir is None else Path(ref_dir)
    required = [
        "human_genes.tsv", "mouse_genes.tsv", "rat_genes.tsv", "zebrafish_genes.tsv",
        "human_assembly.tsv", "mouse_assembly.tsv", "rat_assembly.tsv", "zebrafish_assembly.tsv",
        "mouse_homolog.tsv", "rat_homolog.tsv", "zebrafish_homolog.tsv",
        "rat_tx.tsv", "xenbase_model_map.txt", "xenbase_human_ortho_xl10_1.txt",
        "lawson_v4_3_geneinformation.tab",
    ]
    missing = [f for f in required if not (d / f).exists()]
    if missing:
        raise FileNotFoundError(
            f"Missing stage-2 reference files in {d}: {missing}. "
            "See disease_genes/README.md for reference provenance/retrieval."
        )

    human = _collapse_gene_table(d / "human_genes.tsv", "Gene stable ID", "Gene name",
                                 "NCBI gene (formerly Entrezgene) ID")
    human_primary_ids = _load_primary_ids(d, "human")
    human_id2symbol = dict(zip(human["stable_id"], human["symbol"]))
    human_primary = human[human["stable_id"].isin(human_primary_ids)] if human_primary_ids else human
    human_symbol2ids = _build_symbol_map(human_primary)
    human_entrez2ids = _build_entrez_map(human_primary)
    human_valid_ids = set(human["stable_id"])

    mouse = _collapse_gene_table(d / "mouse_genes.tsv", "Gene stable ID", "Gene name",
                                 "NCBI gene (formerly Entrezgene) ID", "MGI ID")
    rat = _collapse_gene_table(d / "rat_genes.tsv", "Gene stable ID", "Gene name",
                               "NCBI gene (formerly Entrezgene) ID")
    zfish = _collapse_gene_table(d / "zebrafish_genes.tsv", "Gene stable ID", "Gene name",
                                 "NCBI gene (formerly Entrezgene) ID")
    mouse_primary_ids = _load_primary_ids(d, "mouse")
    rat_primary_ids = _load_primary_ids(d, "rat")
    zfish_primary_ids = _load_primary_ids(d, "zebrafish")
    mouse_primary = mouse[mouse["stable_id"].isin(mouse_primary_ids)] if mouse_primary_ids else mouse
    rat_primary = rat[rat["stable_id"].isin(rat_primary_ids)] if rat_primary_ids else rat
    zfish_primary = zfish[zfish["stable_id"].isin(zfish_primary_ids)] if zfish_primary_ids else zfish

    mouse_hom, mouse_hom_audit = _load_homolog(d / "mouse_homolog.tsv", human_id2symbol)
    rat_hom, rat_hom_audit = _load_homolog(d / "rat_homolog.tsv", human_id2symbol)
    zfish_hom, zfish_hom_audit = _load_homolog(d / "zebrafish_homolog.tsv", human_id2symbol)

    rat_tx2gene, rat_refseq2gene = _load_rat_tx_refseq(d)
    rnor34_tx2gene, rnor34_gene2sym = _load_rnor34_gtf(d)
    rat_refseq_ucsc_symbols = _load_ucsc_rat_refseq_symbols(d)
    xenbase = _load_xenbase(d)
    zebrafish_ids = set(zfish["stable_id"])
    ll2ens = _load_ll_lawson(d, zebrafish_ids)

    # map each reliable Xenbase XB gene to human Ensembl stable ID using human Entrez,
    # falling back to unique human symbol in the human Ensembl table.
    xb2human: dict[str, dict[str, str]] = {}
    for xb, h in xenbase["ho_by_xb"].items():
        hs = h.get("human_symbol", "")
        he = h.get("human_entrez", "")
        hum_ids: set[str] = set()
        method = ""
        if he:
            ids = human_entrez2ids.get(str(he), set())
            if len(ids) == 1:
                hum_ids = ids
                method = "xenbase_human_entrez"
        if not hum_ids and hs:
            ids = human_symbol2ids.get(hs, set())
            if len(ids) == 1:
                hum_ids = ids
                method = "xenbase_human_symbol_unique"
        if len(hum_ids) == 1:
            hid = next(iter(hum_ids))
            xb2human[xb] = {
                "human_ensembl": hid,
                "human_symbol": human_id2symbol.get(hid, hs),
                "xenbase_human_symbol": hs,
                "xenbase_human_entrez": he,
                "method": method,
            }

    out = {
        "human": human,
        "human_id2symbol": human_id2symbol,
        "human_symbol2ids": human_symbol2ids,
        "human_entrez2ids": human_entrez2ids,
        "human_valid_ids": human_valid_ids,
        "mouse": mouse,
        "rat": rat,
        "zebrafish": zfish,
        "mouse_symbol2ids": _build_symbol_map(mouse_primary),
        "rat_symbol2ids": _build_symbol_map(rat_primary),
        "zebrafish_symbol2ids": _build_symbol_map(zfish_primary),
        "mouse_entrez2ids": _build_entrez_map(mouse_primary),
        "rat_entrez2ids": _build_entrez_map(rat_primary),
        "zebrafish_entrez2ids": _build_entrez_map(zfish_primary),
        "mouse_ids": set(mouse["stable_id"]),
        "rat_ids": set(rat["stable_id"]),
        "zebrafish_ids": zebrafish_ids,
        "mouse_symbol": dict(zip(mouse["stable_id"], mouse["symbol"])),
        "rat_symbol": dict(zip(rat["stable_id"], rat["symbol"])),
        "zebrafish_symbol": dict(zip(zfish["stable_id"], zfish["symbol"])),
        "mouse_entrez": dict(zip(mouse["stable_id"], mouse["entrez"])),
        "rat_entrez": dict(zip(rat["stable_id"], rat["entrez"])),
        "zebrafish_entrez": dict(zip(zfish["stable_id"], zfish["entrez"])),
        "mouse_homolog": mouse_hom,
        "rat_homolog": rat_hom,
        "zebrafish_homolog": zfish_hom,
        "mouse_homolog_audit": mouse_hom_audit,
        "rat_homolog_audit": rat_hom_audit,
        "zebrafish_homolog_audit": zfish_hom_audit,
        "rat_tx2gene": rat_tx2gene,
        "rat_refseq2gene": rat_refseq2gene,
        "rnor34_tx2gene": rnor34_tx2gene,
        "rnor34_gene2sym": rnor34_gene2sym,
        "rat_refseq_ucsc_symbols": rat_refseq_ucsc_symbols,
        "ll2ens": ll2ens,
        "xenbase": xenbase,
        "xb2human": xb2human,
    }
    if ref_dir is None:
        _CACHE = out
    return out


def choose_unique(mapping: dict[str, set[str]], key: str) -> str | None:
    """Return the sole target if key maps to exactly one, else None."""
    s = mapping.get(str(key), set())
    return next(iter(s)) if len(s) == 1 else None


def species_symbol_map(refs: dict[str, Any], species: str) -> dict[str, set[str]]:
    key = {
        "human": "human_symbol2ids",
        "mouse": "mouse_symbol2ids",
        "rat": "rat_symbol2ids",
        "zebrafish": "zebrafish_symbol2ids",
    }.get(species)
    return refs[key] if key else {}


def species_entrez_map(refs: dict[str, Any], species: str) -> dict[str, set[str]]:
    key = {
        "human": "human_entrez2ids",
        "mouse": "mouse_entrez2ids",
        "rat": "rat_entrez2ids",
        "zebrafish": "zebrafish_entrez2ids",
    }.get(species)
    return refs[key] if key else {}


def species_ids(refs: dict[str, Any], species: str) -> set[str]:
    return {
        "human": refs["human_valid_ids"],
        "mouse": refs["mouse_ids"],
        "rat": refs["rat_ids"],
        "zebrafish": refs["zebrafish_ids"],
    }.get(species, set())


def species_symbol_dict(refs: dict[str, Any], species: str) -> dict[str, str]:
    key = {
        "human": "human_id2symbol",
        "mouse": "mouse_symbol",
        "rat": "rat_symbol",
        "zebrafish": "zebrafish_symbol",
    }.get(species)
    return refs[key] if key else {}


def map_human_ortholog(refs: dict[str, Any], organism: str, stable_id: str,
                       mapping_status: str = "", xb_id: str = "") -> dict[str, Any]:
    """Map one source stable ID to reliable human ortholog (blank fields if none)."""
    blank = {
        "human_ortholog": "",
        "human_symbol": "",
        "ortholog_type": "",
        "ortholog_confidence": "",
        "ortholog_method": "",
        "ortholog_note": "",
    }
    if organism == "Homo sapiens":
        if stable_id in refs["human_valid_ids"]:
            return {
                "human_ortholog": stable_id,
                "human_symbol": refs["human_id2symbol"].get(stable_id, ""),
                "ortholog_type": "self",
                "ortholog_confidence": "1",
                "ortholog_method": "human_input_ensembl_id",
                "ortholog_note": "",
            }
        return blank
    hom_key = {
        "Mus musculus": "mouse_homolog",
        "Rattus norvegicus": "rat_homolog",
        "Danio rerio": "zebrafish_homolog",
    }.get(organism)
    if hom_key:
        entry = refs[hom_key].get(stable_id)
        if entry:
            return {
                "human_ortholog": entry["human_ensembl"],
                "human_symbol": entry["human_symbol"],
                "ortholog_type": entry["orthology_type"],
                "ortholog_confidence": entry["orthology_confidence"],
                "ortholog_method": "ensembl_biomart_highconf_one2one",
                "ortholog_note": "",
            }
        # Record reason if a one2one exists at low confidence or non-one2one exists.
        audit_key = hom_key + "_audit"
        a = refs.get(audit_key, {}).get(stable_id)
        note = ""
        if a:
            note = (
                f"non_reliable_one2one_confidence={a.get('orthology_confidence','')}"
                if a.get("orthology_type") == "ortholog_one2one"
                else f"homology_type={a.get('orthology_type','')}"
            )
        else:
            note = "no_one2one_ortholog_in_ensembl"
        return {**blank, "ortholog_note": note}
    if organism == "Xenopus laevis":
        xb = xb_id or stable_id
        entry = refs["xb2human"].get(xb)
        if entry:
            return {
                "human_ortholog": entry["human_ensembl"],
                "human_symbol": entry["human_symbol"],
                "ortholog_type": "xenbase_human_ortholog",
                "ortholog_confidence": "",
                "ortholog_method": entry["method"],
                "ortholog_note": (
                    f"xenbase_human_symbol={entry.get('xenbase_human_symbol','')};"
                    f"xenbase_human_entrez={entry.get('xenbase_human_entrez','')}"
                ),
            }
        return {**blank, "ortholog_note": "no_unique_xenbase_human_ortholog"}
    return {**blank, "ortholog_note": f"unsupported_organism:{organism}"}
