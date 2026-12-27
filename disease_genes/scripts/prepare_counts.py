#!/usr/bin/env python3
"""Prepare per-study raw-count matrices and sample/design manifests for Step 2.

All matrices are built from the audited raw count files in
``disease_genes/data/raw/geo_suppl``.  Counts are never pooled or normalised
across studies.  Each output matrix has one row per original source gene/feature
identifier and one column per analytic sample.  A sample manifest records the
mapping from matrix column -> original count-file column -> GEO GSM, the
case/control condition, and study-specific covariates.  A design manifest
records the justified DESeq2 design.

Outputs (under ``disease_genes/data/processed/stage2``):
  counts/<GSE>.tsv.gz       original_gene_id + analytic sample count columns
  annotations/<GSE>.tsv.gz  optional source ID/symbol/Entrez annotation
  sample_manifest.csv       one row per analytic sample
  design_manifest.csv       one row per analysable study (35 studies)
  prepare_qc.csv            per-study validation/QC summary
  excluded_studies.csv      studies excluded before DESeq2 (GSE329414)
"""
from __future__ import annotations

import gzip
import io
import re
import sys
import tarfile
from pathlib import Path
from typing import Any

import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
BASE = SCRIPT_DIR.parent
RAW = BASE / "data" / "raw" / "geo_suppl"
OUT = BASE / "data" / "processed" / "stage2"
COUNTS_DIR = OUT / "counts"
ANNOT_DIR = OUT / "annotations"

META = pd.read_csv(BASE / "data" / "processed" / "sample_metadata_included.csv", dtype=str)

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def meta_for(gse: str) -> pd.DataFrame:
    return META[META["accession"] == gse].copy()


def meta_by_gsm(gse: str) -> dict[str, pd.Series]:
    m = meta_for(gse)
    return {str(r["gsm"]): r for _, r in m.iterrows()}


def meta_by_title(gse: str) -> dict[str, pd.Series]:
    m = meta_for(gse)
    return {str(r["title"]).strip(): r for _, r in m.iterrows()}


def read_tar_selected(gse: str, selected_gsms: set[str] | None = None):
    """Yield (gsm, member_name, m) for selected regular tar members."""
    path = RAW / gse / f"{gse}_RAW.tar"
    with tarfile.open(path) as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = Path(m.name).name
            gsm_m = re.match(r"^(GSM\d+)", name)
            if not gsm_m:
                continue
            gsm = gsm_m.group(1)
            if selected_gsms is not None and gsm not in selected_gsms:
                continue
            yield gsm, name, m, tf


def read_member_text(tf: tarfile.TarFile, m: tarfile.TarInfo) -> str:
    raw = tf.extractfile(m).read()
    if m.name.endswith(".gz"):
        raw = gzip.decompress(raw)
    return raw.decode("utf-8", errors="replace")


def make_prep(gse, organism, gene_ids, count_cols, sample_rows, design_class,
              design_formula, rationale, caveats="", n_rows_input=None,
              duplicate_rows_collapsed=0, annotation=None, qc_notes=""):
    """Create a Prepared dict; count_cols and gene_ids are equal-length."""
    gene_ids = pd.Series(gene_ids, dtype=str)
    if gene_ids.isna().any() or (gene_ids.str.strip() == "").any():
        raise ValueError(f"{gse}: blank/null gene identifiers")
    if gene_ids.duplicated().any():
        dups = gene_ids[gene_ids.duplicated()].unique()[:5]
        raise ValueError(f"{gse}: duplicate gene identifiers after prep: {dups}")
    if len(gene_ids) != len(count_cols):
        raise ValueError(f"{gse}: gene_ids/count column length mismatch")
    return {
        "gse": gse,
        "organism": organism,
        "gene_ids": gene_ids.tolist(),
        "count_cols": count_cols,
        "samples": sample_rows,
        "design_class": design_class,
        "design_formula": design_formula,
        "rationale": rationale,
        "caveats": caveats,
        "n_rows_input": n_rows_input if n_rows_input is not None else len(gene_ids),
        "duplicate_rows_collapsed": duplicate_rows_collapsed,
        "annotation": annotation,
        "qc_notes": qc_notes,
    }


def srow(gse, gsm, sample_id, source_column, condition, **cov):
    """Build a sample-manifest row with standard covariate columns."""
    row = {
        "accession": gse,
        "gsm": gsm or "",
        "sample_id": str(sample_id),
        "source_column": str(source_column),
        "group": condition,
        "condition": condition,
        "tag": "",
        "strain": "",
        "batch": "",
        "time": "",
        "hemisphere": "",
        "sex": "",
        "subject": "",
        "mapping_note": "",
    }
    row.update({k: str(v) for k, v in cov.items()})
    return row


def simple_matrix(gse, organism, rel_path, sep, id_col, selected_cols, sample_col_fn,
                  design_class="condition_only", design_formula="~ condition",
                  rationale="Single condition contrast; no other design covariate is identifiable from metadata.",
                  caveats="", annotation_cols=None, usecols=None, **read_kw):
    """Load a regular matrix and build a Prepared object using metadata lookups."""
    p = RAW / gse / rel_path
    kwargs = {"sep": sep, **read_kw}
    if usecols is not None:
        kwargs["usecols"] = usecols
    df = pd.read_csv(p, dtype={id_col: str}, **kwargs)
    if id_col is None:
        df = df.rename(columns={df.columns[0]: "_id"})
        id_col = "_id"
    gene_ids = df[id_col].astype(str).str.strip()
    n_input = len(df)
    # Name collisions after stripping should not occur in source tables; check.
    if gene_ids.duplicated().any():
        raise ValueError(f"{gse}: duplicate source IDs in matrix: {gene_ids[gene_ids.duplicated()].head().tolist()}")
    samples = []
    count_data = {}
    for source_col in selected_cols:
        sid, gsm, cond, cov, note = sample_col_fn(source_col)
        samples.append(srow(gse, gsm, sid, source_col, cond, mapping_note=note, **cov))
        count_data[sid] = df[source_col]
    annotation = None
    if annotation_cols:
        annotation = pd.DataFrame({"original_gene_id": gene_ids})
        for out_name, src_col in annotation_cols.items():
            if src_col in df.columns:
                annotation[out_name] = df[src_col].astype(str)
    return make_prep(gse, organism, gene_ids.tolist(), pd.DataFrame(count_data), samples,
                     design_class, design_formula, rationale, caveats,
                     n_rows_input=n_input, annotation=annotation)


# ---------------------------------------------------------------------------
# per-study loaders
# ---------------------------------------------------------------------------


def load_gse112627():
    gse = "GSE112627"
    samples = []
    cols = {}
    n_input = None
    with tarfile.open(RAW / gse / f"{gse}_RAW.tar") as tf:
        members = [m for m in tf.getmembers() if m.isfile()]
        for m in members:
            name = Path(m.name).name
            gsm = name.split("_")[0]
            mt = re.match(r"^GSM\d+_htseq-count_on_data_(P\d+)_(.+)_(\d+)\.tab\.gz$", name)
            if not mt:
                raise ValueError(f"Unexpected GSE112627 tar member: {name}")
            tag, mid, rep = mt.groups()
            strain = "F1" if mid.startswith("F1") else "129"
            genotype = mid[len(strain):]
            cond = "case" if genotype.startswith("KO") else "control"
            txt = read_member_text(tf, m)
            rows = [ln.split("\t") for ln in txt.splitlines() if ln.strip()]
            ids = [r[0] for r in rows]
            vals = pd.to_numeric([r[1] for r in rows], errors="coerce")
            if n_input is None:
                n_input = len(ids)
                base_ids = ids
            if ids != base_ids:
                raise ValueError("GSE112627 tar members differ in row order")
            sid = gsm
            cols[sid] = pd.Series(vals)
            note = "P24 129 genotype taken from internal tar filename per audit (GEO titles/characteristics swapped)"
            samples.append(srow(gse, gsm, sid, name, cond, tag=tag, strain=strain, mapping_note=note))
    return make_prep(gse, "Mus musculus", base_ids, pd.DataFrame(cols), samples,
                     "condition_plus_tag_strain", "~ tag + strain + condition",
                     "Scn1a+/- vs WT Dravet-model hippocampus spans two ages (P14/P24) and two genetic backgrounds (F1/129); both are plausible technical/biological covariates.",
                     "P24 129 case/control labels follow internal tar filenames (129KO cases, 129WT controls); GEO titles/characteristics for these six GSMs are swapped. Seizure phenotype is not used as the contrast.",
                     n_rows_input=n_input,
                     qc_notes="25 per-GSM htseq-count files; counts integer; 14 case (KO) vs 11 control (WT).")


def load_gse128300():
    gse = "GSE128300"
    df = pd.read_csv(RAW / gse / f"{gse}_RNAstrandedRev_simp_2019.mx.txt.gz", sep="\t", dtype={"Geneid": str})
    idc = "Geneid"
    sample_cols = [c for c in df.columns if c != idc]
    t2g = meta_by_title(gse)
    def fn(col):
        title = re.sub(r"-mRNA$", "-RNA", col, flags=re.I)
        if title not in t2g:
            raise ValueError(f"GSE128300 column {col} -> title {title} not in metadata")
        r = t2g[title]
        return col, str(r["gsm"]), str(r["group"]), {}, ""
    return simple_matrix(gse, "Homo sapiens", f"{gse}_RNAstrandedRev_simp_2019.mx.txt.gz",
                         "\t", idc, sample_cols, fn, rationale="Human resected FCD/HS-epilepsy vs non-epilepsy brain; no further design covariate recorded.",
                         caveats="Columns KK#-MRNA map to GEO GSM title KK#-RNA; 20 cases (15 FCD + 5 HS) vs 8 non-epilepsy controls.",
                         usecols=list(df.columns))


def load_gse128573():
    gse = "GSE128573"
    df = pd.read_csv(RAW / gse / f"{gse}_htseq_rawCounts.txt.gz", sep="\t", index_col=0)
    desc2gsm = {
        "Sample_117645": "GSM3680403", "Sample_117646": "GSM3680404",
        "Sample_117647": "GSM3680405", "Sample_117648": "GSM3680406",
        "Sample_117649": "GSM3680407", "Sample_117650": "GSM3680408",
        "Sample_117651": "GSM3680409", "Sample_117652": "GSM3680410",
    }
    mb = meta_by_gsm(gse)
    sample_cols = [c for c in df.columns if c in desc2gsm]
    samples = []
    data = {}
    for col in sample_cols:
        gsm = desc2gsm[col]
        r = mb[gsm]
        samples.append(srow(gse, gsm, col, col, str(r["group"]), mapping_note="matrix column mapped to GSM via GEO Sample_description"))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", df.index.astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Scn1b-null vs WT cortical layer VI at P10; constant tissue/age.",
                     "Columns Sample_117645..652 mapped via GEO Sample_description; 4 KO vs 4 WT.")


def load_gse133554():
    gse = "GSE133554"
    mb = meta_by_gsm(gse)
    selected = {g for g, r in mb.items() if r["group"] in ("case", "control")}
    cols = {}
    samples = []
    base_ids = None
    with tarfile.open(RAW / gse / f"{gse}_RAW.tar") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = Path(m.name).name
            gsm = name.split("_")[0]
            if gsm not in selected:
                continue
            txt = read_member_text(tf, m)
            lines = [ln for ln in txt.splitlines() if ln.strip()]
            rows = [ln.split("\t") for ln in lines]
            rows = [r for r in rows if not r[0].startswith("N_")]
            ids = [r[0] for r in rows]
            vals = [int(r[1]) for r in rows]
            if base_ids is None:
                base_ids = ids
            if ids != base_ids:
                raise ValueError("GSE133554 members differ in row order")
            sid = gsm
            cols[sid] = pd.Series(vals)
            r = mb[gsm]
            samples.append(srow(gse, gsm, sid, name, str(r["group"]),
                                mapping_note="STAR ReadsPerGene column 2 (unstranded); N_* summary rows dropped"))
    return make_prep(gse, "Mus musculus", base_ids, pd.DataFrame(cols), samples,
                     "condition_only", "~ condition",
                     "Epileptic (KA) vs control mouse hippocampus, sgLacZ-only arm; same age/tissue.",
                     "Only sgLacZ arm included (6 epileptic vs 5 control); sgKcna1 arm excluded. STAR unstranded count column 2 used; 4 N_* rows dropped.",
                     n_rows_input=len(base_ids) + 4,
                     qc_notes="17 tar members present; 11 analytic sgLacZ GSMs selected.")


def load_gse138100():
    gse = "GSE138100"
    df = pd.read_csv(RAW / gse / f"{gse}_counts_gencode.M16.txt.gz", sep="\t", dtype={"GeneID": str})
    selected = ["KRp_1", "KRp_2", "KRp_3", "SRp_1", "SRp_2", "SRp_3"]
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for col in selected:
        title = col + "_mRNA"
        r = t2g[title]
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"])))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", df["GeneID"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Kainate vs sham right hippocampus, NeuN-positive neuronal fraction 24 h post-injection.",
                     "NeuN-negative fraction from same animals excluded to avoid pseudoreplication.")


def load_gse138370():
    gse = "GSE138370"
    p = RAW / gse / f"{gse}_feature_counts.txt.gz"
    df = pd.read_csv(p, sep="\t", comment="#", dtype={"Geneid": str})
    count_cols = [c for c in df.columns if c.endswith(".bam")]
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for col in count_cols:
        short = col.split("_")[0]
        r = t2g[short]
        samples.append(srow(gse, str(r["gsm"]), short, col, str(r["group"])))
        data[short] = df[col]
    return make_prep(gse, "Mus musculus", df["Geneid"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "ORAI1 transgenic vs wild-type hippocampus; condition contrast only.",
                     "featureCounts '# Program' preamble skipped; 6 BAM count columns retained.")


def load_gse139914():
    gse = "GSE139914"
    p = RAW / gse / f"{gse}_Within_Subject_RawCounts.txt.gz"
    with gzip.open(p, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = []
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) != len(header) + 1:
                raise ValueError(f"GSE139914 row field count mismatch: {len(parts)} vs {len(header)+1}")
            rows.append(parts)
    ids = [r[0] for r in rows]
    if len(ids) != len(set(ids)):
        # report duplicates explicitly
        dup = pd.Series(ids)[pd.Series(ids).duplicated()].unique()[:10]
        raise ValueError(f"GSE139914 duplicate gene symbols: {dup}")
    df = pd.DataFrame([list(map(int, r[1:])) for r in rows], columns=header)
    mb = meta_for(gse)
    selected_rows = mb[mb["group"].isin(["case", "control"])]
    selected = selected_rows["title"].astype(str).tolist()
    samples = []
    for _, r in selected_rows.iterrows():
        col = str(r["title"])
        m = re.search(r"batch: (\d+)", str(r["characteristics_all"]))
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"]), batch=m.group(1) if m else "",
                            mapping_note="batch is fully confounded with condition (cases batch 2, controls batch 1)"))
    data = {s["sample_id"]: df[s["sample_id"]] for s in samples}
    return make_prep(gse, "Homo sapiens", ids, pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Post-mortem BA38 epilepsy vs healthy controls; batch is completely confounded with condition (cases batch 2, controls batch 1), so batch is not estimable and is omitted from the model.",
                     "Legacy/resected 'Lega_*' columns excluded; analytic 8 cases vs 12 controls. Confounded batch is recorded but cannot be adjusted.",
                     n_rows_input=len(ids),
                     qc_notes="Header has 47 sample names; data rows have gene + 47 counts.")


def load_gse143555():
    gse = "GSE143555"
    mb = meta_by_gsm(gse)
    selected = {g for g, r in mb.items() if r["group"] in ("case", "control")}
    cols = {}
    samples = []
    base_ids = None
    with tarfile.open(RAW / gse / f"{gse}_RAW.tar") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = Path(m.name).name
            gsm = name.split("_")[0]
            if gsm not in selected:
                continue
            txt = read_member_text(tf, m)
            rows = [ln.split("\t") for ln in txt.splitlines() if ln.strip()]
            ids = [r[0] for r in rows]
            vals = [int(r[1]) for r in rows]
            if base_ids is None:
                base_ids = ids
            if ids != base_ids:
                raise ValueError("GSE143555 tar members differ in row order")
            cols[gsm] = pd.Series(vals)
            r = mb[gsm]
            samples.append(srow(gse, gsm, gsm, name, str(r["group"])))
    return make_prep(gse, "Rattus norvegicus", base_ids, pd.DataFrame(cols), samples,
                     "condition_only", "~ condition",
                     "Deep CA1 epileptic vs control rat hippocampus; analytic deep-sublayer samples only.",
                     "Superficial CA1 samples excluded; per-GSM count files mapped directly by tar filename GSM.",
                     n_rows_input=len(base_ids))


def load_gse153976():
    gse = "GSE153976"
    df = pd.read_csv(RAW / gse / f"{gse}_counts_gencode.M16_LEFT.txt.gz", sep="\t", dtype={"GeneID": str})
    selected = ["KLp_1", "KLp_2", "KLp_3", "SLp_1", "SLp_2", "SLp_3"]
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for col in selected:
        r = t2g[col + "_mRNA"]
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"])))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", df["GeneID"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Kainate vs sham left hippocampus, NeuN-positive neuronal fraction.",
                     "NeuN-negative columns excluded.")


def load_gse164306():
    gse = "GSE164306"
    mb = meta_by_gsm(gse)
    selected = {g for g, r in mb.items() if r["group"] in ("case", "control")}
    cols = {}
    samples = []
    base_ids = None
    with tarfile.open(RAW / gse / f"{gse}_RAW.tar") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = Path(m.name).name
            gsm = name.split("_")[0]
            if gsm not in selected:
                continue
            txt = read_member_text(tf, m)
            lines = [ln for ln in txt.splitlines() if ln.strip()]
            if not lines[0].lower().startswith("geneid"):
                raise ValueError(f"GSE164306 unexpected header in {name}: {lines[0][:80]}")
            rows = [ln.split("\t") for ln in lines[1:]]
            ids = [r[0] for r in rows]
            vals = [int(r[1]) for r in rows]
            if base_ids is None:
                base_ids = ids
            if ids != base_ids:
                raise ValueError("GSE164306 tar members differ in row order")
            cols[gsm] = pd.Series(vals)
            samples.append(srow(gse, gsm, gsm, name, str(mb[gsm]["group"])))
    return make_prep(gse, "Mus musculus", base_ids, pd.DataFrame(cols), samples,
                     "condition_only", "~ condition",
                     "Tsc1 conditional deletion Day 8 vs Cre-negative controls; single timepoint/day 8 selected.",
                     "Other timepoints (Day 4/6/13) and rapamycin arms excluded; 4 Day-8 cases vs 4 controls.")


def load_gse168375():
    gse = "GSE168375"
    mb = meta_by_gsm(gse)
    selected = {g for g, r in mb.items() if r["group"] in ("case", "control")}
    cols = {}
    samples = []
    base_ids = None
    with tarfile.open(RAW / gse / f"{gse}_RAW.tar") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = Path(m.name).name
            gsm = name.split("_")[0]
            if gsm not in selected:
                continue
            txt = read_member_text(tf, m)
            rows = [ln.split("\t") for ln in txt.splitlines() if ln.strip()]
            ids = [r[0] for r in rows]
            vals = [int(r[1]) for r in rows]
            if base_ids is None:
                base_ids = ids
            if ids != base_ids:
                raise ValueError("GSE168375 tar members differ in row order")
            cols[gsm] = pd.Series(vals)
            r = mb[gsm]
            bm = re.search(r"sequencing batch: (\d+)", str(r["characteristics_all"]))
            samples.append(srow(gse, gsm, gsm, name, str(r["group"]), batch=bm.group(1) if bm else ""))
    return make_prep(gse, "Homo sapiens", base_ids, pd.DataFrame(cols), samples,
                     "condition_plus_batch", "~ condition + batch",
                     "Immunopanned cortical astrocytes: epilepsy vs control with four sequencing batches. Batch is partially confounded (batch 1 cases only) but design is full rank because batches 2-4 contain both conditions, so condition is estimable adjusting for batch.",
                     "Batch 1 has cases only; batch effect adjustment relies on within-batch case/control comparisons in batches 2-4 and the assumption of a common condition effect. Peritumor samples (6) excluded.",
                     n_rows_input=len(base_ids),
                     qc_notes="49 tar members; 31 cases + 12 controls selected; batches 1-4 recorded from characteristics.")


def load_gse169481():
    gse = "GSE169481"
    m1 = pd.read_csv(RAW / gse / f"{gse}_Scn1a_GENE_MATRIX_1.txt.gz", sep="\t", dtype={"gene_id": str})
    m2 = pd.read_csv(RAW / gse / f"{gse}_Scn1a_GENE_MATRIX_2.txt.gz", sep="\t", dtype={"gene_id": str})
    n_input = len(m1) + len(m2)
    dup_collapsed = int(m1["gene_id"].duplicated().sum() + m2["gene_id"].duplicated().sum())
    m1 = m1.assign(gene_id=m1["gene_id"].astype(str)).groupby("gene_id", sort=False).sum(numeric_only=True).reset_index()
    m2 = m2.assign(gene_id=m2["gene_id"].astype(str)).groupby("gene_id", sort=False).sum(numeric_only=True).reset_index()
    cases = ["Scn1a_9_F_Het_S153", "Scn1a_10_M_Het_S154", "Scn1a_11_M_Het_S155", "Scn1a_13_M_Het_S157"]
    ctrl1 = ["Scn1a_12_M_WT_S156", "Scn1a_15_M_WT_S158", "Scn1a_16_M_WT_S159"]
    ctrl2 = ["DSRR00_02_S1", "DSRR00_05_S2"]
    part1 = m1[["gene_id"] + cases + ctrl1].copy()
    part2 = m2[["gene_id"] + ctrl2].copy()
    merged = part1.merge(part2, on="gene_id", how="inner")
    desc2gsm = {
        "DSRR00_02_S1": "GSM5206911", "DSRR00_05_S2": "GSM5206912",
        "DSRR00_11_S4": "GSM5206913", "DSRR00_17_S6": "GSM5206914",
        "Scn1a_10_M_Het_S154": "GSM5206915", "Scn1a_11_M_Het_S155": "GSM5206916",
        "Scn1a_12_M_WT_S156": "GSM5206917", "Scn1a_13_M_Het_S157": "GSM5206918",
        "Scn1a_15_M_WT_S158": "GSM5206919", "Scn1a_16_M_WT_S159": "GSM5206920",
        "Scn1a_9_F_Het_S153": "GSM5206921",
    }
    mb = meta_by_gsm(gse)
    samples = []
    for col in cases + ctrl1 + ctrl2:
        gsm = desc2gsm[col]
        r = mb[gsm]
        sex = "F" if "_F_" in col else "M"
        note = "Merged on common gene IDs across MATRIX_1/MATRIX_2; duplicate 1-Mar/2-Mar rows summed within matrix" if col in ctrl2 else "MATRIX_1; duplicate 1-Mar/2-Mar rows summed within matrix"
        samples.append(srow(gse, gsm, col, col, str(r["group"]), sex=sex, mapping_note=note))
    data = {col: merged[col] for col in cases + ctrl1 + ctrl2}
    return make_prep(gse, "Mus musculus", merged["gene_id"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_plus_sex", "~ sex + condition",
                     "Scn1a heterozygous (HT) vs WT hippocampus; both sexes represented in both groups (cases 1F/3M, controls 2F/3M), so sex is included as a justified covariate.",
                     "KO columns excluded. Duplicate symbol-like IDs 1-Mar/2-Mar summed within each matrix; matrices merged on 23,669 common gene IDs (720 MATRIX_1-only and 344 MATRIX_2-only rows dropped under intersection rule).",
                     n_rows_input=n_input, duplicate_rows_collapsed=dup_collapsed,
                     qc_notes="4 HT cases vs 5 WT controls; intersection of matrices used.")


def load_gse173311():
    gse = "GSE173311"
    df = pd.read_csv(RAW / gse / f"{gse}_Raw_counts_matrix.txt.gz", sep="\t", dtype={"Gene_ID": str})
    df["Gene_ID"] = df["Gene_ID"].str.strip()
    selected = ["PBS-1", "PBS-2", "PBS-4", "PTZ-1", "PTZ-2", "PTZ-4"]
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for col in selected:
        r = t2g[col]
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"])))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", df["Gene_ID"].tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "PTZ-treated vs PBS control brain endothelial cells; all male same age.",
                     "Trailing spaces stripped from versioned Ensembl gene IDs.")


def load_gse173885():
    gse = "GSE173885"
    mb = meta_by_gsm(gse)
    selected = {g for g, r in mb.items() if r["group"] in ("case", "control")}
    cols = {}
    samples = []
    base_ids = None
    with tarfile.open(RAW / gse / f"{gse}_RAW.tar") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = Path(m.name).name
            gsm = name.split("_")[0]
            if gsm not in selected:
                continue
            txt = read_member_text(tf, m)
            rows = [ln.split("\t") for ln in txt.splitlines() if ln.strip()]
            ids = [r[0] for r in rows]
            vals = [int(r[1]) for r in rows]
            if base_ids is None:
                base_ids = ids
            if ids != base_ids:
                raise ValueError("GSE173885 tar members differ in row order")
            cols[gsm] = pd.Series(vals)
            samples.append(srow(gse, gsm, gsm, name, str(mb[gsm]["group"])))
    return make_prep(gse, "Rattus norvegicus", base_ids, pd.DataFrame(cols), samples,
                     "condition_only", "~ condition",
                     "Audiogenic-epilepsy-prone (KM) vs wild-type rat corpora quadrigemina; O-line excluded.",
                     "O_* less-prone samples excluded; 3 KM cases vs 4 wild-type controls.")


def load_gse186334():
    gse = "GSE186334"
    guide_lines = []
    with gzip.open(RAW / gse / f"{gse}_guide_Cx_cyt_CTLvsW0.txt.gz", "rt") as fh:
        for line in fh:
            if line.strip():
                parts = line.strip().split()
                label = parts[0].replace(".counts", "")
                grp = parts[1]
                guide_lines.append((label, grp))
    labels = [x[0] for x in guide_lines]
    with gzip.open(RAW / gse / f"{gse}_Cx_cyt_CTLvsW0_countTable_edgeR.txt.gz", "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        raw_rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    if len(labels) != 12 or header[0] != "gene" or len(header) != 13:
        raise ValueError(f"GSE186334 unexpected dimensions: guide={len(labels)}, header={len(header)}")
    if header[1:7] != ["CTL"] * 6 or header[7:] != ["W0"] * 6:
        raise ValueError(f"GSE186334 unexpected duplicate header groups: {header}")
    ids = [r[0] for r in raw_rows]
    df = pd.DataFrame([r[1:] for r in raw_rows], columns=labels).astype(int)
    mb_title = meta_by_title(gse)
    samples = []
    for label, grp in guide_lines:
        cond = "control" if grp == "CTL" else "case"
        # locate metadata row whose title contains [label]
        hit = None
        for r in meta_for(gse).itertuples():
            if f"[{label}]" in str(r.title):
                hit = r
                break
        if hit is None:
            raise ValueError(f"GSE186334 no metadata row for {label}")
        if str(hit.group) != cond:
            raise ValueError(f"GSE186334 group mismatch for {label}: metadata={hit.group}, guide={grp}")
        samples.append(srow(gse, str(hit.gsm), label, label, cond,
                            mapping_note="duplicate count-table column labels CTL/W0 assigned by guide-file order"))
    data = {s["sample_id"]: df[s["sample_id"]] for s in samples}
    return make_prep(gse, "Homo sapiens", ids, pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "mTLE non-hippocampal-sclerosis (W0) vs post-mortem controls, cortex cytoplasm; one contrast from guide file.",
                     "Only Cx_cyt_CTLvsW0 table used (6 controls vs 6 cases), superseding the broader Step-1 46-vs-22 series description. Duplicate CTL/W0 column labels assigned by guide order.",
                     n_rows_input=len(ids),
                     qc_notes="Guide file order defines six CTL and six W0 sample columns.")


def load_gse198756():
    gse = "GSE198756"
    p = RAW / gse / f"{gse}_Processed.Data.Matrix.csv.gz"
    df = pd.read_csv(p, index_col=0, dtype={0: str})
    if df.index.name != "Unnamed: 0" and df.index.name not in (None, ""):
        pass
    df.index = df.index.astype(str)
    cases = ["IGF106020", "IGF106026", "IGF106030", "IGF106032", "IGF106036", "IGF106041", "IGF106044", "IGF106049"]
    controls = ["IGF106043", "IGF106023", "IGF106025", "IGF106027", "IGF106035", "IGF106037", "IGF106039", "IGF106050"]
    t2g = meta_by_title(gse)
    samples = []
    for group_name, cols in [("case", cases), ("control", controls)]:
        for col in cols:
            r = t2g[col]
            samples.append(srow(gse, str(r["gsm"]), col, col, group_name))
    data = {c: df[c] for c in cases + controls}
    return make_prep(gse, "Rattus norvegicus", df.index.tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "GAERS vs non-epileptic control (NEC) rat brain; non-exposed arms only.",
                     "VPA-exposed arms excluded; 8 GAERS cases vs 8 NEC controls.")


def load_gse213393():
    gse = "GSE213393"
    df = pd.read_csv(RAW / gse / f"{gse}_geneCounts.tsv.gz", sep="\t", dtype={"Geneid": str})
    di_cols = [c for c in df.columns if c.endswith("DI")]
    if len(di_cols) != 24:
        raise ValueError(f"GSE213393 expected 24 ipsilateral DI columns, got {len(di_cols)}")
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for col in di_cols:
        r = t2g[col]
        mt = re.search(r"time: (Day\s*\d+)", str(r["characteristics_all"]))
        if not mt:
            raise ValueError(f"GSE213393 no time for {col}")
        time = mt.group(1).replace(" ", "")
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"]), time=time))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", df["Geneid"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_plus_time", "~ time + condition",
                     "Intra-amygdala kainate vs saline ipsilateral dentate gyrus across Day 3/7/14; time is a balanced design factor and included to control temporal variation.",
                     "Contralateral DC columns excluded; 12 KA cases and 12 saline controls (4 per timepoint each).",
                     n_rows_input=len(df))


def load_gse213488():
    gse = "GSE213488"
    df = pd.read_csv(RAW / gse / f"{gse}_grey_matter_count.csv.gz", dtype={"gene_id": str})
    mb = meta_for(gse)
    samples = []
    for _, r in mb.iterrows():
        title = str(r["title"])
        mt = re.search(r"sample (\d+)", title)
        if not mt:
            raise ValueError(f"GSE213488 cannot parse sample number from title: {title}")
        col = "s" + mt.group(1)
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"])))
    selected = [s["sample_id"] for s in samples]
    if len(selected) != 17:
        raise ValueError(f"GSE213488 expected 17 analytic samples, got {len(selected)}")
    data = {c: df[c] for c in selected}
    return make_prep(gse, "Homo sapiens", df["gene_id"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "FCD II frontal-lobe grey matter vs autopsy controls; condition contrast only.",
                     "Grey-matter file used; s# columns mapped to GSM via sample number in GEO titles; 13 FCD vs 4 controls.")


def load_gse215425():
    gse = "GSE215425"
    p = RAW / gse / f"{gse}_processed_data.csv.gz"
    df = pd.read_csv(p, sep="\t", dtype={"EnsemblID": str})
    df = df.rename(columns={"EnsemblID": "original_gene_id"})
    orig_cols = [
        "HPC_WT/WT_M3", "HPC_WT/WT_M2", "HPC_WT/WT_M1", "HPC_WT/WT_F5", "HPC_WT/WT_F4",
        "HPC_P47T/P47T_M7", "HPC_P47T/P47T_M6", "HPC_P47T/P47T_F9", "HPC_P47T/P47T_F8", "HPC_P47T/P47T_F10",
    ]
    sample_ids = [c.replace("/", "_") for c in orig_cols]
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for orig, sid in zip(orig_cols, sample_ids):
        r = t2g[orig]
        sex_m = re.search(r"_([MF])\d+$", orig)
        sex = sex_m.group(1) if sex_m else ""
        samples.append(srow(gse, str(r["gsm"]), sid, orig, str(r["group"]), sex=sex))
        data[sid] = df[orig]
    annotation = pd.DataFrame({"original_gene_id": df["original_gene_id"].astype(str),
                               "source_symbol": df["Gene_Symbol"].astype(str)})
    return make_prep(gse, "Mus musculus", df["original_gene_id"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_plus_sex", "~ sex + condition",
                     "Hippocampus Wwox P47T/P47T vs WT/WT; both sexes represented in both genotypes (WT 3M/2F, P47T 2M/3F), so sex is included as a covariate.",
                     "Only HPC columns used; PFC/CTX/CB columns excluded. Sample IDs sanitised from column names containing '/'.",
                     annotation=annotation)


def load_gse223740():
    gse = "GSE223740"
    df_c = pd.read_csv(RAW / gse / f"{gse}_Con_HA_count.csv.gz", dtype={"gene_id": str}).drop(columns=["Unnamed: 0"])
    df_i = pd.read_csv(RAW / gse / f"{gse}_Ipsi_HA_count.csv.gz", dtype={"gene_id": str}).drop(columns=["Unnamed: 0"])
    if not (df_c["gene_id"].astype(str).tolist() == df_i["gene_id"].astype(str).tolist()):
        raise ValueError("GSE223740 Con/Ipsi gene order differs")
    mb = meta_for(gse)
    selected_rows = mb[mb["group"].isin(["case", "control"])]
    samples = []
    data = {}
    col_order = []
    # retain file column order but only selected analytic columns
    selected_cols = set()
    for _, r in selected_rows.iterrows():
        sid = str(r["title"]).strip().split()[-1]
        selected_cols.add(sid)
    for side, df_side in [("Con", df_c), ("Ipsi", df_i)]:
        for col in df_side.columns:
            if col == "gene_id" or col not in selected_cols:
                continue
            r = selected_rows[selected_rows["title"].str.strip().str.endswith(" " + col)].iloc[0]
            hem = "contra" if side == "Con" else "ipsi"
            subj = re.sub(r"_H_(Con|Ipsi)$", "", col)
            samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"]),
                                hemisphere=hem, subject=subj))
            data[col] = df_side[col]
            col_order.append(col)
    if len(col_order) != 19:
        raise ValueError(f"GSE223740 expected 19 analytic samples, got {len(col_order)}")
    return make_prep(gse, "Mus musculus", df_c["gene_id"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_plus_hemisphere", "~ hemisphere + condition",
                     "Post-traumatic epilepsy PTE+ vs sham astrocytes, combining contralateral and ipsilateral hippocampi; hemisphere is included as a fixed covariate.",
                     "Repeated hemispheres from the same animals create pseudoreplication (several subjects contribute both contra and ipsi samples) that DESeq2 cannot model with random effects; hemisphere adjustment only partially addresses it. Five cases are contralateral and four ipsilateral; 5+5 sham controls.",
                     n_rows_input=len(df_c))


def load_gse241219():
    gse = "GSE241219"
    with gzip.open(RAW / gse / f"{gse}_exprMatrix.tsv.gz", "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        sample_cols = hdr[1:] if hdr[0] == "" else hdr
        rows = []
        for ln in fh:
            if not ln.strip():
                continue
            parts = ln.rstrip("\n").split("\t")
            rows.append(parts)
    ids = [r[0] for r in rows]
    df = pd.DataFrame([r[1:] for r in rows], columns=sample_cols).astype(int)
    num2gsm = {
        "115": "GSM7719597", "116": "GSM7719598", "92": "GSM7719599",
        "109": "GSM7719600", "111": "GSM7719601", "163": "GSM7719602",
        "162": "GSM7719603", "94": "GSM7719604", "96": "GSM7719605",
        "97": "GSM7719606", "98": "GSM7719607", "99": "GSM7719608",
        "113": "GSM7719609", "121": "GSM7719610", "122": "GSM7719611",
        "118": "GSM7719612", "117": "GSM7719613", "102": "GSM7719614",
        "167": "GSM7719615", "168": "GSM7719616", "169": "GSM7719617",
        "120": "GSM7719618", "119": "GSM7719619", "104": "GSM7719620",
    }
    mb = meta_by_gsm(gse)
    samples = []
    for col in sample_cols:
        if col not in num2gsm:
            raise ValueError(f"GSE241219 unmapped numeric column {col}")
        gsm = num2gsm[col]
        r = mb[gsm]
        tm = re.search(r"time: ([0-9]+h)", str(r["characteristics_all"]))
        samples.append(srow(gse, gsm, col, col, str(r["group"]), time=tm.group(1) if tm else "",
                            mapping_note="numeric matrix column mapped to GSM via GEO Sample_description"))
    data = {c: df[c] for c in sample_cols}
    return make_prep(gse, "Mus musculus", ids, pd.DataFrame(data), samples,
                     "condition_plus_time", "~ time + condition",
                     "Pilocarpine-treated vs untreated mouse CA1 across timepoints; time is included as a fixed covariate. Both groups share 12/36/72 h while treated-only 6/24 h samples are absorbed by time effects, so condition remains estimable under a common time-adjusted effect.",
                     "Time distribution is unbalanced: controls have 12/36/72 h only; treated have 6/12/24/36/72 h. Model assumes no condition-by-time interaction.",
                     n_rows_input=len(ids),
                     qc_notes="24 numeric sample columns mapped via GEO descriptions; 15 treated vs 9 untreated.")


def load_gse246519():
    gse = "GSE246519"
    df = pd.read_csv(RAW / gse / f"{gse}_Expression_Profile.mm10.gene_final.txt.gz", sep="\t", dtype={"Gene_ID": str})
    if df["Gene_ID"].duplicated().any():
        raise ValueError("GSE246519 duplicate Gene_ID")
    order = ["B437", "B441", "B442", "B150", "B153", "WTSE131C"]
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for sid in order:
        col = f"{sid}_Read_Count"
        r = t2g[sid]
        samples.append(srow(gse, str(r["gsm"]), sid, col, str(r["group"])))
        data[sid] = df[col]
    annotation = pd.DataFrame({
        "original_gene_id": df["Gene_ID"].astype(str),
        "source_symbol": df["Gene_Symbol"].astype(str),
        "source_transcript": df["Transcript_ID"].astype(str),
    })
    return make_prep(gse, "Mus musculus", df["Gene_ID"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Pilocarpine-treated vs saline sham WT-genotype arm; only raw Read_Count columns used.",
                     "FPKM/TPM columns excluded. cKO genotype arms excluded; 3 WT controls vs 3 WT cases.",
                     annotation=annotation,
                     qc_notes="Only *_Read_Count columns used; Gene_ID is Entrez-like with Gene_Symbol annotation.")


def load_gse264537():
    gse = "GSE264537"
    df = pd.read_csv(RAW / gse / f"{gse}_raw_counts.csv.gz", dtype={"ID": str})
    case_map = {
        "KC872RL.KO.SD": "KC872RL", "KC873RR.KO.SD": "KC873RR",
        "KC888LL.KO.SD": "KC888LL", "KC893RL.KO.SD": "KC893RL",
    }
    ctrl_map = {
        "KC890RL.WT.SD": "KC890RL", "KC894RLL.WT.SD": "KC894RLL",
        "KC897RR.WT.SD": "KC897RR", "KC900RLL.WT.SD": "KC900RLL",
    }
    samples = []
    data = {}
    # Positional within-genotype GSM mapping in matrix column order (documented; no animal IDs in file).
    ctrl_gsms = ["GSM8219665", "GSM8219666", "GSM8219667", "GSM8219668"]
    case_gsms = ["GSM8219669", "GSM8219670", "GSM8219671", "GSM8219672"]
    ctrl_cols = [c for c in df.columns if c in ctrl_map]
    case_cols = [c for c in df.columns if c in case_map]
    if len(ctrl_cols) != 4 or len(case_cols) != 4:
        raise ValueError(f"GSE264537 selected columns {ctrl_cols} / {case_cols}")
    for i, col in enumerate(ctrl_cols):
        sid = ctrl_map[col]
        samples.append(srow(gse, ctrl_gsms[i], sid, col, "control",
                            mapping_note="no external animal IDs; positional within-genotype mapping only"))
        data[sid] = df[col]
    for i, col in enumerate(case_cols):
        sid = case_map[col]
        samples.append(srow(gse, case_gsms[i], sid, col, "case",
                            mapping_note="no external animal IDs; positional within-genotype mapping only"))
        data[sid] = df[col]
    annotation = pd.DataFrame({"original_gene_id": df["ID"].astype(str),
                               "source_symbol": df["Gene.name"].astype(str)})
    return make_prep(gse, "Mus musculus", df["ID"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Kcna1 KO vs WT hippocampus on standard diet; condition contrast only.",
                     "Only WT.SD (4) and KO.SD (4) columns selected; ketogenic-diet arms excluded. Count file has animal codes but no explicit animal-to-GSM table; GSM assignment is positional within genotype (documented, not independently externally verifiable).",
                     annotation=annotation)


def load_gse272142():
    gse = "GSE272142"
    df = pd.read_excel(RAW / gse / f"{gse}_genes.rawcount.anno.xlsx", dtype={"#id": str})
    idc = df.columns[0]
    selected = ["TLE1_DG", "TLE3_DG", "TLE5_DG", "TLE6_DG", "TLE7_DG", "TLE8_DG",
                "XY161222", "XY171205", "XY171229", "XY180413", "XYA0513A", "XYA0516B"]
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for col in selected:
        r = t2g[col]
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"])))
        data[col] = df[col]
    annotation = pd.DataFrame({
        "original_gene_id": df[idc].astype(str),
        "source_symbol": df["Symbol"].astype(str),
        "source_entrez": df["Entrez"].astype(str),
    })
    return make_prep(gse, "Homo sapiens", df[idc].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Temporal-lobe epilepsy dentate gyrus vs non-epilepsy controls; condition contrast only.",
                     "Raw-count xlsx includes both ENSG and NONHSAG identifiers; NONHSAG rows retained in count matrix but cannot be mapped to human Ensembl stable IDs.",
                     annotation=annotation)


def load_gse275235():
    gse = "GSE275235"
    df = pd.read_csv(RAW / gse / f"{gse}_Raw_gene_counts.txt.gz", sep="\t", index_col=0)
    df.index = df.index.astype(str)
    selected = ["WT1", "WT2", "WT3", "DM1", "DM2", "DM3"]
    samples = []
    data = {}
    for col in selected:
        prefix = "WT" if col.startswith("WT") else "DM"
        rep = col[-1]
        if prefix == "WT":
            title = f"WT biol rep {rep}"
            cond = "control"
        else:
            title = f"DM biol rep {rep}"
            cond = "case"
        t2g = meta_by_title(gse)
        r = t2g[title]
        samples.append(srow(gse, str(r["gsm"]), col, col, cond))
        data[col] = df[col]
    return make_prep(gse, "Danio rerio", df.index.tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Double-mutant 5a-/-;5b-/- (DM) vs WT zebrafish heads; 5a/5b single mutants excluded.",
                     "Only WT and DM replicates used (3 vs 3); row IDs are Lawson LL identifiers.")


def load_gse287823():
    gse = "GSE287823"
    df = pd.read_csv(RAW / gse / f"{gse}_subread_counts.csv.gz", index_col=0)
    df.index = df.index.astype(str)
    s_to_gsm = {
        "S1": "GSM8752003", "S4": "GSM8752004", "S5": "GSM8752005", "S6": "GSM8752006",
        "S13": "GSM8752007", "S14": "GSM8752008", "S16": "GSM8752009", "S17": "GSM8752010",
    }
    mb = meta_by_gsm(gse)
    samples = []
    data = {}
    for col, gsm in s_to_gsm.items():
        r = mb[gsm]
        samples.append(srow(gse, gsm, col, col, str(r["group"]),
                            mapping_note="S# mapped to GSM via GEO library_name from audited SOFT metadata"))
        data[col] = df[col]
    return make_prep(gse, "Rattus norvegicus", df.index.tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Kindled 3-Class-V (epileptic) vs sham rat hippocampal tissue; condition contrast only.",
                     "Only S1/S4/S5/S6 controls and S13/S14/S16/S17 cases selected; other columns outside analytic subset excluded.")


def load_gse299376():
    gse = "GSE299376"
    df = pd.read_csv(RAW / gse / f"{gse}_Genecounts.csv.gz", encoding="utf-8-sig")
    idc = df.columns[0]
    selected = ["CAG_GFP1", "CAG_GFP2", "CAGPC1", "CAGPC2", "CAGSC1", "CAGSC2", "CAGSC3"]
    lib2gsm = {
        "CAG_GFP1": "GSM9038220", "CAG_GFP2": "GSM9038221",
        "CAGPC1": "GSM9038222", "CAGPC2": "GSM9038223",
        "CAGSC1": "GSM9038224", "CAGSC2": "GSM9038225", "CAGSC3": "GSM9038226",
    }
    mb = meta_by_gsm(gse)
    samples = []
    data = {}
    for col in selected:
        gsm = lib2gsm[col]
        r = mb[gsm]
        samples.append(srow(gse, gsm, col, col, str(r["group"]),
                            mapping_note="library_name mapped to GSM from GEO SOFT metadata"))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", df[idc].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "CAG-GFP pilocarpine+CNO seizure vs CAG-GFP sham+CNO control hippocampus; DREADD arms excluded.",
                     "Case columns CAGPC1/2 and CAG_GFP1/2 (4) vs CAGSC1-3 controls (3); DREADD/Hm4di arms excluded.")


def load_gse310367():
    gse = "GSE310367"
    mb = meta_by_gsm(gse)
    selected = {g for g, r in mb.items() if r["group"] in ("case", "control")}
    cols = {}
    samples = []
    base_ids = None
    with tarfile.open(RAW / gse / f"{gse}_RAW.tar") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            name = Path(m.name).name
            gsm = name.split("_")[0]
            if gsm not in selected:
                continue
            txt = read_member_text(tf, m)
            lines = [ln for ln in txt.splitlines() if ln.strip()]
            if not lines[0].startswith("#"):
                raise ValueError(f"GSE310367 unexpected header in {name}: {lines[0][:80]}")
            hdr = lines[0].split("\t")
            internal_label = hdr[1] if len(hdr) > 1 else ""
            rows = [ln.split("\t") for ln in lines[1:]]
            ids = [r[0] for r in rows]
            vals = [int(r[1]) for r in rows]
            if base_ids is None:
                base_ids = ids
            if ids != base_ids:
                raise ValueError("GSE310367 tar members differ in row order")
            cols[gsm] = pd.Series(vals)
            note = ""
            if internal_label.startswith("Sample_"):
                note = f"GEO title {mb[gsm]['title']} has internal library name {internal_label}"
            samples.append(srow(gse, gsm, gsm, name, str(mb[gsm]["group"]), mapping_note=note))
    return make_prep(gse, "Homo sapiens", base_ids, pd.DataFrame(cols), samples,
                     "condition_only", "~ condition",
                     "Rasmussen encephalitis + non-RE epilepsy (PWE) surgical brain vs autopsy controls.",
                     "35 cases (25 RE + 10 PWE) vs 14 controls; per-GSM files mapped via tar filename GSM; internal library names Sample_85-88 for RE008/RE044/RE061/RE064 documented.",
                     n_rows_input=len(base_ids))


def load_gse312492():
    gse = "GSE312492"
    df = pd.read_csv(RAW / gse / f"{gse}_readcountmatrix.csv.gz", dtype={"Gene_ID": str})
    selected = [f"Control_{i}" for i in range(1, 6)] + [f"Eef1a2_{i}" for i in range(1, 6)]
    mb = meta_for(gse)
    gsm_map = {}
    for _, r in mb.iterrows():
        title = str(r["title"])
        if str(r["group"]) == "control":
            rm = re.search(r"replicate (\d+)", title)
            if rm:
                gsm_map[f"Control_{rm.group(1)}"] = (str(r["gsm"]), "control")
        elif str(r["group"]) == "case":
            rm = re.search(r"replicate (\d+)", title)
            if rm:
                gsm_map[f"Eef1a2_{rm.group(1)}"] = (str(r["gsm"]), "case")
    samples = []
    data = {}
    for col in selected:
        gsm, cond = gsm_map[col]
        samples.append(srow(gse, gsm, col, col, cond))
        data[col] = df[col]
    return make_prep(gse, "Xenopus laevis", df["Gene_ID"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "eef1a2 mosaic F0 CRISPant vs unedited stage-47 tadpole whole brain; ap3b2 arm excluded.",
                     "Direct X. laevis Ensembl IDs do not exist in Ensembl release 116; mapping uses Xenbase XL10.1 stable XB gene IDs and human orthologs.",
                     n_rows_input=len(df))


def load_gse319769():
    gse = "GSE319769"
    p = RAW / gse / f"{gse}_raw_counts_All_Samples.txt.gz"
    with gzip.open(p, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        rows = []
        for ln in fh:
            if not ln.strip():
                continue
            parts = ln.rstrip("\n").split("\t")
            if len(parts) != len(hdr) + 1:
                raise ValueError(f"GSE319769 field mismatch: {len(parts)} vs {len(hdr)+1}")
            rows.append(parts)
    ids = [r[0] for r in rows]
    df = pd.DataFrame([r[1:] for r in rows], columns=hdr).astype(int)
    t2g = meta_by_title(gse)
    samples = []
    data = {}
    for col in hdr:
        r = t2g[col]
        tm = re.match(r"^(?:iaka|iasl)(\d+)_", col)
        if not tm:
            raise ValueError(f"GSE319769 cannot parse time from {col}")
        time = f"Day{tm.group(1)}"
        samples.append(srow(gse, str(r["gsm"]), col, col, str(r["group"]), time=time))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", ids, pd.DataFrame(data), samples,
                     "condition_plus_time", "~ time + condition",
                     "Intra-amygdala kainate vs saline hippocampus across Day 3/7/14; time is balanced between conditions and included.",
                     "All 36 samples used: 18 kainate cases and 18 saline controls, 6 per timepoint each.",
                     n_rows_input=len(ids))


def load_gse328106():
    gse = "GSE328106"
    df = pd.read_csv(RAW / gse / f"{gse}_count_table.csv.gz", dtype={"gene": str})
    idc = "gene"
    gsm_to_lib = {
        "GSM9672469": "141-1", "GSM9672470": "Astro7", "GSM9672472": "146-2",
        "GSM9672474": "Astro6", "GSM9672476": "143-1", "GSM9672477": "143-3",
        "GSM9672479": "141-2", "GSM9672486": "146-1", "GSM9672488": "143-9",
        "GSM9672489": "141-4", "GSM9672490": "143-2",
    }
    mb = meta_by_gsm(gse)
    samples = []
    data = {}
    for gsm, lib in gsm_to_lib.items():
        col = f"sample_{lib}"
        r = mb[gsm]
        samples.append(srow(gse, gsm, col, col, str(r["group"]),
                            mapping_note="count column sample_<library> mapped via GEO library_name"))
        data[col] = df[col]
    return make_prep(gse, "Mus musculus", df[idc].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Astrocyte cKO vs control cerebral cortex on no-SFN diet; only no-SFN analytic subset.",
                     "SFN-treated arms excluded; 7 cKO_no-SFN cases vs 4 Con_no-SFN controls.")


def load_gse349370():
    gse = "GSE349370"
    df = pd.read_csv(RAW / gse / f"{gse}_Sunny_Matrix.txt.gz", sep="\t", dtype={"GeneID": str})
    order = ["WT_3", "WT_7", "WT_9", "WT_11", "WT_12", "HOM_1", "HOM_2", "HOM_4", "HOM_5", "HOM_10"]
    col2gsm = {
        "WT_3": "GSM10092607", "WT_7": "GSM10092608", "WT_9": "GSM10092609",
        "WT_11": "GSM10092610", "WT_12": "GSM10092611", "HOM_1": "GSM10092602",
        "HOM_2": "GSM10092603", "HOM_4": "GSM10092604", "HOM_5": "GSM10092605", "HOM_10": "GSM10092606",
    }
    mb = meta_by_gsm(gse)
    samples = []
    data = {}
    for col in order:
        gsm = col2gsm[col]
        r = mb[gsm]
        sm = re.search(r"sex: (Male|Female)", str(r["characteristics_all"]))
        sex = "M" if sm and sm.group(1) == "Male" else ("F" if sm else "")
        cond = "case" if col.startswith("HOM") else "control"
        samples.append(srow(gse, gsm, col, col, cond, sex=sex))
        data[col] = df[col]
    annotation = pd.DataFrame({"original_gene_id": df["GeneID"].astype(str),
                               "source_symbol": df["Symbol"].astype(str)})
    return make_prep(gse, "Mus musculus", df["GeneID"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_plus_sex", "~ sex + condition",
                     "Scn2a^gt/gt vs WT DBA/2J brain; both sexes represented in both genotypes (cases 2M/3F, controls 3M/2F), so sex is included as a covariate.",
                     "Row IDs are MGP_DBA2J custom IDs; symbol annotation retained for stable-ID conversion. 5 HOM cases vs 5 WT controls.",
                     annotation=annotation)


def load_gse50079():
    gse = "GSE50079"
    df = pd.read_csv(RAW / gse / f"{gse}_EpimRNACount.txt.gz", sep="\t", dtype={"Names": str})
    desc2gsm = {
        "PILO_FC094_1": "GSM1213660", "CTRL_FC094_2": "GSM1213661",
        "PILO_FC094_4": "GSM1213663", "CTRL_FC094_5": "GSM1213664",
        "PILO_FC094_7": "GSM1213666", "CTRL_FC094_8": "GSM1213667",
    }
    selected = ["CTRL_FC094_2", "CTRL_FC094_5", "CTRL_FC094_8", "PILO_FC094_1", "PILO_FC094_4", "PILO_FC094_7"]
    mb = meta_by_gsm(gse)
    samples = []
    data = {}
    for col in selected:
        gsm = desc2gsm[col]
        r = mb[gsm]
        cond = "control" if col.startswith("CTRL") else "case"
        samples.append(srow(gse, gsm, col, col, cond,
                            mapping_note="matrix column mapped to GSM via GEO Sample_description"))
        data[col] = df[col]
    return make_prep(gse, "Rattus norvegicus", df["Names"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Pilocarpine epileptic vs control dorsal hippocampus; PILOKD columns excluded.",
                     "Row IDs are Ensembl Rnor 3.4 transcript IDs (ENSRNOT...); conversion uses Ensembl release-69 Rnor_5.0 GTF and current rat stable-ID/homolog references.",
                     n_rows_input=len(df))


def load_gse75120():
    gse = "GSE75120"
    p = RAW / gse / f"{gse}_MRNA_TBI_count_matrix.txt.gz"
    with gzip.open(p, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    cols = ["MRNA_RID_1_SHM", "MRNA_RID_2_SHM", "MRNA_RID_3_SHM", "MRNA_RID_4_SHM", "MRNA_RID_5_SHM",
            "MRNA_RID_6_TRM", "MRNA_RID_7_TRM", "MRNA_RID_8_TRM", "MRNA_RID_9_TRM", "MRNA_RID_10_TRM"]
    df = pd.read_csv(p, sep="\t", dtype={"Name": str})
    if not all(c in df.columns for c in cols):
        raise ValueError(f"GSE75120 missing columns: {set(cols)-set(df.columns)}")
    mb = meta_by_gsm(gse)
    gsm_map = {
        "MRNA_RID_1_SHM": "GSM1943613", "MRNA_RID_2_SHM": "GSM1943614",
        "MRNA_RID_3_SHM": "GSM1943615", "MRNA_RID_4_SHM": "GSM1943616",
        "MRNA_RID_5_SHM": "GSM1943617", "MRNA_RID_6_TRM": "GSM1943618",
        "MRNA_RID_7_TRM": "GSM1943619", "MRNA_RID_8_TRM": "GSM1943620",
        "MRNA_RID_9_TRM": "GSM1943621", "MRNA_RID_10_TRM": "GSM1943622",
    }
    samples = []
    data = {}
    for col in cols:
        gsm = gsm_map[col]
        r = mb[gsm]
        cond = "control" if col.endswith("_SHM") else "case"
        samples.append(srow(gse, gsm, col, col, cond))
        data[col] = df[col]
    return make_prep(gse, "Rattus norvegicus", df["Name"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "TBI vs sham rat dorsal hippocampus; condition contrast only.",
                     "Row IDs are RefSeq accessions (some wrapped as gi|...|ref|NM_...|) plus UNMAPPED row; conversion via rat RefSeq tables and UCSC rn5/rn6 symbol bridge.",
                     n_rows_input=len(df))


def load_gse75402():
    gse = "GSE75402"
    p = RAW / gse / f"{gse}_MRNA_aSE_count_matrix.txt.gz"
    df = pd.read_csv(p, sep="\t", dtype={"Name": str})
    # file has a trailing tab, producing a blank final column; select only named sample columns
    cols = ["MRNA_RID_1_C", "MRNA_RID_2_C", "MRNA_RID_3_C", "MRNA_RID_4_C", "MRNA_RID_5_C",
            "MRNA_RID_6_E", "MRNA_RID_7_E", "MRNA_RID_8_E", "MRNA_RID_9_E", "MRNA_RID_10_E"]
    mb = meta_by_gsm(gse)
    gsm_map = {
        "MRNA_RID_1_C": "GSM1954464", "MRNA_RID_2_C": "GSM1954465",
        "MRNA_RID_3_C": "GSM1954466", "MRNA_RID_4_C": "GSM1954467",
        "MRNA_RID_5_C": "GSM1954468", "MRNA_RID_6_E": "GSM1954469",
        "MRNA_RID_7_E": "GSM1954470", "MRNA_RID_8_E": "GSM1954471",
        "MRNA_RID_9_E": "GSM1954472", "MRNA_RID_10_E": "GSM1954473",
    }
    samples = []
    data = {}
    for col in cols:
        gsm = gsm_map[col]
        r = mb[gsm]
        cond = "control" if col.endswith("_C") else "case"
        samples.append(srow(gse, gsm, col, col, cond))
        data[col] = df[col]
    return make_prep(gse, "Rattus norvegicus", df["Name"].astype(str).tolist(), pd.DataFrame(data), samples,
                     "condition_only", "~ condition",
                     "Amygdala-stimulated epileptogenesis vs sham rat dorsal hippocampus; condition contrast only.",
                     "Trailing blank field in count file ignored. Row IDs are rat RefSeq accessions plus UNMAPPED row; conversion via rat RefSeq tables and UCSC rn5/rn6 symbol bridge.",
                     n_rows_input=len(df))


# Mapping of study -> loader
LOADERS = {
    "GSE112627": load_gse112627,
    "GSE128300": load_gse128300,
    "GSE128573": load_gse128573,
    "GSE133554": load_gse133554,
    "GSE138100": load_gse138100,
    "GSE138370": load_gse138370,
    "GSE139914": load_gse139914,
    "GSE143555": load_gse143555,
    "GSE153976": load_gse153976,
    "GSE164306": load_gse164306,
    "GSE168375": load_gse168375,
    "GSE169481": load_gse169481,
    "GSE173311": load_gse173311,
    "GSE173885": load_gse173885,
    "GSE186334": load_gse186334,
    "GSE198756": load_gse198756,
    "GSE213393": load_gse213393,
    "GSE213488": load_gse213488,
    "GSE215425": load_gse215425,
    "GSE223740": load_gse223740,
    "GSE241219": load_gse241219,
    "GSE246519": load_gse246519,
    "GSE264537": load_gse264537,
    "GSE272142": load_gse272142,
    "GSE275235": load_gse275235,
    "GSE287823": load_gse287823,
    "GSE299376": load_gse299376,
    "GSE310367": load_gse310367,
    "GSE312492": load_gse312492,
    "GSE319769": load_gse319769,
    "GSE328106": load_gse328106,
    "GSE349370": load_gse349370,
    "GSE50079": load_gse50079,
    "GSE75120": load_gse75120,
    "GSE75402": load_gse75402,
}


def validate_and_write(prep):
    gse = prep["gse"]
    cols = prep["count_cols"].columns.tolist()
    sample_ids = [s["sample_id"] for s in prep["samples"]]
    if cols != sample_ids:
        raise ValueError(f"{gse}: count columns {cols} != manifest sample_ids {sample_ids}")
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"{gse}: duplicate sample IDs")
    bad_groups = {s["group"] for s in prep["samples"]} - {"case", "control"}
    if bad_groups:
        raise ValueError(f"{gse}: invalid groups {bad_groups}")

    counts = prep["count_cols"].reset_index(drop=True).apply(pd.to_numeric, errors="coerce")
    if counts.isna().any().any():
        raise ValueError(f"{gse}: non-numeric counts present")
    if (counts < 0).any().any():
        raise ValueError(f"{gse}: negative counts present")
    frac = (counts % 1 != 0).any().any()
    if frac:
        raise ValueError(f"{gse}: non-integer counts present")
    counts = counts.astype("int64")

    out_df = pd.concat([pd.Series(prep["gene_ids"], name="original_gene_id").reset_index(drop=True), counts], axis=1)
    out_path = COUNTS_DIR / f"{gse}.tsv.gz"
    out_df.to_csv(out_path, sep="\t", index=False, compression="gzip")

    if prep["annotation"] is not None:
        prep["annotation"].to_csv(ANNOT_DIR / f"{gse}.tsv.gz", sep="\t", index=False, compression="gzip")

    n_case = sum(1 for s in prep["samples"] if s["group"] == "case")
    n_control = sum(1 for s in prep["samples"] if s["group"] == "control")
    qc = {
        "accession": gse,
        "organism": prep["organism"],
        "n_rows_input": prep["n_rows_input"],
        "n_rows_prepared": len(out_df),
        "duplicate_rows_collapsed": prep["duplicate_rows_collapsed"],
        "n_samples": len(sample_ids),
        "n_case": n_case,
        "n_control": n_control,
        "integer_valid": True,
        "total_counts": int(counts.to_numpy().sum()),
        "notes": prep["qc_notes"],
    }
    return out_df, qc, n_case, n_control


def main():
    COUNTS_DIR.mkdir(parents=True, exist_ok=True)
    ANNOT_DIR.mkdir(parents=True, exist_ok=True)
    included = pd.read_csv(BASE / "data" / "processed" / "geo_included_primary.csv")
    included_gs = included["accession"].tolist()
    expected = [g for g in included_gs if g != "GSE329414"]
    missing = [g for g in expected if g not in LOADERS]
    if missing:
        raise ValueError(f"Missing loaders: {missing}")

    sample_rows = []
    design_rows = []
    qc_rows = []
    for gse in expected:
        print(f"[prepare] {gse} ...", flush=True)
        prep = LOADERS[gse]()
        _, qc, n_case, n_control = validate_and_write(prep)
        sample_rows.extend(prep["samples"])
        design_rows.append({
            "accession": gse,
            "organism": prep["organism"],
            "design_class": prep["design_class"],
            "design_formula": prep["design_formula"],
            "n_case": n_case,
            "n_control": n_control,
            "rationale": prep["rationale"],
            "caveats": prep["caveats"],
        })
        qc_rows.append(qc)
        print(f"  rows={qc['n_rows_prepared']} case={n_case} control={n_control} samples={qc['n_samples']}", flush=True)

    sm = pd.DataFrame(sample_rows)
    dm = pd.DataFrame(design_rows)
    qc = pd.DataFrame(qc_rows)
    sm.to_csv(OUT / "sample_manifest.csv", index=False)
    dm.to_csv(OUT / "design_manifest.csv", index=False)
    qc.to_csv(OUT / "prepare_qc.csv", index=False)

    excluded = pd.DataFrame([
        {
            "accession": "GSE329414",
            "reason": "COUNT_FILE_INTEGRITY_FAILURE",
            "detail": "Submitted count file is byte-identical to GSE328106 and maps to GSE328106 library/sample names rather than GSE329414 GSMs; no alternate processed count file available. Excluded rather than fabricate sample mapping.",
        }
    ])
    excluded.to_csv(OUT / "excluded_studies.csv", index=False)
    print(f"Wrote {len(dm)} designs, {len(sm)} samples, {len(qc)} QC rows to {OUT}")


if __name__ == "__main__":
    main()
