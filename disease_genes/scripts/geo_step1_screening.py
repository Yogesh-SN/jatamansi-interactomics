"""GEO Step 1 screening: "Epilepsy" (GSE) -> bulk RNA-seq studies (any
single organism: human, mouse, rat, Drosophila, zebrafish or other
model) with downloadable raw integer count matrices.

Pipeline stages (run in order):
  search        E-utilities esearch/esummary snapshot for
                Epilepsy[All Fields] AND gse[Entry Type]
  fetch-soft    Download GEO family SOFT for single-organism
                HTS-expression candidates and parse a per-series index.
  screen        Automated screens (organism, assay, bulk/single-cell,
                tissue class, epilepsy-vs-control heuristic) ->
                geo_screening_automated.csv + manual_review_queue.csv
  audit-counts  For candidate studies (manual_review.csv CANDIDATE rows,
                or automated candidates), download/inspect the actual
                supplementary count files and verify raw integers.
  finalize      Merge automated + manual + audit -> master screening
                table, included-primary list, reserve lists, funnel,
                included-study sample metadata, and a summary report.

A study is INCLUDE_PRIMARY only if ALL hold: a single organism
(mixed-organism series excluded), bulk RNA-seq samples,
brain/neural-relevant tissue (model cell systems and peripheral
tissue excluded), >=3 epilepsy-model cases and >=3 matched controls
(human non-epileptic controls, or animal vehicle/WT/sham/naive
controls) in the analytic subset, and an audited raw integer count
source (single matrix, per-sample count files, xlsx matrix, or
guide-mapped per-contrast tables). Species is recorded per study
(organism_class / taxon_esummary); studies are never pooled across
species or studies downstream.
Manual overrides live in data/processed/manual_review.csv (see
screen stage output manual_review_queue.csv for the schema).

Dependencies: requests (required), openpyxl (only for .xlsx audit).
Run with the repo venv:  .venv/bin/python disease_genes/scripts/geo_step1_screening.py <stage>
"""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import sys
import tarfile
import time
from collections import Counter, defaultdict
from datetime import date, datetime
from pathlib import Path

import requests

SCRIPT_DIR = Path(__file__).resolve().parent
BASE = SCRIPT_DIR.parent                      # disease_genes/
ROOT = BASE.parent                            # interactomics/
RAW = BASE / "data" / "raw"
PROC = BASE / "data" / "processed"
REPORTS = BASE / "reports"
SOFT_DIR = RAW / "geo_soft"
SUPPL_DIR = RAW / "geo_suppl"
for _p in (RAW, PROC, REPORTS, SOFT_DIR, SUPPL_DIR):
    _p.mkdir(parents=True, exist_ok=True)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
FTP_HTTPS = "https://ftp.ncbi.nlm.nih.gov"
TOOL = "disease_genes_geo_step1"
MIN_PER_GROUP = 3
QUERY_GSE = "Epilepsy[All Fields] AND gse[Entry Type]"
QUERY_BROAD = "Epilepsy[All Fields]"


def eutils_params(extra: dict) -> dict:
    params = {"tool": TOOL, "retmode": "json"}
    import os
    if os.environ.get("NCBI_EMAIL"):
        params["email"] = os.environ["NCBI_EMAIL"]
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    params.update(extra)
    return params


def http_get(url: str, *, stream: bool = False, timeout: int = 120) -> requests.Response:
    last = None
    for attempt in range(4):
        try:
            r = requests.get(url, stream=stream, timeout=timeout)
            if r.status_code in (429, 500, 502, 503, 504) and attempt < 3:
                time.sleep(2 * (attempt + 1))
                continue
            return r
        except requests.RequestException as e:  # noqa: BLE001
            last = e
            time.sleep(2 * (attempt + 1))
    raise last  # type: ignore[misc]


def eutils_get(endpoint: str, params: dict) -> dict:
    url = f"{EUTILS}/{endpoint}"
    last = None
    for attempt in range(4):
        try:
            r = requests.get(url, params=eutils_params(params), timeout=120)
            if r.status_code in (429, 500, 502, 503, 504) and attempt < 3:
                time.sleep(2 * (attempt + 1))
                continue
            r.raise_for_status()
            return r.json()
        except requests.RequestException as e:  # noqa: BLE001
            last = e
            time.sleep(2 * (attempt + 1))
    raise last  # type: ignore[misc]


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fieldnames})
    print(f"wrote {path} ({len(rows)} rows)")


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def shard(acc: str) -> str:
    digits = acc[3:]
    return acc[:3] + digits[:-3] + "nnn" if len(digits) > 3 else acc + "nnn"


def geo_ftp_url(acc: str, *parts: str) -> str:
    return "/".join([FTP_HTTPS, "geo", "series", shard(acc), acc, *parts])


def vals(d: dict, k: str) -> list[str]:
    v = d.get(k, [])
    if isinstance(v, list):
        return v
    return [v] if v != "" else []


def parse_soft(path: Path) -> tuple[dict, list[dict]]:
    """Parse a GEO family SOFT (gz). Returns (series_dict, [sample_dicts]).
    Repeated keys become lists; key prefixes (!Series_/!Sample_) stripped."""
    series: dict = {}
    samples: list[dict] = []
    cur: dict | None = None
    with gzip.open(path, "rt", errors="ignore") as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith("^SERIES"):
                cur = {}
                series = cur
                continue
            if line.startswith("^SAMPLE"):
                cur = {}
                samples.append(cur)
                continue
            if line.startswith("^"):
                cur = None
                continue
            if cur is not None and "=" in line:
                k, v = line.split("=", 1)
                k = k.strip().lstrip("!")
                v = v.strip()
                if k in cur:
                    if isinstance(cur[k], list):
                        cur[k].append(v)
                    else:
                        cur[k] = [cur[k], v]
                else:
                    cur[k] = v
    return series, samples


def char_dict(sample: dict) -> dict[str, list[str]]:
    """!Sample_characteristics_ch1 'key: value' entries -> {key_lower: [values]}."""
    out: dict[str, list[str]] = defaultdict(list)
    for c in vals(sample, "Sample_characteristics_ch1"):
        if ":" in c:
            k, v = c.split(":", 1)
            out[k.strip().lower()].append(v.strip())
    return dict(out)


def sample_text(sample: dict) -> str:
    parts = []
    parts += vals(sample, "Sample_title")
    parts += vals(sample, "Sample_source_name_ch1")
    parts += vals(sample, "Sample_characteristics_ch1")
    return " | ".join(parts)


def label_heuristic(text: str) -> str:
    """case / control / other from sample text (titles+source+characteristics)."""
    t = text.lower()
    case = bool(re.search(
        r"epilep|seizure disorder|dravet|west syndrome|infantile spasm|"
        r"lennox|status epilepticus|\btle\b|mtle|fcd\s*ii|focal cortical dysplasia|"
        r"tuberous sclerosis|\btsc\b|hippocampal sclerosis|drug-resistant epilepsy|"
        r"refractory epilepsy|rasmussen|\bre\b|pwe\b|"
        # animal epilepsy models: induced (chemical/electrical) and genetic
        r"kainate|kainic|pilocarpine|\bpilo\d*|pentylenetetrazole|\bptz\b|kindl|"
        r"flurothyl|hyperthermia[- ]induced seizure|4-aminopyridine|\b4ap\b|"
        r"scn1a|scn2a|scn8a|cdkl5|stxbp1|gabrg2|mecp2|tsc1|tsc2|"
        r"electroshock|maximum electroshock|\bmes\b.*seizure|seizure[- ]induced", t))
    ctrl_neg = bool(re.search(r"non[- ]?epilep|no epilepsy|without epilepsy|"
        r"non[- ]epileptic|healthy|unaffected|normal", t))
    ctrl = bool(re.search(r"control|sham|vehicle|wild[- ]?type|\bwt\b|naive|naïve|saline", t)) or ctrl_neg
    if case and ctrl:
        # 'non-epileptic control', 'healthy control' etc. are controls;
        # plain 'epilepsy control' is ambiguous -> treat explicit negation first
        if re.search(r"non[- ]?epilep|no epilepsy|without epilepsy|healthy|unaffected", t):
            return "control"
        return "other"
    if case:
        return "case"
    if ctrl:
        return "control"
    return "other"


BRAIN_RE = re.compile(
    r"brain|cerebr|hippocamp|cortex|temporal|frontal|parietal|occipital|"
    r"cerebell|amygdala|thalam|entorhinal|neocortex|grey matter|gray matter|"
    r"dentate|brodmann|\bba\d{1,2}\b|resected|epileptic tissue|surgical specimen|"
    r"central nervous system|\bcns\b|\bheads?\b|neural|striatum|substantia nigra|"
    r"hypothalam|brainstem|midbrain|forebrain|telencephalon", re.I)
MODEL_RE = re.compile(
    r"organoid|spheroid|ipsc|induced pluripotent|embryonic stem|hesc|"
    r"cell line|neuroblastoma|immortalized|primary culture|in vitro|"
    r"stem cell-derived|differentiation", re.I)
PERIPHERAL_RE = re.compile(
    r"blood|pbmc|peripheral|platelet|thrombocyt|monocyte|leukocyte|"
    r"saliva|serum|plasma|fibroblast|muscle|testis|lung|retina", re.I)
SC_RE = re.compile(
    r"single[- ]cell|single[- ]nucleus|single nuclei|snrna|scrna|"
    r"10x genomics|cellranger|drop[- ]seq|chromium single cell", re.I)


def tissue_class(samples: list[dict], series: dict) -> str:
    """Series-level tissue/model class from bulk-sample texts."""
    texts = []
    for s in samples:
        texts.append(sample_text(s))
    joined = " | ".join(texts)
    design = " ".join(vals(series, "Series_overall_design") + vals(series, "Series_summary"))
    model_hit = bool(MODEL_RE.search(joined)) and not bool(
        re.search(r"purified|immunopanning|sorted|isolated nuclei|nuclei isolation", joined, re.I))
    if re.search(r"organoid|spheroid", joined, re.I):
        return "model_organoid"
    if model_hit and re.search(r"ipsc|induced pluripotent|embryonic stem|hesc|stem cell-derived", joined, re.I):
        return "model_stemcell_derived"
    if PERIPHERAL_RE.search(joined) and not BRAIN_RE.search(joined):
        return "peripheral"
    if BRAIN_RE.search(joined):
        if model_hit:
            return "brain_cell_model"
        return "brain"
    if model_hit:
        return "model_cell"
    if PERIPHERAL_RE.search(joined):
        return "peripheral"
    return "unknown"


# ---------------------------------------------------------------- search
def stage_search() -> None:
    # broad count (all entry types) for funnel context
    broad = eutils_get("esearch.fcgi", {"db": "gds", "term": QUERY_BROAD, "retmax": 0})
    broad_count = int(broad["esearchresult"]["count"])
    ids: list[str] = []
    start = 0
    esearch_result = None
    while True:
        res = eutils_get("esearch.fcgi", {
            "db": "gds", "term": QUERY_GSE, "retstart": start, "retmax": 500})
        esearch_result = res["esearchresult"]
        batch = esearch_result["idlist"]
        ids += batch
        start += len(batch)
        total = int(esearch_result["count"])
        print(f"esearch GSE: {start}/{total}")
        if not batch or start >= total:
            break
        time.sleep(0.4)
    summaries: dict[str, dict] = {}
    for i in range(0, len(ids), 100):
        batch = ids[i:i + 100]
        res = eutils_get("esummary.fcgi", {"db": "gds", "id": ",".join(batch)})
        for uid, rec in res["result"].items():
            if uid != "uids":
                summaries[uid] = rec
        print(f"esummary: {min(i + 100, len(ids))}/{len(ids)}")
        time.sleep(0.4)
    today = date.today().isoformat()
    snapshot = {
        "retrieved_at": datetime.now().astimezone().isoformat(),
        "query_gse": QUERY_GSE,
        "query_broad_all_entry_types": QUERY_BROAD,
        "broad_all_entry_count": broad_count,
        "esearch_result": esearch_result,
        "esummary_uids": ids,
        "esummary_result": summaries,
    }
    out = RAW / f"geo_search_{today}.json"
    out.write_text(json.dumps(snapshot), encoding="utf-8")
    print(f"wrote {out} ({out.stat().st_size/1e6:.2f} MB); GSE={len(ids)} broad={broad_count}")
    rows = []
    for uid in ids:
        x = summaries.get(uid, {})
        rows.append({
            "uid": uid, "accession": x.get("accession", ""),
            "taxon": x.get("taxon", ""), "gdstype": x.get("gdstype", ""),
            "n_samples": x.get("n_samples", ""), "title": x.get("title", ""),
            "pubmedids": ";".join(x.get("pubmedids") or []),
            "bioproject": x.get("bioproject", ""), "suppfile": x.get("suppfile", ""),
            "ftplink": x.get("ftplink", ""),
        })
    write_csv(PROC / "geo_esummary.csv", rows)


def load_snapshot() -> dict:
    files = sorted(RAW.glob("geo_search_*.json"))
    if not files:
        raise SystemExit("No geo_search snapshot found; run stage 'search' first.")
    return json.loads(files[-1].read_text(encoding="utf-8"))


ORGANISM_CLASS = {
    "Homo sapiens": "human_only",
    "Mus musculus": "mouse_only",
    "Rattus norvegicus": "rat_only",
    "Drosophila melanogaster": "drosophila_only",
    "Danio rerio": "danio_only",
}
ELIGIBLE_ORGANISM_CLASSES = set(ORGANISM_CLASS.values()) | {"other_model_only"}


def real_taxa(x: dict) -> set[str]:
    """Taxonomic labels excluding the non-biological 'synthetic construct'."""
    return {t.strip() for t in (x.get("taxon") or "").split(";") if t.strip()} - {"synthetic construct"}


def eligible_hts_candidates(summaries: dict) -> list[dict]:
    """Single-organism series (any species) with HTS expression profiling.
    Mixed-organism (incl. human+model) series are excluded here."""
    out = []
    for uid, x in summaries.items():
        if len(real_taxa(x)) == 1 and "Expression profiling by high throughput sequencing" in (x.get("gdstype") or ""):
            out.append(x)
    out.sort(key=lambda z: z.get("accession", ""))
    return out


# ---------------------------------------------------------------- fetch-soft
def stage_fetch_soft() -> None:
    snap = load_snapshot()
    cands = eligible_hts_candidates(snap["esummary_result"])
    print(f"single-organism + HTS-expression candidates: {len(cands)}")
    rows = []
    for i, x in enumerate(cands):
        acc = x["accession"]
        path = SOFT_DIR / f"{acc}_family.soft.gz"
        if not path.exists() or path.stat().st_size < 100:
            url = geo_ftp_url(acc, "soft", f"{acc}_family.soft.gz")
            r = http_get(url, timeout=180)
            if r.status_code != 200:
                print(f"WARN {acc} SOFT HTTP {r.status_code}: {url}")
                continue
            path.write_bytes(r.content)
            time.sleep(0.15)
        try:
            series, samples = parse_soft(path)
        except Exception as e:  # noqa: BLE001
            print(f"WARN {acc} parse failed: {e}")
            continue
        rows.append({
            "accession": acc,
            "n_samples_soft": len(samples),
            "library_strategy_values": ";".join(sorted({v for s in samples for v in vals(s, "Sample_library_strategy")})),
            "library_source_values": ";".join(sorted({v for s in samples for v in vals(s, "Sample_library_source")})),
            "molecule_values": ";".join(sorted({v for s in samples for v in vals(s, "Sample_molecule_ch1")})),
            "organism_values": ";".join(sorted({v for s in samples for v in vals(s, "Sample_organism_ch1")})),
            "series_supplementary_files": ";".join(v.rsplit("/", 1)[-1] for v in vals(series, "Series_supplementary_file")),
            "platform_ids": ";".join(vals(series, "Series_platform_id")),
            "soft_file": path.name,
        })
        if (i + 1) % 25 == 0:
            print(f"soft {i+1}/{len(cands)}")
    write_csv(PROC / "geo_soft_index.csv", rows)


# ---------------------------------------------------------------- screen
def assay_reason(gdstype: str) -> tuple[bool, str]:
    """(has_hts_expression, reason_if_not)."""
    segs = [s.strip() for s in (gdstype or "").split(";") if s.strip()]
    if any("Expression profiling by high throughput sequencing" == s for s in segs):
        return True, ""
    joined = " ".join(segs).lower()
    if "methylation" in joined:
        return False, "EXCL_METHYLATION_ASSAY"
    if "genome binding" in joined or "chip" in joined:
        return False, "EXCL_CHIP_BINDING_ASSAY"
    if "expression profiling by array" in joined:
        return False, "EXCL_MICROARRAY"
    if "non-coding rna profiling by high throughput" in joined:
        return False, "EXCL_NONCODING_RNA_ONLY"
    if "snp" in joined or "genome variation" in joined or "genotyping" in joined:
        return False, "EXCL_GENOTYPING_ASSAY"
    if "expression profiling by rt-pcr" in joined:
        return False, "EXCL_RTPCR_ONLY"
    if "proteomics" in joined:
        return False, "EXCL_PROTEOMICS_ASSAY"
    return False, "EXCL_NON_EXPRESSION_ASSAY"


def screen_series(acc: str, x: dict, soft: tuple[dict, list[dict]] | None) -> dict:
    taxa = sorted({t.strip() for t in (x.get("taxon") or "").split(";") if t.strip()})
    row: dict = {
        "accession": acc,
        "uid": x.get("uid", ""),
        "title": x.get("title", ""),
        "taxon_esummary": ";".join(taxa),
        "gdstype": x.get("gdstype", ""),
        "n_samples_esummary": x.get("n_samples", ""),
        "pubmedids": ";".join(x.get("pubmedids") or []),
        "bioproject": x.get("bioproject", ""),
        "organism_class": "", "assay_class": "", "n_bulk_rnaseq_samples": "",
        "sc_evidence": "", "tissue_class_auto": "",
        "auto_case_n": "", "auto_control_n": "",
        "supplementary_files": x.get("suppfile", ""),
        "automated_decision": "", "automated_reason": "",
        "char_value_summary": "",
    }
    # organism: any single real taxon is eligible (species-stratified
    # downstream, one pooled INCLUDE_PRIMARY count); mixed-organism
    # series (incl. human+model SuperSeries) are excluded.
    real = [t for t in taxa if t != "synthetic construct"]
    if len(real) == 1:
        row["organism_class"] = ORGANISM_CLASS.get(real[0], "other_model_only")
    elif "Homo sapiens" in real:
        row["organism_class"] = "mixed_with_human"
    elif real:
        row["organism_class"] = "mixed_organism"
    else:
        row["organism_class"] = "non_human"
    if row["organism_class"].startswith("mixed"):
        row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_MIXED_ORGANISM"
        return row
    has_hts, areason = assay_reason(x.get("gdstype", ""))
    row["assay_class"] = "hts_expression" if has_hts else "other"
    if not has_hts:
        row["automated_decision"], row["automated_reason"] = "EXCLUDE", areason
        return row
    if soft is None:
        row["automated_decision"], row["automated_reason"] = "MANUAL_REVIEW", "REVIEW_SOFT_MISSING"
        return row
    series, samples = soft
    row["supplementary_files"] = ";".join(v.rsplit("/", 1)[-1] for v in vals(series, "Series_supplementary_file"))
    bulk = [s for s in samples
            if vals(s, "Sample_library_strategy") == ["RNA-Seq"]
            and "single cell" not in " ".join(vals(s, "Sample_library_source")).lower()
            and "single nucleus" not in " ".join(vals(s, "Sample_library_source")).lower()]
    row["n_bulk_rnaseq_samples"] = len(bulk)
    # single-cell evidence across design + sample processing
    evidence_text = " ".join(
        vals(series, "Series_title") + vals(series, "Series_overall_design")
        + vals(series, "Series_summary")
        + [v for s in samples[:50] for v in vals(s, "Sample_data_processing")])
    row["sc_evidence"] = "yes" if SC_RE.search(evidence_text) else "no"
    # characteristic distinct values for key fields (manual-review aid)
    key_interest = ["disease", "diagnosis", "group", "condition", "disease state",
                    "classification group", "patient group", "tissue", "sample type",
                    "patient diagnosis", "disease phenotype", "phenotype"]
    dist: dict[str, Counter] = defaultdict(Counter)
    for s in bulk:
        for k, vs in char_dict(s).items():
            if k in key_interest:
                for v in vs:
                    dist[k][v] += 1
    row["char_value_summary"] = " || ".join(
        f"{k}={dict(c.most_common(10))}" for k, c in dist.items())
    if not bulk:
        srcs = " ".join({v for s in samples for v in vals(s, "Sample_library_source")}).lower()
        if "single cell" in srcs or row["sc_evidence"] == "yes":
            row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_SINGLE_CELL"
        else:
            row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_NO_BULK_RNASEQ_SAMPLES"
        return row
    row["tissue_class_auto"] = tissue_class(bulk, series)
    labels = Counter(label_heuristic(sample_text(s)) for s in bulk)
    # brain-restricted counts too (for queue prioritisation)
    brain_labels = Counter(label_heuristic(sample_text(s)) for s in bulk
                            if BRAIN_RE.search(sample_text(s)))
    row["auto_case_n"] = labels.get("case", 0)
    row["auto_control_n"] = labels.get("control", 0)
    row["_brain_case_n"] = brain_labels.get("case", 0)
    row["_brain_control_n"] = brain_labels.get("control", 0)
    row["_design_excerpt"] = " ".join(vals(series, "Series_overall_design"))[:600]
    # automated precedence (pre-count-audit stage)
    if row["sc_evidence"] == "yes" and "single cell" in " ".join(
            {v for s in samples for v in vals(s, "Sample_library_source")}).lower():
        row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_SINGLE_CELL"
        return row
    if row["tissue_class_auto"].startswith("model_") or row["tissue_class_auto"] == "brain_cell_model":
        row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_MODEL_SYSTEM"
        return row
    if row["tissue_class_auto"] == "peripheral":
        row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_NON_BRAIN_TISSUE"
        return row
    if labels.get("case", 0) >= MIN_PER_GROUP and labels.get("control", 0) >= MIN_PER_GROUP:
        row["automated_decision"], row["automated_reason"] = "CANDIDATE_FOR_AUDIT", "AUTO_PASS_PRE_AUDIT"
        return row
    if labels.get("case", 0) >= 1 and labels.get("control", 0) >= 1:
        row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_INSUFFICIENT_N"
        return row
    row["automated_decision"], row["automated_reason"] = "EXCLUDE", "EXCL_NO_CONTRAST"
    return row


def stage_screen() -> None:
    snap = load_snapshot()
    summaries = snap["esummary_result"]
    soft_cache: dict[str, tuple[dict, list[dict]]] = {}
    for p in sorted(SOFT_DIR.glob("*_family.soft.gz")):
        acc = p.name.split("_")[0]
        try:
            soft_cache[acc] = parse_soft(p)
        except Exception as e:  # noqa: BLE001
            print(f"WARN parse {acc}: {e}")
    rows = []
    for uid in snap["esummary_uids"]:
        x = summaries.get(uid, {})
        acc = x.get("accession", "")
        rows.append(screen_series(acc, x, soft_cache.get(acc)))
    rows_sorted = sorted(rows, key=lambda r: r["accession"])
    # strip private helper keys from master automated table
    master_fields = [k for k in rows_sorted[0].keys() if not k.startswith("_")]
    write_csv(PROC / "geo_screening_automated.csv", rows_sorted, master_fields)
    # manual review queue: every single-organism HTS series with >=3 bulk
    # samples, plus any automated candidate / single-cell-evidence borderline case
    queue = []
    for r in rows_sorted:
        nbulk = int(r["n_bulk_rnaseq_samples"] or 0)
        if r["organism_class"] not in ELIGIBLE_ORGANISM_CLASSES:
            continue
        if r["assay_class"] != "hts_expression":
            continue
        if not (nbulk >= 3 or r["automated_decision"] == "CANDIDATE_FOR_AUDIT"):
            continue
        queue.append({
            "accession": r["accession"],
            "title": r["title"],
            "automated_decision": r["automated_decision"],
            "automated_reason": r["automated_reason"],
            "auto_case_n": r["auto_case_n"], "auto_control_n": r["auto_control_n"],
            "brain_case_n": r.get("_brain_case_n", ""), "brain_control_n": r.get("_brain_control_n", ""),
            "tissue_class_auto": r["tissue_class_auto"],
            "sc_evidence": r["sc_evidence"],
            "n_bulk_rnaseq_samples": r["n_bulk_rnaseq_samples"],
            "supplementary_files": r["supplementary_files"],
            "char_value_summary": r["char_value_summary"],
            "design_excerpt": r.get("_design_excerpt", ""),
            "manual_decision": "", "manual_final_reason": "",
            "case_char_key": "", "case_char_values": "",
            "control_char_key": "", "control_char_values": "",
            "subset_char_key": "", "subset_char_values": "",
            "subset_title_contains": "",
            "analytic_stratum": "", "audit_requested": "",
            "notes": "",
        })
    write_csv(PROC / "manual_review_queue.csv", queue)
    print(f"queue rows: {len(queue)}; automated candidates: "
          f"{sum(1 for r in rows if r['automated_decision'] == 'CANDIDATE_FOR_AUDIT')}")


# ---------------------------------------------------------------- audit
COUNTY_NAME_RE = re.compile(
    r"count|featurecounts|htseq|matrix|rawcount|raw_count|readspergene|"
    r"gene_counts|counts\.txt|countmatrix", re.I)
BAD_NAME_RE = re.compile(
    r"tpm|fpkm|rpkm|cpm|normalized|normalised|log2|scaled|\brld\b|"
    r"adjfpkm|fpkmnormalization|siggenes|de_results|_de\.|deseq\.norm|"
    r"processed_data|within_subject_cpm", re.I)


def sniff_numeric_lines(lines: list[str]) -> dict:
    """Stats over delimited data lines: integer/negative fractions of
    numeric cells after the first column."""
    # drop leading comment lines (e.g. featureCounts "# Program: ..." preamble)
    lines = list(lines)
    while lines and lines[0].lstrip().startswith("#"):
        lines.pop(0)
    if not lines:
        return {"delimiter": "", "header": [], "data_rows_sampled": 0, "numeric_cells": 0,
                "integer_frac": 0.0, "negative_frac": 0.0, "ensg_frac_first_col": 0.0,
                "count_col_int_frac": 0.0, "count_col_numeric": 0}
    delim = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else " ")
    header = [c.strip().strip('"') for c in lines[0].split(delim)]
    # columns that claim to be raw counts (used for matrices that also carry
    # normalised columns alongside the integer Read_Count columns)
    count_cols = {i for i, h in enumerate(header)
                  if re.search(r"(?i)read_?count|raw_?count|_counts?$|^counts?$", h)
                  and not re.search(r"(?i)tpm|fpkm|rpkm|cpm|normali[sz]ed", h)}
    num_cells = int_cells = neg_cells = 0
    cc_num = cc_int = 0
    first_col = []
    nrows = 0
    for line in lines[1:]:
        if not line.strip():
            continue
        cells = [c.strip().strip('"') for c in line.split(delim)]
        if len(cells) < 2:
            continue
        nrows += 1
        first_col.append(cells[0])
        for j, c in enumerate(cells[1:], start=1):
            if c == "" or c == "-" or c.lower() == "na":
                continue
            try:
                v = float(c)
            except ValueError:
                continue
            num_cells += 1
            is_int = (v == v and abs(v) != float("inf") and v == int(v))
            if is_int:
                int_cells += 1
            if v < 0:
                neg_cells += 1
            if j in count_cols:
                cc_num += 1
                if is_int:
                    cc_int += 1
    gene_id_re = re.compile(r"^(ENSG|ENSMUSG|ENSRNOG|ENSDARD|ENSDARG|FBgn|WBGene)")
    ensg = sum(1 for c in first_col if gene_id_re.match(c)) / max(len(first_col), 1)
    return {
        "delimiter": delim, "header": header, "data_rows_sampled": nrows,
        "numeric_cells": num_cells,
        "integer_frac": round(int_cells / num_cells, 4) if num_cells else 0.0,
        "negative_frac": round(neg_cells / num_cells, 4) if num_cells else 0.0,
        "ensg_frac_first_col": round(ensg, 4),
        "count_col_int_frac": round(cc_int / cc_num, 4) if cc_num else 0.0,
        "count_col_numeric": cc_num,
    }


def sniff_text_url(url: str, max_lines: int = 600) -> dict | None:
    r = http_get(url, stream=True, timeout=180)
    if r.status_code != 200:
        return {"http_status": r.status_code}
    lines: list[str] = []
    raw = r.raw
    try:
        fh = gzip.GzipFile(fileobj=raw) if url.endswith(".gz") else raw
        for i, line in enumerate(fh):
            lines.append(line.decode("utf-8", errors="ignore").rstrip("\n\r"))
            if i + 1 >= max_lines:
                break
    except Exception as e:  # noqa: BLE001
        return {"error": str(e)}
    finally:
        r.close()
    if len(lines) < 2:
        return {"error": "too few lines"}
    stats = sniff_numeric_lines(lines)
    stats["url"] = url
    stats["content_length"] = r.headers.get("Content-Length", "")
    return stats


def sniff_xlsx_url(url: str, acc: str) -> dict:
    try:
        import openpyxl
    except ImportError:
        return {"error": "openpyxl not available"}
    dest = SUPPL_DIR / acc / Path(url).name
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        r = http_get(url, timeout=300)
        if r.status_code != 200:
            return {"http_status": r.status_code}
        dest.write_bytes(r.content)
    wb = openpyxl.load_workbook(dest, read_only=True, data_only=True)
    ws = wb[wb.sheetnames[0]]
    lines = []
    for i, row in enumerate(ws.iter_rows(values_only=True)):
        lines.append("\t".join("" if c is None else str(c) for c in row))
        if i + 1 >= 400:
            break
    wb.close()
    stats = sniff_numeric_lines(lines)
    stats["url"] = url
    return stats


def sniff_tar_url(url: str, acc: str) -> dict:
    """Stream a RAW.tar: classify members; sniff first count-like member."""
    r = http_get(url, stream=True, timeout=300)
    if r.status_code != 200:
        return {"http_status": r.status_code}
    info: dict = {"member_count_sampled": 0, "member_kinds": Counter()}
    first_count_member = None
    extra_count_members: list[tuple[str, list[str]]] = []
    try:
        tf = tarfile.open(fileobj=r.raw, mode="r|")
        for m in tf:
            if not m.isfile():
                continue
            info["member_count_sampled"] += 1
            name = m.name
            low = name.lower()
            if low.endswith((".mtx.gz", ".mtx")) or "barcodes" in low or "features" in low:
                info["member_kinds"]["10x_mtx_triplet"] += 1
            elif low.endswith((".fastq.gz", ".fq.gz", ".fastq", ".fq")):
                info["member_kinds"]["fastq"] += 1
            elif low.endswith((".txt.gz", ".txt", ".csv.gz", ".csv", ".tsv.gz", ".tsv", ".tab.gz", ".tab")):
                # per-sample count files in GEO RAW.tars go by many names
                # (GSM*_htseq-count_*.tab.gz, *ReadsPerGene.out.tab.gz, GSM*.txt.gz);
                # sniff up to 3 text members and let the integer test decide
                info["member_kinds"]["per_sample_counts"] += 1
                if first_count_member is None or len(extra_count_members) < 2:
                    f = tf.extractfile(m)
                    if f is not None:
                        data_lines: list[str] = []
                        fh = gzip.GzipFile(fileobj=f) if low.endswith(".gz") else f
                        for i, line in enumerate(fh):
                            data_lines.append(line.decode("utf-8", errors="ignore").rstrip("\n\r"))
                            if i + 1 >= 400:
                                break
                        if first_count_member is None:
                            first_count_member = (name, data_lines)
                        else:
                            extra_count_members.append((name, data_lines))
            elif low.endswith((".h5", ".h5.gz", ".rds", ".rds.gz")):
                info["member_kinds"]["singlecell_object"] += 1
            else:
                info["member_kinds"]["other"] += 1
            if info["member_count_sampled"] >= 300 and first_count_member is not None:
                break
            if info["member_count_sampled"] >= 3000:
                break
    except Exception as e:  # noqa: BLE001
        info["error"] = str(e)
    finally:
        r.close()
    info["member_kinds"] = dict(info["member_kinds"])
    candidates = ([first_count_member] if first_count_member else []) + extra_count_members
    best = None
    for name, lines in candidates:
        if not lines:
            continue
        # per-sample count files may have no header (gene \t count);
        # add a pseudo-header if the first line looks like data
        first = lines[0].split("\t")[0] if "\t" in lines[0] else lines[0].split(",")[0]
        if re.match(r"^(ENSG|ENSMUSG|ENSRNOG|ENSDARD|ENSDARG|FBgn|WBGene)", first) or re.fullmatch(r"[A-Za-z0-9\-_]+", first or ""):
            lines = ["gene\tcount"] + lines
        stats = sniff_numeric_lines(lines)
        if stats["integer_frac"] >= 0.99 and stats["negative_frac"] == 0:
            best = (name, stats)
            break
        if best is None:
            best = (name, stats)
    if best is not None:
        info["first_count_member"] = best[0]
        info["member_stats"] = best[1]
    return info


def audit_series(acc: str, supp_files: list[str]) -> dict:
    """Returns audit verdict row for one GSE."""
    base = {"accession": acc, "audit_verdict": "", "audit_reason": "",
            "chosen_file": "", "source_kind": "", "data_rows_sampled": "",
            "numeric_cells": "", "integer_frac": "", "negative_frac": "",
            "header_cols": "", "header_unique_frac": "", "ensg_frac_first_col": "",
            "evidence_notes": ""}
    names = [f for f in supp_files if f]
    urls = {f: geo_ftp_url(acc, "suppl", f) for f in names}
    has_guide = any("guide_" in f.lower() for f in names)
    direct = [f for f in names if not f.endswith(".tar") and not f.endswith(".tar.gz")]
    # prefer count-like, non-normalised filenames
    direct_sorted = sorted(direct, key=lambda f: (
        0 if (COUNTY_NAME_RE.search(f) and not BAD_NAME_RE.search(f)) else
        1 if COUNTY_NAME_RE.search(f) else 2))
    tried = []
    for fn in direct_sorted[:3]:
        url = urls[fn]
        low = fn.lower()
        if low.endswith((".xlsx", ".xls")):
            if low.endswith(".xls"):
                tried.append(f"{fn}: unparsed .xls")
                continue
            stats = sniff_xlsx_url(url, acc)
        elif low.endswith((".txt.gz", ".txt", ".csv.gz", ".csv", ".tsv.gz", ".tsv")):
            stats = sniff_text_url(url)
        else:
            tried.append(f"{fn}: skipped extension")
            continue
        if stats is None or "error" in stats or "http_status" in stats:
            tried.append(f"{fn}: {stats}")
            continue
        tried.append(f"{fn}: int_frac={stats['integer_frac']} neg_frac={stats['negative_frac']} "
                     f"countcol_int={stats.get('count_col_int_frac','')} rows={stats['data_rows_sampled']}")
        int_frac, neg_frac = stats["integer_frac"], stats["negative_frac"]
        # matrices carrying raw Read_Count columns beside normalised columns pass
        # on the count columns alone (Step 2 loads only those columns)
        if stats.get("count_col_int_frac", 0) >= 0.99 and stats.get("count_col_numeric", 0) >= 100:
            int_frac = 1.0
        header = stats["header"]
        uniq_frac = len(set(header)) / max(len(header), 1)
        if int_frac >= 0.99 and neg_frac == 0 and stats["numeric_cells"] >= 100:
            base.update({
                "audit_verdict": "PASS_GUIDE_MAPPED" if (has_guide and uniq_frac < 0.5) else "PASS",
                "audit_reason": "PASS_RAW_INTEGER_MATRIX" if uniq_frac >= 0.5 or not has_guide else "PASS_RAW_INTEGER_GUIDE_MAPPED",
                "chosen_file": fn, "source_kind": "xlsx_matrix" if fn.lower().endswith(".xlsx") else "text_matrix",
                "data_rows_sampled": stats["data_rows_sampled"],
                "numeric_cells": stats["numeric_cells"],
                "integer_frac": int_frac, "negative_frac": neg_frac,
                "header_cols": len(header), "header_unique_frac": round(uniq_frac, 3),
                "ensg_frac_first_col": stats["ensg_frac_first_col"],
                "evidence_notes": "; ".join(tried),
            })
            return base
        if int_frac < 0.90 or neg_frac > 0.01:
            # clearly normalised/log values in a count-named file: strong fail signal,
            # but keep trying other files before concluding
            continue
    # fall through to RAW.tar handling
    tar_names = [f for f in names if f.endswith(".tar") or f.endswith(".tar.gz")]
    if tar_names:
        fn = tar_names[0]
        info = sniff_tar_url(urls[fn], acc)
        kinds = info.get("member_kinds", {})
        tried.append(f"{fn}: members_sampled={info.get('member_count_sampled')} kinds={kinds}")
        ms = info.get("member_stats")
        if ms and ms["integer_frac"] >= 0.99 and ms["negative_frac"] == 0:
            base.update({
                "audit_verdict": "PASS_PER_SAMPLE_FILES",
                "audit_reason": "PASS_PER_SAMPLE_COUNT_FILES",
                "chosen_file": f"{fn}::{info.get('first_count_member','')}",
                "source_kind": "per_sample_count_files_in_tar",
                "data_rows_sampled": ms["data_rows_sampled"],
                "numeric_cells": ms["numeric_cells"],
                "integer_frac": ms["integer_frac"], "negative_frac": ms["negative_frac"],
                "header_cols": 2, "header_unique_frac": 1.0,
                "ensg_frac_first_col": ms["ensg_frac_first_col"],
                "evidence_notes": "; ".join(tried),
            })
            return base
        if kinds.get("10x_mtx_triplet"):
            base.update({"audit_verdict": "FAIL", "audit_reason": "EXCL_SINGLE_CELL_MATRIX",
                         "chosen_file": fn, "source_kind": "10x_mtx_triplets_in_tar",
                         "evidence_notes": "; ".join(tried)})
            return base
        if kinds.get("fastq") and not kinds.get("per_sample_counts"):
            base.update({"audit_verdict": "FAIL", "audit_reason": "EXCL_FASTQ_ONLY",
                         "chosen_file": fn, "source_kind": "fastq_in_tar",
                         "evidence_notes": "; ".join(tried)})
            return base
    base.update({"audit_verdict": "FAIL",
                 "audit_reason": "EXCL_NONINTEGER_OR_NORMALIZED_ONLY" if tried else "EXCL_NO_COUNT_MATRIX",
                 "evidence_notes": "; ".join(tried)[:1500]})
    return base


def load_manual() -> dict[str, dict]:
    p = PROC / "manual_review.csv"
    if not p.exists():
        return {}
    return {r["accession"]: r for r in read_csv(p) if r.get("accession")}


def stage_audit_counts() -> None:
    auto = {r["accession"]: r for r in read_csv(PROC / "geo_screening_automated.csv")}
    manual = load_manual()
    targets: list[str] = []
    for acc, m in manual.items():
        if (m.get("manual_decision") or "").strip().upper() == "CANDIDATE_FOR_AUDIT" \
                and (m.get("audit_requested") or "Y").strip().upper() != "N":
            targets.append(acc)
    for acc, r in auto.items():
        if r["automated_decision"] == "CANDIDATE_FOR_AUDIT" and acc not in manual and acc not in targets:
            targets.append(acc)
    targets = sorted(set(targets))
    print(f"audit targets: {len(targets)}")
    rows = []
    cache_path = PROC / "count_audit.csv"
    cache: dict[str, dict] = {}
    if cache_path.exists():
        cache = {r["accession"]: r for r in read_csv(cache_path)}
    for acc in targets:
        if acc in cache and cache[acc].get("audit_verdict"):
            rows.append(cache[acc])
            print(f"{acc}: cached {cache[acc]['audit_verdict']}")
            continue
        supp = [f.strip() for f in (auto.get(acc, {}).get("supplementary_files") or "").split(";") if f.strip()]
        res = audit_series(acc, supp)
        rows.append(res)
        print(f"{acc}: {res['audit_verdict']} {res['audit_reason']} file={res['chosen_file']}")
    rows_sorted = sorted(rows, key=lambda r: r["accession"])
    write_csv(cache_path, rows_sorted)


# ---------------------------------------------------------------- finalize
RESERVE_FILES = [
    ("EXCL_FASTQ_ONLY", "geo_reserve_fastq_only.csv"),
    ("EXCL_SINGLE_CELL", "geo_reserve_single_cell.csv"),
    ("EXCL_NON_HUMAN", "geo_reserve_mixed_organism.csv"),
    ("EXCL_MIXED_ORGANISM", "geo_reserve_mixed_organism.csv"),
    ("EXCL_NONINTEGER_OR_NORMALIZED_ONLY", "geo_reserve_noninteger_only.csv"),
    ("EXCL_NO_COUNT_MATRIX", "geo_reserve_noninteger_only.csv"),
    ("EXCL_TPM_ONLY", "geo_reserve_noninteger_only.csv"),
    ("EXCL_MODEL_SYSTEM", "geo_reserve_model_system.csv"),
    ("EXCL_NON_BRAIN_TISSUE", "geo_reserve_tier2_peripheral.csv"),
    ("EXCL_INSUFFICIENT_N", "geo_reserve_insufficient_n.csv"),
]


def included_sample_rows(acc: str, manual: dict, soft: tuple[dict, list[dict]]) -> list[dict]:
    series, samples = soft
    bulk = [s for s in samples
            if vals(s, "Sample_library_strategy") == ["RNA-Seq"]
            and "single cell" not in " ".join(vals(s, "Sample_library_source")).lower()]
    case_key = (manual.get("case_char_key") or "").strip().lower()
    case_vals = {v.strip().lower() for v in (manual.get("case_char_values") or "").split("|") if v.strip()}
    ctrl_key = (manual.get("control_char_key") or "").strip().lower()
    ctrl_vals = {v.strip().lower() for v in (manual.get("control_char_values") or "").split("|") if v.strip()}
    sub_key = (manual.get("subset_char_key") or "").strip().lower()
    sub_vals = {v.strip().lower() for v in (manual.get("subset_char_values") or "").split("|") if v.strip()}
    sub_title = (manual.get("subset_title_contains") or "").strip().lower()
    out = []
    for s in bulk:
        cd = char_dict(s)
        title = (vals(s, "Sample_title") or [""])[0]
        if sub_title and sub_title not in title.lower():
            continue
        if sub_key and not (set(v.lower() for v in cd.get(sub_key, [])) & sub_vals):
            continue
        if case_key:
            vals_for_key = {v.lower() for v in cd.get(case_key, [])}
            group = "case" if vals_for_key & case_vals else "control" if vals_for_key & ctrl_vals else "other"
        else:
            group = label_heuristic(sample_text(s))
        flat = {k: ";".join(vs) for k, vs in cd.items()}
        out.append({
            "accession": acc,
            "gsm": (vals(s, "Sample_geo_accession") or [""])[0],
            "title": title,
            "group": group,
            "source": ";".join(vals(s, "Sample_source_name_ch1")),
            "disease": flat.get("disease", ""), "diagnosis": flat.get("diagnosis", ""),
            "group_char": flat.get("group", ""), "condition": flat.get("condition", ""),
            "disease_state": flat.get("disease state", ""),
            "patient_diagnosis": flat.get("patient diagnosis", ""),
            "tissue": flat.get("tissue", ""), "sample_type": flat.get("sample type", ""),
            "library_strategy": ";".join(vals(s, "Sample_library_strategy")),
            "library_source": ";".join(vals(s, "Sample_library_source")),
            "characteristics_all": " | ".join(
                f"{k}: {';'.join(vs)}" for k, vs in sorted(cd.items())),
        })
    return out


def stage_finalize() -> None:
    snap = load_snapshot()
    auto_rows = read_csv(PROC / "geo_screening_automated.csv")
    manual = load_manual()
    audit_path = PROC / "count_audit.csv"
    audit = {r["accession"]: r for r in read_csv(audit_path)} if audit_path.exists() else {}
    soft_cache: dict[str, tuple[dict, list[dict]]] = {}
    for p in sorted(SOFT_DIR.glob("*_family.soft.gz")):
        soft_cache[p.name.split("_")[0]] = parse_soft(p)

    final_rows = []
    for r in auto_rows:
        acc = r["accession"]
        m = manual.get(acc, {})
        row = dict(r)
        row.pop("_brain_case_n", None); row.pop("_brain_control_n", None); row.pop("_design_excerpt", None)
        row["manual_decision"] = (m.get("manual_decision") or "").strip()
        row["manual_final_reason"] = (m.get("manual_final_reason") or "").strip()
        row["analytic_stratum"] = (m.get("analytic_stratum") or "").strip()
        row["manual_notes"] = (m.get("notes") or "").strip()
        a = audit.get(acc, {})
        row["audit_verdict"] = a.get("audit_verdict", "")
        row["audit_reason"] = a.get("audit_reason", "")
        row["audit_chosen_file"] = a.get("chosen_file", "")
        row["audit_integer_frac"] = a.get("integer_frac", "")
        # decision precedence: manual EXCLUDE > manual CANDIDATE (+audit) > automated (+audit if candidate)
        if row["manual_decision"].upper() == "EXCLUDE":
            row["final_decision"] = "EXCLUDE"
            row["final_reason"] = row["manual_final_reason"] or row["automated_reason"]
        elif row["manual_decision"].upper() == "CANDIDATE_FOR_AUDIT" or \
                (not row["manual_decision"] and r["automated_decision"] == "CANDIDATE_FOR_AUDIT"):
            if row["audit_verdict"].startswith("PASS"):
                row["final_decision"] = "INCLUDE_PRIMARY"
                row["final_reason"] = row["audit_reason"]
            elif row["audit_verdict"] == "FAIL":
                row["final_decision"] = "EXCLUDE"
                row["final_reason"] = row["audit_reason"]
            else:
                row["final_decision"] = "EXCLUDE"
                row["final_reason"] = "EXCL_NO_COUNT_MATRIX"
        else:
            row["final_decision"] = "EXCLUDE"
            row["final_reason"] = r["automated_reason"]
        final_rows.append(row)

    final_rows.sort(key=lambda r: r["accession"])
    fields = list(final_rows[0].keys())
    write_csv(PROC / "geo_epilepsy_screening.csv", final_rows, fields)

    included = [r for r in final_rows if r["final_decision"] == "INCLUDE_PRIMARY"]
    write_csv(PROC / "geo_included_primary.csv", included, fields)

    # reserve lists
    by_file: dict[str, list[dict]] = defaultdict(list)
    reason_to_file = dict(RESERVE_FILES)
    for fname in {f for _, f in RESERVE_FILES}:
        by_file[fname] = []
    for r in final_rows:
        if r["final_decision"] == "INCLUDE_PRIMARY":
            continue
        fname = reason_to_file.get(r["final_reason"], "geo_reserve_other_excluded.csv")
        by_file[fname].append(r)
    for fname, rows_ in sorted(by_file.items()):
        if rows_ or fname != "geo_reserve_other_excluded.csv":
            write_csv(PROC / fname, rows_, fields)

    # funnel
    stages = [
        ("S0_geo_search_all_entry_types", snap.get("broad_all_entry_count", ""), ""),
        ("S1_series_gse_epilepsy", len(snap["esummary_uids"]), ""),
    ]
    # recompute stage removals from final reasons in pipeline order
    order = [
        ("eligible_single_organism", lambda r: r["organism_class"] in ELIGIBLE_ORGANISM_CLASSES),
        ("hts_expression_assay", lambda r: r["final_reason"] not in
            ("EXCL_NON_HUMAN", "EXCL_MIXED_ORGANISM", "EXCL_METHYLATION_ASSAY",
             "EXCL_CHIP_BINDING_ASSAY", "EXCL_MICROARRAY", "EXCL_NONCODING_RNA_ONLY",
             "EXCL_GENOTYPING_ASSAY", "EXCL_RTPCR_ONLY", "EXCL_PROTEOMICS_ASSAY",
             "EXCL_NON_EXPRESSION_ASSAY")),
        ("bulk_rnaseq_no_singlecell_final", lambda r: r["final_reason"] not in
            ("EXCL_SINGLE_CELL", "EXCL_NO_BULK_RNASEQ_SAMPLES", "EXCL_SINGLE_CELL_MATRIX")),
        ("brain_tissue_model_ok", lambda r: r["final_reason"] not in
            ("EXCL_NON_BRAIN_TISSUE", "EXCL_MODEL_SYSTEM")),
        ("contrast_ge3v3_ok", lambda r: r["final_reason"] not in
            ("EXCL_NO_CONTRAST", "EXCL_NO_CONTROL", "EXCL_INSUFFICIENT_N",
             "EXCL_CONTRAST_CONTROL_IS_EPILEPTIC_HS", "EXCL_CONTRAST_EPILEPSY_AS_CONTROL_SOURCE",
             "EXCL_CONTRAST_FETAL_VS_ADULT", "EXCL_SUPERSERIES_DUPLICATE")),
        ("raw_integer_counts_ok", lambda r: r["final_decision"] == "INCLUDE_PRIMARY"),
    ]
    funnel = [{"stage": s, "n_after_stage": n, "n_removed_at_stage": ""} for s, n, _ in stages]
    remaining = list(final_rows)
    prev = len(remaining)
    for label, keep_fn in order:
        remaining = [r for r in remaining if keep_fn(r)]
        funnel.append({"stage": label, "n_after_stage": len(remaining),
                       "n_removed_at_stage": prev - len(remaining)})
        prev = len(remaining)
    write_csv(PROC / "screening_funnel.csv", funnel)

    # sample metadata for included studies
    sample_rows: list[dict] = []
    for r in included:
        acc = r["accession"]
        if acc in soft_cache:
            sample_rows += included_sample_rows(acc, manual.get(acc, {}), soft_cache[acc])
    if sample_rows:
        write_csv(PROC / "sample_metadata_included.csv", sample_rows)

    # summary report
    reason_counts = Counter(r["final_reason"] for r in final_rows if r["final_decision"] != "INCLUDE_PRIMARY")
    lines = []
    lines.append("# GEO Step 1 screening summary — Epilepsy\n")
    lines.append(f"- Snapshot: {snap.get('retrieved_at','')} | query: `{QUERY_GSE}`")
    lines.append(f"- Broad `Epilepsy[All Fields]` (all entry types): {snap.get('broad_all_entry_count')} hits")
    lines.append(f"- Series (GSE) retrieved: {len(snap['esummary_uids'])}")
    lines.append(f"- **INCLUDE_PRIMARY: {len(included)} studies**\n")
    lines.append("## Funnel\n")
    lines.append("| Stage | n remaining | n removed |")
    lines.append("|---|---|---|")
    for f in funnel:
        lines.append(f"| {f['stage']} | {f['n_after_stage']} | {f['n_removed_at_stage']} |")
    lines.append("\n## Included primary studies\n")
    lines.append("| GSE | Organism | Title | Case/control (analytic subset) | Count source | Stratum |")
    lines.append("|---|---|---|---|---|---|")
    for r in included:
        srows = [s for s in sample_rows if s["accession"] == r["accession"]]
        nc = sum(1 for s in srows if s["group"] == "case")
        nt = sum(1 for s in srows if s["group"] == "control")
        a = audit.get(r["accession"], {})
        lines.append(f"| {r['accession']} | {r['taxon_esummary']} | {r['title'][:70]} | {nc} vs {nt} | "
                     f"{a.get('chosen_file','')} ({a.get('audit_verdict','')}) | {r['analytic_stratum']} |")
    lines.append("\n## Exclusion reasons (all 650 GSE)\n")
    lines.append("| Reason | n |")
    lines.append("|---|---|")
    for reason, n in reason_counts.most_common():
        lines.append(f"| {reason} | {n} |")
    total = sum(reason_counts.values()) + len(included)
    lines.append(f"\nReconciliation: {len(included)} included + {sum(reason_counts.values())} excluded = {total} (expected {len(final_rows)}).")
    lines.append("\n## Caveats\n")
    lines.append("- Automated labels are heuristic; borderline series were manually adjudicated in `manual_review.csv`.")
    lines.append("- Count audit sniffs up to ~600 rows of each candidate file; full-file integer checks are done in Step 2 when matrices are loaded.")
    lines.append("- Per-sample count files (tar) and guide-mapped tables are flagged in `audit_reason`/`analytic_stratum` for Step 2 handling.")
    lines.append("- Reserve lists (`geo_reserve_*.csv`) retain FASTQ-only, single-cell, mixed-organism, model-system, peripheral and normalised-only studies with reason codes. Included studies span species (see Organism column); DESeq2 is always per-study, with ortholog mapping to human downstream.")
    (REPORTS / "step1_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {REPORTS / 'step1_summary.md'}; included={len(included)}")


# ---------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage", choices=["search", "fetch-soft", "screen", "audit-counts", "finalize"])
    args = ap.parse_args()
    {"search": stage_search, "fetch-soft": stage_fetch_soft, "screen": stage_screen,
     "audit-counts": stage_audit_counts, "finalize": stage_finalize}[args.stage]()


if __name__ == "__main__":
    main()
