"""Literature compound extraction from PubMed abstracts.

Primary mode: an LLM (OpenAI / Anthropic / local Ollama, configured in
settings.yaml, keys from environment variables only) is prompted with strict
rules and must return structured JSON: one record per compound-application
association, with a verbatim evidence sentence.

Validation guards against fabrication:
* The DOI in the output always comes from the article metadata, never the LLM.
* An extraction is dropped (and logged) if its evidence sentence does not
  actually occur in the abstract.
* extraction_method / evidence_type are recorded for provenance.

Fallback mode (``heuristic``): used only when no LLM provider is configured
or reachable and ``llm.fallback_heuristic`` is true. It is deliberately
conservative — it only reports compounds that (a) are already known
candidates for this plant (from IMPPAT/COCONUT records) and (b) are
mentioned verbatim in the abstract, paired with an application keyword in
the same sentence. Records are labelled extraction_method="heuristic" so
they are never confused with LLM extractions. Configure an LLM provider for
full extraction of compounds that are NOT already in IMPPAT/COCONUT.
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Optional

import requests

from common import env_first, load_json, logger, save_json
from compound_normalization import normalize_name_key

PROMPT_TEMPLATE = """You are extracting phytochemical information from a research abstract about the medicinal plant "{plant}".

Rules:
1. Extract ONLY chemical/phytochemical compounds EXPLICITLY mentioned in the abstract. Never infer compounds from the known composition of the plant.
2. For each compound, extract its reported biological or pharmacological application (for example: Antidiabetic activity, Anticancer activity, Antioxidant activity, Anti-inflammatory activity, Antimicrobial activity, Anticonvulsant activity, Neuroprotective activity, Hepatoprotective activity, Cardioprotective activity). The application vocabulary is open-ended; use the wording reported in the abstract.
3. Do NOT assign a compound an application merely because the plant itself has that application. The compound itself must be linked to the application in the text.
4. Distinguish compounds experimentally investigated in this study from compounds merely mentioned in background: evidence_type must be exactly "Experimentally investigated" or "Background mention".
5. A compound can have multiple applications; emit one record per compound-application association.
6. evidence must be a verbatim sentence (or exact contiguous excerpt) from the abstract supporting the association.
7. If no phytochemical is mentioned, return an empty list. Do not invent entries.

Return ONLY JSON in this shape:
{{"compounds": [{{"chemical_name": "...", "application": "...", "evidence": "...", "evidence_type": "Experimentally investigated"}}]}}

Article title: {title}
Abstract: {abstract}"""

# keyword (lowercase, searched in a sentence) -> canonical application label
_APPLICATION_KEYWORDS = [
    (r"\banti-?diabetic\b|\bantihyperglycemi", "Antidiabetic activity"),
    (r"\banti-?cancer\b|\bantitumou?r\b|\banticancer\b", "Anticancer activity"),
    (r"\bantioxidant\b", "Antioxidant activity"),
    (r"\banti-?inflammatory\b", "Anti-inflammatory activity"),
    (r"\bantimicrobial\b|\bantibacterial\b|\bantifungal\b|\bantiviral\b", "Antimicrobial activity"),
    (r"\banticonvulsant\b|\bantiepilep", "Anticonvulsant activity"),
    (r"\bneuroprotective\b", "Neuroprotective activity"),
    (r"\bhepatoprotective\b", "Hepatoprotective activity"),
    (r"\bcardioprotective\b", "Cardioprotective activity"),
    (r"\bimmunomodulat", "Immunomodulatory activity"),
    (r"\banalgesic\b", "Analgesic activity"),
    (r"\banti-?allergic\b", "Anti-allergic activity"),
]

_EXPERIMENTAL_CUES = (
    "we investigated", "we evaluated", "we studied", "we examined",
    "we assessed", "this study", "in this study", "was investigated",
    "were investigated", "was evaluated", "were treated", "was treated",
    "administered", "results showed", "we found", "present study",
)


def _parse_llm_json(text: str) -> list:
    """Tolerantly parse LLM output into a list of compound dicts."""
    if not text:
        return []
    text = re.sub(r"^```(?:json)?\s*|\s*```$", "", text.strip(), flags=re.I)
    candidates = [text]
    m = re.search(r"\{.*\}", text, flags=re.S)
    if m:
        candidates.insert(0, m.group(0))
    for cand in candidates:
        try:
            parsed = json.loads(cand)
        except (json.JSONDecodeError, ValueError):
            continue
        if isinstance(parsed, dict) and isinstance(parsed.get("compounds"), list):
            return parsed["compounds"]
        if isinstance(parsed, list):
            return parsed
    logger.warning("Could not parse LLM JSON response (first 500 chars): %s", text[:500])
    return []


def _call_openai(prompt: str, model: str, temperature: float, timeout: float) -> str:
    key = env_first("OPENAI_API_KEY")
    if not key:
        raise RuntimeError("OPENAI_API_KEY is not set")
    resp = requests.post(
        "https://api.openai.com/v1/chat/completions",
        headers={"Authorization": f"Bearer {key}", "Content-Type": "application/json"},
        json={
            "model": model, "temperature": temperature,
            "messages": [{"role": "user", "content": prompt}],
        },
        timeout=timeout,
    )
    resp.raise_for_status()
    return resp.json()["choices"][0]["message"]["content"]


def _call_anthropic(prompt: str, model: str, temperature: float, timeout: float) -> str:
    key = env_first("ANTHROPIC_API_KEY")
    if not key:
        raise RuntimeError("ANTHROPIC_API_KEY is not set")
    resp = requests.post(
        "https://api.anthropic.com/v1/messages",
        headers={
            "x-api-key": key,
            "anthropic-version": "2023-06-01",
            "Content-Type": "application/json",
        },
        json={
            "model": model, "temperature": temperature, "max_tokens": 4096,
            "messages": [{"role": "user", "content": prompt}],
        },
        timeout=timeout,
    )
    resp.raise_for_status()
    parts = resp.json().get("content", [])
    return "".join(p.get("text", "") for p in parts if p.get("type") == "text")


def _call_ollama(prompt: str, base_url: str, model: str, timeout: float) -> str:
    resp = requests.post(
        f"{base_url.rstrip('/')}/api/chat",
        json={
            "model": model, "stream": False, "format": "json",
            "messages": [{"role": "user", "content": prompt}],
        },
        timeout=timeout,
    )
    resp.raise_for_status()
    return resp.json().get("message", {}).get("content", "")


def _ollama_reachable(base_url: str) -> bool:
    try:
        resp = requests.get(f"{base_url.rstrip('/')}/api/tags", timeout=3)
        return resp.status_code == 200
    except requests.RequestException:
        return False


def resolve_provider(llm_cfg: dict) -> str:
    """Return the concrete provider to use: openai|anthropic|ollama|heuristic|none."""
    requested = str(llm_cfg.get("provider", "auto")).lower()
    if requested in {"openai", "anthropic", "ollama", "heuristic", "none"}:
        return requested
    # auto
    if env_first("OPENAI_API_KEY"):
        return "openai"
    if env_first("ANTHROPIC_API_KEY"):
        return "anthropic"
    if _ollama_reachable(llm_cfg.get("ollama_base_url", "http://localhost:11434")):
        return "ollama"
    if llm_cfg.get("fallback_heuristic", True):
        logger.warning(
            "No LLM provider configured/reachable (set OPENAI_API_KEY, "
            "ANTHROPIC_API_KEY, or run Ollama). Falling back to the "
            "conservative heuristic extractor; its records are labelled "
            "extraction_method='heuristic' and only cover compounds already "
            "known from IMPPAT/COCONUT for this plant."
        )
        return "heuristic"
    return "none"


def _evidence_in_abstract(evidence: str, abstract: str, title: str = "") -> bool:
    def norm(s: str) -> str:
        return re.sub(r"\s+", " ", s or "").strip().lower()
    ev = norm(evidence)
    return bool(ev) and ev in norm(f"{title} {abstract}")


def _validate(raw_compounds: list, article: dict, method: str) -> list:
    out = []
    seen = set()
    for item in raw_compounds:
        if not isinstance(item, dict):
            continue
        name = str(item.get("chemical_name") or item.get("name") or "").strip()
        app = str(item.get("application") or "").strip()
        evidence = str(item.get("evidence") or "").strip()
        if not name or not app:
            continue
        verified = _evidence_in_abstract(evidence, article.get("abstract", ""), article.get("title", ""))
        if not verified:
            logger.warning(
                "Dropping unverified extraction for PMID %s compound %r: "
                "evidence sentence not found in abstract.",
                article.get("pmid"), name,
            )
            continue
        ev_type = str(item.get("evidence_type") or "").strip()
        if ev_type not in {"Experimentally investigated", "Background mention"}:
            ev_type = "Background mention" if method == "heuristic" else "Experimentally investigated"
        key = (normalize_name_key(name), app.lower(), article.get("doi", ""))
        if key in seen:
            continue
        seen.add(key)
        out.append({
            "chemical_name": name,
            "application": app,
            "evidence": evidence,
            "evidence_type": ev_type,
            "doi": article.get("doi", "") or "",   # DOI always from metadata, never the LLM
            "pmid": article.get("pmid", ""),
            "extraction_method": method,
            "evidence_verified": True,
        })
    return out


def _sentences(text: str) -> list:
    parts = re.split(r"(?<=[.!?])\s+", text or "")
    return [p.strip() for p in parts if p.strip()]


def heuristic_extract(article: dict, candidates: dict) -> list:
    """candidates: normalized-name-key -> display name (known for this plant).

    A record is emitted only when a known candidate is mentioned verbatim in
    a sentence that also contains an application keyword.
    """
    title = article.get("title", "")
    abstract = article.get("abstract", "")
    haystack = f"{title} {abstract}"
    out = []
    for sent in _sentences(haystack):
        low = sent.lower()
        for app_pat, app_label in _APPLICATION_KEYWORDS:
            if not re.search(app_pat, low):
                continue
            for norm_key, display in candidates.items():
                # Word-boundary match: plain substring matching produced
                # false positives (e.g. candidate "3" inside words/numbers).
                if re.search(r"\b" + re.escape(display.lower()) + r"\b", low):
                    ev_type = (
                        "Experimentally investigated"
                        if any(cue in low for cue in _EXPERIMENTAL_CUES)
                        else "Background mention"
                    )
                    out.append({
                        "chemical_name": display,
                        "application": app_label,
                        "evidence": sent,
                        "evidence_type": ev_type,
                    })
    return _validate(out, article, "heuristic")


def extract_for_articles(
    articles: list,
    plant_name: str,
    llm_cfg: dict,
    candidates: Optional[dict] = None,
    checkpoint_path: Optional[Path] = None,
) -> list:
    """Extract compound-application associations for every article.

    Checkpoint: JSON list of extraction dicts at checkpoint_path; articles
    whose PMID is already present are skipped on re-runs.
    """
    provider = resolve_provider(llm_cfg)
    logger.info("Extraction provider: %s", provider)
    # Preflight: fail fast with actionable instructions instead of failing
    # once per article when the configured provider has no key.
    if provider == "openai" and not env_first("OPENAI_API_KEY"):
        raise RuntimeError(
            "llm.provider is 'openai' but OPENAI_API_KEY is not set. "
            "See LLM_SETUP.md: create a key at https://platform.openai.com/api-keys "
            "(Billing must have API credits) and paste it into the project .env file "
            "as OPENAI_API_KEY=sk-... , then re-run."
        )
    if provider == "anthropic" and not env_first("ANTHROPIC_API_KEY"):
        raise RuntimeError(
            "llm.provider is 'anthropic' but ANTHROPIC_API_KEY is not set. "
            "Create a key at https://console.anthropic.com and paste it into .env "
            "as ANTHROPIC_API_KEY=sk-ant-... , then re-run."
        )
    if provider == "none":
        raise RuntimeError(
            "No LLM provider available and heuristic fallback is disabled "
            "(llm.fallback_heuristic=false). Set OPENAI_API_KEY / "
            "ANTHROPIC_API_KEY, run Ollama, or enable the fallback."
        )
    candidates = candidates or {}
    done_pmids, results = set(), []
    if checkpoint_path and checkpoint_path.exists():
        results = load_json(checkpoint_path, default=[]) or []
        done_pmids = {r.get("pmid") for r in results}
        logger.info("Extraction checkpoint: %d records covering %d PMIDs", len(results), len(done_pmids))

    temperature = float(llm_cfg.get("temperature", 0))
    timeout = float(llm_cfg.get("timeout_seconds", 120))
    for article in articles:
        pmid = article.get("pmid", "")
        if pmid in done_pmids:
            continue
        if not article.get("abstract"):
            logger.info("PMID %s: no abstract, skipped", pmid)
            continue
        try:
            if provider == "heuristic":
                found = heuristic_extract(article, candidates)
            else:
                prompt = PROMPT_TEMPLATE.format(
                    plant=plant_name,
                    title=article.get("title", ""),
                    abstract=article.get("abstract", ""),
                )
                if provider == "openai":
                    text = _call_openai(prompt, llm_cfg.get("openai_model", "gpt-4o-mini"), temperature, timeout)
                elif provider == "anthropic":
                    text = _call_anthropic(prompt, llm_cfg.get("anthropic_model", "claude-sonnet-4-5"), temperature, timeout)
                elif provider == "ollama":
                    text = _call_ollama(prompt, llm_cfg.get("ollama_base_url", "http://localhost:11434"), llm_cfg.get("ollama_model", "llama3.1"), timeout)
                else:  # pragma: no cover
                    raise RuntimeError(f"Unknown provider {provider}")
                found = _validate(_parse_llm_json(text), article, f"llm:{provider}")
        except Exception as exc:
            logger.warning("Extraction failed for PMID %s (%s); article left for a later retry", pmid, exc)
            continue
        results.extend(found)
        done_pmids.add(pmid)
        logger.info("PMID %s: %d compound-application record(s)", pmid, len(found))
        if checkpoint_path:
            save_json(checkpoint_path, results)
    logger.info("Extraction complete: %d records from %d articles", len(results), len(done_pmids))
    return results


_CAS_LIKE_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")


def _is_usable_candidate(name: str, plant_keys: set) -> bool:
    """Filter junk candidates that caused false heuristic hits in testing:
    pure numbers ('3'), CAS-like codes, very short tokens, the plant's own
    scientific names (which appear as COCONUT synonyms), and long IUPAC
    strings (abstracts use common names; long strings only add noise)."""
    text = str(name or "").strip()
    if not text or len(text) < 4 or len(text) > 60:
        return False
    if not any(c.isalpha() for c in text):
        return False
    if _CAS_LIKE_RE.match(text):
        return False
    if normalize_name_key(text) in plant_keys:
        return False
    return True


def build_candidate_names(records: list, plant_names: Optional[list] = None) -> dict:
    """normalized key -> display name, from IMPPAT/COCONUT records (+synonyms)."""
    plant_keys = {normalize_name_key(p) for p in (plant_names or [])}
    candidates = {}
    for rec in records or []:
        for name in [rec.get("compound_name", ""), *(rec.get("synonyms") or [])]:
            if _is_usable_candidate(name, plant_keys):
                key = normalize_name_key(name)
                candidates.setdefault(key, str(name).strip())
    return candidates
