"""Shared helpers: settings, logging, slug/checkpoint paths, HTTP with retries.

This module is an addition to the requested layout (which listed only the
eight domain modules); keeping cross-cutting helpers in one place avoids
duplicating retry/rate-limit/cache logic in every source module.
"""
from __future__ import annotations

import json
import logging
import os
import re
import time
from pathlib import Path
from typing import Any, Callable, Optional

import requests
import yaml
from dotenv import load_dotenv

PROJECT_ROOT = Path(__file__).resolve().parent.parent
CONFIG_PATH = PROJECT_ROOT / "config" / "settings.yaml"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
OUTPUT_DIR = PROJECT_ROOT / "data" / "output"

logger = logging.getLogger("phytochemical_pipeline")


def load_env() -> None:
    load_dotenv(PROJECT_ROOT / ".env")


def load_settings(path: Path = CONFIG_PATH) -> dict:
    load_env()
    if not path.exists():
        raise FileNotFoundError(f"Settings file not found: {path}")
    with open(path, "r", encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


def setup_logging(log_file: Optional[Path] = None) -> logging.Logger:
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s")
    stream = logging.StreamHandler()
    stream.setFormatter(fmt)
    logger.addHandler(stream)
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_file, encoding="utf-8")
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    return logger


def plant_slug(plant_name: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "_", plant_name.lower()).strip("_")
    return slug or "plant"


def plant_dir(plant_name: str) -> Path:
    d = PROCESSED_DIR / plant_slug(plant_name)
    d.mkdir(parents=True, exist_ok=True)
    return d


def get_synonyms(settings: dict, plant_name: str, cli_synonyms: Optional[list] = None) -> list:
    """Primary name first, then configured synonyms, then CLI synonyms (deduped)."""
    seen, out = set(), []
    configured = (settings.get("plant_synonyms") or {}).get(plant_name, [])
    for name in [plant_name, *configured, *(cli_synonyms or [])]:
        key = name.strip().lower()
        if name.strip() and key not in seen:
            seen.add(key)
            out.append(name.strip())
    return out


def save_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False)
    tmp.replace(path)


def load_json(path: Path, default: Any = None) -> Any:
    if not path.exists():
        return default
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


class JsonCache:
    """Small persistent JSON dict cache (PubChem resolutions, etc.)."""

    def __init__(self, path: Path):
        self.path = path
        self.data: dict = load_json(path, default={}) or {}

    def get(self, key: str):
        return self.data.get(key)

    def set(self, key: str, value: Any) -> None:
        self.data[key] = value
        save_json(self.path, self.data)

    def __contains__(self, key: str) -> bool:
        return key in self.data


def request_with_retries(
    method: str,
    url: str,
    *,
    delay_seconds: float = 0.0,
    max_retries: int = 3,
    timeout: float = 60,
    _sleep: Callable = time.sleep,
    _session: Optional[requests.Session] = None,
    **kwargs,
) -> requests.Response:
    """HTTP request with exponential backoff on 429/5xx and network errors.

    Rate limiting is the caller's job via ``delay_seconds`` (applied before
    every attempt). A 404 response is returned to the caller, not retried:
    for PubChem/COCONUT a 404 means "no match", which is a valid result.
    """
    session = _session or requests
    last_exc: Optional[Exception] = None
    for attempt in range(max_retries + 1):
        if delay_seconds:
            _sleep(delay_seconds)
        try:
            resp = session.request(method, url, timeout=timeout, **kwargs)
        except requests.RequestException as exc:  # network error -> retry
            last_exc = exc
            if attempt >= max_retries:
                raise
            _sleep(2 ** attempt)
            continue
        if resp.status_code == 429 or resp.status_code >= 500:
            if attempt >= max_retries:
                return resp
            retry_after = resp.headers.get("Retry-After")
            _sleep(float(retry_after) if retry_after else 2 ** attempt)
            continue
        return resp
    if last_exc:  # pragma: no cover - exhausted above
        raise last_exc
    raise RuntimeError(f"Request failed unexpectedly: {method} {url}")


def env_first(*names: str) -> Optional[str]:
    for name in names:
        val = os.environ.get(name)
        if val:
            return val
    return None
