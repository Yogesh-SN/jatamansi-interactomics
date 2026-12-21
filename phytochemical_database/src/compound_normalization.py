"""Chemical-name normalization and identifier helpers.

Normalization here is deliberately conservative: case/punctuation/whitespace
only. Salts, hydrates and stereodescriptors are NOT stripped, because
merging e.g. a salt with its parent compound would silently change chemical
identity. Name similarity alone is only used as the last-resort match key in
data_integration, and only when both records lack conflicting identifiers.
"""
from __future__ import annotations

import re
import unicodedata

_INCHI_FORMULA_RE = re.compile(r"^InChI=1S?/([^/]+)/")


def normalize_name_key(name: str) -> str:
    """Lowercase alphanumeric key used for matching ('Quercetin' == 'QUERCETIN')."""
    if not name:
        return ""
    text = unicodedata.normalize("NFKC", str(name)).lower()
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def display_name(name: str) -> str:
    """Return a presentable compound name without inventing a new one.

    COCONUT stores names in upper case ('OLEANOLIC ACID'); title-casing an
    all-upper name is a display-only change. Mixed-case names are kept as-is.
    """
    if not name:
        return ""
    cleaned = re.sub(r"\s+", " ", str(name)).strip()
    if cleaned.isupper() and any(c.isalpha() for c in cleaned):
        return cleaned.title()
    return cleaned


def parse_formula_from_inchi(inchi: str) -> str:
    """Extract the molecular formula token from a standard InChI string.

    'InChI=1S/C30H48O3/c1-...' -> 'C30H48O3'. Returns '' if unparsable.
    """
    if not inchi:
        return ""
    m = _INCHI_FORMULA_RE.match(str(inchi).strip())
    return m.group(1) if m else ""


def clean_identifier(value) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text.lower() in {"", "nan", "none", "null", "nat"}:
        return ""
    return text


def clean_application(value) -> str:
    return re.sub(r"\s+", " ", str(value or "")).strip()
