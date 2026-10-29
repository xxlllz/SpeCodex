"""Small, deterministic molecular-formula normalization helpers."""

from __future__ import annotations

import re
from collections import defaultdict

_FORMULA_TOKEN = re.compile(r"([A-Z][a-z]?)([0-9]*)")


def normalize_formula(value: str | None) -> str:
    """Canonicalize element counts so explicit unit counts compare correctly."""
    text = str(value or "").strip()
    if not text:
        return ""
    counts: dict[str, int] = defaultdict(int)
    position = 0
    for match in _FORMULA_TOKEN.finditer(text):
        if match.start() != position:
            return text
        element, raw_count = match.groups()
        counts[element] += int(raw_count or "1")
        position = match.end()
    if position != len(text) or not counts:
        return text
    order = (["C", "H"] if "C" in counts else [])
    order += sorted(element for element in counts if element not in {"C", "H"})
    return "".join(element + (str(counts[element]) if counts[element] != 1 else "")
                   for element in order)
