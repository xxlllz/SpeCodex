"""Controller-side normalization of worker ``candidate_constraints``.

Workers write free-form constraint modes ("require", "include",
"advisory_present", "exclude_region", ...).  The main agent needs one vocabulary to
tell hard facts from hints, so every mode is mapped to ``present``,
``absent`` or ``advisory``.

Absence claims are only meaningful inside the region the spectrum actually
covers.  The axis ranges are measured from the raw file by the controller,
not taken from the worker, and an ``absent`` claim whose target region lies
outside them is downgraded to ``advisory``.
"""

from __future__ import annotations

import csv
import re
from typing import Any, Optional

_PRESENT = {"present", "presence", "require", "required", "include", "includes",
            "must", "contains", "has"}
_ABSENT = {"absent", "absence", "exclude", "excluded", "exclude_region",
           "forbid", "forbidden", "none", "not_present"}

# Columns holding each axis, per modality.  1D files use ``ppm``.
_AXES = {
    "hnmr": {"h": ["ppm"]},
    "cnmr": {"c": ["ppm"]},
    "hsqc": {"h": ["h_ppm"], "c": ["c_ppm"]},
    "hmbc": {"h": ["h_ppm"], "c": ["c_ppm"]},
    "cosy": {"h": ["h1_ppm", "h2_ppm"]},
}

# Regions a label can refer to: (axis, low, high, label pattern).
_REGIONS = [
    ("c", 155.0, 220.0, r"carbonyl|c\s*=\s*o|ketone|ester|amide|lactam|acid|aldehyde|carboxyl"),
    ("c", 100.0, 160.0, r"aromatic|heteroaromatic|aryl|sp2|olefin|alkene|vinyl"),
    ("c", 60.0, 100.0, r"alkyne|c\s*#\s*c|sp carbon|acetal|anomeric"),
    ("h", 6.0, 9.5, r"aromatic|heteroaromatic|aryl|olefin|alkene|vinyl"),
    ("h", 9.0, 15.0, r"aldehyde|cho\b|cooh|carboxylic|nh\b|amide nh|exchangeable"),
    ("h", 4.0, 6.5, r"alkene|vinyl|olefin|anomeric"),
]


def measured_ranges(path: str, kind: str) -> dict[str, tuple[float, float]]:
    """Min/max of each chemical-shift axis in the raw CSV (empty if unknown)."""
    axes = _AXES.get(kind)
    if not axes or not path:
        return {}
    lows: dict[str, float] = {}
    highs: dict[str, float] = {}
    try:
        with open(path, newline="", encoding="utf-8", errors="replace") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                for axis, columns in axes.items():
                    for column in columns:
                        try:
                            value = float(row.get(column, ""))
                        except (TypeError, ValueError):
                            continue
                        lows[axis] = min(lows.get(axis, value), value)
                        highs[axis] = max(highs.get(axis, value), value)
    except OSError:
        return {}
    return {axis: (round(lows[axis], 2), round(highs[axis], 2)) for axis in lows}


def normalize_mode(mode: Any, label: str = "") -> str:
    text = str(mode or "").strip().lower().replace("-", "_")
    if text in _PRESENT:
        return "present"
    if text in _ABSENT:
        return "absent"
    # "advisory_present", "presence_uncertain", "uncertain", ... are hints.
    return "advisory"


def _uncovered_region(label: str, ranges: dict[str, tuple[float, float]]) -> Optional[str]:
    """Describe the first region the label names that the spectrum does not cover."""
    lower = label.lower()
    for axis, low, high, pattern in _REGIONS:
        if axis not in ranges or not re.search(pattern, lower):
            continue
        seen_low, seen_high = ranges[axis]
        if seen_low > low or seen_high < high:
            nucleus = "13C" if axis == "c" else "1H"
            return (f"{nucleus} {low:g}-{high:g} ppm is not fully covered "
                    f"(this spectrum spans {seen_low:g}-{seen_high:g} ppm)")
    return None


def normalize_constraints(constraints: list[dict[str, Any]],
                          ranges: dict[str, tuple[float, float]]) -> list[dict[str, Any]]:
    """Map modes to present/absent/advisory and downgrade uncovered absences."""
    result = []
    for item in constraints:
        item = dict(item)
        label = str(item.get("label") or "")
        raw = item.get("mode")
        mode = normalize_mode(raw, label)
        if str(raw or "") != mode:
            item["worker_mode"] = raw
        if mode == "absent":
            gap = _uncovered_region(label, ranges)
            if gap:
                mode = "advisory"
                item["coverage_note"] = ("absence not established: " + gap
                                         + "; outside the axis is unknown, not absent")
        item["mode"] = mode
        item["hard"] = False
        result.append(item)
    return result
