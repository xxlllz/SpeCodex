"""Typed feature claims; prose is retained for explanation, never hard gating."""

from __future__ import annotations

import math
from typing import Any

FEATURE_FIELDS = ("present_features", "absent_features", "uncertain_features")


def finite_number(value: Any) -> bool:
    return (isinstance(value, (int, float)) and not isinstance(value, bool)
            and math.isfinite(value))


def feature_errors(facts: dict[str, Any]) -> list[str]:
    errors = []
    polarities: dict[str, str] = {}
    for key in FEATURE_FIELDS:
        if key not in facts:
            continue  # Legacy report: prose may supply advisory hints only.
        values = facts[key]
        if not isinstance(values, list):
            errors.append(f"facts.{key} must be an array")
            continue
        for i, item in enumerate(values):
            where = f"facts.{key}[{i}]"
            if not isinstance(item, dict):
                errors.append(f"{where} must be a feature object")
                continue
            label = item.get("label")
            if not isinstance(label, str) or not label.strip():
                errors.append(f"{where}.label must be nonempty")
            else:
                label = label.strip().lower()
                if label in polarities and polarities[label] != key:
                    errors.append(f"{where}: conflicting polarity for {label}")
                polarities[label] = key
            if item.get("source") not in ("curve", "sidecar", "inferred"):
                errors.append(f"{where}.source must be curve, sidecar or inferred")
            conf = item.get("confidence")
            if not finite_number(conf) or not 0 <= conf <= 1:
                errors.append(f"{where}.confidence must be finite in [0, 1]")
            refs = item.get("supported_by")
            if (not isinstance(refs, list) or not refs
                    or any(not isinstance(r, str) or not r.strip() for r in refs)):
                errors.append(f"{where}.supported_by must cite observation identifiers")
    return errors


def has_typed_features(facts: dict[str, Any]) -> bool:
    # Empty typed fields also intentionally override the legacy prose channel.
    return any(key in facts for key in FEATURE_FIELDS)
