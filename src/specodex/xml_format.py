"""Fixed XML output formats for every model-authored handoff.

Each agent ends with one XML element instead of a JSON object: analyzer
reports (<report>), verifier verdicts (<verdict>) and the main agent summary
(<summary>).  Tags are fixed, so a malformed answer is easy to detect and a
truncated one still yields every complete section.  Row tables are plain
"|"-separated lines with a declared column list, which models write far more
reliably than nested JSON arrays of objects.

The parsers return the same dict shapes the JSON formats used, so all
downstream code (lint, reports.json, binding, selection) is unchanged.
"""

from __future__ import annotations

import re
from typing import Any, Optional

REPORT_FORMAT = """<report>
<summary>one English sentence</summary>
<confidence>0.0-1.0</confidence>
<facts>
  <value name="molecular_formula">C12H21NO3</value>
  <list name="carbon_shifts">210.65 | 171.52 | 82.46</list>
  <table name="one_bond_hc_correlations" columns="h_ppm|c_ppm|intensity|assignment">
  1.405 | 27.46 | 0.12 | CH3
  3.589 | 58.28 | 0.03 | CH
  </table>
</facts>
<observations columns="id|value|unit|assignment">
hsqc:c27.46 | H 1.405 / C 27.46 | ppm | tert-butyl CH3
</observations>
<functional_groups><item>tert-butyl</item></functional_groups>
<fragments><item>...</item></fragments>
<uncertainties><item>...</item></uncertainties>
<constraints columns="label|smarts|mode|confidence|hard|supported_by">
tert-butyl | C(C)(C)C | advisory | 0.5 | false | hsqc:c27.46
</constraints>
</report>"""


SUMMARY_FORMAT = """<summary>
<conclusion>one paragraph</conclusion>
<smiles>SMILES of molecule_spec.json</smiles>
<confidence>0.0-1.0</confidence>
<functional_groups><item>...</item></functional_groups>
<fragments><item>...</item></fragments>
<conflicts><item>row ids still unexplained</item></conflicts>
</summary>"""

_ATTR = re.compile(r'([A-Za-z_][\w.-]*)\s*=\s*"([^"]*)"')


def _unescape(text: str) -> str:
    return (text.replace("&lt;", "<").replace("&gt;", ">")
            .replace("&quot;", '"').replace("&amp;", "&"))


def _block(text: str, tag: str) -> Optional[tuple[dict[str, str], str]]:
    """Attributes and inner text of the LAST complete <tag>...</tag>."""
    found = list(re.finditer(rf"<{tag}(\s[^>]*)?>(.*?)</{tag}>", text, flags=re.S))
    if not found:
        return None
    m = found[-1]
    return dict(_ATTR.findall(m.group(1) or "")), m.group(2)


def _all(text: str, tag: str) -> list[tuple[dict[str, str], str]]:
    out = [(dict(_ATTR.findall(m.group(1) or "")), m.group(2))
           for m in re.finditer(rf"<{tag}(\s[^>]*?)?>(.*?)</{tag}>", text, flags=re.S)]
    out += [(dict(_ATTR.findall(m.group(1) or "")), "")
            for m in re.finditer(rf"<{tag}(\s[^>]*?)\s*/>", text)]
    return out


def _scalar(value: str) -> Any:
    v = _unescape(value.strip())
    low = v.lower()
    if low in {"true", "false"}:
        return low == "true"
    if low in {"null", "none", ""}:
        return None
    try:
        number = float(v)
    except ValueError:
        return v
    return int(number) if re.fullmatch(r"[+-]?\d+", v) else number


def _items(body: str) -> list[Any]:
    items = [_scalar(v) for _a, v in _all(body, "item")]
    if items:
        return items
    return [_scalar(v) for v in body.split("|") if v.strip()] if "|" in body else (
        [_scalar(body)] if body.strip() else [])


def _table(attrs: dict[str, str], body: str) -> list[dict[str, Any]]:
    cols = [c.strip() for c in attrs.get("columns", "").split("|") if c.strip()]
    rows = []
    for line in body.strip().splitlines():
        if not line.strip() or line.strip().startswith("#"):
            continue
        cells = [c.strip() for c in line.split("|")]
        if not cols:
            rows.append({"value": " | ".join(cells)})
            continue
        if len(cells) > len(cols):            # a stray "|" inside the last cell
            cells = cells[:len(cols) - 1] + [" | ".join(cells[len(cols) - 1:])]
        rows.append({c: _scalar(v) for c, v in zip(cols, cells) if v != ""})
    return rows


def parse_report(text: str) -> Optional[dict[str, Any]]:
    """<report> -> the analyzer report dict, or None without a <report>."""
    found = _block(text or "", "report")
    if found is None:
        return None
    _attrs, body = found
    out: dict[str, Any] = {}
    for key in ("summary",):
        b = _block(body, key)
        out[key] = _unescape(b[1].strip()) if b else ""
    b = _block(body, "confidence")
    out["confidence"] = _scalar(b[1]) if b else 0.0
    facts: dict[str, Any] = {}
    fb = _block(body, "facts")
    if fb:
        fbody = fb[1]
        for attrs, v in _all(fbody, "value"):
            if attrs.get("name"):
                facts[attrs["name"]] = _scalar(v)
        for attrs, v in _all(fbody, "list"):
            if attrs.get("name"):
                facts[attrs["name"]] = _items(v)
        for attrs, v in _all(fbody, "table"):
            if attrs.get("name"):
                facts[attrs["name"]] = _table(attrs, v)
    out["facts"] = facts
    ob = _block(body, "observations")
    out["observations"] = [{k: str(v) for k, v in row.items()}
                           for row in (_table(ob[0], ob[1]) if ob else [])]
    for key in ("functional_groups", "fragments", "uncertainties", "skills_used"):
        b = _block(body, key)
        out[key] = [str(v) for v in _items(b[1])] if b else []
    cb = _block(body, "constraints")
    out["candidate_constraints"] = _table(cb[0], cb[1]) if cb else []
    return out


def parse_verdict(text: str) -> Optional[dict[str, Any]]:
    """<verdict> -> the verifier result dict, or None without a <verdict>."""
    found = _block(text or "", "verdict")
    if found is None:
        return None
    attrs, body = found

    def conflicts(tag):
        return [{"check": a.get("check", ""), "row": _unescape(a.get("row", "")),
                 "reason": _unescape(v.strip())} for a, v in _all(body, tag)]
    try:
        score = float(attrs.get("score", 0.0))
    except ValueError:
        score = 0.0
    fix = _block(body, "fix_hint")
    return {"id": attrs.get("id", ""), "verdict": attrs.get("result", "").lower(),
            "score": score, "hard_conflicts": conflicts("hard_conflict"),
            "soft_conflicts": conflicts("soft_conflict"),
            "supported": [_unescape(v.strip()) for _a, v in _all(body, "supported")],
            "assignments": {a.get("atom", ""): _unescape(v.strip())
                            for a, v in _all(body, "assignment")},
            "fix_hint": _unescape(fix[1].strip()) if fix else ""}


def parse_summary(text: str) -> Optional[dict[str, Any]]:
    """The main agent <summary> -> summary dict (needs <conclusion> or <confidence>)."""
    found = _block(text or "", "summary")
    if found is None:
        return None
    _attrs, body = found
    con, conf = _block(body, "conclusion"), _block(body, "confidence")
    if con is None and conf is None:
        return None
    out: dict[str, Any] = {"conclusion": _unescape(con[1].strip()) if con else "",
                           "confidence": _scalar(conf[1]) if conf else 0.0}
    smi = _block(body, "smiles")
    if smi and smi[1].strip():
        out["predicted_smiles"] = smi[1].strip()
    for key in ("functional_groups", "fragments", "conflicts"):
        b = _block(body, key)
        out[key] = [str(v) for v in _items(b[1])] if b else []
    return out
