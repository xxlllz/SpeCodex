"""Spectrum-subset ablations: which modalities a run uses, and model-facing text
that names only those.

    SPECODEX_MODALITIES=hnmr,cnmr,hsqc,ms   (default: all six)

Every system/user message and tool description sent to the model passes
through ``render`` (llm.OpenAIChat.complete), and so do the rendered skill
cards. ``render`` always resolves the conditional markers below; when some
modalities are switched off it also removes every mention of them:

  [[if ms]]...[[else]]...[[end]]   kept when MS is active ("hmbc|cosy" = any,
                                   "!ms" = not, "restricted" = a subset run,
                                   "skills" = skill cards/scripts are loaded,
                                   "verifier" / "unittest" = those components on)
  @@N_SPECTRA@@ / @@SPECTRA_LIST@@ number and names of the active spectra

Removal: a list of spectrum names ("HSQC/HMBC/COSY", "1H, 13C, HSQC and MS")
keeps only the active names; any other sentence, clause, table row or
heading that still names a removed spectrum is dropped. In script source only
comments and docstring lines are touched; code lines stay as they are.
"""

from __future__ import annotations

import os
import re

ALL = ("hnmr", "cnmr", "hsqc", "hmbc", "cosy", "ms")
LABEL = {"hnmr": "1H NMR", "cnmr": "13C NMR", "hsqc": "HSQC", "hmbc": "HMBC",
         "cosy": "COSY", "ms": "MS/MS"}
_ALIAS = {"1h": "hnmr", "h_nmr": "hnmr", "13c": "cnmr", "c_nmr": "cnmr", "msms": "ms"}

# Words that name (or only make sense with) one modality.
TOKENS = {
    "ms": r"MS/MS|\bMS\b|\bms_summary|\bms_pieces|\bmsms\b|m/z|\[M\+H\]|\bprecursor|"
          r"neutral[ -]loss|isotope envelope|mass spec|base peak|fragment ion|\bMS\.csv",
    "hmbc": r"HMBC|\bhmbc|long-range H-C|2-3 bond",
    "cosy": r"COSY|\bcosy|spin[ _]systems?|H-H edge",
    "hsqc": r"HSQC|\bhsqc|one[-_]bond|direct H-C",
    "hnmr": r"(?<![\w/])1H\b|\bhnmr|\bh_nmr|proton NMR|H budget|multiplicit|\bcoupling|J_Hz|"
            r"\bHz\b|integral|integration|singlet|doublet|triplet|aromatic_h|exchangeable_h",
    "cnmr": r"(?<![\w/])13C\b|\bcnmr|\bc_nmr|carbon (?:lines?|shifts?|counts?|class)|"
            r"carbonyl_candidate|C-F merged|cf_multiplet",
}
# Only when no NMR spectrum is left (an MS-only run): generic NMR words.
NMR_TOKENS = (r"\bNMR\b|chemical shift|\bshifts?\b|axis_coverage_ppm|centre_ppm|range_ppm|"
              r"shifts_ppm|carbonyl region|aromatic region")
_NAME = r"(?:MS/MS|MS|1H(?: NMR)?|13C(?: NMR)?|HSQC|HMBC|COSY|IR)"
_SEP = r"(?:\s*,\s*(?:and\s+)?|\s+and\s+|\s*/\s*|\s+/\s+)"
_LIST = re.compile(rf"(?<![\w/]){_NAME}(?:{_SEP}{_NAME})+(?![\w/])")
_NAME_KIND = {"MS/MS": "ms", "MS": "ms", "1H": "hnmr", "1H NMR": "hnmr", "13C": "cnmr",
              "13C NMR": "cnmr", "HSQC": "hsqc", "HMBC": "hmbc", "COSY": "cosy", "IR": "ir"}
# Bodies never contain another "[[if": nested blocks resolve innermost first.
_COND = re.compile(r"\[\[if ([!a-z|]+)\]\]((?:(?!\[\[if ).)*?)"
                   r"(?:\[\[else\]\]((?:(?!\[\[if ).)*?))?\[\[end\]\]", re.S)


def active() -> tuple[str, ...]:
    raw = os.environ.get("SPECODEX_MODALITIES", "").strip()
    if not raw:
        return ALL
    kinds = {_ALIAS.get(k.strip().lower(), k.strip().lower()) for k in raw.split(",") if k.strip()}
    return tuple(k for k in ALL if k in kinds)


def removed() -> tuple[str, ...]:
    act = active()
    return tuple(k for k in ALL if k not in act)


def restricted() -> bool:
    return bool(removed())


def skills_enabled() -> bool:
    """False for the no-skill ablation (SPECODEX_NO_SKILLS=1): no skill cards,
    skill scripts, cross-check or verifier."""
    return os.environ.get("SPECODEX_NO_SKILLS", "").strip().lower() not in {
        "1", "true", "on", "yes"}


def _off(name: str) -> bool:
    return os.environ.get(name, "").strip().lower() in {"1", "true", "on", "yes"}


def verifier_enabled() -> bool:
    """False with SPECODEX_NO_VERIFIER=1 (ablation) or without skills."""
    return skills_enabled() and not _off("SPECODEX_NO_VERIFIER")


def unit_test_enabled() -> bool:
    """False with SPECODEX_NO_UNIT_TEST=1 (ablation): no candidate test gate."""
    return not _off("SPECODEX_NO_UNIT_TEST")


def _cond_true(expr: str) -> bool:
    act = set(active())
    flags = {"restricted": restricted, "skills": skills_enabled,
             "verifier": verifier_enabled, "unittest": unit_test_enabled}
    neg = expr.startswith("!")
    hit = any(flags[k]() if k in flags else k in act for k in expr.lstrip("!").split("|"))
    return not hit if neg else hit


def _conditionals(text: str) -> str:
    def sub(m):
        return m.group(2) if _cond_true(m.group(1)) else (m.group(3) or "")
    while True:
        new = _COND.sub(sub, text)
        if new == text:
            break
        text = new
    act = active()
    if len(act) == 1:                       # "a set of 1 spectra" -> "a single spectrum"
        text = re.sub(r"(?:\ba set of )?@@N_SPECTRA@@ (?:of its )?spectra\b",
                      lambda m: "only one of its spectra" if "of its" in m.group(0)
                      else "a single spectrum", text)
    return (text.replace("@@N_SPECTRA@@", str(len(act)))
            .replace("@@SPECTRA_LIST@@", ", ".join(LABEL[k] for k in act)))


def _removed_re():
    gone = removed()
    pats = [TOKENS[k] for k in gone if k in TOKENS]
    if "hnmr" in gone and "cnmr" in gone and "hsqc" in gone:
        pats.append(NMR_TOKENS)
    return re.compile("|".join(f"(?:{p})" for p in pats)) if pats else None


def _collapse_lists(text: str, gone: set[str]) -> str:
    def sub(m):
        s = m.group(0)
        items = re.split(_SEP, s)
        seps = re.findall(_SEP, s)
        keep = [i for i in items if _NAME_KIND.get(i.strip(), "") not in gone]
        if len(keep) == len(items) or not keep:
            return s
        if len(keep) == 1:
            return keep[0]
        if all("/" in x for x in seps):
            return "/".join(keep)
        tail = " and " if any("and" in x for x in seps) else ", "
        return ", ".join(keep[:-1]) + tail + keep[-1]
    return _LIST.sub(sub, text)


_BLOCK_START = re.compile(r"^\s*(?:[-*]\s|\d+\.\s|\||#)")
_SENT = re.compile(r"(?<=[.;:])\s+(?=[A-Z0-9*`(\[\"'])")


def _scrub_block(lines: list[str], bad) -> list[str]:
    text = "\n".join(lines)
    if not bad.search(text):
        return lines
    first = lines[0]
    if re.match(r"^\s*(\||#)", first):          # table row / heading
        return []
    m = re.match(r"^(\s*(?:[-*]\s+|\d+\.\s+)?)", first)
    prefix = m.group(1) if m else ""
    indent = " " * len(prefix)
    body = " ".join(l.strip() for l in [first[len(prefix):]] + lines[1:])
    kept = [s for s in _SENT.split(body) if not bad.search(s)]
    if not kept or all(re.fullmatch(r"\*\*[^*]+\*\*\.?", s.strip()) for s in kept):
        return []
    out, cur = [], prefix
    for word in " ".join(kept).split():
        if len(cur) + len(word) + 1 > 78 and cur.strip():
            out.append(cur.rstrip())
            cur = indent
        cur += word + " "
    out.append(cur.rstrip())
    return out


def _scrub_prose(text: str, bad) -> str:
    out, block = [], []

    def flush():
        out.extend(_scrub_block(block, bad))
        block.clear()
    for line in text.split("\n"):
        if not line.strip():
            flush()
            out.append(line)
        elif re.match(r"^\s*#", line):          # a heading is a block of its own
            flush()
            block.append(line)
            flush()
        elif _BLOCK_START.match(line) and block:
            flush()
            block.append(line)
        else:
            block.append(line)
    flush()
    return re.sub(r"\n{3,}", "\n\n", "\n".join(out))


def _scrub_code(code: str, bad) -> str:
    out, in_doc = [], False
    for line in code.split("\n"):
        s = line.strip()
        toggles = s.count('"""') + s.count("'''")
        is_doc = in_doc or s.startswith(('"""', "'''"))
        if toggles % 2 == 1:
            in_doc = not in_doc
        if (is_doc or s.startswith("#")) and bad.search(line) and toggles == 0:
            continue
        out.append(line)
    return "\n".join(out)


def render(text: str) -> str:
    """Model-facing text for the active modalities (identity for a full run
    apart from resolving [[...]] markers)."""
    if not text or not isinstance(text, str):
        return text
    if "[[" in text or "@@" in text:
        text = _conditionals(text)
    bad = _removed_re()
    if bad is None:
        return text
    text = _collapse_lists(text, set(removed()))
    if not bad.search(text):
        return text
    parts = re.split(r"(```[a-z]*\n.*?\n```)", text, flags=re.S)
    return "".join(_scrub_code(p, bad) if p.startswith("```") else _scrub_prose(p, bad)
                   for p in parts)


def render_code(code: str) -> str:
    bad = _removed_re()
    return _scrub_code(code, bad) if bad is not None else code


def residual(text: str) -> list[str]:
    """Removed-modality mentions still present (for tests/audits)."""
    bad = _removed_re()
    return [m.group(0) for m in bad.finditer(text or "")] if bad else []
