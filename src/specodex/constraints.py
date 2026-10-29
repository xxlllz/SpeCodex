"""Deterministic evidence-constraint checking of candidate SMILES.

The main agent's final answer must survive checks that the MODEL's own
extracted evidence already implies — no more "phenol OH in the answer
while the IR report says no O-H band".  Everything here is RDKit + regex
on the reports/files; no model calls.

Constraint sources:
  - neutral mass:  `# precursor_mz=` header of the MS/MS file (instrument
    metadata) minus the proton;
  - IR absences:   conservative keyword scan of the IR report for
    "no/absent X" statements (O-H, N-H, C=O, triple bonds);
  - IR presences:  "C=O ... present/strong" statements;
  - 1H integral:   explicit "integration ... N H" style statements;
  - 13C count:     explicit "N unique carbons / signals" statements.

Checks are only applied when the constraint was actually found — a
missing statement means "unknown", never a violation.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Optional

from .evidence import feature_errors, finite_number

_PROTON = 1.007276


@dataclass
class EvidenceConstraints:
    neutral_mass: Optional[float] = None
    ms_formula: Optional[str] = None
    ir_forbid_oh: bool = False       # IR: no O-H / N-H bands
    ir_require_xh: bool = False      # IR (declared): resolved O-H/N-H band
    # present.  HARD only together with hnmr_declares_xh (two-source:
    # 19/19 in the gold audit); IR alone is a soft warning (22/23).
    hnmr_declares_xh: bool = False   # 1H report names an N-H/O-H candidate
    coupling_hard: list[str] = field(default_factory=list)   # unit keys
    coupling_soft: list[str] = field(default_factory=list)   # unit keys
    ir_forbid_carbonyl: bool = False # IR (declared): no C=O band
    ir_require_carbonyl: bool = False
    carbonyl_band_present: Optional[bool] = None  # DATA-verified via
    # pick_peaks on the IR file: False => no band 1580-1920 => the molecule
    # really has no carbonyl (hard); True => a band exists, which proves
    # nothing by itself (C=C/aromatics absorb there too) => no constraint.
    ir_forbid_triple: bool = False   # IR: no nitrile/alkyne
    triple_band_present: Optional[bool] = None  # DATA-verified via pick_peaks
    # on the IR file: False => no band 1900-2500.  Candidate-with-triple-bond
    # gets a SOFT warning only — mol_000012's gold terminal alkyne is
    # IR-silent in this dataset, unlike the carbonyl direction.
    hnmr_total_h: Optional[int] = None
    hnmr_aromatic_h: Optional[int] = None  # declared facts.aromatic_h_count
    hnmr_exchangeable_h: bool = False      # 1H report names a separate NH/OH candidate
    hnmr_methyl_site_preference: Optional[str] = None  # N, S, O, or unresolved
    hnmr_methyl_site_confidence: float = 0.0
    # (soft: overlapped aromatic clusters can collapse and miscount by
    # 2-3 H, so only a gross mismatch is flagged)
    cnmr_signals: Optional[int] = None
    cnmr_signals_observed: Optional[int] = None  # DATA-verified via
    # pick_peaks on the 13C file itself.  A candidate is rejected when its
    # unique-carbon count BOTH exceeds the measured signals by >4 AND is
    # >1.5x the signals — it is missing the molecule's symmetry
    # (mol_000013: flavanone 13 env vs 8 real signals = 1.63x; gold
    # dimethylxanthone has 8).  Plain offsets cannot work: mol_000010's
    # gold sits at +5, exactly where flavanone sits; the ratio separates
    # them.  20/20 gold within +5 env and <=1.28x.
    notes: list[str] = field(default_factory=list)
    ms_formula_source: str = ""
    neutral_mass_source: str = ""
    source_conflicts: list[str] = field(default_factory=list)
    cnmr_carbonyl_ambiguous: bool = False  # measured 13C signal in 148-185 ppm
    joint_carbonyl_evidence: bool = False   # IR + 13C + exchangeable-H convergence

    def to_dict(self) -> dict[str, Any]:
        return {k: v for k, v in self.__dict__.items() if v not in (None, False, [])}


def read_precursor_mass(msms_path: str) -> Optional[float]:
    try:
        with open(msms_path, "r", encoding="utf-8", errors="replace") as fh:
            for _ in range(5):
                line = fh.readline()
                if not line:
                    break
                m = re.match(r"#\s*precursor_mz=([0-9.]+)", line)
                if m:
                    return float(m.group(1)) - _PROTON
    except OSError:
        pass
    return None


_ABSENT_PATTERNS = [
    ("oh", re.compile(r"no[ t-]*(O-?H|N-?H|O/?N ?H|hydroxyl|amine)[^0-9]{0,30}(stretch|band|absorption|observed|present|detected)|"
                      r"(O-?H|N-?H)[^0-9]{0,20}(absent|not (observed|present|detected))|"
                      r"no .{0,10}(O-?H|N-?H)", re.I)),
    ("carbonyl", re.compile(r"no (C=O|carbonyl)[^0-9]{0,30}(band|present|stretch|detected)|"
                            r"(C=O|carbonyl)[^0-9]{0,20}absent", re.I)),
    ("triple", re.compile(r"no (nitrile|alkyne|triple)[^0-9]{0,30}(band|present|stretch|detected)|"
                          r"(nitrile|alkyne|triple)[^0-9]{0,20}absent", re.I)),
]

_PRESENT_CARBONYL = re.compile(r"(strong |intense )?(C=O|carbonyl)[^0-9]{0,40}(stretch|band|present|detected|at \d{4})", re.I)

# X-H PRESENCE counterpart to the absence scan: reports that write "resolved
# X-H band at 3169" in functional_groups but forget facts.ir_present used to
# leave ir_require_xh unset, so a no-NH candidate was never even warned
# (mol_000087 v19: "O-H/N-H (ambiguous; resolved 3169.5 cm-1)" sat in groups
# while facts.ir_present=[]; the gold was a secondary amine).
_PRESENT_XH = re.compile(
    r"\bresolved\b[^.]{0,60}?\b(?:O-?H\s*/\s*N-?H|X-?H|O-?H|N-?H)\b|"
    r"\b(?:O-?H\s*/\s*N-?H|X-?H)\b[^.]{0,40}?\b(?:resolved|sharp|distinct)\b",
    re.I)
_XH_NEGATE = re.compile(r"(?:no|not|without|absent|never)\W{0,12}$", re.I)


def _xh_present_declared(text: str) -> bool:
    """True when the text declares a resolved X-H band; negated mentions
    ("no resolved O-H/N-H band") are skipped via the pre-match window."""
    for m in _PRESENT_XH.finditer(text):
        pre = text[max(0, m.start() - 45):m.start()].lower()
        if _XH_NEGATE.search(pre):
            continue
        return True
    return False

_INTEGRAL_TOTAL = re.compile(r"(?:total (?:proton )?(?:integration|integral)[^0-9]{0,10}|"
                             r"integration (?:is|of|≈|~|about)?\s*)(\d{1,2})\s*H\b", re.I)

_CNMR_COUNT = re.compile(r"(\d{1,2})\s*(?:unique |distinct )?(?:carbon environments|13C signals|signals)", re.I)


def parse_ir_report(text: str, cons: EvidenceConstraints) -> None:
    for name, rx in _ABSENT_PATTERNS:
        if rx.search(text):
            if name == "oh":
                cons.ir_forbid_oh = True
            elif name == "carbonyl":
                cons.ir_forbid_carbonyl = True
            else:
                cons.ir_forbid_triple = True
            cons.notes.append(f"IR forbids {name}")
    if _PRESENT_CARBONYL.search(text) and not cons.ir_forbid_carbonyl:
        cons.ir_require_carbonyl = True
        cons.notes.append("IR requires carbonyl")
    if _xh_present_declared(text) and not cons.ir_forbid_oh:
        cons.ir_require_xh = True
        cons.notes.append("IR requires O-H/N-H (text declaration)")


def parse_hnmr_report(text: str, cons: EvidenceConstraints) -> None:
    m = _INTEGRAL_TOTAL.search(text)
    if m:
        cons.hnmr_total_h = int(m.group(1))
        cons.notes.append(f"1H integral total = {cons.hnmr_total_h}H")


def parse_cnmr_report(text: str, cons: EvidenceConstraints) -> None:
    m = _CNMR_COUNT.search(text)
    if m:
        n = int(m.group(1))
        if 2 <= n <= 40:
            cons.cnmr_signals = n
            cons.notes.append(f"13C signals = {n}")


_FORMULA_CTX = re.compile(
    r"(?:molecular\s+)?formula\s*(?:is|of|=|:)?\s*(C\d+H\d+(?:[A-Z][a-z]?\d*)*)\b"
    r"|(?:matching|matches|consistent with)\s+(C\d+H\d{2,}(?:[A-Z][a-z]?\d*)*)\b")


def parse_ms_formula(text: str) -> Optional[str]:
    """The MOLECULAR formula, only when the report states it explicitly
    ("formula C25H28N8O2", "matching C11H9NO3").  Bare formula tokens are
    usually fragment annotations — never treat those as constraints."""
    m = _FORMULA_CTX.search(text)
    if not m:
        return None
    return m.group(1) or m.group(2)


_XH_CLAIM = re.compile(
    r"\b(N-?H|O-?H|hydroxyl|aniline|amide N-H|sulfonamide N-H|phenol|"
    r"alcohol|carboxylic)\b", re.I)

# Connected-unit claims from facts.coupling_blocks (1H).  Keyword -> SMARTS,
# split hard/soft per the rubric agent's gold audit (analysis_rubric.md):
# the five hard units passed gold 22/22 — a declared unit must exist in the
# candidate as ONE piece (mol_000009: a benzylic CH2 written as =CH2 fails
# the isolated-CH2 check — exactly the aryl/benzyl mis-assignment class).
# tert-butyl/isopropyl/n-butyl stay soft (misclaims observed, n<=3).
_COUPLING_HARD = [
    ("ethyl",            r"\bethyl\b",                       "[CH3][CH2]!@[!#1]"),
    ("-CH2-CH2- chain",  r"CH2\s*[-–]?\s*CH2",               "[CH2]~[CH2]"),
    ("gem-dimethyl",     r"gem[- ]?dimethyl|geminal dimethyl", "[CH3][CX4][CH3]"),
    ("isolated CH2",     r"isolated (?:CH2|methylene)",
     # 两侧邻居均无邻位碳氢:无 H 的碳(季碳/芳环 ipso/C=O 碳)或任意杂原子。
     # 杂原子不过滤其 H——苄醇 Ar-CH2-OH 的 CH2 仍是单峰(O-H 不计邻位耦合)。
     "[CH2;X4]([$([!#6;!#1]),$([#6;H0])])([$([!#6;!#1]),$([#6;H0])])"),
    ("terminal alkyne",  r"terminal alkyne",                 "[CX2H1]#[CX2]"),
]
_COUPLING_SOFT = [
    ("tert-butyl",       r"tert-?butyl|\bt-?Bu\b",           "[CH3][CX4]([CH3])[CH3]"),
    ("isopropyl",        r"isopropyl",                       "[CH1]([CH3])([CH3])"),
    ("n-butyl",          r"\bn-?butyl\b",                    "[CH3][CH2][CH2][CH2]"),
]


def _parse_coupling_blocks(cons: EvidenceConstraints,
                           reports: list[dict[str, Any]]) -> None:
    """Extract connected-unit claims from facts.coupling_blocks.  Hedged
    ("X or Y") and negated blocks never commit — same exemptions as the
    group-claim checks."""
    for rep in reports:
        if rep.get("kind") != "hnmr":
            continue
        facts = rep.get("facts")
        facts = facts if isinstance(facts, dict) else {}
        blocks = facts.get("coupling_blocks")
        if isinstance(blocks, str):
            blocks = [blocks]
        if not isinstance(blocks, list):
            continue
        for block in blocks:
            text = str(block)
            if re.search(r"\bor\b", text) or _NEGATION.search(text):
                continue
            for key, rx, _smarts in _COUPLING_HARD:
                if key not in cons.coupling_hard and re.search(rx, text, re.I):
                    cons.coupling_hard.append(key)
            for key, rx, _smarts in _COUPLING_SOFT:
                if key not in cons.coupling_soft and re.search(rx, text, re.I):
                    cons.coupling_soft.append(key)


def build_constraints(msms_path: Optional[str],
                      reports: list[dict[str, Any]],
                      ir_path: Optional[str] = None,
                      cnmr_path: Optional[str] = None) -> EvidenceConstraints:
    """Structured `facts` fields in the report JSON win over free-text
    parsing; the regex scan is only a fallback for reports without facts.
    When ir_path is given, the carbonyl constraint is DATA-VERIFIED with
    pick_peaks on the IR file itself — model declarations of "no carbonyl"
    can hallucinate (mol_000013), but "no band 1580-1920 => no carbonyl"
    held for 20/20 gold molecules in the skill audit.  Same treatment for
    cnmr_path: the 13C signal count is measured on the file, not trusted
    from the report."""
    cons = EvidenceConstraints()
    data_formula = data_mass = None
    if msms_path:
        cons.neutral_mass = read_precursor_mass(msms_path)
        if cons.neutral_mass is not None:
            cons.neutral_mass_source = "precursor_header"
        data_formula, data_mass = cons.ms_formula, cons.neutral_mass
    cnmr_ppms: list[float] = []
    if cnmr_path:
        try:
            from .probes import make_helpers
            import re as _re
            out = make_helpers(cnmr_path)["pick_peaks"](top_k=80, snr=5.0)
            for ln in str(out).splitlines():
                if _re.match(r"^\d", ln):
                    try:
                        cnmr_ppms.append(float(ln.split(",")[0]))
                    except (ValueError, IndexError):
                        pass
        except Exception as exc:  # verification is optional; never break a run
            cons.notes.append(f"13C data verification failed: {exc}")
    if ir_path:
        try:
            from .probes import make_helpers
            import re as _re
            out = make_helpers(ir_path)["pick_peaks"](lo=1580, hi=1920,
                                                      top_k=40, snr=4.0)
            bands = [ln for ln in str(out).splitlines() if _re.match(r"^\d", ln)]
            cons.carbonyl_band_present = bool(bands)
            cons.notes.append(
                f"IR carbonyl band 1580-1920 {'present' if bands else 'ABSENT'} "
                f"(data-verified, {len(bands)} bands)")
            out = make_helpers(ir_path)["pick_peaks"](lo=1900, hi=2500,
                                                      top_k=40, snr=4.0)
            tbands = [ln for ln in str(out).splitlines()
                      if _re.match(r"^\d", ln)]
            cons.triple_band_present = bool(tbands)
            cons.notes.append(
                f"IR triple-region 1900-2500 {'present' if tbands else 'FLAT'} "
                f"(data-verified, {len(tbands)} bands)")
        except Exception as exc:  # verification is optional; never break a run
            cons.notes.append(f"IR data verification failed: {exc}")
    for rep in reports:
        kind = rep.get("kind", "")
        facts = rep.get("facts")
        facts = facts if isinstance(facts, dict) else {}
        if facts:
            _apply_facts(facts, kind, cons)
            # functional_groups entries are CURATED claims (unlike summary
            # prose, which carries regex traps — hence the facts-beat-regex
            # rule above): scan them for absences the model forgot to copy
            # into facts (mol_000020: "no resolved O-H/N-H band" sat in
            # groups while facts.ir_absent listed only nitrile, and the
            # X-H warning never fired for an NH2-bearing candidate).
            groups_text = " ".join(str(x) for x in rep.get("functional_groups", []) or [])
            if kind == "ir" and groups_text:
                parse_ir_report(groups_text, cons)
            continue
        text = " ".join([
            rep.get("summary", ""),
            " ".join(rep.get("functional_groups", [])),
            " ".join(rep.get("evidence", [])),
            " ".join(rep.get("uncertainties", [])),
        ])
        if kind == "ir":
            parse_ir_report(text, cons)
        elif kind == "hnmr":
            parse_hnmr_report(text, cons)
        elif kind == "cnmr":
            parse_cnmr_report(text, cons)
        elif kind == "ms" and cons.ms_formula is None:
            cons.ms_formula = parse_ms_formula(text)
    if data_formula is not None:
        if cons.ms_formula != data_formula:
            cons.source_conflicts.append(
                f"MS report formula {cons.ms_formula} disagrees with data formula {data_formula}")
        cons.ms_formula = data_formula
    if data_mass is not None:
        if cons.neutral_mass != data_mass:
            cons.source_conflicts.append(
                f"MS report mass {cons.neutral_mass} disagrees with data mass {data_mass}")
        cons.neutral_mass = data_mass
    # two-source X-H: the 1H report (groups or summary, regardless of the
    # facts channel) independently naming an N-H/O-H candidate upgrades
    # the IR declaration from soft to hard (19/19 in the gold audit).
    for rep in reports:
        if rep.get("kind") != "hnmr":
            continue
        text = " ".join([str(x) for x in rep.get("functional_groups", []) or []]
                        + [str(rep.get("summary", ""))])
        if _XH_CLAIM.search(text):
            cons.hnmr_declares_xh = True
            cons.notes.append("1H report names an N-H/O-H candidate")
            break
    if cnmr_ppms:
        n = len(cnmr_ppms)
        # C-F coupling splits ONE carbon into several resolved clusters
        # (1J/2J/3J quartets & doublets; the 13C skill card itself says to
        # merge <1 ppm doublets before counting).  mol_000155 v19: 31 raw
        # clusters for a 22-carbon molecule (the CF3 quartets and the
        # CH-CF3 quartet each count 4-5x) made the hard symmetry check
        # unsatisfiable for every gold-like candidate.  Merge close
        # clusters only when the formula actually contains F.
        if cons.ms_formula and "F" in _formula_counts(cons.ms_formula):
            merged = _merge_close_peaks(cnmr_ppms, 1.0)
            if merged < n:
                cons.notes.append(
                    f"13C signals {n} -> {merged} after merging <1.0 ppm "
                    "C-F split clusters (formula contains F)")
                n = merged
        if n > 0:
            cons.cnmr_signals_observed = n
            cons.notes.append(f"13C signals = {n} (data-verified)")
        # A downfield 13C signal in this range is deliberately ambiguous:
        # amide/lactam carbonyls and heteroaryl ipso carbons overlap.  Keep
        # the ambiguity as a positive hand-off to the main agent rather than silently
        # downgrading it to "aromatic".
        if any(148.0 <= x <= 185.0 for x in cnmr_ppms):
            cons.cnmr_carbonyl_ambiguous = True
            cons.notes.append("13C has carbonyl/heteroaryl-ipso candidate (148-185 ppm)")
    _parse_coupling_blocks(cons, reports)
    if cons.coupling_hard:
        cons.notes.append("coupling units (hard): " + ", ".join(cons.coupling_hard))
    if cons.coupling_soft:
        cons.notes.append("coupling units (soft): " + ", ".join(cons.coupling_soft))
    # Structured 13C facts can carry the same ambiguity when a data file is
    # unavailable (e.g. a replayed report).  This is intentionally not a
    # carbonyl assertion; it only records that main agent must adjudicate it.
    if not cons.cnmr_carbonyl_ambiguous:
        for rep in reports:
            if rep.get("kind") != "cnmr":
                continue
            facts = rep.get("facts")
            if not isinstance(facts, dict):
                continue
            vals = facts.get("carbonyl_candidate_ppm")
            if isinstance(vals, list) and any(
                    isinstance(v, (int, float)) and 148.0 <= float(v) <= 185.0
                    for v in vals):
                cons.cnmr_carbonyl_ambiguous = True
                cons.notes.append("13C facts include carbonyl/heteroaryl-ipso candidate")
                break
    # Carbonyl evidence becomes hard only when three independent channels
    # converge: an IR carbonyl-region band, a downfield 13C candidate, and an
    # exchangeable-H/N-O formula context.  Any single channel remains soft.
    if (cons.carbonyl_band_present is True
            and cons.cnmr_carbonyl_ambiguous
            and (cons.hnmr_exchangeable_h or cons.hnmr_declares_xh)
            and cons.ms_formula):
        counts = _formula_counts(cons.ms_formula)
        cons.joint_carbonyl_evidence = bool(counts.get("N") and counts.get("O"))
        if cons.joint_carbonyl_evidence:
            cons.notes.append("joint carbonyl evidence: IR + 13C + X-H + N/O formula")
    _crosscheck_formula_vs_mass(cons)
    return cons


_ATOMIC = {"C": 12.0, "H": 1.00782503223, "N": 14.00307400443,
           "O": 15.99491461957, "S": 31.9720711744, "F": 18.99840316273,
           "Cl": 34.968852682, "Br": 78.9183376}


def _formula_mass(formula: str) -> Optional[float]:
    """Exact mass of a formula string (Hill or not, count-1 optional)."""
    mass = 0.0
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        if el not in _ATOMIC:
            return None
        mass += _ATOMIC[el] * (int(n) if n else 1)
    return mass if mass > 0 else None


def _crosscheck_formula_vs_mass(cons: EvidenceConstraints) -> None:
    """A analyzer-DECLARED formula that contradicts the precursor neutral
    mass must not become a hard verifier constraint — mol_000008 v1: a
    buggy tool run declared C21H19N2O2S (1 H short) and the verifier then
    rejected the correct formula.  Drop the formula when the two disagree;
    the instrument mass is the more trustworthy of the two."""
    if not cons.ms_formula or cons.neutral_mass is None:
        return
    fm = _formula_mass(cons.ms_formula)
    if fm is None:
        return
    if abs(fm - cons.neutral_mass) > 0.05:
        if cons.ms_formula_source == "ms_sidecar":
            # Both values are data-derived, but the sidecar formula is the
            # validated molecular-ion annotation for this export. Preserve it
            # and make the precursor/header disagreement auditable instead of
            # silently dropping the authoritative formula.
            cons.source_conflicts.append(
                f"sidecar formula {cons.ms_formula} mass {fm:.4f} disagrees "
                f"with precursor neutral mass {cons.neutral_mass:.4f}")
            cons.notes.append("sidecar formula retained over conflicting precursor mass")
            return
        cons.notes.append(
            f"declared formula {cons.ms_formula} (mass {fm:.4f}) contradicts "
            f"precursor neutral mass {cons.neutral_mass:.4f} — formula "
            f"constraint DROPPED")
        cons.ms_formula = None
        cons.joint_carbonyl_evidence = False


_FORMULA_TOKEN = re.compile(r"\b(C\d+H\d+(?:[A-Z][a-z]?\d*)*)\b")


def lint_report_facts(kind: str, report: dict[str, Any]) -> list[str]:
    """Submit-time format lint: a conclusion the model states in PROSE
    (summary/functional_groups/evidence) must also appear in the structured
    `facts` fields it was asked to fill — the verifier reads facts first,
    so a prose-only declaration is a format error, not evidence
    (mol_000087 v19: "resolved 3169.5 cm-1 X-H" sat in functional_groups
    while facts.ir_present stayed empty, and a no-NH candidate shipped).
    Returns a list of problems; empty = pass."""
    problems: list[str] = []
    facts = report.get("facts")
    facts = facts if isinstance(facts, dict) else {}
    problems.extend(feature_errors(facts))
    text = " ".join([str(report.get("summary", ""))]
                    + [str(x) for x in report.get("functional_groups", []) or []]
                    + [str(x) for x in report.get("evidence", []) or []])
    if kind == "ir":
        present = {str(x).lower() for x in facts.get("ir_present", []) or []}
        absent = {str(x).lower() for x in facts.get("ir_absent", []) or []}
        if (_xh_present_declared(text)
                and not present & {"oh", "nh", "oh/nh", "o-h", "n-h",
                                   "hydroxyl", "amine"}):
            problems.append(
                "your prose declares a resolved O-H/N-H band but "
                "facts.ir_present does not list it — add \"oh/nh\" to "
                "facts.ir_present (or delete the claim)")
        if (_PRESENT_CARBONYL.search(text)
                and "carbonyl" not in present):
            problems.append(
                "your prose declares a carbonyl band but facts.ir_present "
                "lacks \"carbonyl\" — add it (or delete the claim)")
        for name, rx in _ABSENT_PATTERNS:
            vocab = {"oh": {"oh", "nh", "hydroxyl", "amine"},
                     "carbonyl": {"carbonyl"},
                     "triple": {"nitrile", "alkyne", "triple"}}[name]
            if rx.search(text) and not absent & vocab:
                problems.append(
                    f"your prose declares \"no {name}\" but facts.ir_absent "
                    f"does not list it — add the matching vocabulary "
                    f"({sorted(vocab)}) to facts.ir_absent")
    elif kind == "ms":
        formula_value = str(facts.get("molecular_formula", "")).strip()
        if formula_value and not re.fullmatch(
                r"C[0-9]*H[0-9]*(?:[A-Z][a-z]?[0-9]*)*", formula_value):
            problems.append(
                "facts.molecular_formula must contain only the bare formula "
                "token such as C12H12O4; move ion/ppm/provisional notes to "
                "summary or uncertainties")
        if not formula_value:
            f = parse_ms_formula(text)
            if f:
                problems.append(
                    f"your prose states the molecular formula ({f}) but "
                    "facts.molecular_formula is empty — fill it with the "
                    "bare formula token")
    elif kind == "hnmr":
        if not isinstance(facts.get("hnmr_total_integration"), (int, float)):
            m = _INTEGRAL_TOTAL.search(text)
            if m:
                problems.append(
                    f"your prose states a total integration of {m.group(1)} H "
                    "but facts.hnmr_total_integration is not set — fill it")
    elif kind == "cnmr":
        if not isinstance(facts.get("cnmr_signal_count"), (int, float)):
            m = _CNMR_COUNT.search(text)
            if m:
                problems.append(
                    f"your prose states {m.group(1)} 13C signals but "
                    "facts.cnmr_signal_count is not set — fill it")
    elif kind in {"hsqc", "hmbc", "cosy"}:
        # Relational reports are consumed as graph constraints downstream.
        # If a model makes a prose claim about a correlation table, silently
        # dropping the rows turns a measured positive into unknown evidence.
        # Ask for a structured repair while still permitting an intentionally
        # empty report that made no correlation claim.
        if kind == "hsqc":
            key = "one_bond_hc_correlations"
            marker = re.compile(r"\b(hsqc|direct\s+h.?c|one[- ]bond)\b", re.I)
        elif kind == "hmbc":
            key = "hmbc_correlations"
            marker = re.compile(r"\b(hmbc|cross[- ]?peak|2[- ]?/?3[- ]?bond)\b", re.I)
        else:
            key = "cosy_correlations"
            marker = re.compile(r"\b(cosy|spin\s+system|coupl(?:e|ing)|cross[- ]?peak)\b", re.I)
        if marker.search(text) and not isinstance(facts.get(key), list):
            problems.append(
                f"your {kind.upper()} prose claims correlation evidence but "
                f"facts.{key} is missing — preserve every verified row there")
    return problems


def _apply_facts(facts: dict[str, Any], kind: str, cons: EvidenceConstraints) -> None:
    if kind == "ms":
        f = facts.get("molecular_formula")
        if isinstance(f, str) and f.strip():
            # analyzers sometimes stuff the whole annotation into the field
            # ("C11H15N3O4S (exact 285.0783, ppm_err ...); runner-up ...") —
            # an exact-string constraint on that garbage rejects EVERY
            # candidate forever (mol_000011 v11: 14 rounds burned on a
            # formula string identical to the gold one).  Keep only the
            # formula token.
            m = _FORMULA_TOKEN.search(f.strip())
            if m:
                cons.ms_formula = m.group(1)
                cons.notes.append(f"MS formula = {cons.ms_formula} (declared)")
        m = facts.get("neutral_mass")
        if finite_number(m) and m > 0:
            cons.neutral_mass = float(m)
            cons.notes.append(f"MS neutral mass = {m} (declared)")
    elif kind == "hnmr":
        n = facts.get("hnmr_total_integration")
        if isinstance(n, (int, float)) and 0 < n < 100:
            cons.hnmr_total_h = int(n)
            cons.notes.append(f"1H integral total = {int(n)}H (declared)")
        ar = facts.get("aromatic_h_count")
        if isinstance(ar, (int, float)) and 0 <= ar < 60:
            cons.hnmr_aromatic_h = int(round(ar))
            cons.notes.append(f"1H aromatic H = {cons.hnmr_aromatic_h} (declared)")
        # Keep plausible exchangeable protons separate from the aromatic
        # count.  Only an explicit structured candidate upgrades the
        # cross-spectrum X-H evidence; a generic downfield peak must remain
        # unresolved until main agent adjudicates it.
        xh = facts.get("exchangeable_h_candidates")
        if isinstance(xh, list) and xh:
            valid = [item for item in xh if isinstance(item, dict)
                     and isinstance(item.get("ppm"), (int, float))]
            if valid:
                cons.hnmr_exchangeable_h = True
                cons.hnmr_declares_xh = True
                cons.notes.append(
                    "1H structured exchangeable-H candidates = "
                    + ", ".join(f"{float(item['ppm']):g} ppm" for item in valid[:8]))
        pref = facts.get("methyl_site_preference")
        if isinstance(pref, str):
            p = pref.strip().lower().replace("-", "")
            aliases = {"n": "n", "nitrogen": "n", "nme": "n", "nmethyl": "n", "nch3": "n",
                       "s": "s", "sulfur": "s", "sme": "s", "smethyl": "s", "sch3": "s",
                       "o": "o", "oxygen": "o", "ome": "o", "omethyl": "o", "och3": "o",
                       "unresolved": "unresolved", "unknown": "unresolved"}
            cons.hnmr_methyl_site_preference = aliases.get(p, "unresolved")
            if cons.hnmr_methyl_site_preference != "unresolved":
                cons.notes.append(
                    f"1H methyl site preference = {cons.hnmr_methyl_site_preference}")
        conf = facts.get("methyl_site_confidence")
        if isinstance(conf, (int, float)) and 0 <= float(conf) <= 1:
            cons.hnmr_methyl_site_confidence = float(conf)
    elif kind == "cnmr":
        n = facts.get("cnmr_signal_count")
        if isinstance(n, (int, float)) and 2 <= n <= 40:
            cons.cnmr_signals = int(n)
            cons.notes.append(f"13C signals = {int(n)} (declared)")
        vals = facts.get("carbonyl_candidate_ppm")
        if isinstance(vals, list) and any(
                isinstance(v, (int, float)) and 148.0 <= float(v) <= 185.0
                for v in vals):
            cons.cnmr_carbonyl_ambiguous = True
            cons.notes.append("13C facts include carbonyl/heteroaryl-ipso candidate")
    elif kind == "ir":
        absent = {str(x).lower() for x in facts.get("ir_absent", [])}
        present = {str(x).lower() for x in facts.get("ir_present", [])}
        if absent & {"oh", "nh", "hydroxyl", "amine"}:
            cons.ir_forbid_oh = True
            cons.notes.append("IR forbids oh (declared)")
        if "carbonyl" in absent:
            cons.ir_forbid_carbonyl = True
            cons.notes.append("IR forbids carbonyl (declared)")
        if absent & {"nitrile", "alkyne", "triple"}:
            cons.ir_forbid_triple = True
            cons.notes.append("IR forbids triple (declared)")
        if "carbonyl" in present and not cons.ir_forbid_carbonyl:
            cons.ir_require_carbonyl = True
            cons.notes.append("IR requires carbonyl (declared)")
        if present & {"oh", "nh", "oh/nh", "o-h", "n-h", "hydroxyl", "amine"}:
            cons.ir_require_xh = True
            cons.notes.append("IR requires O-H/N-H (declared)")


def _merge_close_peaks(ppms: list[float], tol: float = 1.0) -> int:
    """Count peak clusters when adjacent lines closer than `tol` ppm are
    chained into one signal (C-F split multiplets resolved as separate
    pick_peaks clusters)."""
    groups = 0
    last: Optional[float] = None
    for x in sorted(ppms):
        if last is None or x - last >= tol:
            groups += 1
        last = x
    return groups


def _formula_counts(formula: str) -> dict[str, int]:
    return {el: int(n) if n else 1
            for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula or "")}


def _formula_delta(target: str, actual: str) -> str:
    """'missing C4 H5 N5 O; extra H2' — the atom-budget gap between the
    MS formula and the candidate, so a revision knows WHAT to add/remove
    instead of flailing (mol_000004/000019 v7: eleven/ten conclude
    attempts, all short of the formula, zero recovered)."""
    t, a = _formula_counts(target), _formula_counts(actual)
    missing = {el: t[el] - a.get(el, 0) for el in t if t[el] > a.get(el, 0)}
    extra = {el: a[el] - t.get(el, 0) for el in a if a[el] > t.get(el, 0)}
    parts = []
    if missing:
        parts.append("MISSING " + " ".join(f"{el}{n if n > 1 else ''}"
                                           for el, n in sorted(missing.items())))
    if extra:
        parts.append("EXTRA " + " ".join(f"{el}{n if n > 1 else ''}"
                                         for el, n in sorted(extra.items())))
    return "; ".join(parts)


# ---------------------------------------------------------------------------
# conclusion-text vs SMILES self-consistency
#
# The conclusion and the SMILES are written in the same model pass, so they
# can disagree — mol_000013 v2: the conclusion itself reported "a methyl at
# 18.8 ppm" and "8 13C signals", then submitted a flavanone SMILES with NO
# methyl and 15 unique carbons (gold was symmetric dimethylxanthone).  The
# deterministic guard: any group/scaffold the model NAMES in its own
# conclusion / functional_groups / fragments must be countable in the
# SMILES; a claim in a negated sentence ("no independent methoxy") is
# skipped.  Violations force a revision — the model can either fix the
# SMILES or retract the claim.
# ---------------------------------------------------------------------------

# (label, claim regex (case-insensitive), SMARTS that must match)
TEXT_GROUPS: list[tuple[str, str, str]] = [
    # "methyl ester/ether" claims are really ester/methoxy claims (both
    # classic C=O confusions, untrusted) — matching them as bare 'methyl'
    # hard-rejected a methyl-FREE gold (mol_000105: cnmr+ms hallucinated
    # "methyl ester/ether" over a sulfone amide with zero methyls).
    ("methyl",          r"\bmethyl(?!ene)(?!\s+(?:ester|ether)\b)", "[CH3]"),
    ("gem-dimethyl",    r"gem-dimethyl|geminal dimethyl",      "[CH3][CX4][CH3]"),
    ("methoxy",         r"\bmethox|\bOMe\b|\bOCH3\b",          "[CH3][OX2][#6]"),
    ("ethoxy",          r"\bethox|\bOEt\b|\bOCH2CH3\b|\bethyl ester", "[CH3][CH2][OX2]"),
    ("tert-butyl",      r"tert-butyl|tertbutyl|\bt-?butyl|\btBu\b", "[CH3][CX4]([CH3])[CH3]"),
    ("Boc",             r"\bBoc\b|tert-butoxycarbonyl",        "[OX2][CX4]([CH3])([CH3])[CH3]"),
    ("phenyl",          r"\bphenyl",                           "c1ccccc1"),
    ("monosubstituted phenyl", r"monosubstituted (phenyl|benzene)|monosub phenyl", "[cH]1[cH][cH][cH][cH]c1"),
    ("cyclopropyl",     r"cycloprop",                          "[CX4]1[CX4][CX4]1"),
    ("morpholine",      r"morpholine",                         "[NX3]1[CX4][CX4][OX2][CX4][CX4]1"),
    ("piperazine",      r"piperazine",                         "[NX3]1[CX4][CX4][NX3][CX4][CX4]1"),
    ("piperidine",      r"piperidine",                         "[NX3]1[CX4][CX4][CX4][CX4][CX4]1"),
    ("nitro",           r"\bnitro\b",                          "[NX3+](=[OX1])[OX1-]"),
    ("terminal alkyne", r"terminal alkyne",                    "[CX2H1]#[CX2]"),
    ("alkyne",          r"\balkyne",                           "[CX2]#[CX2]"),
    ("nitrile",         r"\bnitrile|\bcyano",                  "[CX2]#[NX1]"),
    ("aldehyde",        r"\baldehyd",                          "[CX3H1]=[OX1]"),
    ("carboxylic acid", r"carboxylic acid",                    "[CX3](=[OX1])[OX2H1]"),
    ("phenol",          r"\bphenol",                           "[OX2H1][c]"),
    ("ester",           r"\bester\b|\blactone\b",              "[#6][CX3](=[OX1])[OX2][#6]"),
    ("amide",           r"\bamide\b|\blactam\b",               "[NX3][CX3]=[OX1]"),
    ("ketone",          r"\bketone\b",                         "[#6][CX3](=[OX1])[#6]"),
    ("xanthone",        r"xanthone",                           "O=c1c2ccccc2oc2ccccc12"),
    ("flavanone",       r"flavanone",                          "O=C1CC(c2ccccc2)Oc2ccccc21"),
    ("phthalimide",     r"(?<!naph)\bphthalimide",             "O=C1NC(=O)c2ccccc12"),
    ("indole",          r"\bindole\b",                         "c1ccc2[nH]ccc2c1"),
    ("benzothiophene",  r"benzothiophene",                     "c1ccc2sccc2c1"),
    ("naphthalene",     r"naphthalen",                         "c1ccc2ccccc2c1"),
    ("quinoline",       r"quinoline",                          "c1ccc2ncccc2c1"),
    ("coumarin",        r"coumarin",                           "O=c1ccc2ccccc2o1"),
]

_NEGATION = re.compile(
    r"\b(no|not|without|absent|absence|rul\w* out|exclud\w*|reject\w*|"
    r"never|lack\w*|instead|rather than|neither|incompatible|impossible|"
    r"re-?interpret\w*|hallucinat\w*|misassign\w*|misread\w*|wrong|"
    r"incorrect|refut\w*|cannot|can't)\b", re.I)


# Labels whose committed claims were confirmed by the gold structure in
# >=80% of occurrences across the 35-trace audit (v1-v4): when two
# DIFFERENT spectra independently commit to one of these, the claim was
# right every single time in the audit — safe as a HARD constraint.
TRUSTED_LABELS = frozenset({
    "methyl", "phenyl", "ethoxy", "tert-butyl", "gem-dimethyl",
    "cyclopropyl", "benzothiophene", "alkyne",
})

# Labels with <50% gold hit-rate in the audit (ester 27%, aldehyde 11%,
# methoxy 30%, amide 44%, ketone 40% — the classic C=O confusions) are
# never promoted to hard constraints, however many spectra repeat them.


def check_report_groups_consistency(reports: list[dict[str, Any]],
                                    smiles: str) -> dict[str, list[str]]:
    """Analyzer group claims vs the final SMILES.

    The MS molecular formula is already a hard constraint of its own
    (right 97% of the time in this pipeline); this guard extends the same
    discipline to group-level claims — mol_000008 (13C: two carbonyls ->
    main agent built a sulfonamide with zero) and mol_000013 (13C: a methyl
    -> main agent submitted a methyl-free flavanone) passed every older check
    while flatly contradicting their own analyzers.

    Calibration from the 35-trace gold audit decides the severity:
      HARD   — a TRUSTED_LABELS group independently committed by >=2
               different spectrum kinds (0 false rejects on gold);
      SOFT   — any other committed claim contradicted by the SMILES
               (single-spectrum claims are right only ~half the time,
               so the model may refute them — but must do so explicitly
               in "conflicts", never silently).
    Hedged entries ("X or Y", "X/Y") and negated ones never fire."""
    out: dict[str, list[str]] = {"violations": [], "warnings": []}
    if not smiles or not smiles.strip():
        return out
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return out
    # Typed feature claims supersede legacy prose. They are advisory until
    # independently calibrated; malformed claims are reported as data-quality
    # warnings and never become hidden hard constraints.
    from .evidence import feature_errors, has_typed_features
    patterns = {label: Chem.MolFromSmarts(smarts) for label, _, smarts in TEXT_GROUPS}
    for rep in reports:
        facts = rep.get("facts")
        if not isinstance(facts, dict) or not has_typed_features(facts):
            continue
        errors = feature_errors(facts)
        if errors:
            out["warnings"].append(f"invalid typed evidence: {'; '.join(errors)}")
            continue
        for key, expect_present in (("present_features", True), ("absent_features", False)):
            for item in facts.get(key, []):
                label = item["label"].strip().lower()
                pattern = patterns.get(label)
                if pattern is None:
                    out["warnings"].append(f"unsupported typed feature {label!r}")
                    continue
                if mol.HasSubstructMatch(pattern) == expect_present:
                    continue
                out["warnings"].append(
                    f"advisory: typed {key} claim {label!r} conflicts with candidate "
                    f"(source={item['source']}, confidence={item['confidence']})")
    # label -> (spectrum kinds committing, example entry)
    committed: dict[str, tuple[set[str], str]] = {}
    # Claims from low-confidence reports are demoted to advisory hints:
    # mol_000094's 0.3-confidence 13C report committed four wrong groups and
    # each became a binding warning the main agent then had to "refute" —
    # a confident-sounding error is worse than no claim.  Threshold matches
    # the mid-confidence band the main agent card uses for adjudication.
    LOW_CONF = 0.5
    hints: list[str] = []
    for rep in reports:
        kind = str(rep.get("kind", "?"))
        # Missing confidence (legacy traces/tests) keeps the historical
        # full-weight behavior; only an explicit low value demotes.
        conf_val = rep.get("confidence")
        try:
            rep_conf = float(conf_val) if conf_val is not None else 1.0
        except (TypeError, ValueError):
            rep_conf = 1.0
        low = rep_conf < LOW_CONF
        for entry in rep.get("functional_groups", []) or []:
            sent = str(entry)
            if re.search(r"\b(absent|absence|no|not present|not detected)\b", sent, re.I):
                continue
            for label, claim_re, _smarts in TEXT_GROUPS:
                rx = re.compile(claim_re, re.I)
                m = rx.search(sent)
                if not m:
                    continue
                if sent[m.end():m.end() + 1] == "/" or sent[m.start() - 1:m.start()] == "/":
                    continue
                if re.search(r"\bor\b", sent):
                    continue
                ctx = sent[max(0, m.start() - 80):m.start()]
                if (_NEGATION.search(ctx)
                        or _NEGATION.search(sent[m.end():m.end() + 80])):
                    continue
                if low:
                    hints.append(f"[{kind} conf={rep_conf:.2f}] '{label}'")
                    continue
                kinds, ex = committed.get(label, (set(), sent))
                kinds.add(kind)
                committed[label] = (kinds, ex)
    for label, (kinds, example) in sorted(committed.items()):
        smarts = next(s for l, _, s in TEXT_GROUPS if l == label)
        pat = Chem.MolFromSmarts(smarts)
        if pat is None or mol.HasSubstructMatch(pat):
            continue
        msg = (f"evidence-binding: analyzer report(s) [{', '.join(sorted(kinds))}] "
               f"commit to '{label}' (\"{example.strip()[:100]}\") but the "
               f"SMILES contains no {label} substructure")
        if label in TRUSTED_LABELS and len(kinds) >= 2:
            out["violations"].append(
                msg + " — cross-spectrum trusted claim: fix the SMILES")
        else:
            out["warnings"].append(
                msg + " — adopt it, or refute it explicitly in 'conflicts' "
                "with your counter-evidence (silently dropping an analyzer "
                "claim is a protocol violation)")
    if hints:
        # Advisory only: these never enter the mandatory-address round (the
        # message deliberately avoids the "evidence-binding"/"refute" markers
        # that trigger it) — a low-confidence report's claim is a hint to
        # double-check, not a claim to defend.
        shown = "; ".join(hints[:6])
        out["warnings"].append(
            f"low-confidence group hint(s) not present in the SMILES: {shown}"
            + (f" (+{len(hints) - 6} more)" if len(hints) > 6 else "")
            + " (advisory: source report confidence < 0.5 — verify if cheap,"
              " ignore otherwise)")
    return out
