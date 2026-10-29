"""Deterministic checks of one candidate against the cross-check and binding.

    python3 skill/scripts/verify_candidate.py [candidate.json]

Reads candidate.json, cross_check.json (when present) and binding.json and
prints one table: every check, the candidate's number, the measured number
and PASS / FAIL / CHECK / n.a. Only formula and total_H are FAIL (hard):
the class counts below are CHECK (soft) because on the development set the
correct structure misses at least one of them in 49 cases (21%): 13C lines
or HSQC carbons that are really one carbon, a CH2 read as two H sites, an
NH under a CH cluster. Uses candidate_facts.py (same folder) for the graph.

  formula        candidate formula == cross_check formula
  total_H        candidate H == formula H (1H integral fitted to it)
  exchangeable_H H on N/O/S == exchangeable 1H clusters (only a lower bound:
                 an NH/OH can sit outside the HSQC window or be broad)
  carbon_classes symmetry classes vs merged 13C lines (lines are a lower
                 bound: FAIL only when the candidate has FEWER classes)
  hsqc_carbons   H-bearing carbon classes vs HSQC carbons (HSQC is a lower
                 bound: FAIL only when the candidate has fewer)
  CH3/CH2/CH     candidate CH3 / sp3 CH2 / sp3 CH classes vs HSQC classes that
                 the cross check resolved (FAIL when the candidate has fewer)
  carbon_regions carbon classes expected below / above 100 ppm (sp3 C, alkyne C
                 vs sp2 C, nitrile C, CF2/CF3) vs merged 13C lines in each
                 region, and classes vs lines overall: on the development set
                 the correct structure matches both regions exactly in 68%
                 and is off by >= 2 in one region in 9% (CHECK, scored)
  ms_pieces      strong MS fragment ions / neutral losses (cross_check
                 ms_pieces) the candidate cannot cut off as one piece through
                 one acyclic single bond (dev: correct vs wrong structures
                 35:5, vs positional isomers 267:13; CHECK, scored)
  aromatic_coupling  1H aromatic multiplets (number of ortho J >= 6.5 Hz
                 splittings: s / d / t / dd ...) vs the ortho C-H neighbours each
                 aromatic C-H of the candidate has: decides substituent positions
                 (H-F 3J/4J allowed; dev: correct structure best among its regioisomers in 89%)
  fragment:*     cross_check.json `fragments`, blocks proved by several spectra
                 (dev precision listed): missing "fixed" = FAIL, "likely" = CHECK
  outside_1h     1H clusters outside the HSQC 1H window (NH/OH or C-H: the
                 candidate needs an H that can sit there; CHECK only)
  hmbc / cosy    rows binding.json could not explain; strong ones listed as
                 CHECK, not FAIL: binding assigns shifts by best fit and can
                 put a crowded aromatic shift on the wrong carbon; every
                 such row is then resolved below (resolve_rows)

Row resolution (resolve_rows): for each HMBC/COSY row binding.json could not
explain, every candidate atom that may carry the H (a carbon whose coarse
13C window, bind._window +- SLACK ppm, fits an HSQC carbon with an H within
0.06 ppm, with the same CH/CH2/CH3 class; an N/O/S-H when no HSQC carbon
owns the H) and every carbon that may be the 13C target (window fits) are
paired. HMBC needs a 2-3 bond H-C path, COSY bonded carbons (3J) or one
carbon with two H sites (2J). PAIR = some other shift assignment explains
the row (dismiss it); NO PAIR = no assignment of this candidate can.
"""
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bind import _window  # noqa: E402
from candidate_facts import load  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdMolDescriptors  # noqa: E402


def read(name):
    try:
        return json.load(open(name))
    except (OSError, ValueError):
        return {}


def checks(mol, cc, bind):
    """(rows, summary): rows are (check, candidate, measured, PASS/FAIL/CHECK/n.a., note)."""
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    classes = {}
    for a in mol.GetAtoms():
        if a.GetSymbol() == "C":
            classes.setdefault(ranks[a.GetIdx()], a)
    n_h = {k: a.GetTotalNumHs() for k, a in classes.items()}
    sp3 = {k: str(a.GetHybridization()) == "SP3" for k, a in classes.items()}
    total_h = sum(a.GetTotalNumHs() for a in mol.GetAtoms())
    exch = sum(a.GetTotalNumHs() for a in mol.GetAtoms() if a.GetSymbol() in ("N", "O", "S"))
    formula = rdMolDescriptors.CalcMolFormula(mol)
    rows = []

    def check(name, cand, meas, ok, note="", soft=False):
        bad = "CHECK" if soft else "FAIL"
        rows.append((name, cand, meas, "n.a." if meas is None else ("PASS" if ok else bad), note))

    f = cc.get("formula")
    check("formula", formula, f, f is None or f == formula)
    fh = (cc.get("h_budget") or {}).get("formula_h")
    check("total_H", total_h, fh, fh is None or fh == total_h)
    ex = cc.get("exchangeable_h")
    n_ex = None if ex is None else sum(int(e.get("nH") or 1) for e in ex)
    check("exchangeable_H", exch, n_ex, n_ex is None or exch >= n_ex,
          "measured is a lower bound", soft=True)
    cnt = cc.get("carbon_count") or {}
    merged = None if cnt.get("unreliable") else (cnt.get("merged") or bind.get("reported_13c_lines"))
    check("carbon_classes", len(classes), merged, merged is None or len(classes) >= merged,
          "13C lines are a lower bound (overlap)", soft=True)
    cls = cc.get("carbon_classes") or {}
    hsqc_n = sum(len(cls.get(k, [])) for k in ("CH3", "CH2", "CH", "unresolved")) if cls else None
    prot = sum(1 for k in classes if n_h[k] > 0)
    check("hsqc_carbons", prot, hsqc_n, hsqc_n is None or prot >= hsqc_n,
          "HSQC carbons are a lower bound (overlap)", soft=True)
    if cls:
        n3 = sum(1 for k in classes if n_h[k] == 3)
        n2 = sum(1 for k in classes if n_h[k] == 2 and sp3[k])
        check("CH3_classes", n3, len(cls.get("CH3", [])), n3 >= len(cls.get("CH3", [])), soft=True)
        check("CH2_classes", n2, len(cls.get("CH2", [])), n2 >= len(cls.get("CH2", [])), soft=True)
        n1 = sum(1 for k in classes if n_h[k] == 1 and sp3[k])
        m1 = sum(1 for e in cls.get("CH", []) if e.get("c_ppm", 999) < 95)
        check("CH_sp3_classes", n1, m1, n1 >= m1, soft=True)
    mp = ms_piece_fraction(mol, cc)
    if mp is not None:
        check("ms_pieces", f"{mp[0]:.2f} explained", "MS ions",
              mp[0] >= 0.999, "strong MS ions/losses not cleavable as one piece: " + ", ".join(
                  f"{p['heavy']} ({p['from']}, {p['intensity']:.2f})" for p in mp[1][:6]), soft=True)
    om = ortho_misses(mol, cc)
    if om is not None:
        check("aromatic_coupling", om, 0, om == 0,
              "aromatic H whose 1H multiplet (ortho J >= 6.5 Hz count) the candidate cannot "
              "carry: substituent positions", soft=True)
    off = region_offsets(mol, cc)
    if off is not None:
        check("carbon_regions", f"{off[0]:+d} <100 / {off[1]:+d} >=100", "13C lines",
              off[0] == 0 and off[1] == 0, f"total classes - lines {off[2]:+d}", soft=True)
    molh = Chem.AddHs(mol)
    for frag in cc.get("fragments") or []:
        patt = Chem.MolFromSmarts(str(frag.get("smarts") or ""))
        if patt is None:
            continue
        has = molh.HasSubstructMatch(patt)
        check(f"fragment:{frag['name']}", "present" if has else "missing", frag.get("strength"),
              has, f"{frag.get('evidence')} (dev {frag.get('dev_precision')})",
              soft=frag.get("strength") != "fixed")
    out1h = cc.get("outside_hsqc_coverage_1h") or []
    if out1h:
        check("outside_1h", "-", len(out1h), False, "1H outside the HSQC window (NH/OH or C-H): "
              + ", ".join(f"{h:.2f}" for h in out1h), soft=True)
    if bind.get("available"):
        hm, co, hs = bind["hmbc"], bind["cosy"], bind["hsqc"]
        strong = [r for r in hm["unexplained"] if r.get("intensity", 0) >= 0.8]
        if hm["reported"]:      # a spectrum-subset run may have no such rows
            check("hmbc_rows", f"{hm['explained']}/{hm['reported']} explained", len(strong),
                  not strong, "strong unexplained: " + ", ".join(
                      f"H {r['h_ppm']:.2f}->C {r['c_ppm']:.1f}" for r in strong[:8]), soft=True)
        if co["reported"]:
            check("cosy_rows", f"{co['reported'] - len(co['unexplained'])}/{co['reported']} explained",
                  len(co["unexplained"]), not co["unexplained"], ", ".join(
                      f"{r['h1_ppm']:.2f}-{r['h2_ppm']:.2f}" for r in co["unexplained"][:8]), soft=True)
        check("hsqc_bound", f"{hs['reported'] - len(hs['unbound'])}/{hs['reported']}",
              len(hs["unbound"]), not hs["unbound"], ", ".join(
                  f"H {r['h_ppm']:.2f}/C {r['c_ppm']:.1f}" for r in hs["unbound"][:8]), soft=True)
    summary = f"# candidate {formula}; {len(classes)} carbon classes, {prot} H-bearing"
    return rows, summary


SLACK = 10.0     # ppm outside the coarse 13C window still allowed for a carbon
J1_HALF, J1_TOL = 0.145, 0.025   # 1J(CH) satellites: 145 Hz / 2 at 500 MHz
WEAK_ROW = 0.4   # an HMBC row this weak may be a conjugated 4J path
REFUTE_ROWS = 2  # NO PAIR rows with intensity >= 0.5 needed to refute; on the
#                  dev traces one such row also hit 9/136 correct structures,
#                  two hit 0/136 (and 21/512 wrong ones)


def high_field_class(atom):
    """True when the carbon's 13C line is expected at >= 100 ppm."""
    hyb = str(atom.GetHybridization())
    nb = [n.GetSymbol() for n in atom.GetNeighbors()]
    if hyb == "SP3":
        return nb.count("F") >= 2 or sum(1 for x in nb if x in ("O", "N")) >= 3
    if hyb == "SP":
        return any(b.GetBondType() == Chem.BondType.TRIPLE and b.GetOtherAtom(atom).GetSymbol() == "N"
                   for b in atom.GetBonds())
    return True


_MULT_ORTHO = {"d": [1], "t": [2], "q": [3], "dd": [1, 1], "dt": [1, 2], "td": [2, 1],
               "ddd": [1, 1, 1]}


def ortho_pattern(mol):
    """Counter: aromatic 6-ring C-H -> number of ortho C-H neighbours; 'w' = 5-ring C-H."""
    six = [set(r) for r in mol.GetRingInfo().AtomRings() if len(r) == 6]
    out = {}
    for a in mol.GetAtoms():
        if not (a.GetIsAromatic() and a.GetSymbol() == "C" and a.GetTotalNumHs() == 1):
            continue
        rings = [r for r in six if a.GetIdx() in r
                 and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
        k = "w" if not rings else sum(
            1 for n in a.GetNeighbors() if n.GetIdx() in rings[0] and n.GetIsAromatic()
            and n.GetSymbol() == "C" and n.GetTotalNumHs() == 1)
        out[k] = out.get(k, 0) + 1
    return out


def measured_ortho(cc):
    """1H clusters 6.3-9.0 ppm with a first-order multiplet: nH per ortho count
    (a J >= 6.5 Hz splitting = one ortho H; s = none)."""
    out = {}
    for cl in cc.get("hnmr_clusters") or []:
        if not 6.3 <= cl["centre_ppm"] <= 9.0:
            continue
        mult = str(cl.get("multiplicity") or "")
        js = [float(x) for x in re.findall(r"\d+\.?\d*", str(cl.get("J_Hz") or ""))]
        if mult == "s":
            k = 0
        elif mult in _MULT_ORTHO and js:
            k = sum(m for m, j in zip(_MULT_ORTHO[mult], js) if j >= 6.5)
        else:
            continue
        if k <= 2:
            out[k] = out.get(k, 0) + int(cl["nH"])
    return out


def ortho_slots(mol):
    """Per aromatic C-H: the set of large-J (>= 6.5 Hz) counts its 1H multiplet
    may show (ortho C-H neighbours, plus 0..n for F 3-4 bonds away: aromatic
    3J/4J H-F are 5-11 Hz); None = 5-ring C-H (any pattern)."""
    six = [set(r) for r in mol.GetRingInfo().AtomRings() if len(r) == 6]
    dm = Chem.GetDistanceMatrix(mol)
    fl = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "F"]
    out = []
    for a in mol.GetAtoms():
        if not (a.GetIsAromatic() and a.GetSymbol() == "C" and a.GetTotalNumHs() == 1):
            continue
        rings = [r for r in six if a.GetIdx() in r
                 and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
        if not rings:
            out.append(None)
            continue
        k = sum(1 for n in a.GetNeighbors() if n.GetIdx() in rings[0] and n.GetIsAromatic()
                and n.GetSymbol() == "C" and n.GetTotalNumHs() == 1)
        nf = sum(1 for f in fl if dm[a.GetIdx()][f] in (2, 3))
        out.append(set(range(k, k + nf + 1)))
    return out


def ortho_misses(mol, cc):
    """Aromatic H whose measured large-J count no candidate C-H can carry
    (bipartite matching of measured H to candidate aromatic C-H).

    On the development set the correct structure has 0 misses in 133/179 and is
    the best (or tied) among its single-move regioisomers in 157/176."""
    meas = measured_ortho(cc)
    if not meas:
        return None
    slots = ortho_slots(mol)
    want = [k for k, n in meas.items() for _ in range(n)]
    match = [None] * len(slots)

    def augment(i, seen):
        for j, s in enumerate(slots):
            if j in seen or (s is not None and want[i] not in s):
                continue
            seen.add(j)
            if match[j] is None or augment(match[j], seen):
                match[j] = i
                return True
        return False
    return len(want) - sum(1 for i in range(len(want)) if augment(i, set()))


def _heavy_key(counts):
    return "".join(f"{k}{counts[k]}" for k in sorted(counts))


def ms_piece_fraction(mol, cc):
    """(explained intensity fraction, unexplained pieces) of cross_check
    ms_pieces: a piece is explained when cutting ONE acyclic single bond of
    the candidate leaves a connected part with exactly that heavy-atom
    composition. None without ms_pieces."""
    pieces = cc.get("ms_pieces") or []
    if not pieces:
        return None
    parts = set()
    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        frag = Chem.FragmentOnBonds(mol, [b.GetIdx()], addDummies=False)
        for idx in Chem.GetMolFrags(frag):
            c = {}
            for i in idx:
                s = mol.GetAtomWithIdx(i).GetSymbol()
                if s != "H":
                    c[s] = c.get(s, 0) + 1
            parts.add(_heavy_key(c))
    total = sum(p["intensity"] for p in pieces)
    missed = [p for p in pieces if p["heavy"] not in parts]
    got = total - sum(p["intensity"] for p in missed)
    return (got / total if total else 1.0), missed


def region_offsets(mol, cc):
    """(classes<100 - lines<100, classes>=100 - lines>=100, classes - lines) or None."""
    cnt = cc.get("carbon_count") or {}
    lines = cnt.get("merged_shifts")
    if not lines or cnt.get("unreliable"):
        return None
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    seen = {}
    for a in mol.GetAtoms():
        if a.GetSymbol() == "C":
            seen.setdefault(ranks[a.GetIdx()], high_field_class(a))
    lo = sum(1 for v in seen.values() if not v) - sum(1 for x in lines if x < 100)
    hi = sum(1 for v in seen.values() if v) - sum(1 for x in lines if x >= 100)
    return lo, hi, len(seen) - len(lines)


def _hsqc_carbons(cc, reports):
    """[(c_ppm, [h_ppm], nH or None)] from the cross check (else the HSQC report)."""
    out = []
    n_of = {"CH3": 3, "CH2": 2, "CH": 1}
    for label, items in (cc.get("carbon_classes") or {}).items():
        for e in items:
            out.append((e["c_ppm"], list(e.get("h_ppm") or []), n_of.get(label)))
    if out:
        return out
    for r in reports or []:
        if str(r.get("modality") or r.get("kind") or "").lower() == "hsqc":
            for row in (r.get("facts") or {}).get("one_bond_hc_correlations") or []:
                try:
                    out.append((float(row["c_ppm"]), [float(row["h_ppm"])], None))
                except (KeyError, TypeError, ValueError):
                    pass
    return out


def resolve_rows(mol, ids, cc, bind, reports, h_tol=0.06):
    """[(kind, row text, intensity, 'PAIR a->b (n bonds)' | 'NO PAIR')]."""
    if not bind.get("available"):
        return []
    dist = Chem.GetDistanceMatrix(mol)
    carbons = [a for a in mol.GetAtoms() if a.GetSymbol() == "C"]
    win = {a.GetIdx(): _window(a) for a in carbons}

    def fits(i, c):
        lo, hi = win[i]
        return lo - SLACK <= c <= hi + SLACK

    hsqc = _hsqc_carbons(cc, reports)

    def h_atoms(h):
        """Atoms that may carry a proton at h."""
        owners = [(c, n) for c, hs, n in hsqc if any(abs(h - x) <= h_tol for x in hs)]
        if not owners:   # no carbon owns it: NH / OH / SH
            return {a.GetIdx() for a in mol.GetAtoms()
                    if a.GetSymbol() in ("N", "O", "S") and a.GetTotalNumHs()}
        return {a.GetIdx() for a in carbons for c, n in owners if a.GetTotalNumHs()
                and (n is None or a.GetTotalNumHs() == n) and fits(a.GetIdx(), c)}

    def c_atoms(c):
        return {a.GetIdx() for a in carbons if fits(a.GetIdx(), c)}

    def name(i):
        return ids.get(i, str(i))

    out = []
    hsqc_pairs = [(c, h) for c, hs, _n in hsqc for h in hs]
    sp2 = {a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()
           or str(a.GetHybridization()) == "SP2"}
    for r in bind["hmbc"]["unexplained"]:
        hs, cs = h_atoms(r["h_ppm"]), c_atoms(r["c_ppm"])
        if any(abs(r["c_ppm"] - c) <= 1.0 and abs(abs(r["h_ppm"] - h) - J1_HALF) <= J1_TOL
               for c, h in hsqc_pairs):
            res = "ARTEFACT 1J(CH) breakthrough (HSQC H +-0.145 ppm at its own carbon)"
            out.append(("hmbc", f"H {r['h_ppm']:.2f} -> C {r['c_ppm']:.1f}", r.get("intensity", 0), res))
            continue
        pair = next(((x, y) for x in sorted(hs) for y in sorted(cs)
                     if x != y and int(dist[x][y]) in (1, 2)), None)
        weak4 = None if pair or r.get("intensity", 0) >= WEAK_ROW else next(
            ((x, y) for x in sorted(hs) for y in sorted(cs)
             if int(dist[x][y]) == 3 and (x in sp2 or y in sp2)), None)
        res = (f"PAIR {name(pair[0])}-H -> {name(pair[1])} ({int(dist[pair[0]][pair[1]]) + 1} bonds)"
               if pair else f"PAIR {name(weak4[0])}-H -> {name(weak4[1])} (weak conjugated 4J)"
               if weak4 else "NO PAIR")
        out.append(("hmbc", f"H {r['h_ppm']:.2f} -> C {r['c_ppm']:.1f}", r.get("intensity", 0), res))
    for r in bind["cosy"]["unexplained"]:
        a, b = h_atoms(r["h1_ppm"]), h_atoms(r["h2_ppm"])
        pair = next(((x, y) for x in sorted(a) for y in sorted(b)
                     if int(dist[x][y]) == 1
                     or (x == y and mol.GetAtomWithIdx(x).GetTotalNumHs() >= 2)), None)
        res = f"PAIR {name(pair[0])}-H / {name(pair[1])}-H" if pair else "NO PAIR"
        out.append(("cosy", f"H {r['h1_ppm']:.2f} - H {r['h2_ppm']:.2f}", r.get("intensity", 0), res))
    return out


def main(path="candidate.json"):
    mol, ids, _index = load(path)
    cc, bind, reports = read("cross_check.json"), read("binding.json"), read("reports.json")
    rows, summary = checks(mol, cc, bind)
    print(summary)
    print(f"{'check':15s} {'candidate':>22s} {'measured':>10s}  result  note")
    for name, cand, meas, res, note in rows:
        print(f"{name:15s} {str(cand):>22s} {str(meas):>10s}  {res:6s}  {note}")
    fails = [r[0] for r in rows if r[3] == "FAIL"]
    print("# FAIL (formula / total H / fixed fragment; hard):", ", ".join(fails) if fails else "none")
    soft = [r[0] for r in rows if r[3] == "CHECK"]
    print("# CHECK (soft: class counts and 2D rows; on the development set the correct"
          " structure misses one class count in 21% of cases):", ", ".join(soft) if soft else "none")
    resolved = resolve_rows(mol, ids, cc, bind, reports)
    if resolved:
        print("# row resolution: PAIR = another shift assignment explains it (dismiss);"
              " NO PAIR = no assignment of this candidate explains it")
        for kind, row, inten, res in resolved:
            print(f"{kind:5s} {row:24s} I={inten:<5.2f} {res}")
        nopair = [r for r in resolved if r[3] == "NO PAIR"]
        strong = [r for r in nopair if r[2] >= 0.5]
        print(f"# NO PAIR rows: {len(nopair)} (intensity >= 0.5: {len(strong)}; refute needs "
              f">= {REFUTE_ROWS} of those)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "candidate.json"))
