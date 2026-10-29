"""Bind reported HSQC/HMBC/COSY rows to one candidate structure.

    python3 skill/scripts/bind.py "<SMILES>" [reports.json]   -> JSON

Identical to the controller's binding (src/specodex/binding.py): the
controller writes its output for each candidate as binding.json.
Deterministic binding of reported 2D rows to a candidate graph.

The controller computes this for each candidate before its verifier runs,
from the rows the analyzers extracted (no raw-spectrum processing
here): carbon shift windows, HSQC-row grouping and C-F line merging,
and a best-fit shift assignment driven only by the reported rows, with
HMBC = 2-3 bond H-C and COSY = protons on adjacent carbons (plus weak 4J).
"""

from __future__ import annotations

from typing import Any, Optional

H_TOL, C_TOL = 0.06, 1.0
C13_MHZ = 125.0


def _facts(reports: list[dict[str, Any]], kind: str) -> dict[str, Any]:
    for report in reports:
        if isinstance(report, dict) and str(report.get("kind", "")).lower() == kind:
            facts = report.get("facts")
            if isinstance(facts, dict):
                return facts
    return {}


def _num(value: Any) -> Optional[float]:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _rows(items: Any, keys: tuple[str, ...]) -> list[tuple]:
    out = []
    for item in items if isinstance(items, list) else []:
        if not isinstance(item, dict):
            continue
        values = tuple(_num(item.get(k)) for k in keys)
        if all(v is not None for v in values):
            out.append(values + (_num(item.get("intensity")) or 1.0,))
    return out


def _hsqc_h_count(items: Any) -> dict[tuple[float, float], int]:
    """H count per HSQC row when the worker labelled it (CH3/CH2/CH or nH)."""
    out = {}
    for item in items if isinstance(items, list) else []:
        if not isinstance(item, dict):
            continue
        h, c = _num(item.get("h_ppm")), _num(item.get("c_ppm"))
        if h is None or c is None:
            continue
        n = _num(item.get("nH"))
        label = str(item.get("assignment") or item.get("multiplicity") or "").upper()
        if n is None:
            for tag, value in (("CH3", 3), ("CH2", 2), ("CH", 1)):
                if tag in label:
                    n = value
                    break
        if n is not None:
            out[(h, c)] = int(round(n))
    return out


def _window(atom) -> tuple[float, float]:
    """Broad 13C window for a carbon (binding's own table, deliberately coarse)."""
    zs = [n.GetAtomicNum() for n in atom.GetNeighbors()]
    hetero = sum(1 for z in zs if z not in (1, 6))
    sp = str(atom.GetHybridization())
    if any(b.GetBondTypeAsDouble() == 2.0 and b.GetOtherAtom(atom).GetAtomicNum() == 8
           for b in atom.GetBonds()):
        return 150.0, 215.0
    if sp == "SP":
        return 60.0, 130.0
    if atom.GetIsAromatic() or sp == "SP2":
        return (95.0, 175.0) if hetero else (95.0, 160.0)
    if hetero:
        return 20.0, 105.0
    return 0.0, 65.0


def _merge_cf_lines(lines: list[float], has_f: bool) -> list[float]:
    """Collapse 13C line pairs whose spacing matches a C-F coupling."""
    if not has_f:
        return sorted(lines)
    lines = sorted(lines)
    used, out = set(), []
    for i, a in enumerate(lines):
        if i in used:
            continue
        partner = None
        for j in range(i + 1, len(lines)):
            if j in used:
                continue
            hz = (lines[j] - a) * C13_MHZ
            if hz > 300:
                break
            if 225 <= hz <= 300 or 17 <= hz <= 28 or 5 <= hz <= 11:
                partner = j
                break
        if partner is None:
            out.append(a)
        else:
            used.add(partner)
            out.append((a + lines[partner]) / 2)
    return out


def bind_candidate(smiles: str, reports: list[dict[str, Any]]) -> dict[str, Any]:
    """Return which reported rows the candidate explains and which it cannot."""
    import numpy as np
    from rdkit import Chem
    from scipy.optimize import linear_sum_assignment

    hsqc_items = _facts(reports, "hsqc").get("one_bond_hc_correlations")
    hsqc = _rows(hsqc_items, ("h_ppm", "c_ppm"))
    labelled = _hsqc_h_count(hsqc_items)
    hmbc = _rows(_facts(reports, "hmbc").get("hmbc_correlations"), ("h_ppm", "c_ppm"))
    cosy = _rows(_facts(reports, "cosy").get("cosy_correlations"), ("h1_ppm", "h2_ppm"))
    c_lines = [v for v in (_num(x) for x in _facts(reports, "cnmr").get("carbon_shifts") or [])
               if v is not None]
    if not hsqc or not c_lines:
        return {"available": False,
                "reason": "the HSQC or 13C report has no structured rows to bind"}
    raw = Chem.MolFromSmiles(smiles or "")
    if raw is None:
        return {"available": False, "reason": "candidate SMILES is not parseable"}
    mol = Chem.MolFromSmiles(Chem.MolToSmiles(raw))
    dm = Chem.GetDistanceMatrix(mol)
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    classes: dict[int, list[int]] = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 6:
            classes.setdefault(ranks[atom.GetIdx()], []).append(atom.GetIdx())
    keys = list(classes)
    rep = {k: mol.GetAtomWithIdx(v[0]) for k, v in classes.items()}
    n_h = {k: rep[k].GetTotalNumHs() for k in keys}
    window = {k: _window(rep[k]) for k in keys}
    has_f = any(a.GetAtomicNum() == 9 for a in mol.GetAtoms())
    lines = _merge_cf_lines(c_lines, has_f)

    # HSQC rows on one carbon (within 0.4 ppm 13C) = one carbon, several H.
    groups: list[dict] = []
    for h, c, _i in sorted(hsqc, key=lambda r: r[1]):
        if groups and abs(groups[-1]["c"] - c) <= 0.4:
            groups[-1]["h"].append(h)
            if (h, c) in labelled and groups[-1]["n"] is not None:
                groups[-1]["n"] = max(groups[-1]["n"], labelled[(h, c)])
        else:
            groups.append({"c": c, "h": [h], "n": labelled.get((h, c))})
    for g in groups:   # use the higher-resolution 1D line near the HSQC carbon
        near = min(lines, key=lambda v: abs(v - g["c"]))
        if abs(near - g["c"]) <= 1.0:
            g["c"] = near

    def penalty(k: int, c: float) -> float:
        lo, hi = window[k]
        return 0.0 if lo <= c <= hi else min(abs(c - lo), abs(c - hi))

    c_of: dict[int, Optional[float]] = {k: None for k in keys}
    h_of: dict[int, list[float]] = {k: [] for k in keys}
    prot = [k for k in keys if n_h[k] > 0]
    class_mismatch: list[dict] = []
    if prot and groups:
        # a worker-labelled CH3/CH2/CH class must match the carbon's H count
        cost = np.array([[penalty(k, g["c"]) + (20.0 if g["n"] is not None
                                                 and g["n"] != n_h[k] else 0.0)
                          for g in groups] for k in prot])
        for i, j in zip(*linear_sum_assignment(cost)):
            c_of[prot[i]], h_of[prot[i]] = groups[j]["c"], list(groups[j]["h"])
            if groups[j]["n"] is not None and groups[j]["n"] != n_h[prot[i]]:
                class_mismatch.append({"c_ppm": groups[j]["c"], "reported_nH": groups[j]["n"],
                                       "candidate_nH": n_h[prot[i]]})
    # carbon classes vs worker-labelled HSQC classes, counted as a whole
    want = sorted(g["n"] for g in groups if g["n"] is not None)
    have = sorted(n_h[k] for k in prot)
    class_counts = {"reported": {f"CH{n if n > 1 else ''}": want.count(n) for n in set(want)},
                    "candidate": {f"CH{n if n > 1 else ''}": have.count(n) for n in set(have)}}
    taken = [c for c in c_of.values() if c is not None]
    free = [v for v in lines if all(abs(v - t) > 0.3 for t in taken)]
    left = [k for k in keys if c_of[k] is None]
    if left and free:
        cost = np.array([[penalty(k, v) for v in free] for k in left])
        for i, j in zip(*linear_sum_assignment(cost)):
            c_of[left[i]] = free[j]

    near = {(a, b): min(int(dm[x][y]) for x in classes[a] for y in classes[b])
            for a in keys for b in keys}
    self_3j = {k: any(int(dm[x][y]) == 2 for x in classes[k] for y in classes[k] if x != y)
               for k in keys}

    def predict():
        hmbc_p, cosy_p = [], []
        for a in keys:
            for b in keys:
                if a != b and near[a, b] in (1, 2):
                    if c_of[b] is not None:
                        hmbc_p += [(h, c_of[b]) for h in h_of[a]]
                    cosy_p += [(x, y) for x in h_of[a] for y in h_of[b]]
            if self_3j[a] and c_of[a] is not None:
                hmbc_p += [(h, c_of[a]) for h in h_of[a]]
            if len(set(h_of[a])) > 1:
                cosy_p += [(x, y) for x in h_of[a] for y in h_of[a] if x != y]
        return hmbc_p, cosy_p

    def hit(row, predicted, ta, tb):
        return any(abs(row[0] - p[0]) <= ta and abs(row[1] - p[1]) <= tb for p in predicted)

    def score():
        hp, cp = predict()
        got = sum(i for h, c, i in hmbc if hit((h, c), hp, H_TOL, C_TOL))
        got += sum(i for a, b, i in cosy if abs(a - b) > H_TOL
                   and (hit((a, b), cp, H_TOL, H_TOL) or hit((b, a), cp, H_TOL, H_TOL)))
        return got

    # Best fit: swap shifts between same-H-count classes while the fit to the
    # reported rows improves and both shifts stay plausible (<= 15 ppm outside
    # the coarse window).  Every candidate gets the same search.
    best = score()
    improved = True
    while improved:
        improved = False
        for i, a in enumerate(keys):
            for b in keys[i + 1:]:
                if n_h[a] != n_h[b] or c_of[a] == c_of[b]:
                    continue
                if (c_of[b] is not None and penalty(a, c_of[b]) > 15
                        or c_of[a] is not None and penalty(b, c_of[a]) > 15):
                    continue
                c_of[a], c_of[b] = c_of[b], c_of[a]
                h_of[a], h_of[b] = h_of[b], h_of[a]
                trial = score()
                if trial > best + 1e-9:
                    best, improved = trial, True
                else:
                    c_of[a], c_of[b] = c_of[b], c_of[a]
                    h_of[a], h_of[b] = h_of[b], h_of[a]
    predicted_hmbc, predicted_cosy = predict()
    protonated = sorted({h for hs in h_of.values() for h in hs})

    unexplained_hmbc = [{"h_ppm": h, "c_ppm": c, "intensity": i} for h, c, i in hmbc
                        if not hit((h, c), predicted_hmbc, H_TOL, C_TOL)]
    unexplained_cosy = [{"h1_ppm": a, "h2_ppm": b, "intensity": i} for a, b, i in cosy
                        if abs(a - b) > H_TOL
                        and not hit((a, b), predicted_cosy, H_TOL, H_TOL)
                        and not hit((b, a), predicted_cosy, H_TOL, H_TOL)]
    unbound_hsqc = [{"h_ppm": h, "c_ppm": c} for h, c, _i in hsqc
                    if not any(abs(h - p) <= H_TOL for p in protonated)]
    strong = [r for r in unexplained_hmbc if r["intensity"] >= 0.8]
    return {
        "available": True,
        "method": ("reported HSQC/13C shifts assigned to the candidate's carbon symmetry "
                   "classes (best fit to the reported 2D rows within coarse shift "
                   "windows); a row is explained if ANY candidate H/C within "
                   f"{H_TOL} ppm (1H) / {C_TOL} ppm (13C) has a 2-3 bond HMBC or "
                   "adjacent-carbon COSY path. Real HMBC can miss 3J or show 4J peaks, "
                   "so a few unexplained rows are expected even for the right structure"),
        "hmbc": {"reported": len(hmbc), "explained": len(hmbc) - len(unexplained_hmbc),
                 "unexplained": unexplained_hmbc[:20],
                 "unexplained_strong": len(strong)},
        "cosy": {"reported": sum(1 for a, b, _i in cosy if abs(a - b) > H_TOL),
                 "unexplained": unexplained_cosy[:20]},
        "hsqc": {"reported": len(hsqc), "unbound": unbound_hsqc[:20],
                 "class_mismatch": class_mismatch[:20], "class_counts": class_counts},
        "unassigned_carbon_classes": sum(1 for k in keys if c_of[k] is None),
        "carbon_classes": len(keys),
        "reported_13c_lines": len(c_lines),
        "merged_13c_lines": len(lines),
    }


if __name__ == "__main__":
    import json
    import sys
    reports = json.load(open(sys.argv[2] if len(sys.argv) > 2 else "reports.json"))
    print(json.dumps(bind_candidate(sys.argv[1], reports), indent=1))
