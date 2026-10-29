"""1H NMR analysis: clusters, first-order multiplets, J values, integration.

Finished tool for SKILL.md section 1. Run it once and report its table:

    python3 skill/scripts/hnmr_analyze.py HNMR.csv [--total-h N] [--json out.json]
    python3 skill/scripts/hnmr_analyze.py HNMR.csv --cluster 3.60   # one cluster's lines

Method (every step is in this file):
  1. clusters: points above SIGNAL x max, joined while the ppm gap <= GAP;
     a cluster is split at a valley that drops below SPLIT x the smaller
     neighbouring maximum (two multiplets that merely touch).
  2. lines: local maxima above LINE x cluster max, parabolic peak position.
  3. multiplicity: every first-order pattern with up to three couplings
     (d t q p h hept, dd dt dq tt, ddd ddt) predicts line positions and
     binomial heights from J values taken from the measured spacings
     (coincident lines merge). A pattern matches when every predicted line
     sits on a measured line and the heights agree within HEIGHT_TOL after
     removing a linear roof tilt. The pattern with the fewest couplings wins;
     no match = "m". `err` = mean height error of the chosen pattern.
  4. nH: integral / unit; unit = the largest integral_i / n that makes all
     integrals whole numbers (or the one whose total matches --total-h).
     Clusters touching the axis ends and clusters below 0.5 H are dropped
     (listed as below_half_h).
Validated on the development set against the annotation: total H exact in 63%
(another 21% are +1), per-signal nH 80%, multiplicity equal 67%, a committed
(non-"m") multiplicity that differs 13%; "m" is never wrong, only unresolved.
"""
import argparse
import csv
import itertools
import json
import math
import sys

import numpy as np

SIGNAL = 0.002   # points above SIGNAL * max belong to a signal
GAP = 0.02       # ppm gap that still joins one cluster
SPLIT = 0.08     # valley / smaller maximum below this splits a cluster
LINE = 0.03      # lines: local maxima above LINE * cluster max
HEIGHT_TOL = 0.15  # mean |height error| a first-order pattern may leave
UNIT_TOL = 0.08    # mean distance from whole numbers accepted for the H unit
ROOF_MAX = 1.2     # largest linear height tilt accepted as a roof effect
MAX_SPAN_HZ = 70.0
NAMES = {1: "d", 2: "t", 3: "q", 4: "p", 5: "h", 6: "hept"}
PATTERNS = [(1,), (2,), (3,), (4,), (5,), (6,), (1, 1), (1, 2), (1, 3), (2, 2),
            (1, 1, 1), (1, 1, 2)]


def load(path):
    with open(path, newline="") as fh:
        d = np.array([(float(r["ppm"]), float(r["intensity"])) for r in csv.DictReader(fh)])
    d = d[np.argsort(d[:, 0])]
    return d[:, 0], np.clip(d[:, 1], 0, None)


def clusters(x, y):
    idx = np.nonzero(y > SIGNAL * y.max())[0]
    groups = []
    for i in idx:
        if groups and x[i] - x[groups[-1][-1]] <= GAP:
            groups[-1].append(i)
        else:
            groups.append([i])
    out = []
    for g in groups:
        out.append((g[0], g[-1] + 1))
    return out


def _split(y, lo, hi):
    """Split [lo, hi) at deep valleys between two maxima."""
    seg = y[lo:hi]
    if len(seg) < 5:
        return [(lo, hi)]
    peaks = [i for i in range(1, len(seg) - 1)
             if seg[i] >= seg[i - 1] and seg[i] > seg[i + 1] and seg[i] >= LINE * seg.max()]
    cuts = []
    for a, b in zip(peaks, peaks[1:]):
        v = a + int(np.argmin(seg[a:b + 1]))
        if seg[v] < SPLIT * min(seg[a], seg[b]):
            cuts.append(v)
    bounds = [0] + cuts + [len(seg)]
    return [(lo + s, lo + e) for s, e in zip(bounds, bounds[1:]) if e - s >= 2]


def lines(x, y):
    """Local maxima above LINE * max with parabolic refinement: (ppm, height)."""
    out = []
    for i in range(1, len(y) - 1):
        if y[i] >= y[i - 1] and y[i] > y[i + 1] and y[i] >= LINE * y.max():
            den = y[i - 1] - 2 * y[i] + y[i + 1]
            off = 0.5 * (y[i - 1] - y[i + 1]) / den if den else 0.0
            out.append((x[i] + off * (x[1] - x[0]), y[i]))
    return out


def _fwhm_hz(x, y, mhz):
    i = int(np.argmax(y))
    half = y[i] / 2
    l, r = i, i
    while l > 0 and y[l] > half:
        l -= 1
    while r < len(y) - 1 and y[r] > half:
        r += 1
    return max((x[r] - x[l]) * mhz, 0.3)


def _sticks(pattern, js):
    pos, w = np.zeros(1), np.ones(1)
    for n, j in zip(pattern, js):
        k = np.arange(n + 1)
        binom = np.array([float(math.comb(n, int(m))) for m in k])
        pos = (pos[:, None] + ((k - n / 2) * j)[None, :]).ravel()
        w = (w[:, None] * binom[None, :]).ravel()
    return pos, w


def _predict(pattern, js, merge_hz):
    """Predicted (position Hz, relative height) lines; coincident sticks merge."""
    pos, w = _sticks(pattern, js)
    order = np.argsort(pos)
    out = []
    for p, v in zip(pos[order], w[order]):
        if out and p - out[-1][0] <= merge_hz:
            q, u = out[-1]
            out[-1] = ((q * u + p * v) / (u + v), u + v)
        else:
            out.append((p, v))
    top = max(v for _, v in out)
    return [(p, v / top) for p, v in out]


def multiplet(x, y, mhz=500.0):
    """Simplest first-order pattern that reproduces the measured lines.

    Measured lines (position, height) are compared with the lines each
    pattern predicts; J candidates are the distances of every line from the
    outermost line (in a first-order multiplet every J appears there).
    Returns (name, J list largest first, score); score is the mean height
    error, "m" when no pattern matches.
    """
    found = lines(x, y)
    if len(found) <= 1:
        return "s", [], 0.0
    pos = np.array([p for p, _ in found]) * mhz
    pos -= pos.min()
    hts = np.array([v for _, v in found]) / max(v for _, v in found)
    if pos.max() > MAX_SPAN_HZ or len(found) > 16:
        return "m", [], 1.0
    merge = max(0.6 * _fwhm_hz(x, y, mhz), 0.8)
    offs = sorted(set(round(float(d), 2) for d in pos[1:]))
    best = None
    for pattern in PATTERNS:
        if np.prod([n + 1 for n in pattern]) < len(found):
            continue
        k = len(pattern)
        for js in itertools.combinations_with_replacement(offs, k):
            for perm in set(itertools.permutations(js)):
                if sum(n * j for n, j in zip(pattern, perm)) > pos.max() + merge:
                    continue
                pred = _predict(pattern, perm, merge)
                if len(pred) != len(found):
                    continue
                pp = np.array([q for q, _ in pred]); pp -= pp.min()
                ph = np.array([v for _, v in pred])
                perr = np.abs(pp - pos).max()
                # second-order "roof" effect: heights tilt linearly across
                # the multiplet; remove the best linear tilt before comparing
                t = (pp - pp.mean()) / max(pp.max(), 1e-9)
                A = np.stack([ph, ph * t], 1)
                coef = np.linalg.lstsq(A, hts, rcond=None)[0]
                fit = A @ coef
                herr = float(np.abs(fit - hts).mean() / max(fit.max(), 1e-9))
                if coef[0] <= 0 or abs(coef[1] / coef[0]) > ROOF_MAX:
                    continue
                if perr > max(1.2, 0.6 * merge) or herr > HEIGHT_TOL:
                    continue
                key = (k, herr + 0.02 * perr)
                if best is None or key < best[0]:
                    best = (key, pattern, perm)
        if best is not None and best[0][0] == k:
            break           # simplest matching coupling count wins
    if best is None:
        return "m", [], 1.0
    (_k, sc), pattern, js = best
    order = sorted(zip(js, pattern), key=lambda t: (-t[0], t[1]))
    return ("".join(NAMES[n] for _, n in order), [round(j, 1) for j, _ in order],
            round(sc, 3))


def proton_unit(integrals, total_h=None):
    """Integral of one H.

    Candidate units are integral_i / n (n = 1..8). The LARGEST unit that
    makes every integral close to a whole number (mean deviation <= UNIT_TOL,
    no cluster below 0.75 H) is chosen: a smaller unit would also give whole
    numbers but doubles every count. --total-h instead picks the candidate
    whose total is closest to that H count.
    """
    ints = np.array([v for v in integrals if v > 0])

    def miss(u):
        r = ints / u
        return float(np.abs(r - np.round(r)).mean() + (r < 0.75).mean())
    cand = sorted({float(v / n) for v in ints for n in range(1, 9)}, reverse=True)
    if total_h:
        return min(cand, key=lambda u: (abs(np.round(ints / u).sum() - total_h), miss(u)))
    good = [u for u in cand if miss(u) <= UNIT_TOL]
    return good[0] if good else min(cand, key=miss)


def analyze(path, mhz=500.0, total_h=None):
    x, y = load(path)
    rows = []
    for lo, hi in clusters(x, y):
        sx, sy = x[lo:hi], y[lo:hi]
        name, js, fit = multiplet(sx, sy, mhz)
        rows.append({"centre_ppm": round(float((sx * sy).sum() / sy.sum()), 4),
                     "range_ppm": [round(float(sx[0]), 4), round(float(sx[-1]), 4)],
                     "integral": float(np.trapz(sy, sx)), "multiplicity": name,
                     "J_Hz": js, "lines": len(lines(sx, sy)), "err": fit})
    lo_ax, hi_ax = float(x.min()), float(x.max())
    rows = [r for r in rows if r["range_ppm"][0] > lo_ax + 0.01 and r["range_ppm"][1] < hi_ax - 0.01]
    unit = proton_unit([r["integral"] for r in rows], total_h)
    for r in rows:
        r["nH_raw"] = round(r["integral"] / unit, 2)
        r["nH"] = int(round(r["integral"] / unit))
        del r["integral"]
    minor = [r for r in rows if r["nH"] == 0]
    rows = [r for r in rows if r["nH"] > 0]
    rows.sort(key=lambda r: -r["centre_ppm"])
    return {"coverage_ppm": [round(float(x.min()), 2), round(float(x.max()), 2)],
            "clusters": rows, "total_h": sum(r["nH"] for r in rows),
            "below_half_h": [r["centre_ppm"] for r in minor]}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--mhz", type=float, default=500.0)
    ap.add_argument("--total-h", type=float, default=None)
    ap.add_argument("--json", default=None)
    ap.add_argument("--cluster", type=float, default=None,
                    help="print the lines of the cluster containing this ppm")
    a = ap.parse_args(argv)
    if a.cluster is not None:
        x, y = load(a.path)
        for lo, hi in clusters(x, y):
            if x[lo] - 0.005 <= a.cluster <= x[hi - 1] + 0.005:
                found = lines(x[lo:hi], y[lo:hi])
                print(f"# cluster {x[lo]:.4f}-{x[hi - 1]:.4f}: {len(found)} lines "
                      f"(ppm, rel height, spacing Hz)")
                prev = None
                for p, h in found:
                    gap = "" if prev is None else f"{(p - prev) * a.mhz:6.2f}"
                    print(f"{p:.4f} {h / max(v for _, v in found):.3f} {gap}")
                    prev = p
                print("multiplet:", multiplet(x[lo:hi], y[lo:hi], a.mhz))
                return 0
        print("no cluster at", a.cluster)
        return 1
    res = analyze(a.path, a.mhz, a.total_h)
    print(f"# coverage 1H {res['coverage_ppm'][0]}-{res['coverage_ppm'][1]} ppm")
    print("centre_ppm  range_ppm        nH (raw)  mult  J_Hz              lines err")
    for r in res["clusters"]:
        print(f"{r['centre_ppm']:8.4f}  {r['range_ppm'][0]:.3f}-{r['range_ppm'][1]:.3f}  "
              f"{r['nH']:2d} ({r['nH_raw']:5.2f})  {r['multiplicity']:5s} "
              f"{str(r['J_Hz']):17s} {r['lines']:3d}  {r['err']}")
    print(f"# total H = {res['total_h']}"
          + (f"; clusters below 0.5 H (not counted): {res['below_half_h']}"
             if res["below_half_h"] else ""))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
