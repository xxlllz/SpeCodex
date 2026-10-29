"""13C line list with region labels, relative heights and C-F multiplets.

Finished tool for SKILL.md section 1. Run it once and report its table:

    python3 skill/scripts/cnmr_lines.py CNMR.csv [--mhz 125] [--fluorine N]

Method (every step is in this file):
  1. lines = local maxima above LINE x tallest, parabolic position; maxima
     closer than MERGE ppm are one line (the taller).
  2. rel = height / median line height (>= 1.8 hints at 2+ equivalent C;
     heights are not quantitative).
  3. with --fluorine N > 0: pairs/triplets/quartets of lines with equal
     spacing matching a C-F coupling (1J 230-290, 2J 15-35, 3J 5-12,
     4J 1.5-4.5 Hz at --mhz) are reported as ONE carbon at their centre.
     A line is used by at most one multiplet (largest J first).
Prints raw line count and the count after C-F merging.
"""
import argparse
import csv
import sys

import numpy as np

LINE = 0.01      # lines above LINE * tallest
MERGE = 0.01     # ppm; maxima closer than this are one line (grid 0.025)
J_WINDOWS = [("1J", 230.0, 290.0), ("2J", 15.0, 35.0), ("3J", 5.0, 12.0), ("4J", 1.5, 4.5)]
REGIONS = [(195, "ketone/aldehyde C=O"), (148, "C=O or heteroaryl C-N/C-O ipso"),
           (100, "aromatic/alkene sp2, C#N"), (55, "C-O/C-N sp3, sp C#C, acetal"),
           (40, "C-N/C-S/CH, OMe 51-56"), (-99, "aliphatic CH3/CH2/CH")]


def load(path):
    with open(path, newline="") as fh:
        d = np.array([(float(r["ppm"]), float(r["intensity"])) for r in csv.DictReader(fh)])
    d = d[np.argsort(d[:, 0])]
    return d[:, 0], np.clip(d[:, 1], 0, None)


def lines(x, y):
    idx = np.nonzero((y[1:-1] >= y[:-2]) & (y[1:-1] > y[2:]) & (y[1:-1] >= LINE * y.max()))[0] + 1
    out = []
    step = x[1] - x[0]
    for i in idx:
        den = y[i - 1] - 2 * y[i] + y[i + 1]
        p = x[i] + (0.5 * (y[i - 1] - y[i + 1]) / den * step if den else 0.0)
        if out and p - out[-1][0] <= MERGE:
            if y[i] > out[-1][1]:
                out[-1] = (p, y[i])
        else:
            out.append((p, y[i]))
    return out


def cf_multiplets(ppm, mhz, max_lines=4):
    """Equal-spaced groups (2-4 lines) whose spacing is a C-F J.

    Returns [(centre, [line indices], label, J_Hz)], largest J first; each
    line is used once. Spacing tolerance: 15% of J or 0.8 Hz.
    """
    order = np.argsort(ppm)
    used, found = set(), []
    for label, lo, hi in J_WINDOWS:
        for a in range(len(order)):
            ia = order[a]
            if ia in used:
                continue
            for b in range(a + 1, len(order)):
                ib = order[b]
                if ib in used:
                    continue
                j = (ppm[ib] - ppm[ia]) * mhz
                if j > hi:
                    break
                if j < lo:
                    continue
                group = [ia, ib]
                tol = max(0.15 * j, 0.8)
                for c in range(b + 1, len(order)):
                    ic = order[c]
                    if ic in used or len(group) == max_lines:
                        continue
                    if abs((ppm[ic] - ppm[group[-1]]) * mhz - j) <= tol:
                        group.append(ic)
                used.update(group)
                found.append((float(np.mean([ppm[g] for g in group])), group, label,
                              round(float(j), 1)))
                break
    return found


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--mhz", type=float, default=125.0)
    ap.add_argument("--fluorine", type=int, default=0, help="number of F in the formula")
    a = ap.parse_args(argv)
    x, y = load(a.path)
    found = lines(x, y)
    ppm = np.array([p for p, _ in found])
    med = float(np.median([h for _, h in found]))
    multi = cf_multiplets(ppm, a.mhz) if a.fluorine > 0 else []
    in_multi = {i: (c, lab, j, len(g)) for c, g, lab, j in multi for i in g}
    print(f"# coverage 13C {x.min():.1f}-{x.max():.1f} ppm; {len(found)} raw lines")
    print("ppm      rel   region                              C-F")
    for i in np.argsort(-ppm):
        p, h = found[i]
        region = next(name for lo, name in REGIONS if p >= lo)
        flag = " 2+ equivalent C?" if h >= 1.8 * med else ""
        cf = ""
        if i in in_multi:
            c, lab, j, n = in_multi[i]
            cf = f"part of {n}-line {lab} {j} Hz multiplet, centre {c:.2f}"
        print(f"{p:8.3f} {h / med:5.2f}  {region + flag:35s} {cf}")
    merged = len(found) - sum(len(g) - 1 for _, g, _, _ in multi)
    print(f"# carbons after C-F merging: {merged} (raw {len(found)}; "
          f"{len(multi)} multiplets: " +
          ", ".join(f"{c:.2f} {lab} {j}Hz x{len(g)}" for c, g, lab, j in multi) + ")")
    print("# line count is a lower bound on distinct carbon environments")
    return 0


if __name__ == "__main__":
    sys.exit(main())
