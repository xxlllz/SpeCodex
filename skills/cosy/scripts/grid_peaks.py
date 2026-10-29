"""Peaks of a cropped 2D raster export (HSQC / HMBC / COSY).

Finished tool for SKILL.md section 1. Run it once and report its table:

    python3 skill/scripts/grid_peaks.py HSQC.csv hsqc [--noise 0.02]
    python3 skill/scripts/grid_peaks.py HMBC.csv hmbc
    python3 skill/scripts/grid_peaks.py COSY.csv cosy

Method (every step is in this file):
  1. read the CSV, record the axis coverage (min/max of each axis);
  2. raster = every axis gap is a whole number of grid steps; a file that
     is already a peak table keeps one row per input row;
  3. grid of max intensity per cell; peaks = cells >= NOISE x max that are
     >= all 8 neighbours; centre = intensity-weighted mean of the 3x3 window
     above the floor; intensity is relative to the strongest peak;
  4. modality step:
     hsqc  peaks on the same carbon (within C_SAME ppm) are one carbon;
           H maxima on it more than H_SPLIT ppm apart are separate H sites
           (diastereotopic CH2 or two overlapped carbons);
     hmbc  the distinct target carbons (merged within C_SAME ppm);
     cosy  diagonal peaks (|h1-h2| <= 1.5 grid steps) are the proton list;
           each cross-peak shift is snapped to its proton (within SNAP grid
           steps), mirror pairs merge to h1 < h2, and spin systems are the
           connected components of the coupled protons.
The synthetic 2D files draw every correlation as a Gaussian spot over ~5x5
cells with weaker shoulders; the 3x3 local-maximum rule above keeps one row
per spot. This was validated on the development set (see SKILL.md) and needs
no cell-by-cell re-check or second threshold.
"""
import argparse
import csv
import sys

import numpy as np

NOISE = 0.02     # fraction of max intensity; raise if one spot splits
C_SAME = 0.6     # ppm: carbon shifts closer than this are one carbon
H_SPLIT = 0.08   # ppm: H maxima on one carbon farther apart are two H sites
SNAP = 2.0       # COSY: a cross-peak shift within SNAP grid steps of a diagonal proton is that proton
COLS = {"hsqc": ("h_ppm", "c_ppm"), "hmbc": ("h_ppm", "c_ppm"), "cosy": ("h1_ppm", "h2_ppm")}


def load(path, a_col, b_col):
    with open(path, newline="") as fh:
        return np.array([(float(r[a_col]), float(r[b_col]), float(r["intensity"]))
                         for r in csv.DictReader(fh)])


def is_raster(values):
    v = np.unique(np.round(values, 5))
    step = np.diff(v)
    if len(step) < 2 or step.min() <= 0:
        return False
    ratio = step / step.min()
    return bool((np.abs(ratio - np.round(ratio)) / np.round(ratio)).max() < 0.02)


def peaks(data, noise=NOISE):
    a = np.unique(np.round(data[:, 0], 5))
    b = np.unique(np.round(data[:, 1], 5))
    grid = np.zeros((len(a), len(b)))
    np.maximum.at(grid, (np.searchsorted(a, np.round(data[:, 0], 5)),
                         np.searchsorted(b, np.round(data[:, 1], 5))), data[:, 2])
    floor = noise * grid.max()
    pad = np.pad(grid, 1, constant_values=-np.inf)
    out = []
    for i, j in zip(*np.nonzero(grid >= floor)):
        if grid[i, j] < pad[i:i + 3, j:j + 3].max():
            continue
        win = grid[max(0, i - 1):i + 2, max(0, j - 1):j + 2]
        w = np.where(win >= floor, win, 0.0)
        aa, bb = np.meshgrid(a[max(0, i - 1):i + 2], b[max(0, j - 1):j + 2], indexing="ij")
        out.append([float((aa * w).sum() / w.sum()), float((bb * w).sum() / w.sum()),
                    float(grid[i, j])])
    top = max((p[2] for p in out), default=1.0)
    steps = (float(np.median(np.diff(a))) if len(a) > 1 else 0.0,
             float(np.median(np.diff(b))) if len(b) > 1 else 0.0)
    return [(p[0], p[1], p[2] / top) for p in out], steps


def _groups(values, tol):
    """Indices grouped by value (sorted), consecutive gaps <= tol."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    groups = []
    for i in order:
        if groups and values[i] - values[groups[-1][-1]] <= tol:
            groups[-1].append(i)
        else:
            groups.append([i])
    return groups


def report_hsqc(rows):
    print("c_ppm,h_ppm,intensity,other_h_on_same_c")
    for g in sorted(_groups([r[1] for r in rows], C_SAME), key=lambda g: rows[g[0]][1]):
        c = float(np.average([rows[i][1] for i in g], weights=[rows[i][2] for i in g]))
        sites = []
        for hg in _groups([rows[i][0] for i in g], H_SPLIT):
            idx = [g[k] for k in hg]
            sites.append((float(np.average([rows[i][0] for i in idx],
                                           weights=[rows[i][2] for i in idx])),
                          max(rows[i][2] for i in idx)))
        for h, inten in sites:
            other = [round(s[0], 3) for s in sites if s[0] != h]
            print(f"{c:.2f},{h:.3f},{inten:.3f},{other if other else ''}")
    print(f"# {len(_groups([r[1] for r in rows], C_SAME))} protonated carbons")


def report_hmbc(rows):
    print("h_ppm,c_ppm,intensity")
    for h, c, v in sorted(rows, key=lambda r: (r[0], r[1])):
        print(f"{h:.3f},{c:.2f},{v:.3f}")
    targets = [float(np.mean([rows[i][1] for i in g]))
               for g in _groups([r[1] for r in rows], C_SAME)]
    print(f"# {len(rows)} correlations; {len(targets)} target carbons:",
          ", ".join(f"{t:.2f}" for t in sorted(targets, reverse=True)))


def report_cosy(rows, step):
    """Diagonal = proton list; every cross-peak shift is snapped to its
    proton (nearest diagonal peak within SNAP grid steps, else a new proton),
    so one proton is one node and the spin systems are connected components."""
    tol = SNAP * step
    protons = []
    for h in sorted(r[0] for r in rows if abs(r[0] - r[1]) <= 1.5 * step):
        if not protons or h - protons[-1] > tol:
            protons.append(h)

    def proton(h):
        best = min(protons, key=lambda p: abs(p - h)) if protons else None
        if best is None or abs(best - h) > tol:
            protons.append(h)
            protons.sort()
            return h
        return best
    pairs = {}
    for h1, h2, v in rows:
        if abs(h1 - h2) <= 1.5 * step:
            continue
        a, b = sorted((proton(h1), proton(h2)))
        if a != b:
            pairs[(a, b)] = max(pairs.get((a, b), 0.0), v)
    print("# protons (diagonal):", ", ".join(f"{h:.3f}" for h in protons))
    print("h1_ppm,h2_ppm,intensity")
    for (lo, hi), v in sorted(pairs.items()):
        print(f"{lo:.3f},{hi:.3f},{v:.3f}")
    parent = {h: h for h in protons}

    def find(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]
            n = parent[n]
        return n
    for lo, hi in pairs:
        parent[find(lo)] = find(hi)
    systems = {}
    for h in protons:
        systems.setdefault(find(h), []).append(h)
    coupled = [sorted(v) for v in systems.values() if len(v) > 1]
    print("# spin systems (connected components):",
          " | ".join("-".join(f"{h:.2f}" for h in s) for s in coupled) or "-")
    print("# diagonal only (no cross peak inside coverage):",
          ", ".join(f"{s[0]:.3f}" for s in systems.values() if len(s) == 1) or "-")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("kind", choices=sorted(COLS))
    ap.add_argument("--noise", type=float, default=NOISE)
    a = ap.parse_args(argv)
    a_col, b_col = COLS[a.kind]
    data = load(a.path, a_col, b_col)
    print(f"# coverage {a_col} {data[:, 0].min():.2f}-{data[:, 0].max():.2f}, "
          f"{b_col} {data[:, 1].min():.2f}-{data[:, 1].max():.2f}")
    if is_raster(data[:, 0]) and is_raster(data[:, 1]):
        rows, steps = peaks(data, a.noise)
    else:
        top = data[:, 2].max()
        rows, steps = [(x, y, v / top) for x, y, v in data], (0.02, 0.02)
        print("# file is a peak table: one row per input row")
    {"hsqc": lambda: report_hsqc(rows), "hmbc": lambda: report_hmbc(rows),
     "cosy": lambda: report_cosy(rows, steps[0])}[a.kind]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
