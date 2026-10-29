"""Deterministic preprocessing of one raw spectrum into its key information.

Reference implementation of the processing recipes in the skills.  The
analyzers never see it; the controller uses it for axis coverage and the
deterministic constraints.

    python -m specodex.preprocess FILE.csv [--kind hsqc]

Input is only the raw CSV.  No annotation sidecar is read.  Every output
starts with the measured axis coverage, then one table of extracted signals.
All tunable parameters are module constants at the top of this file; a
worker may copy this file, change a parameter, and rerun it, but must say
in its report which parameter it changed and why.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from typing import Any

import numpy as np

# ---------------------------------------------------------------- parameters
H1_SPECTROMETER_MHZ = 500.0   # converts line spacing (ppm) to J (Hz)
H1_CLUSTER_FRACTION = 0.002   # signal region: points above this x max height
H1_MERGE_GAP_PPM = 0.02      # gaps shorter than this stay in one multiplet
H1_LINE_FRACTION = 0.05       # multiplet lines: local maxima above this x cluster max
C13_LINE_FRACTION = 0.01      # 13C lines: sticks above this x tallest stick
C13_MERGE_PPM = 0.01          # sticks closer than this are one carbon line (grid 0.025 ppm)
TWO_D_NOISE_FRACTION = 0.02   # 2D cells below this x max intensity are ignored
HSQC_SAME_CARBON_CELLS = 1    # H maxima within +-N carbon cells share a carbon
HSQC_H_SPLIT_PPM = 0.08       # two H maxima farther apart than this = two H sites
MS_PRECURSOR_MIN_PERCENT = 1.0  # precursor candidates need >= this % of base peak
PROTON_MASS = 1.007276


# ---------------------------------------------------------------- reading
def read_csv(path: str) -> tuple[list[str], np.ndarray, list[list[str]]]:
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        rows = list(csv.reader(fh))
    header = [h.strip() for h in rows[0]]
    numeric, raw = [], []
    for row in rows[1:]:
        if not row:
            continue
        try:
            numeric.append([float(row[0]), float(row[1])] +
                           ([float(row[2])] if len(row) > 2 and _is_float(row[2]) else []))
            raw.append(row)
        except ValueError:
            continue
    width = min(len(r) for r in numeric) if numeric else 0
    return header, np.array([r[:width] for r in numeric], dtype=float), raw


def _is_float(text: str) -> bool:
    try:
        float(text)
        return True
    except ValueError:
        return False


def detect_kind(header: list[str], data: np.ndarray, path: str = "") -> str:
    stem = path.rsplit("/", 1)[-1].lower()
    for kind, keys in (("hsqc", ("hsqc",)), ("hmbc", ("hmbc",)), ("cosy", ("cosy",)),
                       ("hnmr", ("hnmr", "h_nmr")), ("cnmr", ("cnmr", "c_nmr")),
                       ("ms", ("ms",))):
        if any(k in stem for k in keys):
            return kind
    names = [h.lower() for h in header]
    if "h1_ppm" in names:
        return "cosy"
    if "h_ppm" in names and "c_ppm" in names:
        # HMBC reaches carbonyl/quaternary carbons and has dense intensities.
        # HSQC rasters are mostly empty cells; HMBC spot lists are not.
        return "hmbc" if float(np.median(data[:, 2])) > 0.01 * float(data[:, 2].max()) else "hsqc"
    if "mz" in names:
        return "ms"
    if "wavenumber" in names:
        return "ir"
    if "ppm" in names:
        return "cnmr" if float(data[:, 0].max()) > 30 else "hnmr"
    raise ValueError(f"cannot detect spectrum kind from header {header}")


def _coverage(values: np.ndarray) -> list[float]:
    return [round(float(values.min()), 2), round(float(values.max()), 2)]


# ---------------------------------------------------------------- 1H
def _local_maxima(y: np.ndarray, floor: float) -> np.ndarray:
    if len(y) < 3:
        return np.array([int(np.argmax(y))]) if len(y) else np.array([], int)
    inner = (y[1:-1] >= y[:-2]) & (y[1:-1] > y[2:]) & (y[1:-1] >= floor)
    idx = np.nonzero(inner)[0] + 1
    return idx if len(idx) else np.array([int(np.argmax(y))])


def _multiplicity(lines: np.ndarray, heights: np.ndarray) -> str:
    n = len(lines)
    if n == 1:
        return "s"
    gaps = np.diff(lines)
    even = gaps.max() - gaps.min() <= 0.25 * gaps.mean() + 1e-9
    ratio = heights / heights.max()
    if n == 2 and abs(ratio[0] - ratio[1]) < 0.35:
        return "d"
    if even and n == 3 and ratio[1] > ratio[0]:
        return "t"
    if even and n == 4 and ratio[1] > ratio[0] and ratio[2] > ratio[3]:
        return "q"
    if n == 4 and not even:
        return "dd"
    if even and n in (5, 6, 7):
        return {5: "quint", 6: "sext", 7: "sept"}[n]
    return "m"


def _proton_unit(integrals: np.ndarray, expected_h: float | None) -> float:
    """Integral per proton: smallest unit that makes every cluster ~integer."""
    ints = np.sort(integrals[integrals > 0])
    med = float(np.median(ints))

    def score(unit: float) -> float:
        ratio = ints / unit
        return float(np.abs(ratio - np.round(ratio)).sum() + 0.05 * (ratio < 0.6).sum())

    scored = []
    for k in range(1, 13):
        grid = med / k * (1 + 0.004 * np.arange(-20, 21))
        best = min(grid, key=score)
        scored.append((score(best), k, float(best)))
    best_score = min(s for s, _, _ in scored)
    pool = sorted((k, u) for s, k, u in scored if s <= best_score * 1.15 + 0.05)
    if expected_h:
        return min(pool, key=lambda ku: (abs(ints.sum() / ku[1] - expected_h), ku[0]))[1]
    return pool[0][1]


def extract_hnmr(data: np.ndarray, expected_h: float | None = None) -> dict[str, Any]:
    data = data[np.argsort(data[:, 0])]
    x, y = data[:, 0], np.clip(data[:, 1], 0, None)
    step = float(np.median(np.diff(x)))
    above = np.nonzero(y > H1_CLUSTER_FRACTION * y.max())[0]
    clusters: list[list[int]] = []
    for i in above:
        if clusters and x[i] - x[clusters[-1][-1]] <= H1_MERGE_GAP_PPM:
            clusters[-1].append(i)
        else:
            clusters.append([i])
    rows = []
    for members in clusters:
        lo, hi = members[0], members[-1]
        seg_x, seg_y = x[lo:hi + 1], y[lo:hi + 1]
        integral = float(np.trapz(seg_y, seg_x)) if len(seg_x) > 1 else float(seg_y.sum() * step)
        peaks = _local_maxima(seg_y, H1_LINE_FRACTION * seg_y.max())
        lines, heights = seg_x[peaks], seg_y[peaks]
        rows.append({
            "center": round(float((seg_x * seg_y).sum() / seg_y.sum()), 4),
            "range": [round(float(seg_x[0]), 4), round(float(seg_x[-1]), 4)],
            "integral": integral,
            "lines": len(lines),
            "multiplicity": _multiplicity(lines, heights),
            "J_Hz": [round(float(g) * H1_SPECTROMETER_MHZ, 1) for g in np.diff(lines)][:8],
        })
    unit = _proton_unit(np.array([r["integral"] for r in rows]), expected_h)
    for r in rows:
        r["nH"] = round(r["integral"] / unit, 1)
    rows.sort(key=lambda r: -r["center"])
    return {"kind": "hnmr", "axis_coverage_ppm": {"1H": _coverage(x)},
            "total_H": round(sum(r["nH"] for r in rows), 1),
            "proton_unit_note": ("nH = integral / smallest unit giving near-integer clusters; "
                                 "symmetric molecules can be off by an integer factor"
                                 + ("" if expected_h is None else f"; expected_h={expected_h:g} used")),
            "signals": [{k: v for k, v in r.items() if k != "integral"} for r in rows]}


# ---------------------------------------------------------------- 13C
def _c13_region(ppm: float) -> str:
    if ppm >= 195:
        return "ketone/aldehyde C=O"
    if ppm >= 155:
        return "C=O (acid/ester/amide) or heteroaryl C-N/C-O"
    if ppm >= 100:
        return "aromatic/alkene sp2"
    if ppm >= 60:
        return "C-O/C-N sp3, alkyne sp, or acetal"
    if ppm >= 40:
        return "C-N/C-S/CH aliphatic"
    return "aliphatic CH3/CH2"


def extract_cnmr(data: np.ndarray) -> dict[str, Any]:
    data = data[np.argsort(data[:, 0])]
    x, y = data[:, 0], np.clip(data[:, 1], 0, None)
    idx = _local_maxima(y, C13_LINE_FRACTION * y.max())
    lines: list[list[float]] = []
    for i in idx:
        if lines and x[i] - lines[-1][0] <= C13_MERGE_PPM:
            if y[i] > lines[-1][1]:
                lines[-1] = [float(x[i]), float(y[i])]
        else:
            lines.append([float(x[i]), float(y[i])])
    median_h = float(np.median([h for _, h in lines])) if lines else 1.0
    rows = [{"ppm": round(p, 2), "rel_height": round(h / median_h, 2),
             "region": _c13_region(p),
             **({"equivalent_carbons_hint": "height >= 1.8x median; possibly 2+ equivalent C"}
                if h >= 1.8 * median_h else {})}
            for p, h in sorted(lines, key=lambda t: -t[0])]
    return {"kind": "cnmr", "axis_coverage_ppm": {"13C": _coverage(x)},
            "line_count": len(rows),
            "note": "13C heights are not quantitative; rel_height only hints at equivalent carbons",
            "lines": rows}


# ---------------------------------------------------------------- 2D
def _grid(data: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    a_vals = np.unique(np.round(data[:, 0], 5))
    b_vals = np.unique(np.round(data[:, 1], 5))
    grid = np.zeros((len(a_vals), len(b_vals)))
    ai = np.searchsorted(a_vals, np.round(data[:, 0], 5))
    bi = np.searchsorted(b_vals, np.round(data[:, 1], 5))
    np.maximum.at(grid, (ai, bi), data[:, 2])
    return a_vals, b_vals, grid


def _is_raster(data: np.ndarray) -> bool:
    """True for a raster export (cells on a regular grid), False for a peak table."""
    for col in (0, 1):
        vals = np.unique(np.round(data[:, col], 5))
        if len(vals) < 3:
            return False
        steps = np.diff(vals)
        unit = steps.min()
        if unit <= 0:
            return False
        # A raster's gaps are whole multiples of one grid step (up to
        # coordinate rounding); a peak table's gaps are arbitrary.
        ratio = steps / unit
        if (np.abs(ratio - np.round(ratio)) / np.maximum(np.round(ratio), 1)).max() > 0.02:
            return False
    return True


def _peak_table(data: np.ndarray, a_name: str, b_name: str) -> list[dict[str, Any]]:
    return [{a_name: round(float(a), 3), b_name: round(float(b), 2 if b_name == "c_ppm" else 3),
             "intensity": round(float(v), 4), "cells": 1} for a, b, v in data]


def _grid_maxima(grid: np.ndarray, floor: float) -> list[tuple[int, int]]:
    padded = np.pad(grid, 1, constant_values=-np.inf)
    peaks = []
    for i, j in zip(*np.nonzero(grid >= floor)):
        window = padded[i:i + 3, j:j + 3]
        if grid[i, j] >= window.max():
            peaks.append((int(i), int(j)))
    return peaks


def _spot_rows(a_vals, b_vals, grid, floor, a_name, b_name):
    rows = []
    for i, j in _grid_maxima(grid, floor):
        lo_i, hi_i = max(0, i - 1), min(len(a_vals), i + 2)
        lo_j, hi_j = max(0, j - 1), min(len(b_vals), j + 2)
        w = grid[lo_i:hi_i, lo_j:hi_j]
        w = np.where(w >= floor, w, 0)
        aa, bb = np.meshgrid(a_vals[lo_i:hi_i], b_vals[lo_j:hi_j], indexing="ij")
        total = w.sum() or 1.0
        rows.append({a_name: round(float((aa * w).sum() / total), 3),
                     b_name: round(float((bb * w).sum() / total), 2 if b_name == "c_ppm" else 3),
                     "intensity": round(float(grid[i, j]), 4),
                     "cells": int((w > 0).sum())})
    return rows


def extract_hsqc(data: np.ndarray) -> dict[str, Any]:
    if not _is_raster(data):
        rows = sorted(_peak_table(data, "h_ppm", "c_ppm"), key=lambda r: (r["c_ppm"], r["h_ppm"]))
        return {"kind": "hsqc", "input_format": "peak table (one row per correlation)",
                "axis_coverage_ppm": {"1H": _coverage(data[:, 0]), "13C": _coverage(data[:, 1])},
                "protonated_carbon_count": len({r["c_ppm"] for r in rows}),
                "correlations": rows}
    h_vals, c_vals, grid = _grid(data)
    floor = TWO_D_NOISE_FRACTION * grid.max()
    spots = _spot_rows(h_vals, c_vals, grid, floor, "h_ppm", "c_ppm")
    c_step = float(np.median(np.diff(c_vals))) if len(c_vals) > 1 else 0.5
    spots.sort(key=lambda s: (s["c_ppm"], s["h_ppm"]))
    carbons: list[dict[str, Any]] = []
    for s in spots:
        host = next((c for c in carbons
                     if abs(c["c_ppm"] - s["c_ppm"]) <= HSQC_SAME_CARBON_CELLS * c_step + 1e-6), None)
        if host is None:
            carbons.append({"c_ppm": s["c_ppm"], "h_maxima": [s["h_ppm"]],
                            "intensity": s["intensity"], "cells": s["cells"]})
        else:
            host["h_maxima"].append(s["h_ppm"])
            host["intensity"] = max(host["intensity"], s["intensity"])
            host["cells"] += s["cells"]
    out = []
    for c in carbons:
        hs = sorted(c["h_maxima"])
        sites: list[list[float]] = []
        for h in hs:
            if sites and h - sites[-1][-1] <= HSQC_H_SPLIT_PPM:
                sites[-1].append(h)
            else:
                sites.append([h])
        for site in sites:
            entry = {"c_ppm": c["c_ppm"], "h_ppm": round(float(np.mean(site)), 3),
                     "intensity": c["intensity"], "cells": c["cells"]}
            if len(sites) > 1:
                entry["same_carbon_other_h"] = [round(float(np.mean(o)), 3)
                                                for o in sites if o is not site]
                entry["note"] = "two H sites on one carbon: diastereotopic CH2 or overlapped carbons"
            out.append(entry)
    return {"kind": "hsqc",
            "axis_coverage_ppm": {"1H": _coverage(h_vals), "13C": _coverage(c_vals)},
            "grid_step_ppm": {"1H": round(float(np.median(np.diff(h_vals))), 4),
                              "13C": round(c_step, 4)},
            "note": ("file is cropped to its signals: carbons outside the 13C coverage "
                     "(often C=O, quaternary, aromatic) are not visible here"),
            "protonated_carbon_count": len(carbons),
            "correlations": out}


def extract_hmbc(data: np.ndarray) -> dict[str, Any]:
    h_vals, c_vals, grid = _grid(data)
    spots = (_spot_rows(h_vals, c_vals, grid, TWO_D_NOISE_FRACTION * grid.max(), "h_ppm", "c_ppm")
             if _is_raster(data) else _peak_table(data, "h_ppm", "c_ppm"))
    spots.sort(key=lambda s: (s["h_ppm"], s["c_ppm"]))
    return {"kind": "hmbc",
            "axis_coverage_ppm": {"1H": _coverage(h_vals), "13C": _coverage(c_vals)},
            "note": "each spot is a possible 2-3 bond H->C path; distance is not determined",
            "carbon_targets": sorted({s["c_ppm"] for s in spots}, reverse=True),
            "correlations": spots}


def extract_cosy(data: np.ndarray) -> dict[str, Any]:
    h1, h2, grid = _grid(data)
    spots = _spot_rows(h1, h2, grid, TWO_D_NOISE_FRACTION * grid.max(), "h1_ppm", "h2_ppm")
    step = float(np.median(np.diff(h1))) if len(h1) > 1 else 0.02
    diagonal = sorted({s["h1_ppm"] for s in spots if abs(s["h1_ppm"] - s["h2_ppm"]) <= 1.5 * step})
    cross = []
    for s in spots:
        if abs(s["h1_ppm"] - s["h2_ppm"]) <= 1.5 * step or s["h1_ppm"] > s["h2_ppm"]:
            continue
        cross.append(s)
    return {"kind": "cosy", "axis_coverage_ppm": {"1H": _coverage(h1)},
            "diagonal_protons": diagonal,
            "note": "cross peaks listed once (h1 < h2); intensity reflects coupling strength",
            "cross_peaks": cross}


# ---------------------------------------------------------------- MS
def extract_ms(raw_rows: list[list[str]]) -> dict[str, Any]:
    peaks = []
    for row in raw_rows:
        try:
            peaks.append((float(row[0]), float(row[1]), row[2].strip() if len(row) > 2 else ""))
        except ValueError:
            continue
    base = max(i for _, i, _ in peaks)
    strong = [p for p in peaks if p[1] >= MS_PRECURSOR_MIN_PERCENT / 100 * base]
    strong.sort(key=lambda p: -p[0])
    precursor = strong[0]
    candidates = [{"mz": round(m, 4), "percent": round(100 * i / base, 1), "annotated_formula": f}
                  for m, i, f in strong[:5]]
    top = sorted(peaks, key=lambda p: -p[1])[:15]
    fragments = [{"mz": round(m, 4), "percent": round(100 * i / base, 1),
                  "annotated_formula": f, "loss_from_precursor": round(precursor[0] - m, 4)}
                 for m, i, f in sorted(top, key=lambda p: -p[0])]
    return {"kind": "ms", "axis_coverage_mz": _coverage(np.array([p[0] for p in peaks])),
            "precursor_candidates": candidates,
            "assumed_precursor": {"mz": round(precursor[0], 4),
                                  "neutral_mass_if_MH+": round(precursor[0] - PROTON_MASS, 4),
                                  "annotated_formula": precursor[2]},
            "note": ("annotated_formula is the ion composition written in the file; "
                     "the neutral formula of [M+H]+ has one H fewer"),
            "top_fragments": fragments}


# ---------------------------------------------------------------- driver
def extract(path: str, kind: str | None = None, expected_h: float | None = None) -> dict[str, Any]:
    header, data, raw = read_csv(path)
    kind = kind or detect_kind(header, data, path)
    if kind == "hnmr":
        return extract_hnmr(data, expected_h)
    if kind == "cnmr":
        return extract_cnmr(data)
    if kind == "hsqc":
        return extract_hsqc(data)
    if kind == "hmbc":
        return extract_hmbc(data)
    if kind == "cosy":
        return extract_cosy(data)
    if kind == "ms":
        return extract_ms(raw)
    raise ValueError(f"no extractor for kind {kind!r}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("path")
    parser.add_argument("--kind", choices=["hnmr", "cnmr", "hsqc", "hmbc", "cosy", "ms"])
    parser.add_argument("--expected-h", type=float, help="formula H count for 1H normalization")
    args = parser.parse_args(argv)
    print(json.dumps(extract(args.path, args.kind, args.expected_h), ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
