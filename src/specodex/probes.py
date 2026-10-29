"""Deterministic probes of one raw spectrum file.

``make_helpers(path)`` returns bounded, streaming helpers over the file
(head, stats, window, pick_peaks, integrate, 2D correlation tables, MS
overview, ...).  The controller uses them for its deterministic constraints
(e.g. the 13C line count); the agents do not see this module, they run the
reference scripts of their skills.  ``MAX_OUT`` is the shell-output cap of
the agent workspaces.
"""

from __future__ import annotations

import heapq
import json
import math
import re
import statistics

MAX_OUT = 4000  # chars of stdout returned to the analyzer
MAX_ROWS = 200  # rows returned by any single helper call
_PEAK_CANDIDATES = 2000  # bounded candidate pool for peak picking


def make_helpers(target: str):
    import os

    target = os.path.abspath(target)

    def _check(path):
        if path is None:
            return target
        if os.path.abspath(path) != target:
            raise PermissionError(
                "this analyzer may only read its own spectrum file; "
                f"attempted: {path!r}"
            )
        return path

    def _iter(path):
        with open(_check(path), "r", encoding="utf-8", errors="replace") as fh:
            for lineno, line in enumerate(fh, 1):
                yield lineno, line.rstrip("\n")

    def _points(path):
        from specodex.files import iter_points  # resolved via PYTHONPATH
        yield from iter_points(_check(path))

    def _hc_points(path):
        """Stream converted HSQC rows as (H ppm, C ppm, intensity)."""
        for lineno, line in _iter(path):
            parts = re.split(r"[,\t;]|\s+", line.strip())
            if len(parts) < 3:
                continue
            try:
                yield float(parts[0]), float(parts[1]), float(parts[2])
            except ValueError:
                continue  # header row

    def head(n=20, path=None):
        """First n raw lines (bounded). Accepts head(30) or head(path)."""
        if isinstance(n, str):  # head("file.csv") form
            n, path = 20, n
        n = max(1, min(int(n), MAX_ROWS))
        out = []
        for lineno, line in _iter(path):
            out.append(f"{lineno}: {line}")
            if len(out) >= n:
                break
        return "\n".join(out)

    def grep(pattern, max_hits=50, path=None):
        """Regex search over raw lines; returns at most max_hits matches."""
        rx = re.compile(pattern)
        max_hits = max(1, min(int(max_hits), MAX_ROWS))
        hits = []
        for lineno, line in _iter(path):
            if rx.search(line):
                hits.append(f"{lineno}: {line}")
                if len(hits) >= max_hits:
                    break
        return "\n".join(hits) if hits else "<no match>"

    def count(path=None):
        """Number of numeric data points (streams the file)."""
        return sum(1 for _ in _points(path))

    def stats(path=None):
        """x/y ranges and point count in one streaming pass."""
        n = 0
        xlo = xhi = ylo = yhi = None
        for x, y in _points(path):
            n += 1
            xlo = x if xlo is None else min(xlo, x)
            xhi = x if xhi is None else max(xhi, x)
            ylo = y if ylo is None else min(ylo, y)
            yhi = y if yhi is None else max(yhi, y)
        return {"n": n, "x_range": [xlo, xhi], "y_range": [ylo, yhi]}

    def _extract_table(kind, key, columns, max_points, path):
        """Correlation rows from the deterministic raw-file extractor.

        No annotation sidecar is read: the result comes only from the raw
        2-D table (see specodex/preprocess.py)."""
        from specodex.preprocess import extract
        result = extract(_check(path), kind)
        rows = result.get(key) or []
        cap = max(1, min(int(max_points), MAX_ROWS))
        cov = ", ".join(f"{k} {v[0]:g}-{v[1]:g}" for k, v in
                        result.get("axis_coverage_ppm", {}).items())
        lines = [f"# axis coverage: {cov}", ",".join(columns)]
        for row in rows[:cap]:
            lines.append(",".join(f"{row.get(c, '')}" for c in columns))
        return "\n".join(lines) if rows else f"<no {kind.upper()} correlations>"

    def hsqc_correlations(max_points=MAX_ROWS, path=None):
        """Clustered one-bond H-C spots (one row per H site on a carbon)."""
        return _extract_table("hsqc", "correlations",
                              ["h_ppm", "c_ppm", "intensity", "cells"], max_points, path)

    def hmbc_correlations(max_points=MAX_ROWS, path=None, **_ignored):
        """Clustered long-range H->C spots."""
        return _extract_table("hmbc", "correlations",
                              ["h_ppm", "c_ppm", "intensity", "cells"], max_points, path)

    def cosy_correlations(max_points=MAX_ROWS, path=None):
        """Clustered off-diagonal H-H cross peaks (h1 < h2)."""
        return _extract_table("cosy", "cross_peaks",
                              ["h1_ppm", "h2_ppm", "intensity", "cells"], max_points, path)

    def window(lo, hi, max_points=MAX_ROWS, path=None):
        """Points with lo <= x <= hi as at most max_points rows.

        One streaming pass, O(max_points) memory: the range is split into
        max_points x-bins and each bin keeps its strongest point.
        """
        lo, hi = float(lo), float(hi)
        if lo > hi:
            lo, hi = hi, lo
        max_points = max(1, min(int(max_points), MAX_ROWS))
        width = (hi - lo) or 1e-12
        bins: dict[int, tuple[float, float]] = {}
        total = 0
        for x, y in _points(path):
            if lo <= x <= hi:
                total += 1
                b = min(int((x - lo) / width * max_points), max_points - 1)
                if b not in bins or abs(y) > abs(bins[b][1]):
                    bins[b] = (x, y)
        if not bins:
            return "<empty window>"
        pts = [bins[b] for b in sorted(bins)]
        body = "\n".join(f"{x:.6g},{y:.6g}" for x, y in pts)
        return f"# {total} raw points in [{lo}, {hi}], {len(pts)} shown\n{body}"

    def points(lo=None, hi=None, max_points=2000, path=None):
        """Raw (x, y) tuples for computation (integration, curve fitting).

        Unlike window() this returns DATA, not text.  At most max_points
        tuples; denser ranges are stride-downsampled in a second pass only
        over the requested interval.
        """
        cap = max(1, min(int(max_points), 5000))
        if lo is None and hi is None:
            src = _points(path)
        else:
            lo = float("-inf") if lo is None else float(lo)
            hi = float("inf") if hi is None else float(hi)
            if lo > hi:
                lo, hi = hi, lo
            src = ((x, y) for x, y in _points(path) if lo <= x <= hi)
        buf: list[tuple[float, float]] = []
        for x, y in src:
            buf.append((x, y))
            if len(buf) > cap * 2:          # keep memory bounded mid-stream
                buf = buf[::2]
        if len(buf) > cap:
            step = len(buf) / cap
            buf = [buf[int(i * step)] for i in range(cap)]
        return buf

    # ---------------- deterministic preprocessing helpers ----------------

    _PREP_CAP = 60_000  # points held for preprocessing, stride-downsampled

    def _prep_buffer(path, lo=None, hi=None):
        src = _points(path)
        if lo is not None or hi is not None:
            lo = float("-inf") if lo is None else float(lo)
            hi = float("inf") if hi is None else float(hi)
            if lo > hi:
                lo, hi = hi, lo
            src = ((x, y) for x, y in src if lo <= x <= hi)
        buf = []
        for x, y in src:
            buf.append((x, y))
            if len(buf) > _PREP_CAP * 2:
                buf = buf[::2]
        if len(buf) > _PREP_CAP:
            step = len(buf) / _PREP_CAP
            buf = [buf[int(i * step)] for i in range(_PREP_CAP)]
        return buf

    def _noise_sigma(ys):
        """Sigma-clip: iteratively reject >3 sigma outliers; what remains is noise."""
        work = list(ys)
        for _ in range(10):
            m = sum(work) / len(work)
            var = sum((y - m) ** 2 for y in work) / len(work)
            s = var ** 0.5
            nw = [y for y in work if abs(y - m) <= 3 * s]
            if len(nw) == len(work) or len(nw) < 10:
                break
            work = nw
        m = sum(work) / len(work)
        s = (sum((y - m) ** 2 for y in work) / len(work)) ** 0.5
        return m, s

    def direction(path=None):
        """Guess the signal convention: 'absorbance' (peaks up from ~0
        baseline) or 'transmittance' (dips down from a high baseline)."""
        buf = _prep_buffer(path)
        if not buf:
            return "unknown"
        ys = sorted(y for _, y in buf)
        med = ys[len(ys) // 2]
        mid = (ys[0] + ys[-1]) / 2
        conv = "transmittance" if med > mid else "absorbance"
        return f"{conv} (baseline~{med:.4g}, range [{ys[0]:.4g}, {ys[-1]:.4g}])"

    def integrate(lo, hi, path=None):
        """Trapezoid integral of the (downsampled) curve over [lo, hi]."""
        buf = _prep_buffer(path, lo, hi)
        if len(buf) < 2:
            return {"integral": 0.0, "n_points": len(buf)}
        area = abs(sum((buf[i + 1][0] - buf[i][0]) * (buf[i + 1][1] + buf[i][1]) / 2
                       for i in range(len(buf) - 1)))
        return {"integral": area, "n_points": len(buf),
                "x_range": [buf[0][0], buf[-1][0]]}

    def pick_peaks(top_k=30, snr=6.0, gap=None, lo=None, hi=None, path=None):
        """Deterministic peak picking: sigma-clip noise, prominence filter,
        multiplet-aware clustering.  Returns one line per cluster:
        x_center, height, snr, sub_peaks (multiplicity), integral.
        Handles both absorbance (up) and transmittance (dip) conventions.
        """
        buf = _prep_buffer(path, lo, hi)
        if len(buf) < 5:
            return "<too few points>"
        xs = [x for x, _ in buf]
        ys = [y for _, y in buf]
        ys_sorted = sorted(ys)
        med = ys_sorted[len(ys_sorted) // 2]
        mid = (ys_sorted[0] + ys_sorted[-1]) / 2
        invert = med > mid  # transmittance-like: signals are dips
        sig = [-y for y in ys] if invert else ys
        base, sigma = _noise_sigma(sig)
        if sigma <= 0:
            # zero-baseline spectra (e.g. stick-ified 13C) have NO noise
            # floor: sigma=0 collapses the threshold to 1e-12 and reports
            # snr=999.0 everywhere, which reads as nonsense (mol_000003/
            # 000008).  Fall back to a fraction of the strongest signal.
            sigma = max((abs(v) for v in sig), default=0.0) * 1e-3 or 1e-12
        thr = max(float(snr) * sigma, 1e-12)

        # local maxima with prominence over a +/-W neighbourhood
        W = 25
        cands = []
        n = len(sig)
        for i in range(1, n - 1):
            if sig[i] <= sig[i - 1] or sig[i] < sig[i + 1]:
                continue
            lb = min(sig[max(0, i - W):i] or [sig[i]])
            rb = min(sig[i + 1:i + W + 1] or [sig[i]])
            prom = sig[i] - max(lb, rb)
            if prom >= thr and sig[i] - base >= thr:
                cands.append((prom, xs[i], sig[i]))
        # min-distance selection, strongest first
        cands.sort(key=lambda c: -c[0])
        min_pts = 3
        chosen = []
        for prom, x, y in cands:
            if any(abs(x - cx) <= min_pts * (abs(xs[1] - xs[0]) or 1e-12)
                   for _, cx, _ in chosen):
                continue
            chosen.append((prom, x, y))
        chosen.sort(key=lambda c: c[1])

        # cluster nearby peaks (multiplet lines share a cluster)
        span = abs(xs[-1] - xs[0]) or 1e-12
        dx = abs(xs[1] - xs[0]) or 1e-12
        if gap is not None:
            gap_x = abs(float(gap))
        else:
            gap_x = span * 0.005
            # wide-span STICK spectra (13C: span ~250 ppm, near-zero
            # baseline) are not multiplets: a span-scaled gap (~1.15 ppm)
            # chains distinct carbons 0.2-1.1 ppm apart into one cluster
            # and the signal count collapses (mol_000010: 11 reported vs
            # 18 real).  Detect stick data (median |y| ~ 0 vs tall sticks)
            # and shrink the gap to a few data spacings.
            abs_y = sorted(abs(v) for v in sig)
            med_abs = abs_y[len(abs_y) // 2]
            tallest = abs_y[-1] or 1e-12
            # exact-zero median = literal stick file (13C); IR absorbance
            # has continuum noise everywhere, so its median stays nonzero
            if span > 50 and med_abs <= 1e-12 * tallest:
                gap_x = max(6 * dx, span * 0.0005)
        clusters = []
        for prom, x, y in chosen:
            if clusters and abs(x - clusters[-1][-1][1]) <= gap_x:
                clusters[-1].append((prom, x, y))
            else:
                clusters.append([(prom, x, y)])

        rows = []
        for cl in clusters:
            tot = sum(y for _, _, y in cl) or 1e-12
            xc = sum(x * y for _, x, y in cl) / tot
            h = max(y for _, _, y in cl)
            # position of the TALLEST member: the weighted centroid of a
            # chained cluster (IR bands merged by gap-chaining) can sit on
            # empty space where no real band exists (mol_000005's "1641"
            # was a 1610-1654 envelope).  x_max always names a real peak.
            x_max = max(cl, key=lambda c: c[2])[1]
            x0, x1 = cl[0][1], cl[-1][1]
            pad = max(3 * dx, gap_x * 0.2)  # include peak tails in the area
            rows.append({
                "x": round(xc, 6), "x_max": round(x_max, 6),
                "height": round(h if not invert else -h, 6),
                "snr": round((h - base) / sigma, 1) if sigma > 0 else 999.0,
                "sub_peaks": len(cl),
                "integral": round(integrate(x0 - pad, x1 + pad)["integral"], 6),
                "span": [round(x0, 6), round(x1, 6)],
                "members": [round(mx, 6) for _, mx, _ in cl],
            })
        rows.sort(key=lambda r: -abs(r["height"]))
        rows = rows[:max(1, min(int(top_k), 100))]
        rows.sort(key=lambda r: r["x"])
        head_ = (f"# direction={'transmittance(dips)' if invert else 'absorbance(up)'}"
                 f" noise_sigma={sigma:.3g} threshold={thr:.3g} clusters={len(rows)}")
        lines = [head_, "x_center,x_max,height,snr,sub_peaks,integral,span_lo,span_hi,members_x"]
        for r in rows:
            mem = ";".join(f"{m:g}" for m in r["members"]) if r["sub_peaks"] > 1 else ""
            lines.append(f"{r['x']},{r['x_max']},{r['height']},{r['snr']},"
                         f"{r['sub_peaks']},{r['integral']},{r['span'][0]},"
                         f"{r['span'][1]},{mem}")
        return "\n".join(lines)

    def peaks(top_k=20, lo=None, hi=None, path=None):
        """Streaming top-k local maxima with x-separation, bounded memory.
        Noise floor: sigma-clip estimate (same as pick_peaks, with the
        zero-baseline fallback) — without it, baseline jitter (~1e-6)
        interleaves with real 13C sticks (~1e-1) and reads as signal."""
        top_k = max(1, min(int(top_k), MAX_ROWS))
        prev2 = prev1 = None
        heap: list[tuple[float, float]] = []  # (|y|, x) strongest-first pool
        for x, y in _points(path):
            if lo is not None and x < float(lo):
                continue
            if hi is not None and x > float(hi):
                continue
            if prev2 is not None and prev1 is not None and prev1[1] > prev2[1] and prev1[1] >= y:
                item = (abs(prev1[1]), prev1[0], prev1[1])
                if len(heap) < _PEAK_CANDIDATES:
                    heapq.heappush(heap, item)
                elif item > heap[0]:
                    heapq.heapreplace(heap, item)
            prev2, prev1 = prev1, (x, y)
        cand = sorted(((x, y) for _, x, y in heap), key=lambda p: -abs(p[1]))
        if cand:
            _, sigma = _noise_sigma([p[1] for p in cand] or [0.0])
            tallest = max(abs(p[1]) for p in cand)
            if sigma <= 0:
                sigma = tallest * 1e-3 or 1e-12
            floor = max(5 * sigma, 1e-3 * tallest)
            kept = [p for p in cand if abs(p[1]) >= floor]
            if kept:  # never return empty when candidates exist
                cand = kept
        xs = sorted(x for x, _ in cand)
        span = (xs[-1] - xs[0]) if len(xs) > 1 else 1.0
        min_sep = max(span / (top_k * 3), 1e-12)
        chosen: list[tuple[float, float]] = []
        for x, y in cand:
            if any(abs(x - cx) < min_sep for cx, _ in chosen):
                continue
            chosen.append((x, y))
            if len(chosen) >= top_k:
                break
        chosen.sort()
        return "\n".join(f"{x:.6g},{y:.6g}" for x, y in chosen) or "<no peaks>"

    _MASS = {"C": 12.0, "H": 1.00782503223, "N": 14.00307400443,
             "O": 15.99491461957, "S": 31.9720711744, "F": 18.99840316273,
             "Cl": 34.968852682, "Br": 78.9183376}

    def _ms_meta(path):
        """precursor, adduct, [(mz, intensity, formula)], element union.
        Duplicate rows (same m/z within 0.005 Da) are aggregated: summed
        intensities, first non-empty formula — otherwise the loss list
        prints the same loss several times and weak evidence looks repeated."""
        prec = adduct = None
        frags: list[tuple[float, float, str]] = []
        union: set[str] = set()
        for _, line in _iter(path):
            if line.startswith("#"):
                m = re.search(r"precursor_mz=([\d.]+)", line)
                if m:
                    prec = float(m.group(1))
                m = re.search(r"adduct=(\S+)", line)
                if m:
                    adduct = m.group(1)
                continue
            parts = line.split(",")
            if len(parts) < 2 or parts[0] == "mz":
                continue
            try:
                mz, inten = float(parts[0]), float(parts[1])
            except ValueError:
                continue
            formula = parts[2] if len(parts) > 2 else ""
            frags.append((mz, inten, formula))
            union |= set(re.findall(r"[A-Z][a-z]?", formula))
        agg: dict[float, list] = {}
        for mz, inten, formula in frags:
            key = round(mz / 0.005)
            if key not in agg:
                agg[key] = [mz, inten, formula]
            else:
                agg[key][1] += inten
                if not agg[key][2] and formula:
                    agg[key][2] = formula
        frags = [(mz, inten, formula) for mz, inten, formula in agg.values()]
        return prec, adduct, frags, union

    def formula_from_mass(neutral_mass=None, elements=None, tol_ppm=8.0,
                          top=5, path=None):
        """Enumerate molecular formulas matching a neutral monoisotopic mass.

        Defaults: neutral_mass from the file's annotated precursor
        ([M+H]+ minus 1.0073); elements from the fragment formula union.
        Hard filters: exact mass within tol_ppm, nitrogen rule, RDBE >= 0.
        Soft ranking follows the skill card's plausibility rules.
        Returns the best `top` candidates, best first.
        """
        prec, _, frags, union = _ms_meta(path)
        if neutral_mass is None:
            if prec is None:
                return "<error> no neutral_mass given and no precursor in header"
            neutral_mass = prec - 1.0073
        M = float(neutral_mass)
        if elements is None:
            els = sorted((union or {"C", "H", "N", "O"}) - {"H"}) + []
        else:
            # accept "CHNOS", "C,H,N,O,S", "C H N O S" alike: split into
            # element SYMBOLS, not on separators — "CHNOS" has none, and
            # separator-splitting silently dropped it to carbon-only
            # (mol_000008 lesson: returned C29H16 for a C21 molecule).
            els = sorted({e for e in re.findall(r"[A-Z][a-z]?", str(elements))
                          if e != "H"})
        els = [e for e in els if e in _MASS and e != "H"]
        if "C" not in els:
            els = ["C"] + els
        lim = {"N": 10, "O": 15, "S": 3, "F": 3, "Cl": 3, "Br": 3}
        cands = []
        heavy_els = [e for e in els if e != "C"]
        ranges = [range(0, lim.get(e, 0) + 1) for e in heavy_els]
        import itertools as _it
        nC_max = int(M // 12) + 1
        for counts in _it.product(*ranges):
            heavy = sum(_MASS[e] * n for e, n in zip(heavy_els, counts))
            if heavy > M + 0.5:
                continue
            nN = counts[heavy_els.index("N")] if "N" in heavy_els else 0
            for nC in range(1, nC_max + 1):
                rest = M - heavy - 12.0 * nC
                nH = int(round(rest / _MASS["H"]))
                if nH < 0 or nH > 2 * nC + 2 + nN + 2:
                    continue
                exact = 12.0 * nC + _MASS["H"] * nH + heavy
                ppm = abs(exact - M) / M * 1e6
                if ppm > tol_ppm:
                    continue
                if (round(M) % 2) != (nN % 2):  # nitrogen rule
                    continue
                rdbe = 1 + nC - nH / 2 + nN / 2
                if rdbe < 0:
                    continue
                pen = 0.0
                pen += max(0.0, nN / nC - 0.4) * 10
                pen += max(0.0, counts[heavy_els.index("O")] / nC - 1.0) * 10 if "O" in heavy_els else 0.0
                pen += max(0.0, rdbe / nC - 0.75) * 10
                pen += max(0.0, rdbe - M / 20) * 2
                pen += max(0.0, M / 30 - nC) * 2
                formula = f"C{nC}H{nH}" + "".join(
                    f"{e}{n if n > 1 else ''}" for e, n in zip(heavy_els, counts) if n)
                cands.append((round(pen + ppm / 10, 3), formula, round(exact, 4),
                              round(ppm, 2), round(rdbe, 1)))
        cands.sort()
        if not cands:
            return f"<no formula within {tol_ppm} ppm of {M:.4f} with elements {els}>"
        lines = [f"# neutral_mass={M:.4f} elements={els} tol={tol_ppm}ppm",
                 "formula, exact_mass, ppm_err, RDBE, penalty"]
        for pen, formula, exact, ppm, rdbe in cands[:max(1, min(int(top), 20))]:
            lines.append(f"{formula}, {exact}, {ppm}, {rdbe}, pen={pen}")
        return "\n".join(lines)

    def ms_overview(min_intensity=1.0, top_losses=10, path=None):
        """One-shot MS/MS fact sheet: precursor/adduct/neutral mass,
        element union (INCLUDES halogens/S), top fragments, and the top
        neutral losses matched against the loss table (+-0.05 Da).
        Deterministic — prefer this over re-deriving with grep/re.
        """
        prec, adduct, frags, union = _ms_meta(path)
        if not frags:
            return "<no mz,intensity[,formula] rows — not an MS/MS file?>"
        lines = []
        if prec is not None:
            lines.append(f"precursor_mz={prec} adduct={adduct} "
                         f"neutral_mass={prec - 1.0073:.4f}")
        else:
            lines.append("precursor_mz=<missing> — estimate from high-mass end")
        lines.append(f"element_union={','.join(sorted(union))}")
        frags_s = sorted(frags, key=lambda f: -f[1])
        lines.append(f"# top fragments (>= {min_intensity}% base):")
        lines.append("# mz, intensity, annotated_formula, dmz(mz-formula_mass) "
                     "— rows flagged (!) have an annotation inconsistent with "
                     "their own m/z; do NOT build scaffolds on them")

        def _fmass(f):
            mass = 0.0
            for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f or ""):
                if el not in _MASS:
                    return None
                mass += _MASS[el] * (int(n) if n else 1)
            return mass or None

        n_shown = 0
        for mz, inten, formula in frags_s:
            if inten < float(min_intensity):
                continue
            if n_shown >= 60:  # bound the output: an unbounded list blew
                # past the 4000-char tool cap mid-run (mol_000001 trace)
                lines.append(f"... <{sum(1 for _, i, _ in frags_s if i >= float(min_intensity)) - 60} more fragments truncated>")
                break
            dmz_s = ""
            fm = _fmass(formula)
            if fm:
                dmz = mz - fm
                ok = any(abs(dmz - off) <= 0.01
                         for off in (0.0, 1.0073, 2.0146))  # radical/protonations
                dmz_s = f", dmz={dmz:+.4f}{'' if ok else ' (!)'}"
            lines.append(f"{mz:.4f}, {inten:.4g}, {formula}{dmz_s}")
            n_shown += 1
        # nominal mass is NOT enough: many losses share it (28 = CO/C2H4/
        # CH2N; 31 = OCH3/CH5N).  Sorted by mass and matched CLOSEST-first,
        # then filtered by the element union; unmatched losses stay visible
        # so the model interprets them itself instead of trusting a label.
        LOSSES = sorted([
            (15.0235, "CH3"), (17.0027, "OH"), (17.0265, "NH3"),
            (18.0106, "H2O"), (27.0109, "HCN"), (27.9949, "CO"),
            (28.0187, "CH2N"), (28.0313, "C2H4"), (31.0184, "OCH3"),
            (31.0422, "CH5N"), (32.0262, "CH3OH"), (42.0106, "CH2CO"),
            (42.0470, "C3H6"), (43.9898, "CO2"), (44.0262, "C2H4O"),
            (46.0055, "CH2O2"), (46.0419, "C2H6O"), (56.0626, "C4H8"),
            (60.0211, "C2H4O2"), (63.9619, "SO2"), (79.9568, "SO3"),
        ])

        def _loss_plausible(name):
            # a loss containing elements absent from the element union is
            # a mislabel, not a loss (mol_000009: 63.97 Da was Cl-bearing,
            # not SO2 — the file has no S).  H is exempt: formulas often
            # omit it.  Unknown union => allow everything.
            if not union:
                return True
            need = set(re.findall(r"[A-Z][a-z]?", name)) - {"H"}
            return need <= union

        if prec is not None:
            hits = []
            unmatched = []
            for mz, inten, formula in frags_s:
                loss = prec - mz
                if loss < 2.0:
                    continue
                best = None
                for lm, name in LOSSES:
                    d = abs(loss - lm)
                    if d <= 0.05 and _loss_plausible(name):
                        if best is None or d < best[0]:
                            best = (d, loss, name)
                if best is not None:
                    hits.append((inten, round(best[1], 3), best[2], mz, formula))
                else:
                    unmatched.append((inten, round(loss, 3), mz, formula))
            hits.sort(key=lambda h: -h[0])
            lines.append("# top neutral losses (precursor - fragment), "
                         "closest-match within +-0.05 Da:")
            for inten, loss, name, mz, formula in hits[:max(1, min(int(top_losses), 30))]:
                lines.append(f"-{loss} {name} (frag {mz:.4f} {formula}, int {inten:.4g})")
            unmatched.sort(key=lambda h: -h[0])
            if unmatched:
                lines.append("# intense losses with NO table match — interpret "
                             "these yourself, they often carry the real story:")
                for inten, loss, mz, formula in unmatched[:5]:
                    lines.append(f"-{loss} ? (frag {mz:.4f} {formula}, int {inten:.4g})")
        return "\n".join(lines)

    def proton_budget(top_k=40, snr=6.0, expected_h=None, path=None):
        """Deterministic 1H proton budget from pick_peaks clusters:
        each cluster's integral normalised to an estimated proton count.
        Unit = median/k grid search with an Occam tie-break (a plain median
        collapses on CH2-dominated spectra — mol_000002: 12.4H for 25H).
        Optional expected_h (e.g. the MS formula H count) breaks k ties
        toward the matching total: symmetric molecules are undecidable
        from the spectrum alone (mol_000013: 6H vs 12H both fit).
        1H-NMR ONLY: refuses non-1H targets by x-range.
        Report the per-cluster table AND the estimated total H.
        """
        st = stats(path=path)
        xr = st.get("x_range") if isinstance(st, dict) else None
        if xr and xr[1] is not None and float(xr[1]) > 30.0:
            return (f"<proton_budget is 1H-NMR-only; this file spans "
                    f"x={xr[0]:g}..{xr[1]:g} (IR wavenumbers or 13C ppm) — "
                    f"check the TARGET path>")
        text = pick_peaks(top_k=top_k, snr=snr, path=path)
        rows = []
        for ln in str(text).splitlines():
            if re.match(r"^\d", ln):
                p = ln.split(",")
                # columns: x_center,x_max,height,snr,sub_peaks,integral,...
                rows.append((float(p[0]), float(p[2]), int(float(p[4])),
                             float(p[5])))
        if not rows:
            return "<no clusters>"
        ints = sorted(r[3] for r in rows if r[3] > 0)
        if not ints:
            return "<zero integrals>"
        # candidate units: median/k for k=1..12 (a CH2-dominated spectrum
        # puts the median at 2H, tert-butyl clusters at 9H, so the true
        # 1H unit is often a FRACTION of the median), each polished by a
        # local grid search.  Score = L1 distance of every cluster to its
        # nearest integer proton count + a small sub-1H penalty.
        # Selection is OCCAM: the smallest k within 15% of the best score
        # wins — otherwise noisy spectra overfit to tiny units (k=5
        # "fitting" a 6-cluster noise file by a 6% margin).  With
        # expected_h given, the in-tolerance candidate whose TOTAL H is
        # closest to it wins instead (symmetry is invisible to residuals).
        med = ints[len(ints) // 2]

        def _score(u):
            s = sum(abs(v / u - round(v / u)) for v in ints)
            return s + 0.05 * sum(1 for v in ints if v / u < 0.6)

        scored = []
        for k in range(1, 13):
            u0 = med / k
            u = min((u0 * (1 + 0.004 * j) for j in range(-20, 21)), key=_score)
            scored.append((_score(u), k, u))
        best = min(s for s, _, _ in scored)
        pool = sorted((k, u) for s, k, u in scored if s <= best * 1.15 + 0.05)
        unit = pool[0][1]
        if expected_h is not None:
            try:
                eh = float(expected_h)
                total_i = sum(ints)
                unit = min(pool, key=lambda ku: (abs(total_i / ku[1] - eh),
                                                 ku[0]))[1]
            except (TypeError, ValueError):
                pass
        lines = ["# unit_integral(median/k grid-searched)=%.6g" % unit,
                 "x_ppm, height, sub_peaks, integral, est_H"]
        total = 0.0
        for x, hgt, sub, integ in rows:
            est = integ / unit if unit > 0 else 0.0
            total += est
            lines.append(f"{x:.4f}, {hgt:.6g}, {sub}, {integ:.6g}, ~{est:.1f}H")
        alt = ""
        if expected_h is None and len(pool) > 1:
            alts = [f"~{sum(ints) / u:.0f}H(k={k})" for k, u in pool
                    if abs(u - unit) > 1e-12]
            if alts:
                alt = ("; alternative units fit equally well: "
                       + ", ".join(alts[:3])
                       + " — pass expected_h=<MS formula H> to disambiguate")
        lines.append(
            f"# clusters={len(rows)} estimated_total_H={total:.1f} "
            f"(if this is far BELOW the MS formula H count, suspect missing "
            f"signals or a failed normalisation — do NOT silently assume "
            f"exchangeable H; a ~2x deficit means unit collapse, re-check "
            f"per-cluster ratios){alt}")
        return "\n".join(lines)

    return {
        "TARGET": target,
        "head": head,
        "grep": grep,
        "count": count,
        "stats": stats,
        "hsqc_correlations": hsqc_correlations,
        "hmbc_correlations": hmbc_correlations,
        "cosy_correlations": cosy_correlations,
        "window": window,
        "points": points,
        "peaks": peaks,
        "pick_peaks": pick_peaks,
        "integrate": integrate,
        "direction": direction,
        "formula_from_mass": formula_from_mass,
        "ms_overview": ms_overview,
        "proton_budget": proton_budget,
        "json": json,
        "math": math,
        "re": re,
        "statistics": statistics,
    }
