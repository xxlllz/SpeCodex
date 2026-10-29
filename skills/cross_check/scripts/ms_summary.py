"""MS/MS summary: precursor, neutral formula, formula enumeration, losses.

Finished tool for SKILL.md section 1. Run it once and report its table:

    python3 skill/scripts/ms_summary.py MS.csv [--neutral-mass M] [--elements CHNOS]
                                        [--tol-ppm 8] [--top 15]

Prints:
  - precursor = highest m/z ion >= PREC_MIN (0.5%) of base ([M+H]+), neutral mass,
    the file's formula for that row in Hill order, and its RDBE; when a weak
    ion (>= 0.1% of base) sits exactly C4H8 (56.0626) above it, that ion is
    the real [M+H]+ of a tert-butyl ester/Boc compound whose precursor lost
    isobutene in the source (2/2 such dev cases; no other loss does this);
  - formulas within --tol-ppm of the neutral mass (elements = union of the
    formula column unless --elements is given), nitrogen rule applied;
  - the --top (30) most intense fragments: m/z, % base, ion formula
    recomputed from m/z as a sub-formula of [M+H]+, its RDBE, the file's
    annotation in Hill order, the neutral loss from the precursor and its
    composition ([M+H]+ minus the ion), with common loss names.
These files contain no isotope envelope (no M+1/M+2 rows).
"""
import argparse
import csv
import itertools
import re
import sys

PROTON = 1.007276
ELECTRON = 0.000549
MASS = {"C": 12.0, "H": 1.00782503223, "N": 14.00307400443, "O": 15.99491461957,
        "S": 31.9720711744, "F": 18.99840316273, "Cl": 34.968852682, "Br": 78.9183376,
        "P": 30.97376199842, "I": 126.904473}
PREC_MIN = 0.005   # [M+H]+ can be weak: at 1% of base some precursors were missed
#                    (a fragment taken instead); 0.5% is right on all development
#                    cases (formula column of that row)
LIMIT = {"N": 10, "O": 15, "S": 3, "F": 6, "Cl": 4, "Br": 3, "P": 2, "I": 2}
HALOGEN = {"F", "Cl", "Br", "I"}
LOSSES = {"CH3": 15.0235, "NH3": 17.0265, "H2O": 18.0106, "HF": 20.0062, "HCN": 27.0109,
          "CO": 27.9949, "C2H4": 28.0313, "CH2O": 30.0106, "OCH3/CH3OH-H": 31.0184,
          "CH5N": 31.0422, "CH3OH": 32.0262, "HCl": 35.9767, "C3H6": 42.0470,
          "CH2CO": 42.0106, "CONH": 43.0058, "CO2": 43.9898, "C2H4O": 44.0262,
          "C4H8": 56.0626, "SO2": 63.9619, "C2H4O2": 60.0211, "SO3": 79.9568,
          "HBr": 79.9262, "C5H8O": 84.0575, "C5H8O2 (Boc)": 100.0524}


def parse(formula):
    counts = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula or ""):
        counts[el] = counts.get(el, 0) + int(n or 1)
    return counts


def hill(counts):
    order = ["C", "H"] + sorted(e for e in counts if e not in ("C", "H"))
    return "".join(e + (str(counts[e]) if counts[e] > 1 else "") for e in order
                   if counts.get(e))


def rdbe(counts):
    x = sum(counts.get(e, 0) for e in HALOGEN)
    return counts.get("C", 0) - (counts.get("H", 0) + x) / 2 + counts.get("N", 0) / 2 + 1


def mono(counts):
    return sum(MASS[e] * n for e, n in counts.items() if e in MASS)


def enumerate_formulas(mass, elements, tol_ppm=8.0, ion=False):
    """Neutral (or singly charged cation, ion=True) formulas within tol_ppm."""
    els = [e for e in elements if e in MASS and e not in ("C", "H")]
    out = []
    for combo in itertools.product(*[range(LIMIT.get(e, 0) + 1) for e in els]):
        heavy = sum(MASS[e] * n for e, n in zip(els, combo))
        target = mass + (ELECTRON if ion else 0.0)
        if heavy > target + 0.5:
            continue
        n_n = combo[els.index("N")] if "N" in els else 0
        n_x = sum(n for e, n in zip(els, combo) if e in HALOGEN)
        for n_c in range(0 if ion else 1, int(target // 12) + 2):
            n_h = int(round((target - heavy - 12.0 * n_c) / MASS["H"]))
            if n_h < 0 or n_h + n_x > 2 * n_c + n_n + 3:
                continue
            exact = 12.0 * n_c + MASS["H"] * n_h + heavy - (ELECTRON if ion else 0.0)
            ppm = abs(exact - mass) / mass * 1e6
            if ppm > tol_ppm:
                continue
            if not ion and (round(mass) % 2) != (n_n % 2):
                continue                       # nitrogen rule (neutral)
            counts = {"C": n_c, "H": n_h, **{e: n for e, n in zip(els, combo) if n}}
            r = rdbe(counts) - (0.5 if ion else 0.0)
            if r < -0.5:
                continue
            out.append((round(ppm, 2), hill(counts), round(exact, 4), r))
    return sorted(out)


def ion_formula(mz, prec, tol_ppm=5.0):
    """Closest sub-formula of the [M+H]+ composition for a cation at mz."""
    els = [e for e in prec if e in MASS and e != "H"]
    best = None
    for combo in itertools.product(*[range(prec[e] + 1) for e in els]):
        heavy = dict(zip(els, combo))
        m = sum(MASS[e] * n for e, n in heavy.items()) - ELECTRON
        n_h = int(round((mz - m) / MASS["H"]))
        if n_h < 0 or n_h > prec.get("H", 0):
            continue
        err = abs(m + n_h * MASS["H"] - mz) / mz * 1e6
        if err <= tol_ppm and (best is None or err < best[0]):
            best = (err, {**heavy, "H": n_h})
    return {e: n for e, n in best[1].items() if n} if best else {}


def load(path):
    with open(path, newline="") as fh:
        return [(float(r["mz"]), float(r["intensity"]), r.get("formula", "") or "")
                for r in csv.DictReader(fh)]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("path")
    ap.add_argument("--neutral-mass", type=float)
    ap.add_argument("--elements")
    ap.add_argument("--tol-ppm", type=float, default=8.0)
    ap.add_argument("--top", type=int, default=30)
    a = ap.parse_args(argv)
    peaks = load(a.path)
    base = max(i for _, i, _ in peaks)
    strong = sorted((p for p in peaks if p[1] >= PREC_MIN * base), key=lambda p: -p[0])
    pmz, pint, pform = strong[0]
    weak = [p for p in peaks if abs(p[0] - pmz - 56.0626) <= 0.005 and p[1] >= 0.001 * base]
    if weak:
        print(f"# weak ion {weak[0][0]:.4f} ({100 * weak[0][1] / base:.2f}% of base) = "
              f"{pmz:.4f} + C4H8: the real [M+H]+ (tert-butyl ester/Boc lost isobutene)")
        pmz, pint, pform = weak[0]
    neutral = a.neutral_mass if a.neutral_mass is not None else pmz - PROTON
    file_counts = parse(pform)
    elements = sorted(set(re.findall(r"[A-Z][a-z]?", a.elements)) if a.elements else
                      {e for _, _, f in peaks for e in parse(f)} | {"C", "H"})
    print(f"# {len(peaks)} rows; precursor [M+H]+ {pmz:.4f} ({100 * pint / base:.1f}% of base)")
    print(f"# neutral mass {neutral:.4f}; file formula of that row {hill(file_counts) or '-'}"
          f" (calc {mono(file_counts):.4f}, RDBE {rdbe(file_counts):g})")
    print(f"# other high-m/z ions >={100 * PREC_MIN:g}%:", [(round(m, 4), f) for m, _, f in strong[1:4]])
    print(f"# elements {elements}; neutral formulas within {a.tol_ppm} ppm:")
    found = enumerate_formulas(neutral, elements, a.tol_ppm)
    for ppm, f, exact, r in found[:8]:
        print(f"  {f:16s} {exact:10.4f}  {ppm:5.2f} ppm  RDBE {r:g}")
    if not found:
        print("  <none>")
    # parent formula: the file formula of the precursor row when it fits the
    # neutral mass (all development cases with the C4H8 rule), else the best enumerated formula
    fits = file_counts and abs(mono(file_counts) - neutral) / neutral * 1e6 <= a.tol_ppm
    parent = file_counts if fits else (parse(found[0][1]) if found else {})
    print(f"# parent formula used for losses: {hill(parent) or '-'}"
          f" ({'file formula' if fits else 'enumeration'})")
    print("# no isotope envelope is simulated in these files: do not look for M+1/M+2")
    print("# fragment ion formulas are recomputed from m/z as sub-formulas of [M+H]+"
          " (+-5 ppm); the file's formula column is often off by 1-3 H;"
          " ion RDBE x.5 = even-electron ion, integer = radical ion")
    prec = dict(parent)
    prec["H"] = prec.get("H", 0) + 1
    print("mz,pct_base,ion_formula,ion_rdbe,file_formula,loss_da,loss_composition")
    for mz, inten, f in sorted(sorted(peaks, key=lambda p: -p[1])[:a.top], key=lambda p: -p[0]):
        ion = ion_formula(mz, prec)
        loss = pmz - mz
        comp = ({e: prec.get(e, 0) - ion.get(e, 0) for e in prec} if ion else {})
        named = [n for n, m in LOSSES.items() if abs(m - loss) <= 0.01]
        loss_txt = hill({e: n for e, n in comp.items() if n}) if ion and loss > 0.5 else ""
        if named:
            loss_txt += f" ({'/'.join(named)})"
        r = f"{rdbe(ion):g}" if ion else ""
        print(f"{mz:.4f},{100 * inten / base:.1f},{hill(ion) or '?'},{r},"
              f"{hill(parse(f)) if f else ''},{loss:.4f},{loss_txt}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
