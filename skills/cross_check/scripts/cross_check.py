"""Cross-spectrum reconciliation from the raw spectra (deterministic).

    python3 skill/scripts/cross_check.py [--formula C12H21NO3] [--json cross_check.json]

Runs the SAME functions the single-spectrum analyzers use (hnmr_analyze.py,
cnmr_lines.py, grid_peaks.py, ms_summary.py in this folder; their source is
in the skill card) on the files in spectra/, maps each file to its kind with
reports.json, and reconciles them:
  1. formula (argument, else the MS precursor row), DBE, formula H;
  2. 1H clusters integrated with --total-h = formula H; H budget;
  3. HSQC carbons and their H sites; the CH3/CH2/CH class of each carbon
     from the nH of the 1H clusters at its H sites;
  4. exchangeable-H candidates: 1H clusters inside the HSQC 1H coverage
     with no HSQC H site within H_TOL ppm;
  5. 13C lines, C-F multiplets merged (n F from the formula), quaternary
     carbons = merged lines - HSQC carbons;
  6. methyl_attachment: the atom each HSQC CH3 most likely sits on, from
     its 13C/1H shift pair (methyl_site; dev-set ranges in its docstring);
  7. sp2_h_excess: 1H clusters at >= 5.5 ppm whose nH exceeds the number of
     sp2 HSQC carbons owning them: the extra H is an NH/OH hidden under
     the aromatic envelope OR a second equivalent CH (symmetric ring);
  8. fragments: blocks proved by several spectra together (fragment_rules;
     precision on the development set in FRAGMENT_RULES). strength "fixed" =
     never wrong on dev: every candidate must contain it; "likely" = a score
     penalty when missing;
  9. ms_pieces: heavy-atom compositions (H ignored) of the 12 strongest MS
     fragment ions (>= 10% of base, >= 3 heavy atoms) and of their neutral
     losses, with intensity: a correct structure can cut each one off as a
     connected piece through ONE acyclic single bond far more often than a
     wrong one (dev: vs positional isomers 267:13 pairs, vs wrong predictions
     35:5); verify_candidate.ms_piece_fraction scores it;
 10. disagreements with the numbers the analyzer reports state.
A merged 13C count above the formula carbon count is flagged
(carbon_count.unreliable): it is then no lower bound on carbon classes.
"""
import argparse
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cnmr_lines  # noqa: E402
import grid_peaks  # noqa: E402
import hnmr_analyze  # noqa: E402
import ms_summary  # noqa: E402

H_TOL = 0.06      # ppm: a 1H cluster and an HSQC H site are the same proton
SP2_C = 95.0      # ppm: protonated carbons above this are sp2 CH


# name, SMARTS, strength, dev precision (fired / correct on the development set)
FRAGMENT_RULES = {
    "tBu-O": ("[CH3]C([CH3])([CH3])O", "fixed", "12/12"),
    "tBu on O/N (C4H8 loss)": ("[CH3]C([CH3])([CH3])[O,N]", "fixed", "11/11"),
    "ketone/aldehyde C=O": ("[#6][CX3](=O)[#1,#6]", "fixed", "18/18"),
    "internal/terminal alkyne": ("C#C", "fixed", "8/8"),
    "THP on N/O": ("[CH1]1([#7,#8])OCCCC1", "fixed", "1/1"),
    "aryl/vinyl F": ("[c,$(C=*)]F", "likely", "25/26"),
    "O-CH3": ("[CH3][OX2]", "likely", "33/35"),
    "N-CH3 or CH3SO2": ("[CH3][#7,$([#16](=O)=O)]", "likely", "31/38"),
    "sp3 CF2/CF3": ("[CX4](F)F", "fixed", "18/18"),
}


def ms_losses(path):
    """[(neutral loss from the precursor, intensity / base)] of an MS/MS file."""
    peaks = ms_summary.load(path)
    base = max(i for _, i, _ in peaks)
    pmz = max((p for p in peaks if p[1] >= ms_summary.PREC_MIN * base), key=lambda p: p[0])[0]
    weak = [p for p in peaks if abs(p[0] - pmz - 56.0626) <= 0.005 and p[1] >= 0.001 * base]
    if weak:      # same rule as ms_summary: the real [M+H]+ of a Boc / t-Bu ester
        pmz = weak[0][0]
    return [(pmz - mz, i / base) for mz, i, _ in peaks]


def _loss(losses, mass, tol=0.005, min_rel=0.02):
    return any(abs(d - mass) <= tol and r >= min_rel for d, r in losses)


def fragment_rules(classes, merged, losses, methyls, cf):
    """[(rule name, evidence)] for the FRAGMENT_RULES that fire."""
    out = []
    allc = [e for v in classes.values() for e in v]
    hs_c = [e["c_ppm"] for e in allc]
    quats = [c for c in merged if all(abs(c - h) > 1.0 for h in hs_c)]
    tbu = [e for e in classes.get("CH3", []) if 26.5 <= e["c_ppm"] <= 29.5
           and (e.get("cluster_nH") or 0) >= 9 and 1.3 <= e["h_ppm"][0] <= 1.6]
    tbu_q = [c for c in quats if 78 <= c <= 84] if tbu else []
    if tbu and tbu_q:
        out.append(("tBu-O", f"9H CH3 {tbu[0]['c_ppm']} + quaternary {tbu_q[0]}"))
    tbu_xq = [c for c in quats if 45 <= c <= 85]       # O-/N-C(CH3)3 quaternary
    if tbu and tbu_xq and _loss(losses, 56.0626, min_rel=0.05):
        # an aryl tert-butyl (quaternary ~34 ppm) also loses C4H8: require the
        # O/N-bound quaternary carbon (45-85 ppm)
        out.append(("tBu on O/N (C4H8 loss)", f"9H CH3 + quaternary {tbu_xq[0]} + C4H8 loss >= 5%"))
    if any(c >= 195 for c in merged):
        out.append(("ketone/aldehyde C=O", f"13C {max(merged)}"))
    sp = sorted((c for c in quats if 78 <= c <= 96 and not (tbu_q and c in tbu_q)), reverse=True)
    if len(sp) >= 2 and sp[0] >= 85 and sp[0] - sp[1] <= 12:
        out.append(("internal/terminal alkyne", f"non-protonated 13C {sp[0]} / {sp[1]}"))
    anom = [e for e in allc if 82 <= e["c_ppm"] <= 92 and 5.3 <= e["h_ppm"][0] <= 6.1]
    och2 = [e for e in allc if 60 <= e["c_ppm"] <= 72 and any(3.4 <= h <= 4.2 for h in e["h_ppm"])]
    if anom and och2 and _loss(losses, 84.0575):
        out.append(("THP on N/O", f"CH {anom[0]['c_ppm']}/{anom[0]['h_ppm'][0]} + O-CH2 "
                    f"{och2[0]['c_ppm']} + C5H8O loss"))
    for e in methyls:
        if e["attached_to"] == "O":
            out.append(("O-CH3", f"CH3 {e['c_ppm']}/{e['h_ppm']}"))
        if e["attached_to"] == "N or SO2":
            out.append(("N-CH3 or CH3SO2", f"CH3 {e['c_ppm']}/{e['h_ppm']}"))
    for c, lab, j, _n in cf:
        if lab == "1J" and 150 <= c <= 168 and 235 <= j <= 260:
            out.append(("aryl/vinyl F", f"1J C-F {j} Hz at {c}"))
        if lab == "1J" and 230 <= j <= 290 and ((_n >= 4 and 100 <= c <= 130)
                                                 or (_n == 3 and 100 <= c <= 125)):
            out.append(("sp3 CF2/CF3", f"1J C-F {j} Hz {_n}-line multiplet at {c}"))
    seen, uniq = set(), []
    for name, ev in out:
        if name not in seen:
            seen.add(name)
            uniq.append((name, ev))
    return uniq


def ms_pieces(path, formula, top=12, min_rel=0.10):
    """[{"heavy": "C7N1", "intensity": 0.8, "from": "ion 120.08" | "loss"}]."""
    peaks = ms_summary.load(path)
    base = max(i for _, i, _ in peaks)
    prec = ms_summary.parse(formula or "")
    if not prec:
        return []
    prec["H"] = prec.get("H", 0) + 1
    out = []
    strong = sorted((p for p in peaks if p[1] >= min_rel * base), key=lambda p: -p[1])[:top]
    for mz, inten, _ in strong:
        ion = ms_summary.ion_formula(mz, prec)
        if not ion:
            continue
        loss = {e: prec.get(e, 0) - ion.get(e, 0) for e in prec}
        if sum(v for k, v in loss.items() if k != "H" and v > 0) < 2:
            continue      # precursor, H2O/NH3/HF loss ions: not a skeletal cleavage
        for comp, src in ((ion, f"ion {mz:.4f}"), (loss, f"loss from {mz:.4f}")):
            heavy = {k: v for k, v in comp.items() if k != "H" and v > 0}
            if sum(heavy.values()) >= 3:
                out.append({"heavy": "".join(f"{k}{heavy[k]}" for k in sorted(heavy)),
                            "intensity": round(inten / base, 3), "from": src})
    return out


def methyl_site(c, h):
    """Most likely attachment of a CH3 at 13C c / 1H h.

    Ranges from the development set (cross-check CH3 rows vs the true
    attachment): O-CH3 51-58 / 3.3-4.0; N-CH3 (amine, amide, azole N) and
    CH3SO2 27-42 / 2.3-4.2; C(sp2)-CH3, CH3C(=O) and CH3S 13-26 / 2.1-2.8;
    C(sp3)-CH3 below 2.0 ppm 1H (3-31 ppm 13C).
    """
    if 45 <= c <= 62 and h >= 3.0:
        return "O"
    if 26 <= c <= 45 and h >= 2.2:
        return "N or SO2"
    if c < 27 and 2.0 <= h <= 2.9:
        return "C(sp2), C(=O) or S"
    if h < 2.0:
        return "C(sp3)"
    return "unresolved"


def files_by_kind(reports_path="reports.json", spectra="spectra"):
    reports = json.load(open(reports_path))
    names = {os.path.splitext(n)[0]: os.path.join(spectra, n) for n in os.listdir(spectra)}
    out, facts = {}, {}
    for r in reports:
        sid = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(r.get("spectrum_id", "")))
        kind = str(r.get("kind", "")).lower()
        if sid in names:
            out[kind] = names[sid]
            facts[kind] = r.get("facts") or {}
    return out, facts


def hsqc_sites(path):
    """[(carbon ppm, [H site ppm, ...])] and the 1H coverage of the file."""
    data = grid_peaks.load(path, "h_ppm", "c_ppm")
    if grid_peaks.is_raster(data[:, 0]) and grid_peaks.is_raster(data[:, 1]):
        rows, _ = grid_peaks.peaks(data)
    else:
        rows = [(x, y, v) for x, y, v in data]
    carbons = []
    for g in grid_peaks._groups([r[1] for r in rows], grid_peaks.C_SAME):
        c = sum(rows[i][1] for i in g) / len(g)
        sites = [sum(rows[g[k]][0] for k in hg) / len(hg)
                 for hg in grid_peaks._groups([rows[i][0] for i in g], grid_peaks.H_SPLIT)]
        carbons.append((round(c, 2), [round(h, 3) for h in sites]))
    return sorted(carbons), (float(data[:, 0].min()), float(data[:, 0].max()))


def carbon_lines(path, n_f):
    x, y = cnmr_lines.load(path)
    found = cnmr_lines.lines(x, y)
    ppm = [p for p, _ in found]
    multi = cnmr_lines.cf_multiplets(__import__("numpy").array(ppm), 125.0) if n_f else []
    used = {i for _, g, _, _ in multi for i in g}
    merged = sorted([round(p, 2) for i, p in enumerate(ppm) if i not in used]
                    + [round(c, 2) for c, _, _, _ in multi], reverse=True)
    return ppm, merged, [(round(c, 2), lab, j, len(g)) for c, g, lab, j in multi]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--formula")
    ap.add_argument("--json")
    a = ap.parse_args(argv)
    paths, facts = files_by_kind()
    out = {"files": paths}
    formula = a.formula
    if not formula and "ms" in paths:
        peaks = ms_summary.load(paths["ms"])
        base = max(i for _, i, _ in peaks)
        top = max((p for p in peaks if p[1] >= ms_summary.PREC_MIN * base), key=lambda p: p[0])
        weak = [p for p in peaks if abs(p[0] - top[0] - 56.0626) <= 0.005 and p[1] >= 0.001 * base]
        top = weak[0] if weak else top
        formula = ms_summary.hill(ms_summary.parse(top[2]))
    counts = ms_summary.parse(formula or "")
    out["formula"], out["dbe"] = formula, ms_summary.rdbe(counts) if counts else None
    formula_h, n_f = counts.get("H"), counts.get("F", 0)

    clusters = []
    if "hnmr" in paths:
        res = hnmr_analyze.analyze(paths["hnmr"], total_h=formula_h)
        free = hnmr_analyze.analyze(paths["hnmr"])
        clusters = res["clusters"]
        out["h_budget"] = {"formula_h": formula_h, "integral_total_fitted": res["total_h"],
                           "integral_total_free_unit": free["total_h"],
                           "difference": None if formula_h is None else res["total_h"] - formula_h}
        out["hnmr_clusters"] = [{k: c[k] for k in ("centre_ppm", "range_ppm", "nH", "multiplicity", "J_Hz")}
                                for c in clusters]

    def cluster_at(h):
        hit = [c for c in clusters if c["range_ppm"][0] - H_TOL <= h <= c["range_ppm"][1] + H_TOL]
        return min(hit, key=lambda c: abs(c["centre_ppm"] - h)) if hit else None

    hsqc_carbons = []
    if "hsqc" in paths:
        hsqc_carbons, cov = hsqc_sites(paths["hsqc"])
        classes = {"CH3": [], "CH2": [], "CH": [], "unresolved": []}
        for c, sites in hsqc_carbons:
            sp2 = c >= SP2_C
            if len(sites) == 2:
                # two H sites on one carbon: diastereotopic CH2 (sp3) or two
                # overlapped CH carbons (sp2 carbons carry at most one H here)
                label = "CH" if sp2 else "CH2"
                classes[label].append({"c_ppm": c, "h_ppm": sites, "why":
                                       "two H sites; sp2: two overlapped CH carbons"
                                       if sp2 else "two H sites (diastereotopic)"})
                continue
            cl = cluster_at(sites[0])
            n = cl["nH"] if cl else None
            shared = cl is not None and sum(
                1 for c2, s2 in hsqc_carbons for h in s2 if cluster_at(h) is cl) > 1
            if shared or n is None:
                label, why = "unresolved", ("1H cluster shared by several HSQC carbons"
                                            if shared else "no 1H cluster at this H")
            elif sp2:
                label, why = "CH", f"sp2 carbon: {n} equivalent CH" if n > 1 else "nH 1"
            elif n % 3 == 0:
                label, why = "CH3", f"{n // 3} equivalent CH3" if n > 3 else "nH 3"
            elif n == 2:
                label, why = "CH2", "nH 2 (or two equivalent CH)"
            elif n == 1:
                label, why = "CH", "nH 1"
            else:
                label, why = "unresolved", f"nH {n}"
            classes[label].append({"c_ppm": c, "h_ppm": sites, "cluster_nH": n, "why": why})
        out["carbon_classes"] = classes
        out["hsqc_1h_coverage"] = [round(cov[0], 2), round(cov[1], 2)]
        all_sites = [h for _, s in hsqc_carbons for h in s]
        out["exchangeable_h"] = [
            {"h_ppm": cl["centre_ppm"], "nH": cl["nH"], "multiplicity": cl["multiplicity"],
             "likely": "NH2" if cl["nH"] == 2 else ("NH/OH/COOH" if cl["nH"] == 1 else "NH/OH")}
            for cl in clusters
            if cov[0] - 0.02 <= cl["centre_ppm"] <= cov[1] + 0.02
            and not any(cl["range_ppm"][0] - H_TOL <= h <= cl["range_ppm"][1] + H_TOL
                        for h in all_sites)]
        out["outside_hsqc_coverage_1h"] = [cl["centre_ppm"] for cl in clusters
                                           if not cov[0] - 0.02 <= cl["centre_ppm"] <= cov[1] + 0.02]
        out["methyl_attachment"] = [
            {"c_ppm": e["c_ppm"], "h_ppm": e["h_ppm"][0], "n_CH3": (e.get("cluster_nH") or 3) // 3,
             "attached_to": methyl_site(e["c_ppm"], e["h_ppm"][0])} for e in classes["CH3"]]
        excess = []
        for cl in clusters:
            if cl["centre_ppm"] < 5.5:
                continue
            owners = [c for c, s2 in hsqc_carbons
                      if any(cl["range_ppm"][0] - H_TOL <= h <= cl["range_ppm"][1] + H_TOL for h in s2)]
            if owners and all(c >= SP2_C for c in owners) and cl["nH"] > len(owners):
                excess.append({"h_ppm": cl["centre_ppm"], "nH": cl["nH"], "sp2_carbons": owners,
                               "extra_h": cl["nH"] - len(owners),
                               "options": "NH/OH under the aromatic envelope (true in 43/112 dev cases) or equivalent CH"})
        out["sp2_h_excess"] = excess

    if "cnmr" in paths:
        raw, merged, multi = carbon_lines(paths["cnmr"], n_f)
        out["carbon_count"] = {"raw_lines": len(raw), "merged": len(merged),
                               "cf_multiplets": multi, "formula_c": counts.get("C"),
                               "merged_shifts": merged}
        if hsqc_carbons:
            out["carbon_count"]["quaternary_estimate"] = len(merged) - len(hsqc_carbons)
        if counts.get("C") and len(merged) > counts["C"]:
            out["carbon_count"]["unreliable"] = (
                f"{len(merged)} merged lines > {counts['C']} formula C: some splittings "
                "(C-F or close pairs) were not merged; not a lower bound on carbon classes")

    if "ms" in paths and formula:
        out["ms_pieces"] = ms_pieces(paths["ms"], formula)
    if "hsqc" in paths and "cnmr" in paths:
        losses = ms_losses(paths["ms"]) if "ms" in paths else []
        out["fragments"] = [
            {"name": name, "smarts": FRAGMENT_RULES[name][0], "strength": FRAGMENT_RULES[name][1],
             "dev_precision": FRAGMENT_RULES[name][2], "evidence": ev}
            for name, ev in fragment_rules(out["carbon_classes"], out["carbon_count"]["merged_shifts"],
                                           losses, out.get("methyl_attachment") or [],
                                           out["carbon_count"]["cf_multiplets"])]

    conflicts = []

    def compare(kind, key, ours, label):
        theirs = facts.get(kind, {}).get(key)
        if isinstance(theirs, (int, float)) and ours is not None and abs(theirs - ours) > 0.5:
            conflicts.append({"between": f"{kind} report / raw recompute", "fact": label,
                              "report": theirs, "recomputed": ours})
    compare("hnmr", "hnmr_total_integration", out.get("h_budget", {}).get("integral_total_fitted"),
            "total 1H integration")
    compare("cnmr", "cnmr_signal_count", out.get("carbon_count", {}).get("raw_lines"), "13C line count")
    compare("hsqc", "protonated_carbon_count", len(hsqc_carbons) if "hsqc" in paths else None,
            "HSQC protonated carbons")
    ms_formula = str(facts.get("ms", {}).get("molecular_formula") or "")
    if ms_formula and formula and ms_formula != formula:
        conflicts.append({"between": "ms report / formula", "report": ms_formula,
                          "recomputed": formula})
    out["conflicts"] = conflicts
    text = json.dumps(out, indent=1)
    if a.json:
        open(a.json, "w").write(text)
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
