"""Screen a batch of candidate SMILES and write candidate_pool.json.

    python3 skill/scripts/make_pool.py batch.json [--fixed fixed.json] [--keep 4]
                                                  [--target C12H21NO3]

batch.json: [{"id": "A", "smiles": "...", "decisions": {"core": "...", ...}}, ...]
(a plain list of SMILES strings is accepted too; at most MAX_BATCH entries).
--expand: after screening, the best formula-valid entry's positional isomers
(regio_isomers.neighbours: one substituent moved / two swapped, at most
MAX_EXPAND) are screened in the same run, so a substituent-position decision
is settled by the scorer instead of by a guess.
Fragments: cross_check.json `fragments` (derived by the cross check from
several spectra, precision on the dev cases listed there) are applied by
score_candidates.score_one: a missing "fixed" fragment is a hard FAIL, a
missing "likely" one lowers the score. fixed.json (optional, your own
SMARTS list) only lowers the score of a candidate that misses one.
The controller allows at most 3 batches per session.

For every entry, in one run:
  - RDKit parse (valence), connectivity, formula vs the target formula
    (cross_check.json / molecule_spec.json, or --target) with the element
    difference (e.g. "+CH2" = the candidate has one CH2 too many), DBE;
  - for formula-valid entries: score_candidates.score_one (the same scorer
    as tests/test_candidate.py: hard FAIL, soft CHECK, binding score).
Writes candidate_pool.json with the --keep best formula-valid, distinct
molecules without a hard FAIL (graph built from the SMILES: kekulized
atoms/bonds with stable ids a0, a1, ...), keeping the decisions of each.
The pool still has to be tested: run tests/test_candidate.py next.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdMolDescriptors  # noqa: E402
from score_candidates import score_one  # noqa: E402
from verify_candidate import read  # noqa: E402
from regio_isomers import neighbours  # noqa: E402

MAX_BATCH = 20
MAX_EXPAND = 30
OWN_FRAGMENT_PENALTY = 0.05


def counts(formula):
    import re
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula or ""):
        out[el] = out.get(el, 0) + int(n or 1)
    return out


def delta(have, want):
    d = {e: have.get(e, 0) - want.get(e, 0) for e in set(have) | set(want)}
    order = ["C", "H"] + sorted(e for e in d if e not in ("C", "H"))
    parts = [("+" if d[e] > 0 else "-") + e + (str(abs(d[e])) if abs(d[e]) > 1 else "")
             for e in order if d.get(e)]
    return " ".join(parts) or "0"


def graph(mol):
    m = Chem.Mol(mol)
    Chem.Kekulize(m, clearAromaticFlags=True)
    atoms = []
    for a in m.GetAtoms():
        item = {"id": f"a{a.GetIdx()}", "element": a.GetSymbol()}
        if a.GetFormalCharge():
            item["charge"] = a.GetFormalCharge()
        if a.GetSymbol() not in ("C", "N", "O", "S", "F", "Cl", "Br", "I", "P") or \
                a.GetNumExplicitHs() or a.GetFormalCharge():
            item["h"] = a.GetTotalNumHs()
        atoms.append(item)
    bonds = [{"from": f"a{b.GetBeginAtomIdx()}", "to": f"a{b.GetEndAtomIdx()}",
              "order": str(b.GetBondType()).lower()} for b in m.GetBonds()]
    return {"atoms": atoms, "bonds": bonds}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("batch")
    ap.add_argument("--keep", type=int, default=4)
    ap.add_argument("--target")
    ap.add_argument("--fixed")
    ap.add_argument("--expand", action="store_true")
    a = ap.parse_args(argv)
    batch = json.load(open(a.batch))
    batch = batch.get("candidates", batch) if isinstance(batch, dict) else batch
    batch = [{"smiles": e} if isinstance(e, str) else e for e in batch]
    fixed = []
    for sm in (json.load(open(a.fixed)) if a.fixed else []):
        patt = Chem.MolFromSmarts(str(sm))
        if patt is None:
            print(f"# fixed fragment {sm!r} is not valid SMARTS; ignored")
        else:
            fixed.append((str(sm), patt))
    if len(batch) > MAX_BATCH:
        print(f"# {len(batch)} entries; only the first {MAX_BATCH} are screened")
        batch = batch[:MAX_BATCH]
    cc = read("cross_check.json")
    target = a.target or cc.get("formula") or read("molecule_spec.json").get("target_formula")
    if target and not cc.get("formula"):
        cc = {**cc, "formula": target}
    reports = read("reports.json") or []
    want = counts(target)
    print(f"# target {target or '?'}; {len(batch)} entries")
    for frag in cc.get("fragments") or []:
        print(f"# cross-check fragment ({frag.get('strength')}): {frag.get('name')} "
              f"{frag.get('smarts')}  [{frag.get('evidence')}]")
    print("id               formula        delta      DBE   score  hard  smiles")
    rows, seen, deltas = [], set(), []

    def screen(cid, smiles, decisions, quiet=False):
        mol = Chem.MolFromSmiles(str(smiles or ""))
        if mol is None:
            print(f"{cid:16s} invalid SMILES (valence/aromaticity): {smiles}")
            return
        if len(Chem.GetMolFrags(mol)) > 1:
            print(f"{cid:16s} disconnected ('.' joins separate molecules; never pad a "
                  f"formula with fragments): {smiles}")
            return
        f = rdMolDescriptors.CalcMolFormula(mol)
        have = counts(f)
        x = sum(have.get(h, 0) for h in ("F", "Cl", "Br", "I"))
        dbe = have.get("C", 0) - (have.get("H", 0) + x) / 2 + have.get("N", 0) / 2 + 1
        d = delta(have, want) if want else "?"
        smi = Chem.MolToSmiles(mol)
        if want and d != "0":
            deltas.append(d)
            print(f"{cid:16s} {f:14s} {d:10s} {dbe:4g}      -     -  {smi}")
            return
        if smi in seen:
            if not quiet:
                print(f"{cid:16s} {f:14s} {d:10s} {dbe:4g}      -     -  {smi}  (duplicate)")
            return
        seen.add(smi)
        missing = [sm for sm, patt in fixed if not mol.HasSubstructMatch(patt)]
        g = graph(mol)
        score, fails, soft, _ = score_one({"graph": g}, reports, cc)
        if missing and score is not None:
            score = round(score - OWN_FRAGMENT_PENALTY * len(missing), 3)
            soft = soft + [f"own fixed.json fragment missing: {m}" for m in missing]
        print(f"{cid:16s} {f:14s} {d:10s} {dbe:4g}  {score!s:6s} {len(fails):4d}  {smi}")
        for r in fails:
            print(f"    FAIL  {r}")
        for r in (soft if not quiet else [r for r in soft if not r.startswith(("hmbc", "cosy"))]):
            print(f"    CHECK {r}")
        if not fails:
            rows.append((score, cid, smi, g, decisions or {}))

    for i, e in enumerate(batch):
        screen(str(e.get("id") or f"c{i + 1}"), e.get("smiles"), e.get("decisions"))
    if a.expand and rows:
        best = max(rows, key=lambda r: r[0] or 0)
        isos = neighbours(best[2], MAX_EXPAND)
        print(f"# --expand: {len(isos)} positional isomers of {best[1]} (one substituent "
              "moved / two swapped)")
        for j, smi in enumerate(isos):
            screen(f"{best[1]}~p{j + 1}", smi, {**best[4], "position": f"isomer {j + 1} of {best[1]}"},
                   quiet=True)
    if deltas:
        common, n = max(((x, deltas.count(x)) for x in set(deltas)), key=lambda t: t[1])
        if n >= max(3, len(batch) // 2):
            print(f"# {n}/{len(batch)} entries share the formula delta {common}: the core "
                  "ring system is probably wrong; change the core, not the substituents")
    rows.sort(key=lambda r: -(r[0] or 0))
    pool = [{"id": cid, "smiles": smi, "decisions": dec, "graph": g, "screen_score": s}
            for s, cid, smi, g, dec in rows[:a.keep]]
    if len(pool) >= 2:
        json.dump({"candidates": pool}, open("candidate_pool.json", "w"), indent=1)
        print(f"# wrote candidate_pool.json: {[p['id'] for p in pool]}")
    else:
        print(f"# only {len(pool)} formula-valid candidate(s) without FAIL: "
              "candidate_pool.json not written; fix the decisions and screen another batch")
    return 0


if __name__ == "__main__":
    sys.exit(main())
