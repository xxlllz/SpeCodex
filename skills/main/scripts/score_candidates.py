"""Score every candidate in candidate_pool.json with the verifier's checks.

    python3 skill/scripts/score_candidates.py [candidate_pool.json]

For each candidate (same functions the controller and the verifier use):
  1. graph -> RDKit molecule (candidate_facts.load); invalid valence or a
     disconnected graph is a hard rejection;
  2. verify_candidate.checks: formula and total H (FAIL = hard rejection);
     exchangeable H, carbon classes vs 13C lines, H-bearing classes vs HSQC
     carbons, CH3/CH2/CH classes (CHECK = soft, each costs COUNT_PENALTY);
  3. bind.bind_candidate: reported HSQC/HMBC/COSY rows bound to the
     candidate's atoms, binding = explained fraction of all HSQC, HMBC and
     COSY rows together;
  4. verify_candidate.resolve_rows: an unexplained HMBC/COSY row that another
     shift assignment explains (PAIR) counts PAIR_CREDIT of a row; one that NO
     assignment explains costs ROW_PENALTY x intensity;
  5. carbon_regions (verify_candidate.region_offsets): each carbon class off
     in the <100 / >=100 ppm line counts costs REGION_PENALTY, each class
     beyond one more than the 13C lines (symmetry missed) EXCESS_PENALTY;
  6. aromatic_coupling (verify_candidate.ortho_misses): each aromatic H whose
     1H multiplet needs more/fewer ortho C-H neighbours than any free
     aromatic C-H of the candidate has costs ORTHO_PENALTY;
  7. ms_pieces (verify_candidate.ms_piece_fraction): MS_PIECE_WEIGHT x the
     intensity fraction of strong MS ions/losses the candidate cannot cut off
     as one piece through one acyclic single bond;
  8. cross_check.json `fragments` (checked in verify_candidate.checks): a
     missing "fixed" fragment (never wrong on the dev cases) is a hard FAIL,
     a missing "likely" one costs FRAGMENT_PENALTY.
  score = binding - penalties.
Writes candidate_selection.json {tested_ids, scores, rejected_ids, reasons,
selected_id}: the best-scoring candidate without a hard rejection, or the
best-scoring valid graph when every candidate is rejected (never abstain).
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bind import bind_candidate  # noqa: E402
from candidate_facts import load  # noqa: E402
from rdkit import Chem  # noqa: E402
from verify_candidate import (checks, ms_piece_fraction, ortho_misses, read,  # noqa: E402
                              region_offsets, resolve_rows)

COUNT_PENALTY = 0.05   # per soft class-count miss (CHECK)
ROW_PENALTY = 0.03     # per unit intensity of a NO PAIR 2D row
PAIR_CREDIT = 0.5      # a row binding missed but another shift assignment explains (PAIR)
#                        counts half: dev48 runs, correct structure top among its
#                        positional isomers 45 -> 47 of 88 (1.0 gave 38)
FRAGMENT_PENALTY = 0.08  # per missing "likely" cross-check fragment
REGION_PENALTY = 0.02    # per carbon class off in the <100 / >=100 ppm regions
EXCESS_PENALTY = 0.03    # per carbon class beyond one more than the 13C lines
MS_PIECE_WEIGHT = 0.20   # x (1 - explained fraction of the strong MS pieces); 125 real-report
#                          cases: gold top 61 -> 69, gold beats the wrong prediction 37 -> 46 of 85
ORTHO_PENALTY = 0.06     # per aromatic H whose ortho-coupling count does not fit (dev48v3+new40 real
#                          reports: mean gold rank among isomers 2.16 at 0.03, 2.01 at 0.06)


def candidates(pool):
    items = pool.get("candidates") if isinstance(pool, dict) else pool
    return [c for c in items or [] if isinstance(c, dict)]


def binding_score(bind):
    """Explained fraction of ALL reported HSQC/HMBC/COSY rows (pooled). HMBC
    and COSY rows count with bind's path/intensity credit (a strong HMBC row
    explained only by 2J counts 0.7, a weak one only by a conjugated 4J 0.6);
    1J breakthrough artefacts are not counted."""
    if not bind.get("available"):
        return 0.0
    hs, hm, co = bind["hsqc"], bind["hmbc"], bind["cosy"]
    total = hs["reported"] + hm["reported"] + co["reported"]
    if not total:
        return 0.0
    ok = (hs["reported"] - len(hs["unbound"])
          + hm.get("credit", hm["explained"])
          + co.get("credit", co["reported"] - len(co["unexplained"])))
    return round(ok / total, 3)


def score_one(cand, reports, cc):
    try:
        mol, _ids, _index = load(cand)
    except Exception as exc:                       # bad valence / unknown atom id
        return None, [f"invalid graph: {exc}"], [], ""
    if len(Chem.GetMolFrags(mol)) > 1:
        return None, ["disconnected graph"], [], Chem.MolToSmiles(mol)
    smiles = Chem.MolToSmiles(mol)
    bind = bind_candidate(smiles, reports)
    rows, _summary = checks(mol, cc, bind)
    fails = [f"{r[0]}: candidate {r[1]} vs measured {r[2]}" for r in rows if r[3] == "FAIL"]
    counts = [r for r in rows if r[3] == "CHECK" and not r[0].endswith("_rows")
              and r[0] not in ("hsqc_bound", "outside_1h", "carbon_regions", "aromatic_coupling",
                               "ms_pieces")
              and not r[0].startswith("fragment:")]
    likely_missing = sum(1 for r in rows if r[3] == "CHECK" and r[0].startswith("fragment:"))
    soft = [f"{r[0]}: candidate {r[1]} vs measured {r[2]}" for r in counts]
    resolved = resolve_rows(mol, _ids, cc, bind, reports)
    nopair = [r for r in resolved if r[3] == "NO PAIR"]
    n_rows = (bind["hsqc"]["reported"] + bind["hmbc"]["reported"] + bind["cosy"]["reported"]
              if bind.get("available") else 0)
    pair_credit = PAIR_CREDIT * (len(resolved) - len(nopair)) / n_rows if n_rows else 0.0
    soft += [f"{k} {row} (I {i:.2f}): NO PAIR" for k, row, i, _res in nopair]
    soft += [f"{r[0]} missing: {r[4]}" for r in rows
             if r[3] == "CHECK" and r[0].startswith("fragment:")]
    off = region_offsets(mol, cc)
    region = (REGION_PENALTY * (abs(off[0]) + abs(off[1])) + EXCESS_PENALTY * max(0, off[2] - 1)
              if off else 0.0)
    if off and region:
        soft.append(f"carbon_regions: {off[0]:+d} classes <100 ppm, {off[1]:+d} >=100 ppm, "
                    f"{off[2]:+d} total vs 13C lines")
    mp = ms_piece_fraction(mol, cc)
    ms_pen = MS_PIECE_WEIGHT * (1 - mp[0]) if mp else 0.0
    if mp and mp[1]:
        soft.append("ms_pieces: not cleavable as one piece: "
                    + ", ".join(f"{p['heavy']} ({p['intensity']:.2f})" for p in mp[1][:5]))
    om = ortho_misses(mol, cc) or 0
    if om:
        soft.append(f"aromatic_coupling: {om} aromatic H with an ortho-J pattern the candidate "
                    "cannot carry")
    score = (binding_score(bind) + pair_credit - COUNT_PENALTY * len(counts) - FRAGMENT_PENALTY * likely_missing
             - region - ORTHO_PENALTY * om - ms_pen
             - ROW_PENALTY * sum(float(i or 0) for _k, _r, i, _x in nopair))
    return round(score, 3), fails, soft, smiles


def main(path="candidate_pool.json"):
    pool = candidates(read(path))
    reports, cc = read("reports.json") or [], read("cross_check.json")
    if not cc.get("formula"):
        target = read("molecule_spec.json").get("target_formula")
        cc = {**cc, "formula": target} if target else cc
    scores, rejected, reasons, smiles = {}, [], {}, {}
    print("id               score  hard  smiles / reasons")
    for cand in pool:
        cid = str(cand.get("id") or f"candidate_{len(scores) + 1}")
        score, fails, soft, smi = score_one(cand, reports, cc)
        scores[cid], smiles[cid] = score, smi
        reasons[cid] = {"hard": fails, "soft": soft}
        if fails:
            rejected.append(cid)
        print(f"{cid:16s} {score if score is not None else '-'!s:6s} {len(fails):4d}  {smi}")
        for r in fails:
            print(f"    FAIL  {r}")
        for r in soft:
            print(f"    CHECK {r}")
    valid = {c: s for c, s in scores.items() if s is not None}
    ok = {c: s for c, s in valid.items() if c not in rejected}
    pick = ok or valid
    selected = max(pick, key=lambda c: pick[c]) if pick else ""
    out = {"tested_ids": list(scores), "scores": scores, "rejected_ids": rejected,
           "reasons": reasons, "smiles": smiles, "selected_id": selected,
           "all_rejected": bool(valid) and not ok}
    with open("candidate_selection.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"# selected {selected or '-'}"
          + (" (every candidate has a hard conflict: best valid graph)" if out["all_rejected"] else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "candidate_pool.json"))
