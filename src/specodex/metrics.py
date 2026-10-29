"""Similarity metrics between a predicted and a reference molecule (Section 4.1).

The paper reports the Tanimoto and cosine similarities of Morgan
fingerprints (radius 2, 2048 bits), the Tanimoto similarity of MACCS keys
and the Fraggle similarity.  A prediction that cannot be parsed scores zero
on every metric (``paper_metrics``).
"""

from __future__ import annotations

from rdkit import Chem
from rdkit import RDLogger
from rdkit.Chem import AllChem, DataStructs
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

MODE = "rdkit_canonical"
# (label, key in a result row) of the four similarities in Tables 2-3.
PAPER_METRICS = (("Tanimoto", "tanimoto"), ("Cosine", "morgan2_cosine"),
                 ("MACCS", "maccs_tanimoto"), ("Fraggle", "fraggle_similarity"))


def canonical(smi: str) -> str | None:
    mol = Chem.MolFromSmiles(smi or "")
    return Chem.MolToSmiles(mol) if mol else None


def tanimoto(gold: str, pred: str) -> float | None:
    mg, mp = Chem.MolFromSmiles(gold or ""), Chem.MolFromSmiles(pred or "")
    if not (mg and mp):
        return None
    return DataStructs.TanimotoSimilarity(
        AllChem.GetMorganFingerprintAsBitVect(mg, 2, 2048),
        AllChem.GetMorganFingerprintAsBitVect(mp, 2, 2048))


def formula(smi: str) -> str | None:
    mol = Chem.MolFromSmiles(smi or "")
    return rdMolDescriptors.CalcMolFormula(mol) if mol else None


def fraggle(gold_mol, pred_mol) -> float | None:
    """Fraggle similarity (pred as query, gold as reference).  RDKit's
    implementation can fail on a fragment it cannot sanitize; fragments
    that fail are skipped, and None means no fragment could be scored."""
    from rdkit.Chem.Fraggle import FraggleSim
    try:
        sim, _ = FraggleSim.GetFraggleSimilarity(pred_mol, gold_mol)
        return round(float(sim), 4)
    except Exception:
        pass
    best = None
    try:
        frags = FraggleSim.generate_fraggle_fragmentation(pred_mol)
    except Exception:
        return None
    for frag in frags:
        try:
            q = Chem.MolToSmiles(pred_mol)
            _, sim = FraggleSim.compute_fraggle_similarity_for_subs(
                gold_mol, pred_mol, q, frag, 0.8)
            best = sim if best is None else max(best, sim)
        except Exception:
            continue
    return round(float(best), 4) if best is not None else None


def structure_metrics(gold: str, pred: str) -> dict:
    """Position-aware similarity.  Morgan r=2 cannot tell substituent
    swaps apart (mol_000179: two aryl groups exchanged -> Tanimoto 1.0),
    so also report atom-pair (topological distances), Morgan r=3, MCS
    coverage and InChIKey identity (full / connectivity-only)."""
    out = {"inchikey_match": False, "connectivity_match": False,
           "atompair_tanimoto": None, "morgan3_tanimoto": None,
           "morgan2_cosine": None, "maccs_tanimoto": None,
           "fraggle_similarity": None, "mcs_fraction": None}
    mg = Chem.MolFromSmiles(gold or "")
    mp = Chem.MolFromSmiles(pred or "") if (pred or "").strip() else None
    if not (mg and mp and mp.GetNumAtoms()):
        return out
    kg, kp = Chem.MolToInchiKey(mg), Chem.MolToInchiKey(mp)
    out["inchikey_match"] = bool(kg and kg == kp)
    out["connectivity_match"] = bool(kg and kg.split("-")[0] == kp.split("-")[0])
    ap = rdMolDescriptors.GetHashedAtomPairFingerprintAsBitVect
    out["atompair_tanimoto"] = round(DataStructs.TanimotoSimilarity(
        ap(mg, 2048), ap(mp, 2048)), 4)
    out["morgan3_tanimoto"] = round(DataStructs.TanimotoSimilarity(
        AllChem.GetMorganFingerprintAsBitVect(mg, 3, 2048),
        AllChem.GetMorganFingerprintAsBitVect(mp, 3, 2048)), 4)
    fg = AllChem.GetMorganFingerprintAsBitVect(mg, 2, 2048)
    fp = AllChem.GetMorganFingerprintAsBitVect(mp, 2, 2048)
    out["morgan2_cosine"] = round(DataStructs.CosineSimilarity(fg, fp), 4)
    from rdkit.Chem import MACCSkeys
    out["maccs_tanimoto"] = round(DataStructs.TanimotoSimilarity(
        MACCSkeys.GenMACCSKeys(mg), MACCSkeys.GenMACCSKeys(mp)), 4)
    out["fraggle_similarity"] = fraggle(mg, mp)
    try:
        from rdkit.Chem import rdFMCS
        mcs = rdFMCS.FindMCS([mg, mp], timeout=10, ringMatchesRingOnly=True,
                             completeRingsOnly=True)
        out["mcs_fraction"] = round(mcs.numAtoms / max(mg.GetNumAtoms(),
                                                       mp.GetNumAtoms()), 4)
    except Exception:
        pass
    return out


def scaffold(smi: str) -> str | None:
    # RDKit parses "" as an empty molecule; an empty prediction must not
    # match the empty Murcko scaffold of an acyclic gold structure.
    if not (smi or "").strip():
        return None
    mol = Chem.MolFromSmiles(smi)
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    core = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(core) if core and core.GetNumAtoms() else ""


def score(gold: str, pred: str) -> dict:
    """All metrics of one prediction, as stored in eval_results.jsonl."""
    gold_c, pred_c = canonical(gold), canonical(pred)
    gold_formula, pred_formula = formula(gold), formula(pred)
    gold_scaffold, pred_scaffold = scaffold(gold), scaffold(pred)
    return {
        "correct": gold_c is not None and gold_c == pred_c,
        "scoring": MODE,
        "tanimoto": tanimoto(gold, pred),
        **structure_metrics(gold, pred),
        "gold_formula": gold_formula, "pred_formula": pred_formula,
        "formula_correct": bool(gold_formula and pred_formula == gold_formula),
        "scaffold": pred_scaffold,
        "scaffold_correct": bool(gold_scaffold is not None and pred_scaffold == gold_scaffold),
    }


def paper_metrics(rows: dict[str, dict], ids: list[str]) -> dict:
    """Means of the four paper similarities over ``ids``; a missing or failed
    case counts as zero.  Also the number of connectivity matches."""
    out = {"n": len(ids), "missing": sum(i not in rows for i in ids)}
    for label, key in PAPER_METRICS:
        values = [float((rows.get(i) or {}).get(key) or 0.0) for i in ids]
        out[label] = sum(values) / max(1, len(values))
    out["connectivity"] = sum(bool((rows.get(i) or {}).get("connectivity_match")) for i in ids)
    return out
