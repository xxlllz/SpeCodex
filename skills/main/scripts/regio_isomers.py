"""Positional isomers of one candidate (substituent position decisions).

    python3 skill/scripts/regio_isomers.py "<SMILES>" [--limit 30]

neighbours(smiles): every structure one move away from the candidate:
  - regio_isomers: one ring substituent moved to another ring C-H position
    of the same ring;
  - swap_isomers: two substituents on ring atoms exchanging their positions.
Formula and connectivity are preserved. make_pool.py --expand ID screens
these for the batch entry ID in the same run.
"""
from rdkit import Chem

def regio_isomers(smiles, limit=40):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    mol = Chem.RWMol(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    for a in mol.GetAtoms():
        a.SetNumExplicitHs(a.GetTotalNumHs())
        a.SetNoImplicit(True)
    mol = mol.GetMol()
    ri = mol.GetRingInfo()
    base = Chem.MolToSmiles(mol)
    out = []
    seen = {base}
    for ring in ri.AtomRings():
        rset = set(ring)
        for r in ring:
            ra = mol.GetAtomWithIdx(r)
            for b in ra.GetBonds():
                s = b.GetOtherAtomIdx(r)
                if s in rset or b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing():
                    continue
                for t in ring:
                    ta = mol.GetAtomWithIdx(t)
                    if t == r or ta.GetSymbol() != "C" or ta.GetTotalNumHs() == 0:
                        continue
                    rw = Chem.RWMol(mol)
                    rw.RemoveBond(r, s)
                    rw.AddBond(t, s, Chem.BondType.SINGLE)
                    rw.GetAtomWithIdx(r).SetNumExplicitHs(rw.GetAtomWithIdx(r).GetNumExplicitHs() + 1)
                    rw.GetAtomWithIdx(t).SetNumExplicitHs(rw.GetAtomWithIdx(t).GetNumExplicitHs() - 1)
                    try:
                        m = rw.GetMol()
                        Chem.SanitizeMol(m)
                        smi = Chem.MolToSmiles(m)
                    except Exception:
                        continue
                    if smi not in seen and Chem.MolFromSmiles(smi) is not None:
                        seen.add(smi)
                        out.append(smi)
                        if len(out) >= limit:
                            return out
    return out


def swap_isomers(smiles, limit=40):
    """Swap the attachment points of two substituents on ring atoms."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    mol = Chem.RWMol(mol)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    for a in mol.GetAtoms():
        a.SetNumExplicitHs(a.GetTotalNumHs()); a.SetNoImplicit(True)
    mol = mol.GetMol()
    ring_atoms = {i for r in mol.GetRingInfo().AtomRings() for i in r}
    subs = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) if b.GetBeginAtomIdx() in ring_atoms else (b.GetEndAtomIdx(), b.GetBeginAtomIdx())
            for b in mol.GetBonds() if not b.IsInRing() and b.GetBondType() == Chem.BondType.SINGLE
            and (b.GetBeginAtomIdx() in ring_atoms) != (b.GetEndAtomIdx() in ring_atoms) or (not b.IsInRing() and b.GetBondType() == Chem.BondType.SINGLE and b.GetBeginAtomIdx() in ring_atoms and b.GetEndAtomIdx() in ring_atoms)]
    out, seen = [], {Chem.MolToSmiles(mol)}
    for i in range(len(subs)):
        for j in range(i + 1, len(subs)):
            (r1, s1), (r2, s2) = subs[i], subs[j]
            if len({r1, s1, r2, s2}) < 4:
                continue
            rw = Chem.RWMol(mol)
            rw.RemoveBond(r1, s1); rw.RemoveBond(r2, s2)
            if rw.GetBondBetweenAtoms(r1, s2) or rw.GetBondBetweenAtoms(r2, s1):
                continue
            rw.AddBond(r1, s2, Chem.BondType.SINGLE); rw.AddBond(r2, s1, Chem.BondType.SINGLE)
            try:
                m = rw.GetMol(); Chem.SanitizeMol(m); smi = Chem.MolToSmiles(m)
            except Exception:
                continue
            if smi not in seen and "." not in smi:
                seen.add(smi); out.append(smi)
                if len(out) >= limit:
                    return out
    return out


def neighbours(smiles, limit=60):
    a = regio_isomers(smiles, limit)
    return a + [s for s in swap_isomers(smiles, limit) if s not in a]


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("smiles")
    ap.add_argument("--limit", type=int, default=30)
    a = ap.parse_args()
    for smi in neighbours(a.smiles, a.limit):
        print(smi)
