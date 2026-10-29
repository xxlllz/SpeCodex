"""Candidate topology facts for spectral verification (template, ready to run).

    python3 skill/scripts/candidate_facts.py candidate.json

Prints, for the candidate graph in candidate.json:
  - formula, DBE, heavy atoms, total H, exchangeable H (on N/O/S);
  - every carbon: id, H count (CH3/CH2/CH/C), hybridisation, aromatic flag,
    heteroatom neighbours, bond distance to the nearest F, and its symmetry
    class (topologically equivalent carbons give ONE 13C line);
  - the number of distinct carbon and proton environments;
  - helpers you can import: bond_distance(a, b), hmbc_ok(h_carbon, c, max_bonds=3),
    cosy_ok(c1, c2) (H-C-C-H, i.e. carbons 1 bond apart; 2 bonds = 4J weak).

Copy it before editing; extend it with the row-by-row binding of the reports.
"""

from __future__ import annotations

import json
import sys

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


def load(path):
    """candidate.json path (or an already loaded candidate / graph dict)."""
    data = json.load(open(path)) if isinstance(path, str) else path
    graph = data.get("graph", data)
    rw = Chem.RWMol()
    index = {}
    for atom in graph["atoms"]:
        a = Chem.Atom(atom["element"])
        if atom.get("charge"):
            a.SetFormalCharge(int(atom["charge"]))
        if atom.get("aromatic"):
            a.SetIsAromatic(True)
        if atom.get("h") is not None:
            a.SetNumExplicitHs(int(atom["h"]))
            a.SetNoImplicit(True)
        index[atom["id"]] = rw.AddAtom(a)
    orders = {"single": Chem.BondType.SINGLE, "double": Chem.BondType.DOUBLE,
              "triple": Chem.BondType.TRIPLE, "aromatic": Chem.BondType.AROMATIC}
    for bond in graph["bonds"]:
        rw.AddBond(index[bond["from"]], index[bond["to"]],
                   orders.get(str(bond.get("order", "single")).lower(), Chem.BondType.SINGLE))
        if str(bond.get("order")).lower() == "aromatic":
            b = rw.GetBondBetweenAtoms(index[bond["from"]], index[bond["to"]])
            b.SetIsAromatic(True)
            b.GetBeginAtom().SetIsAromatic(True)
            b.GetEndAtom().SetIsAromatic(True)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    ids = {v: k for k, v in index.items()}
    return mol, ids, index


def main(path: str) -> None:
    mol, ids, index = load(path)
    dist = Chem.GetDistanceMatrix(mol)
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    fluorines = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "F"]
    total_h = sum(a.GetTotalNumHs() for a in mol.GetAtoms())
    exch = sum(a.GetTotalNumHs() for a in mol.GetAtoms() if a.GetSymbol() in ("N", "O", "S"))
    formula = rdMolDescriptors.CalcMolFormula(mol)
    n_c = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "C")
    n_n = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "N")
    n_x = sum(1 for a in mol.GetAtoms() if a.GetSymbol() in ("F", "Cl", "Br", "I"))
    dbe = n_c - (total_h + n_x) / 2 + n_n / 2 + 1
    print(f"formula {formula}  DBE {dbe:g}  total_H {total_h}  exchangeable_H(N/O/S) {exch}")
    print("carbon  H  type  hyb  arom  hetero_nbrs  dist_to_F  sym_class")
    classes_c, classes_h = set(), set()
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "C":
            continue
        i = atom.GetIdx()
        h = atom.GetTotalNumHs()
        kind = {3: "CH3", 2: "CH2", 1: "CH", 0: "C"}.get(h, f"CH{h}")
        hetero = ",".join(sorted(n.GetSymbol() for n in atom.GetNeighbors()
                                 if n.GetSymbol() not in ("C", "H"))) or "-"
        dF = min((int(dist[i][f]) for f in fluorines), default="-")
        classes_c.add(ranks[i])
        if h:
            classes_h.add(ranks[i])
        print(f"{ids[i]:6s} {h}  {kind:4s} {str(atom.GetHybridization())[-3:]:4s} "
              f"{int(atom.GetIsAromatic())}  {hetero:10s}  {dF!s:3s}  {ranks[i]}")
    print(f"distinct carbon environments (expected 13C lines before C-F splitting): {len(classes_c)}")
    print(f"distinct H-bearing carbon environments (expected HSQC rows): {len(classes_h)}")
    if fluorines:
        near = sorted({int(dist[i][f]) for a in mol.GetAtoms() if a.GetSymbol() == "C"
                       for i in [a.GetIdx()] for f in fluorines if dist[i][f] <= 4})
        print(f"carbons within 1-4 bonds of F show C-F doublets (1J~245, 2J~21, 3J~8, 4J~3 Hz); "
              f"present distances: {near}")


_STATE = {}


def bond_distance(a: str, b: str) -> int:
    mol, ids, index, dist = _STATE["mol"], _STATE["ids"], _STATE["index"], _STATE["dist"]
    return int(dist[index[a]][index[b]])


def hmbc_ok(h_carbon: str, carbon: str, max_bonds: int = 3) -> bool:
    """H on h_carbon to carbon: 2J = 1 bond apart, 3J = 2 bonds apart."""
    return 1 <= bond_distance(h_carbon, carbon) <= max_bonds - 1


def cosy_ok(c1: str, c2: str) -> bool:
    """3J H-H coupling: the two H-bearing carbons are bonded."""
    return bond_distance(c1, c2) == 1


def init(path: str):
    mol, ids, index = load(path)
    _STATE.update(mol=mol, ids=ids, index=index, dist=Chem.GetDistanceMatrix(mol))
    return mol, ids, index


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "candidate.json")
