"""Chemical graph intermediate representation for candidate generation.

The language model may describe a candidate as a small atom/bond graph.  This
module is the only place where that representation becomes a SMILES string.
Keeping the conversion deterministic lets the rest of the pipeline continue to
use RDKit, while making atom IDs and evidence links available to the model.
"""

from __future__ import annotations

from typing import Any, Mapping, Optional
import re

from .formula_utils import normalize_formula


_BOND_TYPES = {
    "1": "SINGLE", "single": "SINGLE", "-": "SINGLE",
    "2": "DOUBLE", "double": "DOUBLE", "=": "DOUBLE",
    "3": "TRIPLE", "triple": "TRIPLE", "#": "TRIPLE",
    "aromatic": "AROMATIC", ":": "AROMATIC", "4": "AROMATIC",
}


class GraphValidationError(ValueError):
    """A graph error with enough local context for a model to repair it."""

    def __init__(self, message: str, *, details: Optional[list[dict[str, Any]]] = None):
        self.details = details or []
        if self.details:
            context = "; ".join(
                f"{item['id']}({item['element']}) neighbors={item['neighbors']} "
                f"bond_order_sum={item['bond_order_sum']} explicit_h={item['explicit_h']} "
                f"charge={item['charge']} valence={item['valence']}"
                for item in self.details)
            message = f"{message}; local atom diagnostics: {context}"
        super().__init__(message)


def _diagnostic_atoms(atoms: list[Any], bonds: list[Any], mol: Any = None,
                      focus: Optional[set[int]] = None) -> list[dict[str, Any]]:
    """Build stable-id diagnostics without making a second chemistry decision."""
    ids: dict[str, int] = {}
    elements: dict[str, str] = {}
    charges: dict[str, int] = {}
    hydrogens: dict[str, int] = {}
    for position, raw in enumerate(atoms):
        if not isinstance(raw, Mapping):
            continue
        atom_id = str(_atom_value(raw, "id", "atom_id", "name", default="")).strip()
        if not atom_id:
            continue
        ids[atom_id] = position
        elements[atom_id] = str(_atom_value(raw, "element", "symbol", default="?"))
        try:
            charges[atom_id] = int(_atom_value(raw, "charge", "formal_charge", default=0) or 0)
        except (TypeError, ValueError):
            charges[atom_id] = 0
        try:
            hydrogens[atom_id] = int(_atom_value(raw, "h", "hydrogens", "explicit_h", default=0) or 0)
        except (TypeError, ValueError):
            hydrogens[atom_id] = 0
    neighbors: dict[str, list[str]] = {atom_id: [] for atom_id in ids}
    order_sums: dict[str, float] = {atom_id: 0.0 for atom_id in ids}
    for raw in bonds:
        if not isinstance(raw, Mapping):
            continue
        left = str(_atom_value(raw, "from", "source", "a", "begin", default="")).strip()
        right = str(_atom_value(raw, "to", "target", "b", "end", default="")).strip()
        if left not in ids or right not in ids:
            continue
        order = str(_atom_value(raw, "order", "bond_order", "type", default="single")).strip().lower()
        numeric = {"single": 1.0, "1": 1.0, "-": 1.0,
                   "double": 2.0, "2": 2.0, "=": 2.0,
                   "triple": 3.0, "3": 3.0, "#": 3.0,
                   "aromatic": 1.5, "4": 1.5, ":": 1.5}.get(order, 0.0)
        neighbors[left].append(f"{right}:{order}")
        neighbors[right].append(f"{left}:{order}")
        order_sums[left] += numeric
        order_sums[right] += numeric
    focused = focus or set(range(len(atoms)))
    output: list[dict[str, Any]] = []
    for atom_id, position in ids.items():
        if position not in focused:
            continue
        valence: Any = "unknown"
        if mol is not None and position < mol.GetNumAtoms():
            try:
                valence = int(mol.GetAtomWithIdx(position).GetExplicitValence())
            except Exception:
                pass
        output.append({"id": atom_id, "element": elements[atom_id],
                       "neighbors": neighbors[atom_id],
                       "bond_order_sum": order_sums[atom_id],
                       "explicit_h": hydrogens[atom_id],
                       "charge": charges[atom_id], "valence": valence})
    return output


def _as_int(value: Any, name: str) -> int:
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be an integer") from exc


def _bond_type(value: Any):
    from rdkit import Chem

    key = str(value if value is not None else "single").strip().lower()
    name = _BOND_TYPES.get(key)
    if name is None:
        raise ValueError(f"unsupported bond order: {value!r}")
    return getattr(Chem.BondType, name)


def _atom_value(node: Mapping[str, Any], *keys: str, default: Any = None) -> Any:
    for key in keys:
        if key in node:
            return node[key]
    return default


def graph_to_smiles(spec: Mapping[str, Any], expected_formula: Optional[str] = None) -> str:
    """Convert a GraphSpec/MoleCode-like object to canonical RDKit SMILES.

    Accepted aliases are intentionally small: ``atoms``/``nodes`` and
    ``bonds``/``edges``.  Every atom needs a stable ``id`` and ``element``;
    every bond needs two endpoint IDs and a bond order.  Optional atom fields
    are ``charge``, ``aromatic``, ``isotope`` and explicit ``h``.
    """
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula

    if not isinstance(spec, Mapping):
        raise ValueError("graph must be an object")
    atoms = spec.get("atoms", spec.get("nodes"))
    bonds = spec.get("bonds", spec.get("edges"))
    if not isinstance(atoms, list) or not atoms:
        raise ValueError("graph must contain a non-empty atoms/nodes list")
    if not isinstance(bonds, list):
        raise ValueError("graph must contain a bonds/edges list")

    rw = Chem.RWMol()
    ids: dict[str, int] = {}
    aromatic_ids: set[str] = set()
    for position, raw in enumerate(atoms):
        if not isinstance(raw, Mapping):
            raise ValueError(f"atom {position} is not an object")
        atom_id = str(_atom_value(raw, "id", "atom_id", "name", default="")).strip()
        if not atom_id or atom_id in ids:
            raise ValueError(f"atom {position} has a missing or duplicate id")
        element = str(_atom_value(raw, "element", "symbol", default="")).strip()
        if not element:
            raise ValueError(f"atom {atom_id} has no element")
        try:
            atom = Chem.Atom(element)
        except Exception as exc:
            raise ValueError(f"invalid element for atom {atom_id}: {element}") from exc
        charge = _atom_value(raw, "charge", "formal_charge")
        if charge is not None:
            atom.SetFormalCharge(_as_int(charge, f"charge of {atom_id}"))
        isotope = _atom_value(raw, "isotope")
        if isotope is not None:
            atom.SetIsotope(_as_int(isotope, f"isotope of {atom_id}"))
        aromatic = bool(_atom_value(raw, "aromatic", "is_aromatic", default=False))
        if aromatic:
            atom.SetIsAromatic(True)
            aromatic_ids.add(atom_id)
        hydrogens = _atom_value(raw, "h", "hydrogens", "explicit_h")
        if hydrogens is not None:
            count = _as_int(hydrogens, f"hydrogens of {atom_id}")
            if count < 0 or count > 8:
                raise ValueError(f"unreasonable explicit hydrogen count for {atom_id}")
            atom.SetNumExplicitHs(count)
            atom.SetNoImplicit(True)
        ids[atom_id] = rw.AddAtom(atom)

    seen_edges: set[tuple[int, int]] = set()
    for position, raw in enumerate(bonds):
        if not isinstance(raw, Mapping):
            raise ValueError(f"bond {position} is not an object")
        left = str(_atom_value(raw, "from", "source", "a", "begin", default="")).strip()
        right = str(_atom_value(raw, "to", "target", "b", "end", default="")).strip()
        if left not in ids or right not in ids or left == right:
            raise ValueError(f"bond {position} references unknown/self atom")
        edge = tuple(sorted((ids[left], ids[right])))
        if edge in seen_edges:
            raise ValueError(f"duplicate bond between {left} and {right}")
        seen_edges.add(edge)
        bond = _bond_type(_atom_value(raw, "order", "bond_order", "type", default="single"))
        rw.AddBond(ids[left], ids[right], bond)

    mol = rw.GetMol()
    # RDKit requires aromatic bonds and atoms to agree.  The explicit graph
    # format lets the model mark either side, so promote both endpoints of an
    # aromatic edge before sanitization.
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.AROMATIC:
            bond.SetIsAromatic(True)
            bond.GetBeginAtom().SetIsAromatic(True)
            bond.GetEndAtom().SetIsAromatic(True)
    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:
        # RDKit's message usually contains the zero-based atom index.  Keep
        # the model-facing error tied to stable graph ids and include the
        # complete local neighborhood so it can choose a precise edit.
        focus: set[int] = set()
        match = re.search(r"atom #\s*(\d+)", str(exc), flags=re.I)
        if match:
            focus.add(int(match.group(1)))
        if not focus:
            focus = set(range(len(atoms)))
        details = _diagnostic_atoms(atoms, bonds, mol=mol, focus=focus)
        raise GraphValidationError(
            f"graph violates RDKit valence/aromaticity rules: {exc}",
            details=details) from exc
    if mol.GetNumAtoms() and len(Chem.GetMolFrags(mol)) != 1:
        frags = Chem.GetMolFrags(mol)
        id_of = {index: atom_id for atom_id, index in ids.items()}
        parts = [[id_of[i] for i in frag][:6] for frag in frags]
        raise ValueError(
            f"graph is disconnected into {len(frags)} fragments "
            f"(atom ids per fragment, first 6 each: {parts}); add the missing bond")
    formula = CalcMolFormula(mol)
    if expected_formula and normalize_formula(formula) != normalize_formula(expected_formula):
        raise ValueError(f"graph formula {formula} != expected {expected_formula}")
    return Chem.MolToSmiles(mol, canonical=True)


def graph_from_candidate(value: Any, expected_formula: Optional[str] = None) -> str:
    """Accept a graph object or a JSON-encoded graph and return SMILES."""
    import json

    spec = value
    if isinstance(value, str):
        try:
            spec = json.loads(value)
        except json.JSONDecodeError as exc:
            raise ValueError("graph string is not valid JSON") from exc
    return graph_to_smiles(spec, expected_formula=expected_formula)


def smiles_to_graph(smiles: str) -> dict[str, Any]:
    """Create a repairable heavy-atom graph from a valid SMILES.

    This is deliberately a lossless-enough controller representation: atom
    IDs are stable within one repair trajectory, aromaticity/charge/isotopes
    are retained, and explicit hydrogens are retained only when the source
    SMILES explicitly requires them.  The model never needs to rewrite a
    complete SMILES while repairing a candidate.
    """
    from rdkit import Chem

    mol = Chem.MolFromSmiles(str(smiles or ""))
    if mol is None:
        raise ValueError("SMILES is not parseable")
    atoms: list[dict[str, Any]] = []
    for atom in mol.GetAtoms():
        item: dict[str, Any] = {
            "id": f"a{atom.GetIdx() + 1}",
            "element": atom.GetSymbol(),
            "aromatic": bool(atom.GetIsAromatic()),
        }
        if atom.GetFormalCharge():
            item["charge"] = int(atom.GetFormalCharge())
        if atom.GetIsotope():
            item["isotope"] = int(atom.GetIsotope())
        # [nH], [NH], etc. cannot safely be reconstructed from implicit H.
        if atom.GetNumExplicitHs():
            item["h"] = int(atom.GetNumExplicitHs())
        atoms.append(item)
    bonds: list[dict[str, Any]] = []
    for bond in mol.GetBonds():
        bt = bond.GetBondType()
        order = {
            Chem.BondType.SINGLE: "single",
            Chem.BondType.DOUBLE: "double",
            Chem.BondType.TRIPLE: "triple",
            Chem.BondType.AROMATIC: "aromatic",
        }.get(bt)
        if order is None:
            raise ValueError(f"unsupported RDKit bond type: {bt}")
        bonds.append({
            "from": f"a{bond.GetBeginAtomIdx() + 1}",
            "to": f"a{bond.GetEndAtomIdx() + 1}",
            "order": order,
        })
    return {"atoms": atoms, "bonds": bonds}


__all__ = ["GraphValidationError", "graph_to_smiles", "graph_from_candidate", "smiles_to_graph"]
