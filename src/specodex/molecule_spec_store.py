"""Controller-owned molecular spec files and Codex-style edit operations.

The model proposes ``write_file``/``edit_file`` operations.  This module owns
the file, applies only a small allow-list of JSON edits, and validates every
checkpoint through the existing RDKit GraphSpec converter.
"""

from __future__ import annotations

import copy
import json
import os
import tempfile
from pathlib import Path
from typing import Any, Optional

from .molecule_graph import graph_from_candidate
from .text_edit import replace_text


def _graph(spec: dict[str, Any]) -> dict[str, Any]:
    return {"atoms": list(spec.get("atoms") or []),
            "bonds": list(spec.get("bonds") or [])}


def graph_fingerprint(spec: dict[str, Any]) -> str:
    """Stable structural fingerprint used to report copied rewrites."""
    graph = _graph(spec)
    atoms = sorted((a for a in graph["atoms"] if isinstance(a, dict)),
                   key=lambda item: str(item.get("id", "")))
    bonds = []
    for bond in graph["bonds"]:
        if not isinstance(bond, dict):
            bonds.append(bond)
            continue
        left, right = _endpoint(bond, "from"), _endpoint(bond, "to")
        edge = dict(bond)
        if left and right and left > right:
            for key in ("from", "source", "a", "begin"):
                if key in edge:
                    edge[key] = right
            for key in ("to", "target", "b", "end"):
                if key in edge:
                    edge[key] = left
        bonds.append(edge)
    bonds.sort(key=lambda item: json.dumps(item, sort_keys=True, ensure_ascii=False))
    return json.dumps({"atoms": atoms, "bonds": bonds}, sort_keys=True,
                      ensure_ascii=False, separators=(",", ":"))


def _coerce_spec_content(content: Any) -> Optional[dict[str, Any]]:
    """Accept native objects and JSON text returned by a file-writing tool."""
    if isinstance(content, dict) and isinstance(content.get("graph"), dict):
        return {**content, **_graph(content["graph"])}
    if isinstance(content, dict) and set(content) == {"text"}:
        content = content.get("text")
    if isinstance(content, str):
        try:
            content = json.loads(content)
        except json.JSONDecodeError:
            return None
    return content if isinstance(content, dict) else None


def _endpoint(bond: dict[str, Any], key: str) -> str:
    aliases = {"from": ("from", "source", "a", "begin"),
               "to": ("to", "target", "b", "end")}
    for name in aliases[key]:
        if name in bond:
            return str(bond[name])
    return ""


def _same_edge(left: dict[str, Any], a: str, b: str) -> bool:
    return {_endpoint(left, "from"), _endpoint(left, "to")} == {a, b}


class MoleculeSpecStore:
    """Persist one molecule state and apply safe local edits transactionally."""

    def __init__(self, path: str | os.PathLike[str], expected_formula: Optional[str] = None):
        self.path = Path(path)
        self.expected_formula = str(expected_formula or "").strip() or None
        self.path.parent.mkdir(parents=True, exist_ok=True)

    @property
    def exists(self) -> bool:
        return self.path.is_file()

    def set_expected_formula(self, formula: Optional[str]) -> None:
        """Update the controller-owned formula ledger for future checkpoints."""
        value = str(formula or "").strip()
        self.expected_formula = value or None

    def snapshot(self) -> dict[str, Any]:
        if not self.exists:
            return {"version": 1, "target_formula": self.expected_formula,
                    "atoms": [], "bonds": [], "history": []}
        try:
            value = json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {"version": 1, "target_formula": self.expected_formula,
                    "atoms": [], "bonds": [], "history": []}
        return value if isinstance(value, dict) else {
            "version": 1, "target_formula": self.expected_formula,
            "atoms": [], "bonds": [], "history": []}

    def seed_graph(self, graph: dict[str, Any]) -> None:
        if self.exists:
            return
        self._write({"version": 1, "target_formula": self.expected_formula,
                     **_graph(graph), "history": []})

    def _write(self, value: dict[str, Any]) -> None:
        # Atomic replacement makes the spec safe to inspect after an
        # interrupted model call, just like a normal editor's file save.
        fd, tmp = tempfile.mkstemp(prefix=".molecule_spec.", dir=str(self.path.parent))
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                json.dump(value, fh, ensure_ascii=False, indent=2)
                fh.write("\n")
                fh.flush()
                os.fsync(fh.fileno())
            os.replace(tmp, self.path)
        finally:
            try:
                os.unlink(tmp)
            except FileNotFoundError:
                pass

    def _validate(self, spec: dict[str, Any]) -> tuple[str, str]:
        try:
            smi = graph_from_candidate(
                _graph(spec), expected_formula=self.expected_formula)
            return smi, ""
        except Exception as exc:
            return "", str(exc)

    @staticmethod
    def _find_atom(spec: dict[str, Any], atom_id: str) -> Optional[dict[str, Any]]:
        return next((a for a in spec.get("atoms", [])
                     if isinstance(a, dict) and str(a.get("id")) == atom_id), None)

    def _apply_edit(self, spec: dict[str, Any], edit: dict[str, Any]) -> None:
        if not isinstance(edit, dict):
            raise ValueError("edit must be an object")
        op = str(edit.get("op") or edit.get("operation") or "").strip()
        atoms = spec.setdefault("atoms", [])
        bonds = spec.setdefault("bonds", [])
        if op == "add_atom":
            atom = copy.deepcopy(edit.get("atom"))
            if not isinstance(atom, dict) or not str(atom.get("id") or "").strip():
                raise ValueError("add_atom requires an atom with an id")
            if self._find_atom(spec, str(atom["id"])):
                raise ValueError(f"atom already exists: {atom['id']}")
            atoms.append(atom)
            return
        if op in {"update_atom", "replace_atom"}:
            atom_id = str(edit.get("id") or "").strip()
            atom = self._find_atom(spec, atom_id)
            fields = edit.get("fields", edit.get("atom"))
            if atom is None or not isinstance(fields, dict):
                raise ValueError(f"{op} requires an existing id and fields")
            allowed = {"element", "aromatic", "is_aromatic", "charge",
                       "formal_charge", "isotope", "h", "hydrogens", "explicit_h"}
            atom.update({k: copy.deepcopy(v) for k, v in fields.items() if k in allowed})
            return
        if op in {"set_atom_h", "set_h"}:
            atom_id = str(edit.get("id") or "").strip()
            atom = self._find_atom(spec, atom_id)
            if atom is None:
                raise ValueError(f"unknown atom: {atom_id}")
            atom["h"] = int(edit.get("value"))
            return
        if op == "remove_atom":
            atom_id = str(edit.get("id") or "").strip()
            if self._find_atom(spec, atom_id) is None:
                raise ValueError(f"unknown atom: {atom_id}")
            if any(_same_edge(b, atom_id, _endpoint(b, "to")) or
                   _endpoint(b, "from") == atom_id or _endpoint(b, "to") == atom_id
                   for b in bonds):
                raise ValueError(f"remove connected bonds before atom: {atom_id}")
            spec["atoms"] = [a for a in atoms if str(a.get("id")) != atom_id]
            return
        if op == "add_bond":
            bond = copy.deepcopy(edit.get("bond"))
            if not isinstance(bond, dict):
                raise ValueError("add_bond requires a bond")
            left, right = _endpoint(bond, "from"), _endpoint(bond, "to")
            if not left or not right or left == right:
                raise ValueError("bond endpoints must be distinct")
            if self._find_atom(spec, left) is None or self._find_atom(spec, right) is None:
                raise ValueError("bond endpoint does not exist")
            if any(_same_edge(b, left, right) for b in bonds):
                raise ValueError(f"bond already exists: {left}-{right}")
            bonds.append(bond)
            return
        if op in {"remove_bond", "delete_bond"}:
            left, right = str(edit.get("from") or edit.get("a") or ""), str(
                edit.get("to") or edit.get("b") or "")
            before = len(bonds)
            spec["bonds"] = [b for b in bonds if not _same_edge(b, left, right)]
            if len(spec["bonds"]) == before:
                raise ValueError(f"bond does not exist: {left}-{right}")
            return
        if op in {"set_bond_order", "replace_bond"}:
            old = edit.get("old") if op == "replace_bond" else edit
            left, right = str(old.get("from") or old.get("a") or ""), str(
                old.get("to") or old.get("b") or "")
            bond = next((b for b in bonds if _same_edge(b, left, right)), None)
            if bond is None:
                raise ValueError(f"bond does not exist: {left}-{right}")
            bond["order"] = edit.get("order", edit.get("new_order", edit.get("bond", {}).get("order")))
            if not bond.get("order"):
                raise ValueError("set_bond_order requires order")
            return
        raise ValueError(f"unsupported molecule spec edit: {op!r}")

    def apply(self, operation: dict[str, Any]) -> dict[str, Any]:
        """Apply one write/edit operation and return the validated checkpoint."""
        if not isinstance(operation, dict):
            return {"graph": _graph(self.snapshot()), "smiles": "",
                    "graph_error": "operation must be an object",
                    "operation_error": True, "operation": operation}
        name = str(operation.get("operation") or operation.get("op") or "").strip()
        current = self.snapshot()
        if name == "write_file":
            content = _coerce_spec_content(operation.get("content"))
            if not isinstance(content, dict):
                return {"graph": _graph(current), "smiles": "",
                        "graph_error": "write_file.content must be a molecule spec object or JSON text containing atoms and bonds",
                        "operation_error": True,
                        "operation": operation}
            candidate = {"version": 1,
                         "target_formula": (self.expected_formula
                                            or str(content.get("target_formula") or "").strip()
                                            or None),
                         **_graph(content),
                         # A full rewrite is still part of the same auditable
                         # trajectory; retain prior checkpoints.
                         "history": list(current.get("history") or [])}
        elif name == "edit_file":
            old_string = operation.get("old_string")
            if isinstance(old_string, str):
                new_string = operation.get("new_string")
                if not isinstance(new_string, str):
                    return {"graph": _graph(current), "smiles": "",
                            "graph_error": "edit_file.new_string must be a string",
                            "operation_error": True, "operation": operation}
                try:
                    raw = self.path.read_text(encoding="utf-8")
                    raw = replace_text(raw, old_string, new_string,
                                       operation.get("replace_all", False))
                    parsed = json.loads(raw)
                    if not isinstance(parsed, dict):
                        raise ValueError("replacement did not produce a JSON object")
                    candidate = copy.deepcopy(parsed)
                except Exception as exc:
                    return {"graph": _graph(current), "smiles": "",
                            "graph_error": str(exc), "operation_error": True,
                            "operation": operation}
            else:
                candidate = copy.deepcopy(current)
                edits = operation.get("edits") or operation.get("patch")
                if not isinstance(edits, list):
                    return {"graph": _graph(current), "smiles": "",
                            "graph_error": "edit_file requires old_string/new_string or an edits array",
                            "operation_error": True, "operation": operation}
                try:
                    for edit in edits:
                        self._apply_edit(candidate, edit)
                except Exception as exc:
                    return {"graph": _graph(current), "smiles": "",
                            "graph_error": str(exc), "operation_error": True,
                            "operation": operation}
        else:
            return {"graph": _graph(current), "smiles": "",
                    "graph_error": "only write_file or edit_file is allowed",
                    "operation_error": True,
                    "operation": operation}

        if self.expected_formula:
            candidate["target_formula"] = self.expected_formula
        else:
            candidate["target_formula"] = (
                str(candidate.get("target_formula") or "").strip() or None)
        smi, error = self._validate(candidate)
        # Keep detecting exact copies so the main agent response can explain that
        # no structural progress was made, but do not block or discard them:
        # the model must receive the full validation diagnostic and decide how
        # to repair it in the next turn.
        _, current_error = self._validate(current)
        repeated_graph = bool(
            error and current_error
            and graph_fingerprint(candidate) == graph_fingerprint(current))
        history = list(candidate.get("history") or [])
        history.append({"operation": name, "edits": len(operation.get("edits") or []),
                        "formula": self.expected_formula, "smiles": smi,
                        "error": error, "repeated_graph": repeated_graph})
        candidate["history"] = history[-30:]
        candidate["validation"] = {"formula": self.expected_formula,
                                    "smiles": smi, "error": error,
                                    "status": "valid" if smi else "invalid"}
        self._write(candidate)
        return {"graph": _graph(candidate), "smiles": smi,
                "graph_error": error, "operation": operation,
                "operation_error": False, "repeated_graph": repeated_graph,
                "spec_path": str(self.path)}


__all__ = ["MoleculeSpecStore", "graph_fingerprint"]
