"""Candidate test template: copy it, do not rewrite it.

    mkdir -p tests && cp skill/scripts/test_candidate.py tests/test_candidate.py
    python3 -m pytest -q tests/test_candidate.py

Runs score_candidates.py on candidate_pool.json and checks that the saved
molecule_spec.json is the selected candidate.
"""
import json
import os
import subprocess
import sys

from rdkit import Chem

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "skill", "scripts"))
from candidate_facts import load  # noqa: E402


def _smiles(graph):
    mol, _ids, _index = load(graph)
    return Chem.MolToSmiles(mol)


def test_pool_scored_and_spec_is_selected():
    run = subprocess.run([sys.executable, os.path.join(ROOT, "skill", "scripts",
                                                       "score_candidates.py")],
                         cwd=ROOT, capture_output=True, text=True)
    print(run.stdout)
    assert run.returncode == 0, run.stderr
    sel = json.load(open(os.path.join(ROOT, "candidate_selection.json")))
    pool = json.load(open(os.path.join(ROOT, "candidate_pool.json")))
    pool = pool.get("candidates", pool) if isinstance(pool, dict) else pool
    assert len(sel["tested_ids"]) >= 2 and sel["selected_id"]
    chosen = next(c for c in pool if c.get("id") == sel["selected_id"])
    spec = json.load(open(os.path.join(ROOT, "molecule_spec.json")))
    assert _smiles(spec) == _smiles(chosen), "copy the selected graph into molecule_spec.json"
