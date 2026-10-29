"""Skill pool loading.

A pool is a directory with one folder per skill (``SKILL.md``, optional
``reference.md`` and ``scripts/``); see ``skills/``.  A flat JSONL pool
(one card per line) is still accepted for historical skill versions.
"""

from __future__ import annotations

import json
import os
import re
from typing import Optional

from .models import Skill

_WORD = re.compile(r"[a-z0-9_.\-]+", re.I)


def _tokens(text: str) -> set[str]:
    return {t.lower() for t in _WORD.findall(text) if len(t) > 1}


def skill_scripts_text(skill: Skill) -> str:
    """Full source of every script in the skill folder.

    Deterministic code an agent runs must be in its context: the agent sees
    exactly what each command computes and can change it, instead of calling
    an opaque external tool.
    """
    folder = os.path.join(skill.path or "", "scripts")
    if not skill.path or not os.path.isdir(folder):
        return ""
    from .modalities import unit_test_enabled
    # Unit-test ablation: the test template and its scorer are not shown.
    hidden = set() if unit_test_enabled() else {"test_candidate.py", "score_candidates.py"}
    parts = []
    for name in sorted(os.listdir(folder)):
        path = os.path.join(folder, name)
        if name.endswith(".py") and os.path.isfile(path) and name not in hidden:
            with open(path, encoding="utf-8") as fh:
                parts.append(f"### skill/scripts/{name}\n```python\n{fh.read().rstrip()}\n```")
    if not parts:
        return ""
    return ("\n\n## Script source (the complete code of every skill script; "
            "run it as documented, edit a copy only when its output is wrong)\n\n"
            + "\n\n".join(parts))


def render_skill(skill: Skill) -> str:
    """Skill card body followed by the source of its scripts."""
    from .modalities import render
    return render(skill.body + skill_scripts_text(skill))


class SkillPool:
    def __init__(self, skills: Optional[list[Skill]] = None):
        self.skills: list[Skill] = list(skills or [])

    @classmethod
    def load(cls, path: Optional[str]) -> "SkillPool":
        if not path or not os.path.exists(path):
            return cls()  # empty start is the default, not an error
        if os.path.isdir(path):
            return cls.load_dir(path)
        skills = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line:
                    d = json.loads(line)
                    skills.append(Skill(
                        id=d["id"], kind=d.get("kind", "any"),
                        title=d.get("title", ""), body=d.get("body", ""),
                        gains=[float(g) for g in d.get("gains", [])],
                        uses=int(d.get("uses", 0)),
                    ))
        return cls(skills)

    def save(self, path: str) -> None:
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            for s in self.skills:
                fh.write(json.dumps(s.to_dict(), ensure_ascii=False) + "\n")

    @classmethod
    def load_dir(cls, root: str) -> "SkillPool":
        """Load a directory pool: one folder per skill with SKILL.md (YAML-like
        front matter: id, kind, title), optional reference.md and scripts/."""
        skills = []
        for name in sorted(os.listdir(root)):
            folder = os.path.join(root, name)
            card = os.path.join(folder, "SKILL.md")
            if not os.path.isfile(card):
                continue
            text = open(card, encoding="utf-8").read()
            meta: dict[str, str] = {}
            if text.startswith("---\n"):
                head, _, text = text[4:].partition("\n---\n")
                for line in head.splitlines():
                    key, _, value = line.partition(":")
                    meta[key.strip()] = value.strip()
            skills.append(Skill(id=meta.get("id", f"{name}.domain"),
                                kind=meta.get("kind", "any"),
                                title=meta.get("title", name), body=text.strip(),
                                path=folder))
        return cls(skills)

    def retrieve(self, kind: str, question: str, top_k: int = 3) -> list[Skill]:
        """Kind is a HARD filter; lexical overlap only ranks within it."""
        eligible = [s for s in self.skills if s.kind in (kind, "any")]
        q = _tokens(question) | {kind.lower()}
        scored = sorted(
            ((len(q & _tokens(s.title + " " + s.body)) + 0.1 * s.score, s) for s in eligible),
            key=lambda t: -t[0],
        )
        return [s for _, s in scored[:top_k]]

    def add(self, skill: Skill) -> None:
        if any(s.id == skill.id for s in self.skills):
            raise ValueError(f"duplicate skill id: {skill.id}")
        self.skills.append(skill)

    def get(self, skill_id: str) -> Optional[Skill]:
        return next((s for s in self.skills if s.id == skill_id), None)

