"""Data structures shared across the specodex workflow.

Raw spectra never enter any prompt.  Models only ever see the small
dataclasses defined here plus bounded evidence produced by the sandbox.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Any, Optional


@dataclass
class SpectrumRef:
    """A reference to one spectrum file on the server.

    ``kind`` is the detected spectrum type ("ir", "hnmr", "cnmr", "hsqc",
    "ms", "uv", or "unknown").  ``path`` is a server-side path and is never
    forwarded to the model-facing report payloads.
    """

    id: str
    path: str
    kind: str = "unknown"
    size_bytes: int = 0
    n_lines: Optional[int] = None
    sample_id: Optional[str] = None

    def public_view(self) -> dict[str, Any]:
        """What the model is allowed to see: no filesystem path."""
        return {
            "id": self.id,
            "kind": self.kind,
            "size_bytes": self.size_bytes,
            "n_lines": self.n_lines,
            "sample_id": self.sample_id,
        }


@dataclass
class SpectrumReport:
    """Structured, bounded analysis of one spectrum produced by an analyzer."""

    spectrum_id: str
    kind: str
    summary: str = ""
    functional_groups: list[str] = field(default_factory=list)
    fragments: list[str] = field(default_factory=list)
    evidence: list[str] = field(default_factory=list)
    # Raw measured rows submitted by the worker.  Keep these separate from
    # prose evidence so the main agent handoff does not lose observation IDs.
    observations: list[dict[str, Any]] = field(default_factory=list)
    uncertainties: list[str] = field(default_factory=list)
    confidence: float = 0.0
    skills_used: list[str] = field(default_factory=list)
    facts: dict[str, Any] = field(default_factory=dict)
    candidate_constraints: list[dict[str, Any]] = field(default_factory=list)
    metrics: dict[str, Any] = field(default_factory=dict)

    def main_view(self) -> dict[str, Any]:
        """The only thing the main agent receives: no raw trace, no points."""
        return {
            "spectrum_id": self.spectrum_id,
            "kind": self.kind,
            "summary": self.summary,
            "functional_groups": self.functional_groups,
            "fragments": self.fragments,
            "evidence": self.evidence,
            "observations": self.observations,
            "uncertainties": self.uncertainties,
            "confidence": self.confidence,
            "facts": self.facts,
            "candidate_constraints": self.candidate_constraints,
        }

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class FinalResult:
    """Aggregated answer from the main agent."""

    question: str
    spectra: list[dict[str, Any]]
    conclusion: str
    predicted_smiles: str = ""
    functional_groups: list[str] = field(default_factory=list)
    fragments: list[str] = field(default_factory=list)
    conflicts: list[str] = field(default_factory=list)
    confidence: float = 0.0
    metrics: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class Skill:
    """One analysis-strategy card.  The pool starts EMPTY and grows only
    through the non-parametric PPO update loop."""

    id: str
    kind: str  # spectrum kind this skill applies to, or "any"
    title: str
    body: str
    gains: list[float] = field(default_factory=list)
    uses: int = 0
    # Skill folder (SKILL.md + reference.md + scripts/) when loaded from a
    # directory pool; staged into the worker workspace as ./skill/.
    path: str = ""

    @property
    def score(self) -> float:
        return sum(self.gains) / len(self.gains) if self.gains else 0.0

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["score"] = self.score
        return d
