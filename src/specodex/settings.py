"""Run settings shared by the Python API and the command line.

Every module of SpeCodex reads its knobs from ``SPECODEX_*`` environment
variables, so a run can also be configured from the shell.  ``Settings``
collects the knobs that the paper varies (backbone, spectra, ablations) and
the fixed experimental settings of Section 4.1, and ``apply()`` writes them to
the environment of the current process (and of the processes it starts).
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence

SPECTRA = ("hnmr", "cnmr", "hsqc", "hmbc", "cosy", "ms")
# Spectrum settings of Table 2 (two, three, four and six spectra).
PRESETS = {"2": ("hnmr", "cnmr"), "3": ("hnmr", "cnmr", "hsqc"),
           "4": ("hnmr", "cnmr", "hsqc", "ms"), "6": SPECTRA, "all": SPECTRA}
ALIASES = {"1h": "hnmr", "h": "hnmr", "13c": "cnmr", "c": "cnmr",
           "msms": "ms", "ms/ms": "ms"}
def _default_skills() -> Path:
    """skills/ of the repository (editable install or run from a clone),
    else ./skills in the current directory."""
    repo = Path(__file__).resolve().parents[2] / "skills"
    return repo if repo.is_dir() else Path.cwd() / "skills"


def parse_spectra(value: str | Sequence[str] | None) -> tuple[str, ...]:
    """``"4"``, ``"hnmr,cnmr,ms"``, ``["1H", "13C"]`` -> spectrum kinds."""
    if value is None:
        return SPECTRA
    if isinstance(value, str):
        if value.strip().lower() in PRESETS:
            return PRESETS[value.strip().lower()]
        value = value.split(",")
    kinds = []
    for item in value:
        kind = ALIASES.get(item.strip().lower(), item.strip().lower())
        if kind not in SPECTRA:
            raise ValueError(f"unknown spectrum {item!r}; use {', '.join(SPECTRA)} "
                             "or one of the presets 2, 3, 4, 6")
        kinds.append(kind)
    return tuple(k for k in SPECTRA if k in kinds)


@dataclass
class Settings:
    # Backbone of every agent (any OpenAI-compatible endpoint).  ``None``
    # keeps SPECODEX_LLM_MODEL / SPECODEX_LLM_BASE_URL / SPECODEX_LLM_API_KEY.
    model: Optional[str] = None
    base_url: Optional[str] = None
    api_key: Optional[str] = None
    # Skills directory (default: the evolved skills in skills/).
    skills: Optional[str] = None
    # Spectra the agents receive (default: all six).
    spectra: Optional[Sequence[str] | str] = None
    # Ablations (Section 4.4).
    use_skills: bool = True
    use_unit_tests: bool = True
    use_verifiers: bool = True
    # Section 4.1: thinking at low effort, 24k tokens per main-agent and
    # verifier turn, 16k per analyzer turn, 120 s per sandbox command.
    reasoning_effort: str = "low"
    main_max_tokens: int = 24000
    analyzer_max_tokens: int = 16000
    sandbox_timeout: int = 120
    # OS sandbox (user namespaces).  False only for debugging on hosts
    # without unprivileged user namespaces.
    sandbox: bool = True

    @property
    def skill_dir(self) -> str:
        return str(self.skills or os.environ.get("SPECODEX_SKILL_POOL") or _default_skills())

    def apply(self) -> "Settings":
        kinds = parse_spectra(self.spectra)
        env = {
            "SPECODEX_LLM_MODEL": self.model,
            "SPECODEX_LLM_BASE_URL": self.base_url,
            "SPECODEX_LLM_API_KEY": self.api_key,
            "SPECODEX_SKILL_POOL": self.skill_dir,
            "SPECODEX_MODALITIES": "" if kinds == SPECTRA else ",".join(kinds),
            "SPECODEX_NO_SKILLS": "" if self.use_skills else "1",
            "SPECODEX_NO_UNIT_TEST": "" if self.use_unit_tests else "1",
            "SPECODEX_NO_VERIFIER": "" if self.use_verifiers else "1",
            "SPECODEX_MAIN_THINKING": "1",
            "SPECODEX_MAIN_REASONING_EFFORT": self.reasoning_effort,
            "SPECODEX_ANALYZER_REASONING_EFFORT": self.reasoning_effort,
            "SPECODEX_MAIN_MAX_TOKENS": str(self.main_max_tokens),
            "SPECODEX_ANALYZER_MAX_TOKENS": str(self.analyzer_max_tokens),
            "SPECODEX_SANDBOX_TIMEOUT": str(self.sandbox_timeout),
            "SPECODEX_OS_SANDBOX": "1" if self.sandbox else "0",
        }
        for key, value in env.items():
            if value is not None:
                os.environ[key] = value
        return self

    def skill_pool(self):
        """The skills the agents load; empty in the no-skill ablation."""
        from .skills import SkillPool
        if not self.use_skills:
            return SkillPool()
        if not os.path.isdir(self.skill_dir):
            raise ValueError(f"skills directory {self.skill_dir!r} not found; pass "
                             "--skills <repository>/skills or install with pip install -e .")
        return SkillPool.load(self.skill_dir)

    def llm(self):
        from .llm import OpenAIChat
        self.apply()
        return OpenAIChat.from_env()
