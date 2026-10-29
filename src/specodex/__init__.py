"""SpeCodex: evolving code agents for structure elucidation from multiple
raw spectra.

    elucidate(files, settings)          one molecule -> FinalResult (api.py)
    evaluate(cases, out_dir, settings)  a case manifest -> paper metrics (evaluation.py)
    Settings                            backbone, spectra, ablations (settings.py)

    SpeCodex      pipeline: dispatches the agents, returns the SMILES (pipeline.py)
    MainAgent     main agent A_main: evidence matrix, candidate pool,
                  cross-spectrum unit tests, selection (main_agent.py)
    Analyzer      analyzer sub-agent A_ana, one per raw spectrum (analyzer.py)
    verifier      verifier sub-agents A_ver and the cross-check (verifier.py)
    Workspace     per-agent workspace and sandbox (workspace.py)
"""

from .analyzer import Analyzer
from .api import elucidate
from .evaluation import evaluate
from .main_agent import MainAgent, MainWorkflow
from .models import FinalResult, Skill, SpectrumRef, SpectrumReport
from .pipeline import SpeCodex
from .settings import Settings
from .skills import SkillPool
from .workspace import Workspace

__all__ = [
    "elucidate",
    "evaluate",
    "Settings",
    "SpeCodex",
    "MainAgent",
    "MainWorkflow",
    "Analyzer",
    "Workspace",
    "SkillPool",
    "Skill",
    "SpectrumRef",
    "SpectrumReport",
    "FinalResult",
]
