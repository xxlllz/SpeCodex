"""Python entry points.

    from specodex import Settings, elucidate

    result = elucidate(["h_nmr.csv", "c_nmr.csv", "hsqc.csv", "msms.csv",
                        "x_hmbc.csv", "x_cosy.csv"],
                       Settings(model="DeepSeek-V4.1-Flash"))
    print(result.predicted_smiles)
"""

from __future__ import annotations

from typing import Optional, Sequence

from .files import identify_file
from .modalities import active
from .models import FinalResult
from .pipeline import SpeCodex
from .settings import Settings
from .trace import TraceRecorder

QUESTION = "Infer the molecular structure and give the SMILES."


def elucidate(files: Sequence[str], settings: Optional[Settings] = None,
              trace_path: Optional[str] = None) -> FinalResult:
    """Predict the structure of one molecule from its raw spectrum files.

    The kind of each file is recognised from its name and header (HMBC and
    COSY files carry ``_hmbc`` / ``_cosy`` in their names).  Files of spectra
    outside ``settings.spectra`` are ignored.  With ``trace_path`` every
    agent's turns, commands and reports are streamed to that JSONL file.
    """
    settings = (settings or Settings()).apply()
    keep = set(active())
    files = [str(f) for f in files if identify_file(str(f)).kind in keep]
    if not files:
        raise ValueError("no spectrum file of the selected spectra")
    recorder = TraceRecorder(trace_path) if trace_path else None
    agent = SpeCodex(settings.llm(), settings.skill_pool(), recorder=recorder,
                     unbounded=True)
    result, _ = agent.run(files, QUESTION)
    return result
