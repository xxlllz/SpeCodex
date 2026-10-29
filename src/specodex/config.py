"""Environment-backed configuration for SpeCodex."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional


# Any OpenAI-compatible chat-completions endpoint; set SPECODEX_LLM_BASE_URL.
DEFAULT_LLM_BASE_URL = "https://api.openai.com/v1"
DEFAULT_LLM_MODEL = "DeepSeek-V4.1-Flash"
_LOCAL_API_KEY_FILE = Path(__file__).resolve().parents[2] / ".api_key"


def llm_api_key() -> str:
    # SPECODEX_LLM_API_KEY, else OPENAI_API_KEY, else the git-ignored
    # .api_key file at the repository root.  The value is never logged.
    key = (os.environ.get("SPECODEX_LLM_API_KEY")
           or os.environ.get("OPENAI_API_KEY"))
    if key:
        return key
    try:
        return _LOCAL_API_KEY_FILE.read_text(encoding="utf-8").strip()
    except FileNotFoundError:
        return ""


def llm_model() -> Optional[str]:
    return os.environ.get("SPECODEX_LLM_MODEL", DEFAULT_LLM_MODEL)


def llm_base_url() -> str:
    return os.environ.get("SPECODEX_LLM_BASE_URL", DEFAULT_LLM_BASE_URL)


def llm_wire_api() -> str:
    """Transport protocol for the model client.

    ``auto`` (the default) uses Chat Completions; set ``responses`` for an
    endpoint that only serves the Responses API.
    """
    value = os.environ.get("SPECODEX_LLM_WIRE_API", "auto").strip().lower()
    if value not in {"auto", "chat", "responses"}:
        raise ValueError("SPECODEX_LLM_WIRE_API must be auto, chat, or responses")
    if value != "auto":
        return value
    return "chat"


def llm_timeout() -> int:
    """HTTP read/connect timeout for one model request.

    Keep the historical generous default for interactive runs, while making
    the value configurable so a batch cannot be held by one stalled request.
    """
    return max(1, int(os.environ.get("SPECODEX_LLM_TIMEOUT", "600")))


def llm_max_retries() -> int:
    """Maximum attempts for one request (including the initial attempt)."""
    return max(1, int(os.environ.get("SPECODEX_LLM_MAX_RETRIES", "10")))


def reasoning_effort(default: str = "high") -> str:
    """Default effort of a model call that does not set its own."""
    return os.environ.get("SPECODEX_REASONING_EFFORT", default)


def analyzer_reasoning_effort() -> str:
    """Reasoning level for per-spectrum agents.

    Deep spectrum analysis is implemented as a bounded extract -> challenge
    -> revise loop, rather than as an unbounded hidden chain of thought.  Keep
    the transport-level reasoning budget low by default; callers can opt into
    medium/high when benchmarking a model that needs it.
    """
    # Do not inherit SPECODEX_REASONING_EFFORT: that legacy global knob may
    # legitimately be high for another caller, but every spectrum worker in
    # this scaffold is an explicitly bounded deep loop and must stay cheap.
    return os.environ.get("SPECODEX_ANALYZER_REASONING_EFFORT", "low")


def analyzer_deep_enabled() -> bool:
    """Whether each analyzer performs a second challenge pass.

    Off by default: the skill scripts are validated deterministic tools, and
    the extra pass mostly re-measured what the script already printed.
    Set SPECODEX_ANALYZER_DEEP=1 to turn it back on.
    """
    value = os.environ.get("SPECODEX_ANALYZER_DEEP", "0").strip().lower()
    return value in {"1", "true", "on", "yes"}


def candidate_graph_repair_rounds() -> int | None:
    """Optional fixed graph-edit ceiling.

    The production graph workflow is progress-driven by default: it has no
    arbitrary repair-round cap. Set ``SPECODEX_CANDIDATE_GRAPH_REPAIR_ROUNDS``
    to a positive integer only for a bounded experiment or replay.
    """
    value = os.environ.get("SPECODEX_CANDIDATE_GRAPH_REPAIR_ROUNDS", "").strip().lower()
    if not value or value in {"none", "unlimited", "inf", "infinite"}:
        return None
    return max(1, int(value))


def reasoning_keep_last() -> int:
    """Number of recent assistant reasoning fields sent back verbatim.

    Older reasoning is already replaced with a stub by ``ChatHistory``.  One
    full turn is enough for continuity and avoids carrying two long DeepSeek
    reasoning blocks through every request.
    """
    return max(0, int(os.environ.get("SPECODEX_REASONING_KEEP_LAST", "1")))


def analyzer_max_tokens() -> int:
    """Per-turn completion cap for spectrum analyzers."""
    return max(256, int(os.environ.get("SPECODEX_ANALYZER_MAX_TOKENS", "16000")))


def analyzer_max_budget() -> int:
    """Maximum retry/escalation cap for spectrum analyzers."""
    return max(analyzer_max_tokens(), int(
        os.environ.get("SPECODEX_ANALYZER_MAX_BUDGET", "32000")))


def analyzer_max_steps() -> int:
    """Per-spectrum tool-step ceiling; callers may raise it for open runs."""
    # Unset = no limit: the worker ends when it returns its report.
    value = os.environ.get("SPECODEX_ANALYZER_MAX_STEPS", "").strip()
    return max(1, int(value)) if value and value != "0" else 100_000


def sandbox_timeout() -> int:
    """Per-spectrum local probe timeout, configurable for loaded batches."""
    return max(1, int(os.environ.get("SPECODEX_SANDBOX_TIMEOUT", "120")))


def modality_timeout() -> float:
    """Optional wall-clock limit for one modality dispatch wave.

    Zero keeps the historical case-level limit only.  A positive value lets a
    partial wave return completed reports to the main agent, which can then
    start candidate generation while a slow modality is cancelled.
    """
    return max(0.0, float(os.environ.get("SPECODEX_MODALITY_TIMEOUT", "0")))
