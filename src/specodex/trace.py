"""Reasoning-trace recorder: every model turn and sandbox execution,
kept in order, so a run can be replayed and inspected afterwards."""

from __future__ import annotations

import threading
import time
import os
import json
from typing import Any


class TraceRecorder:
    """Thread-safe event log shared by the main agent and all analyzers."""

    def __init__(self, path: str | None = None) -> None:
        self._events: list[dict[str, Any]] = []
        self._lock = threading.Lock()
        self._t0 = time.time()
        self.path = path
        if self.path:
            parent = os.path.dirname(os.path.abspath(self.path))
            os.makedirs(parent, exist_ok=True)

    def log(self, actor: str, kind: str, **fields: Any) -> None:
        # DeepSeek reasoning can dominate a persisted trace (500–700 KB in
        # runs_v21) while Codex stores only short reasoning summaries.  Keep
        # the full value available only by explicit opt-in; normal traces
        # retain a useful preview and exact character count without copying
        # the entire chain into every JSON artifact.
        if kind == "llm_turn" and "reasoning" in fields:
            reasoning = str(fields.get("reasoning") or "")
            mode = os.environ.get("SPECODEX_TRACE_REASONING", "summary").lower()
            if mode not in {"full", "off"}:
                limit = max(0, int(os.environ.get(
                    "SPECODEX_TRACE_REASONING_CHARS", "400")))
                fields["reasoning"] = reasoning[:limit] + (
                    f" … [truncated; chars={len(reasoning)}]"
                    if len(reasoning) > limit else "")
            elif mode == "off":
                fields["reasoning"] = ""
        with self._lock:
            event = {
                "t": round(time.time() - self._t0, 3),
                "actor": actor,          # "pipeline" or a spectrum id
                "kind": kind,            # llm_turn / sandbox / report / ...
                **fields,
            }
            self._events.append(event)
            if self.path:
                # Append and flush every event so an interrupted/timeout run
                # still leaves a usable partial trajectory on disk.
                with open(self.path, "a", encoding="utf-8") as fh:
                    fh.write(json.dumps(event, ensure_ascii=False) + "\n")
                    fh.flush()

    def to_list(self) -> list[dict[str, Any]]:
        with self._lock:
            return [dict(e) for e in self._events]
