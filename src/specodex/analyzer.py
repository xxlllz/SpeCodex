"""Analyzer sub-agent A_ana (Section 3.3, "Spectrum Analysis").

One code agent per raw spectrum.  It works in its own sandboxed workspace
that holds only its raw CSV file and its modality skill (SKILL.md,
reference.md, scripts/).  The raw spectrum never enters the prompt: the agent
runs the skill's reference code (or its own) with Bash, reads the printed
signal table, and returns one evidence report whose values all come from
commands it ran.  The loop ends when the model replies with the <report>
XML element and no tool call, or on repeated malformed actions.
"""

from __future__ import annotations

import json
import os
import re
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter
from typing import Any, Optional, Protocol

from .config import (reasoning_keep_last,
                     analyzer_deep_enabled,
                     analyzer_max_budget, analyzer_max_tokens,
                     analyzer_reasoning_effort)
from .llm import (OpenAIChat, ChatHistory, LLMError,
                  attach_reasoning, extract_json, salvage_dsml_invoke)
from .models import SpectrumRef, SpectrumReport
from .prompts import analyzer_tool_schema, system_prompt
from .skills import SkillPool
from .workspace import Workspace


def _workspace_edit_args(arguments: dict) -> list[dict]:
    """Normalize Claude-Code style edit arguments for the workspace writer."""
    if isinstance(arguments.get("old_string"), str):
        return [{"op": "replace", "old": arguments["old_string"],
                 "new": arguments.get("new_string"),
                 "replace_all": arguments.get("replace_all", False)}]
    return arguments.get("edits") or []

MAX_STEPS = 100_000  # no step limit by default: the worker ends with its report


def _opt_int(name: str) -> Optional[int]:
    """Optional experiment cap from the environment; unset/0 = no cap."""
    value = os.environ.get(name, "").strip()
    return int(value) if value and value != "0" else None


DEEP_DRAFT_STEP = _opt_int("SPECODEX_ANALYZER_DRAFT_STEP")     # forced first draft
DEEP_REVIEW_STEPS = _opt_int("SPECODEX_ANALYZER_DEEP_STEPS")   # challenge-pass cap
WORKER_KEEP_OUTPUTS = 12  # most recent tool outputs kept verbatim in the history
MAX_TRACE_CHARS = _opt_int("SPECODEX_ANALYZER_TRACE_CHARS")
MAX_PARALLEL_TOOLS = 5


class Planner(Protocol):
    def next_action(self, trace: list[dict[str, Any]]) -> dict[str, Any]: ...
class LLMPlanner:
    """Drives the loop with an OpenAI-compatible chat model."""

    def __init__(self, llm: OpenAIChat, ref: SpectrumRef, question: str, skills_block: str,
                 max_steps: int = MAX_STEPS, max_trace_chars: int = MAX_TRACE_CHARS,
                 recorder=None, actor: str = "analyzer"):
        self.llm = llm
        self.max_steps = max_steps
        self.max_trace_chars = max_trace_chars
        self.recorder = recorder
        self.actor = actor
        self.hist = ChatHistory([
            {"role": "system", "content": system_prompt("analyzer")},
            {"role": "user", "content": self._brief(ref, question, skills_block,
                                                    max_steps, max_trace_chars)},
        ])
        self.messages = self.hist.messages  # alias: history compression edits in place
        self._usage = {"prompt_tokens": 0, "completion_tokens": 0, "total_tokens": 0}
        self._fb_msgs: list[tuple[int, str]] = []  # (message index, code summary)
        self._compressed: set[int] = set()
        # Controller instructions (deep-review request, lint feedback, forced
        # submit) must never be replaced by "output omitted".
        self._controller_msgs: set[int] = set()
        self._last_fed_step = 0
        self._deep_steps_left: Optional[int] = None
        self.tool_schema = analyzer_tool_schema(ref.kind)
        self.use_tools = True          # native tool calling; auto-fallback to JSON

    @staticmethod
    def _brief(ref: SpectrumRef, question: str, skills_block: str,
               max_steps: int, max_trace_chars: int) -> str:
        registry = ", ".join(
            item["function"]["name"] for item in analyzer_tool_schema(ref.kind)
            if item["function"]["name"] != "submit")
        # The skill card is fixed input and goes into this message (the same
        # text is in SKILL.md), so the model does not spend turns re-reading it.
        raw_name = f"{ref.kind.upper()}{os.path.splitext(ref.path)[1] or '.txt'}"
        digest_block = (
            f"The workspace contains the assigned raw file {raw_name}, SKILL.md "
            "(the skill below), and skill/ (reference.md with detailed rules and "
            "scripts/ whose full source is in the skill card below). There is no "
            "precomputed digest or annotation file.\n"
        ) if skills_block else (
            f"The workspace contains only the assigned raw file {raw_name}. There "
            "is no script, precomputed digest or annotation file.\n")
        from .report_normalize import measured_ranges
        coverage = measured_ranges(ref.path, ref.kind)
        coverage_line = ""
        if coverage:
            coverage_line = (
                "Axis coverage of this file (measured by the controller): "
                + ", ".join(f"{'1H' if k == 'h' else '13C'} {lo:g}-{hi:g} ppm"
                            for k, (lo, hi) in sorted(coverage.items()))
                + ". A signal outside these ranges cannot appear here: never report "
                "it as absent, only as not covered.\n")
        coverage_line += (
            "Processing: run the skill script named in section 1 of the skill card "
            "(its full source is in the card) once on the raw file; its table is the "
            "measurement. Follow the card's granularity rule: report what the table "
            "gives, check only the specific signals the card lists, and do not build "
            "your own lineshape fits, deconvolution or spectrum simulation.\n"
            if skills_block else
            "Processing: write your own Python (numpy/scipy) to read the raw file and "
            "print a compact signal table; that table is the measurement.\n")
        return (
            f"Spectrum: id={ref.id!r}, detected kind={ref.kind!r}, "
            f"size={ref.size_bytes} bytes, lines={ref.n_lines}.\n"
            + coverage_line +
            "There is no step limit, but a good report needs only a few commands: "
            + ("run the script, read the reference section a signal needs, then return "
               if skills_block else "extract the signals with your own code, then return ") +
            "the report as one <report> XML element in a plain assistant message "
            "(no tool call), in the format of the system prompt.\n"
            f"Question: {question}\n"
            f"Native tool registry for this {ref.kind} spectrum: {registry}. "
            "Use only these tools; do not emit probes for another modality. "
            "The final report is the only automatic handoff to the main agent; intermediate "
            "shell output and scratch files are not evidence unless their measured "
            "values are copied into the report. When done, return the <report> XML "
            "directly as an assistant message. Do not return a final SMILES or a "
            "complete scaffold from this single spectrum.\n"
            "Report contract: the report's primary content is VERIFIED facts, "
            "groups, fragments, and uncertainties for THIS spectrum only. "
            "You MAY additionally attach ONE structural hypothesis — but ONLY "
            "when this spectrum's own extracted numbers directly support "
            "every atom of it (e.g. a 1H trace that fully resolves a small "
            "molecule). It must go in `facts.hypothesis` as "
            "{\"smiles\": ..., \"confidence\": <=0.5, \"evidence\": [...]}, "
            "never in the summary prose, and never more than one. A "
            "hypothesis is a candidate seed for the main agent verifier, NOT an "
            "established fact; an unsupported or partly-guessed scaffold is "
            "a protocol violation (mol_000194: an analyzer's wrong 'pyridyl' "
            "guess redirected a whole run; mol_000159: an analyzer's evidence-"
            "backed full read saved it). Structure assembly remains the "
            "main agent's job.\n"
            f"{digest_block}"
            + (f"Skill card for this spectrum:\n{skills_block}\n" if skills_block else "")
            + "Begin."
        )

    def next_action(self, trace: list[dict[str, Any]]) -> dict[str, Any]:
        if trace:
            # keep prompts small: compress all but the last 3 step feedbacks
            # to one-liners; the model still knows WHAT it ran, without
            # re-sending thousands of stale output characters every call.
            for idx, summ in self._fb_msgs[:-WORKER_KEEP_OUTPUTS]:
                if idx not in self._compressed:
                    old = self.messages[idx]
                    compressed = {"role": old.get("role", "user"),
                                  "content": f"Step feedback: ran {summ} (output omitted)"}
                    # CRITICAL: a role=tool message must stay a tool message
                    # with its tool_call_id — rewriting it to role=user breaks
                    # the function-calling protocol (HTTP 400 on strict
                    # backends: tool_calls must be followed by tool messages).
                    if old.get("role") == "tool" and old.get("tool_call_id"):
                        compressed["tool_call_id"] = old["tool_call_id"]
                    self.messages[idx] = compressed
                    self._compressed.add(idx)
            last = trace[-1]
            used = last["step"]
            summ = (last.get("command") or last.get("code") or "?").replace("\n", " ")[:80]
            feedback = str(last.get("output", ""))
            # Most callers feed all results immediately after executing a
            # turn.  Keep this fallback for direct Planner users/tests that
            # only provide a trace and call next_action again.
            if used > self._last_fed_step:
                same_step = [e for e in trace if e.get("step") == used]
                feedbacks = [str(e.get("output", "")) for e in same_step] or [feedback]
                if self.hist._pending:
                    n_pending = len(self.hist._pending)
                    self.hist.answer_many(feedbacks[:n_pending])
                    for extra in feedbacks[n_pending:]:
                        self.hist.add_user(extra)
                else:
                    for fb in feedbacks:
                        self.hist.add_user(fb)
                self._last_fed_step = used
            self._track_outputs(len(self.messages) - 1, summ)
        return self._call(trace)

    def _track_outputs(self, last_index: int, summary: str, count: int = 1) -> None:
        """Register the last ``count`` tool-output messages for compression."""
        for idx in range(last_index - count + 1, last_index + 1):
            if idx >= 0 and idx not in self._controller_msgs and all(
                    idx != known for known, _ in self._fb_msgs):
                self._fb_msgs.append((idx, summary))

    def feed_tool_results(self, step: int, results: list[str]) -> None:
        """Pair every native tool call from ``step`` with its result."""
        if not results:
            return
        # JSON-only fallback actions have no pending native ids; their
        # feedback is added by next_action as a normal user message.
        if not self.hist._pending:
            return
        n_pending = len(self.hist._pending)
        self.hist.answer_many(results[:n_pending])
        for extra in results[n_pending:]:
            self.hist.add_user(extra)
        self._last_fed_step = max(self._last_fed_step, step)
        self._track_outputs(len(self.messages) - 1, f"step {step} tools",
                            count=len(results))

    def begin_deep_review(self, step: int, draft: dict[str, Any]) -> None:
        """Turn a first report into a bounded challenge-pass request.

        A native ``submit`` call is still pending in ``ChatHistory``.  Answer
        that call as a tool result so the next model turn preserves the strict
        assistant-tool pairing invariant.  For plain JSON backends,
        ``ChatHistory.answer`` adds an ordinary user turn instead.
        """
        self.hist.answer(
            "DEEP VERIFICATION PASS. The report you just submitted is only a "
            "provisional draft (it stays in this conversation above). "
            "Now challenge the single riskiest assignment in that draft. "
            "Run at least one targeted, bounded probe when the file can test "
            "it; compare the returned numbers against the draft. Then return "
            "ONE corrected final report JSON. Keep supported claims, retract "
            "or downgrade contradicted claims, and do not restart a full-file "
            "extraction or emit prose outside the JSON. Two downgrade rules: "
            "(1) a probe whose output you cannot cleanly interpret is not "
            "evidence against a claim — keep the claim and record the probe "
            "limitation in uncertainties instead of downgrading; "
            "(2) before downgrading a claim that a raw-curve observation or "
            "another extracted fact supports, you must run the cross-check "
            "[[if skills]]your skill card prescribes[[else]]that applies[[end]] for that claim class (e.g. an "
            "sp-carbon reading requires a triple-bond/IR and RDBE check), or "
            "state that the check is unavailable and keep the claim as-is. "
            "For MS specifically, never replace a resolved precursor/neutral "
            "formula with the formula of a lower-m/z base peak or fragment. "
            "If a fragment formula is challenged, retain the parent formula "
            "in facts.molecular_formula and record the fragment separately; "
            "only clear the formula when every precursor candidate is truly "
            "unresolved."
        )
        # The review instruction already answers the pending submit call; the
        # next_action() fallback must not append the previous tool feedback a
        # second time.
        self._last_fed_step = max(self._last_fed_step, step)
        self._controller_msgs.add(len(self.messages) - 1)
        self._deep_steps_left = DEEP_REVIEW_STEPS

    def force_submit(self, trace: list[dict[str, Any]],
                     extra: str = "") -> Optional[dict[str, Any]]:
        """Budget is gone: give the model one last chance to report what it
        has, instead of throwing the whole run away.  `extra` appends a
        follow-up requirement (e.g. lint feedback for a resubmission)."""
        nudge = ("You MUST now reply with ONLY one <report> XML element "
                 "(no tool call and no prose), "
                 "reporting whatever the evidence collected so far supports "
                 f"(empty lists if nothing). No more shell actions.{extra}")
        # pairing invariant: an unanswered tool_call gets a role=tool nudge,
        # a plain-text turn gets a user message — ChatHistory decides.
        self.hist.answer(nudge)
        self._controller_msgs.add(len(self.messages) - 1)
        action = self._call(trace)
        if isinstance(action.get("report"), dict):
            return action["report"]
        if action.get("action") not in (None, "invalid") and self.hist._pending:
            # A tool call instead of the report: answer it so the pairing stays
            # valid, and ask once more for the JSON with thinking kept short.
            self.hist.skip_unanswered(
                "Not executed. Reply with only the <report> XML element now.")
            self._controller_msgs.add(len(self.messages) - 1)
            action = self._call(trace)
            if isinstance(action.get("report"), dict):
                return action["report"]
        return None

    def _call(self, trace: list[dict[str, Any]]) -> dict[str, Any]:
        resp = None
        if self.use_tools:
            try:
                resp = self.llm.complete(
                    self.messages, tools=self.tool_schema,
                    max_tokens=analyzer_max_tokens(),
                    max_budget=analyzer_max_budget(),
                    reasoning_keep_last=reasoning_keep_last(),
                    reasoning_effort=analyzer_reasoning_effort())
            except LLMError as exc:
                # error layering: degrade to the plain-JSON protocol ONLY
                # when the backend lacks the tools feature; protocol and
                # transient errors fail fast (see main_agent).
                if exc.kind != "tools_unsupported":
                    raise
                self.use_tools = False
                resp = None
        if resp is None:
            resp = self.llm.complete(
                self.messages, max_tokens=analyzer_max_tokens(),
                max_budget=analyzer_max_budget(),
                reasoning_keep_last=reasoning_keep_last(),
                reasoning_effort=analyzer_reasoning_effort())
        for k in self._usage:
            self._usage[k] += int(resp["usage"].get(k, 0))
        text = resp["text"]
        action: Any = None
        tool_calls = resp.get("tool_calls") or []
        if tool_calls:
            actions: list[dict[str, Any]] = []

            def parse_call(tc: dict[str, Any]) -> dict[str, Any]:
                name, args = tc.get("name"), tc.get("arguments") or {}
                if isinstance(args, dict) and set(args) == {"_raw"}:
                    # The backend could not parse the arguments JSON (usually
                    # truncation at the token budget).  Try to salvage the
                    # complete payload before classifying the action.
                    salvaged = _salvage_raw_arguments(str(args["_raw"]))
                    if salvaged is not None:
                        args = salvaged
                if name in {"shell", "Bash"}:
                    return {"action": "shell", "command":
                            str((args or {}).get("command", ""))}
                if name in {"read_file", "write_file", "edit_file", "Read", "Write", "Edit"}:
                    normalized = {"Read": "read_file", "Write": "write_file",
                                  "Edit": "edit_file"}.get(name, name)
                    payload = args if isinstance(args, dict) else {}
                    if "path" not in payload and "file_path" in payload:
                        payload = {**payload, "path": payload["file_path"]}
                    return {"action": normalized, **payload}
                if name == "submit":
                    if isinstance(args, dict) and set(args) == {"_raw"}:
                        return {"action": "invalid", "raw": (
                            "your submit tool-call arguments were not valid JSON "
                            "and could not be repaired; resend a shorter report")}
                    return {"action": "submit", "report": args}
                return {"action": "invalid", "raw": (
                    f"unknown tool {name!r}; available tools are Bash, Read, Write, Edit")}

            actions = [parse_call(tc) for tc in tool_calls]
            # Echo ALL tool_calls and queue every id.  The executor answers
            # each id, including parallel calls, before the next request.
            self.hist.add_assistant(attach_reasoning({
                "role": "assistant", "content": text or "",
                "tool_calls": [{"id": t.get("id"), "type": "function",
                                "function": {"name": t.get("name"),
                                             "arguments": json.dumps(
                                                 t.get("arguments") or {},
                                                 ensure_ascii=False)}}
                               for t in tool_calls]},
                resp.get("reasoning")),
                pending_ids=[t.get("id") for t in tool_calls])
            action = actions[0] if len(actions) == 1 else {
                "action": "parallel", "actions": actions}
        else:
            # reasoning models may return empty content; the endpoint rejects
            # empty assistant messages in history, so keep a placeholder.
            self.hist.add_assistant(attach_reasoning(
                {"role": "assistant", "content": text or "<empty response>"},
                resp.get("reasoning")))
            from .xml_format import parse_report
            xml_report = parse_report(text or "")
            action = ({"action": "final", "report": xml_report} if xml_report is not None
                      else extract_json(text))
            # a dict without "action" is extract_json grabbing an embedded
            # payload out of DSML markup — defer to the DSML salvage.
            if isinstance(action, dict) and "action" not in action:
                # New protocol: no tool call means the model is done. Accept
                # a bare report object (or a report wrapper) directly.
                if isinstance(action.get("report"), dict):
                    action = {"action": "final", "report": action["report"]}
                elif "summary" in action or "functional_groups" in action:
                    action = {"action": "final", "report": action}
                else:
                    action = salvage_dsml_invoke(text or "")
            elif not isinstance(action, dict):
                action = salvage_dsml_invoke(text or "")
        # JSON-only backends may emit the registry name directly rather than
        # wrapping it in {action: probe, tool: ...}.  Normalize both forms so
        # DeepSeek's non-native-tool path follows exactly the same executor.
        if isinstance(action, dict):
            direct = action.get("action")
            if direct in {"Bash", "Read", "Write", "Edit"}:
                normalized = {"Bash": "shell", "Read": "read_file",
                              "Write": "write_file", "Edit": "edit_file"}[direct]
                payload = action.get("arguments") or action
                # normalized name last: the payload still carries "action": "Write"
                action = {**payload, "action": normalized}
                if "path" not in action and "file_path" in action:
                    action["path"] = action["file_path"]
                direct = normalized
            if direct == "shell":
                action = {"action": "shell", "command":
                          str(action.get("command", ""))}
            elif direct in {"read_file", "write_file", "edit_file"}:
                action = {"action": direct,
                          **(action.get("arguments") or action)}
                if "path" not in action and "file_path" in action:
                    action["path"] = action["file_path"]
        if self.recorder is not None:
            self.recorder.log(self.actor, "llm_turn",
                              step=(trace[-1]["step"] + 1) if trace else 1,
                              response=text, reasoning=resp.get("reasoning", ""),
                              usage=resp.get("usage", {}),
                              parsed=action if isinstance(action, dict) else None)
        if isinstance(action, dict) and action.get("action") == "invalid":
            return action  # keep the specific rejection reason for the model
        if not isinstance(action, dict) or action.get("action") not in (
                "shell", "read_file", "write_file", "edit_file",
                "submit", "final", "parallel"):
            return {"action": "invalid", "raw": text[:500]}
        # models habitually nest the payload one extra level (the JSON
        # protocol shows {"action":"submit","report":{...}}, so tool calls
        # arrive as submit(report={...})) — unwrap defensively, otherwise
        # the whole report silently lands in a "report" key and downstream
        # sees an empty summary (mol_000018 replay lesson).
        if action.get("action") == "submit":
            rpt = action.get("report")
            if (isinstance(rpt, dict) and set(rpt.keys()) == {"report"}
                    and isinstance(rpt["report"], dict)):
                action = {"action": "submit", "report": rpt["report"]}
        return action

    def usage(self) -> dict[str, int]:
        return dict(self._usage)


def _salvage_raw_arguments(raw: str) -> Optional[dict[str, Any]]:
    """Repair tool-call arguments that arrived as an unparsed string.

    First try a clean extraction; if the string was truncated mid-JSON
    (token budget cut), close any open string and braces and retry.
    Returns None when nothing parseable can be recovered.
    """
    if not raw:
        return None
    fixed = extract_json(raw)
    if isinstance(fixed, dict):
        return fixed
    start = raw.find("{")
    if start < 0:
        return None
    s = raw[start:]
    depth, in_str, esc = 0, False, False
    for ch in s:
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == '"':
                in_str = False
        elif ch == '"':
            in_str = True
        elif ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
    frag = s
    if in_str:
        frag += '"'
    frag = re.sub(r",\s*$", "", frag)      # dangling comma after last value
    frag += "}" * max(depth, 0)
    frag = re.sub(r",\s*([}\]])", r"\1", frag)
    try:
        obj = json.loads(frag)
    except (json.JSONDecodeError, ValueError):
        return None
    return obj if isinstance(obj, dict) else None


def render_skills(skills) -> str:
    from .skills import render_skill
    return "\n---\n".join(f"[{s.id}] {s.title}\n{render_skill(s)}" for s in skills)


class Analyzer:
    def __init__(
        self,
        pool: SkillPool,
        llm: Optional[OpenAIChat] = None,
        max_steps: int = MAX_STEPS,
        max_trace_chars: int = MAX_TRACE_CHARS,
        sandbox_timeout: int = 120,
        recorder=None,
        cancel_event=None,            # threading.Event: run-level timeout kill
        deep: Optional[bool] = None,
    ):
        self.pool = pool
        self.llm = llm
        self.max_steps = max_steps
        self.max_trace_chars = max_trace_chars
        self.sandbox_timeout = sandbox_timeout
        self.recorder = recorder
        self.cancel_event = cancel_event
        self.deep = analyzer_deep_enabled() if deep is None else bool(deep)

    def analyze(self, ref: SpectrumRef, question: str) -> tuple[SpectrumReport, dict[str, Any]]:
        started = perf_counter()
        skills = self.pool.retrieve(ref.kind, question)
        skills_block = render_skills(skills)
        # The analyzer reads its raw file from the workspace; nothing about
        # the spectrum itself is placed in the prompt.
        shell = Workspace(mode="spectrum", spectrum_path=ref.path,
                          skill_text=skills_block,
                          skill_dirs=[sk.path for sk in skills if sk.path],
                          timeout=self.sandbox_timeout,
                          spectrum_name=ref.kind.upper())
        rec = self.recorder
        if rec is not None:
            rec.log(ref.id, "analyzer_start", kind_of_spectrum=ref.kind,
                    question=question, skills=[s.id for s in skills])

        planner: Planner
        if self.llm is not None:
            planner = LLMPlanner(self.llm, ref, question, skills_block,
                                 max_steps=self.max_steps,
                                 max_trace_chars=self.max_trace_chars,
                                 recorder=rec, actor=ref.id)
        else:
            raise ValueError("the analyzer needs an LLM client")

        trace: list[dict[str, Any]] = []
        report: Optional[dict[str, Any]] = None
        draft_report: Optional[dict[str, Any]] = None
        deep_review_started = False
        deep_review_completed = False
        deep_draft_forced = False
        invalid = 0
        lint_rejects = 0
        model_calls = 0
        trace_chars = 0

        def execute_tool(a: dict[str, Any], step: int) -> tuple[dict[str, Any], str]:
            """Execute one parsed tool action; safe for parallel workers."""
            kind = a.get("action")
            if kind == "shell":
                command = str(a.get("command", ""))
                result = shell.run(command)
                return ({"step": step, "ok": result.ok, "command": command,
                         "output": result.output}, "shell")
            if kind == "read_file":
                path = str(a.get("path", ""))
                result = shell.read_file(path, a.get("offset"), a.get("limit"))
                return ({"step": step, "ok": result.ok, "path": path,
                         "offset": a.get("offset"), "limit": a.get("limit"),
                         "output": result.output}, "read")
            if kind in {"write_file", "edit_file"}:
                if kind == "write_file":
                    result = shell.write_file(str(a.get("path", "")),
                                              a.get("content"))
                else:
                    result = shell.edit_file(str(a.get("path", "")),
                                             _workspace_edit_args(a))
                return ({"step": step, "ok": result.ok,
                         "path": str(a.get("path", "")),
                         "edits": _workspace_edit_args(a),
                         "output": result.output}, "file")
            return ({"step": step, "ok": False,
                     "output": f"<unknown action {kind!r}>"}, "")

        def feedback_for(event: dict[str, Any], step: int, index: int = 0,
                         total: int = 1) -> str:
            return str(event.get("output", ""))

        def record_event(event: dict[str, Any], rec_kind: str) -> None:
            trace.append(event)
            if rec is not None and rec_kind:
                if rec_kind == "shell":
                    rec.log(ref.id, "shell", step=event["step"],
                            command=event.get("command", ""),
                            output=event.get("output", ""), ok=event.get("ok", False))
                elif rec_kind == "read":
                    rec.log(ref.id, "read_file", step=event["step"],
                            path=event.get("path", ""), offset=event.get("offset"),
                            limit=event.get("limit"), output=event.get("output", ""),
                            ok=event.get("ok", False))
                elif rec_kind == "file":
                    rec.log(ref.id, "file_operation", step=event["step"],
                            path=event.get("path", ""),
                            edits=event.get("edits", []),
                            output=event.get("output", ""),
                            ok=event.get("ok", False))

        for step in range(1, self.max_steps + 1):
            if (self.cancel_event is not None
                    and self.cancel_event.is_set()):
                break  # run-level timeout: stop probing, report what we have
            # Models occasionally keep probing without ever serialising their
            # first report. Reserve the tail of the step budget for the deep
            # challenge pass by forcing a provisional report at step 8 (or
            # earlier for a deliberately tiny test budget).
            if (self.deep and not deep_review_started and report is None
                    and isinstance(planner, LLMPlanner)
                    # Tiny unit-test/replay budgets need their first normal
                    # tool turn; reserve a checkpoint only when there are at
                    # least two exploratory steps before it.
                    and DEEP_DRAFT_STEP is not None and self.max_steps >= 5
                    and step == min(DEEP_DRAFT_STEP, self.max_steps - 2)):
                model_calls += 1
                forced = planner.force_submit(trace, extra=(
                    "\nThis is the bounded deep draft checkpoint. Return the "
                    "best provisional report now; the controller will give "
                    "you one separate challenge pass."))
                if isinstance(forced, dict):
                    from .constraints import lint_report_facts
                    problems = lint_report_facts(ref.kind, forced)
                    if problems:
                        model_calls += 1
                        fixed = planner.force_submit(trace, extra=(
                            "\nThe provisional report failed format lint:\n - "
                            + "\n - ".join(problems)
                            + "\nReturn the corrected <report> XML now."))
                        if isinstance(fixed, dict):
                            forced = fixed
                    draft_report = forced
                    deep_review_started = True
                    deep_draft_forced = True
                    if rec is not None:
                        rec.log(ref.id, "deep_review_start", step=step,
                                forced=True,
                                draft_summary=str(forced.get("summary", ""))[:500])
                    planner.begin_deep_review(step, forced)
                    continue
            if (deep_review_started and isinstance(planner, LLMPlanner)
                    and planner._deep_steps_left is not None
                    and planner._deep_steps_left <= 0):
                # The challenge pass is bounded: ask for the corrected report.
                model_calls += 1
                final = planner.force_submit(trace, extra=(
                    "\nThe deep verification pass is over. Return the corrected "
                    "final report now."))
                if isinstance(final, dict):
                    report = final
                    deep_review_completed = True
                break
            action = planner.next_action(trace)
            model_calls += 1
            if deep_review_started and isinstance(planner, LLMPlanner) \
                    and planner._deep_steps_left is not None:
                planner._deep_steps_left -= 1
            kind = action.get("action")
            if kind == "invalid":
                # Loop guard for a broken backend only: several malformed
                # replies in a row (not a step limit; any valid action resets it).
                invalid += 1
                trace.append({"step": step, "ok": False,
                              "output": f"<invalid action> {action.get('raw', '')}"})
                if invalid >= 5:
                    break
                continue
            invalid = 0
            if kind in ("submit", "final"):
                if isinstance(action.get("report"), dict):
                    # submit-time format lint: prose conclusions must be
                    # dual-written into the structured facts fields — the
                    # verifier reads facts first, so a prose-only declaration
                    # is a format error (mol_000087 v19).  Reject and let the
                    # model fix its own report instead of patching downstream.
                    from .constraints import lint_report_facts
                    problems = lint_report_facts(ref.kind, action["report"])
                    if problems and lint_rejects < 2:
                        lint_rejects += 1
                        trace.append({"step": step, "ok": False, "output": (
                            "<report format lint FAILED — prose/facts mismatch:\n - "
                            + "\n - ".join(problems)
                            + "\nFix the facts fields (or retract the prose claim) "
                            "and return a corrected <report> XML>")})
                        continue
                    candidate_report = action["report"]
                    # Deep mode is an explicit second phase, not a larger
                    # hidden-reasoning budget: accept one draft, challenge
                    # its riskiest claim, then ship the revised report.
                    if self.deep and not deep_review_started:
                        draft_report = candidate_report
                        deep_review_started = True
                        if rec is not None:
                            rec.log(ref.id, "deep_review_start", step=step,
                                    draft_summary=str(
                                        candidate_report.get("summary", ""))[:500])
                        if isinstance(planner, LLMPlanner):
                            planner.begin_deep_review(step, candidate_report)
                        # Keep the draft as a safe fallback if the bounded
                        # challenge pass exhausts its step budget.
                        continue
                    report = candidate_report
                    if deep_review_started:
                        deep_review_completed = True
                break
            if kind == "parallel":
                actions = [a for a in action.get("actions", [])
                           if isinstance(a, dict)]
                # A final report must be alone.  Answer every id so the next
                # request remains protocol-valid, but execute no side effect.
                has_final = any(a.get("action") in ("submit", "final")
                                for a in actions)
                if has_final:
                    msg = ("parallel tool calls cannot include a final report; "
                           "resend the report alone or run the probes first")
                    events = [{"step": step, "ok": False, "output": msg}
                              for _ in actions]
                    rec_kinds = [""] * len(events)
                else:
                    with ThreadPoolExecutor(
                            max_workers=max(1, min(MAX_PARALLEL_TOOLS,
                                                   len(actions)))) as ex:
                        pairs = list(ex.map(lambda a: execute_tool(a, step), actions))
                    events = [p[0] for p in pairs]
                    rec_kinds = [p[1] for p in pairs]
                for event, rec_kind in zip(events, rec_kinds):
                    record_event(event, rec_kind)
                if isinstance(planner, LLMPlanner):
                    planner.feed_tool_results(
                        step, [feedback_for(e, step, i, len(events))
                               for i, e in enumerate(events)])
                trace_chars += sum(
                    len(str(e.get("output", ""))) + len(str(e.get("command", e.get("code", ""))))
                    for e in events)
                if self.max_trace_chars and trace_chars > self.max_trace_chars:
                    break
                continue
            if kind == "shell":
                event, rec_kind = execute_tool(action, step)
                record_event(event, rec_kind)
                if isinstance(planner, LLMPlanner):
                    planner.feed_tool_results(step, [feedback_for(event, step)])
                trace_chars += len(str(event.get("command", ""))) + len(event.get("output", ""))
                if self.max_trace_chars and trace_chars > self.max_trace_chars:
                    break
                continue
            if kind in {"read_file", "write_file", "edit_file"}:
                event, rec_kind = execute_tool(action, step)
                record_event(event, rec_kind)
                if isinstance(planner, LLMPlanner):
                    planner.feed_tool_results(step, [feedback_for(event, step)])
                trace_chars += len(str(event.get("path", ""))) + len(event.get("output", ""))
                if self.max_trace_chars and trace_chars > self.max_trace_chars:
                    break
                continue
            trace.append({"step": step, "ok": False,
                          "output": f"<unknown action {kind!r}>"})
            invalid += 1
            if invalid >= 5:
                break

        if report is None and draft_report is not None:
            # A cancelled or budget-exhausted deep pass must not erase the
            # useful first draft.  It is explicitly marked provisional in the
            # trace/metrics below, but remains a valid spectrum report.
            report = draft_report
        if report is None and isinstance(planner, LLMPlanner):
            model_calls += 1
            report = planner.force_submit(trace)
            if report is not None:
                # the dual-write rule applies to FORCED reports too —
                # budget-exhausted cases are exactly where the facts fields
                # get skipped (code-review A2: the lint used to stop at the
                # normal submit path only).
                from .constraints import lint_report_facts
                problems = lint_report_facts(ref.kind, report)
                if problems:
                    model_calls += 1
                    fixed = planner.force_submit(trace, extra=(
                        "\nYour forced report FAILED the format lint:\n - "
                        + "\n - ".join(problems)
                        + "\nFix the facts fields (or retract the prose claim) "
                        "and resubmit the <report> XML ONCE more>"))
                    if fixed is not None:
                        report = fixed

        usage = planner.usage() if hasattr(planner, "usage") else {}
        # Credit assignment: only skills the model declares it actually
        # followed (and that were really retrieved) count.  Never blame/
        # credit every retrieved card — that was the old repo's flaw.
        retrieved_ids = {s.id for s in skills}
        declared = (report or {}).get("skills_used", [])
        if not isinstance(declared, list):
            declared = []
        skills_used = [str(x) for x in declared if str(x) in retrieved_ids]
        facts = (report or {}).get("facts", {})
        if not isinstance(facts, dict):
            facts = {}
        raw_observations = (report or {}).get("observations", [])
        observations = [dict(item) for item in raw_observations[:40]
                        if isinstance(item, dict)] if isinstance(raw_observations, list) else []
        raw_constraints = (report or {}).get("candidate_constraints", [])
        candidate_constraints = [dict(item) for item in raw_constraints[:20]
                                 if isinstance(item, dict)] if isinstance(raw_constraints, list) else []
        # Controller-measured axis coverage: one constraint vocabulary, and no
        # absence claim outside the region this file actually spans.
        from .report_normalize import measured_ranges, normalize_constraints
        axis_ranges = measured_ranges(ref.path, ref.kind)
        candidate_constraints = normalize_constraints(candidate_constraints, axis_ranges)
        if axis_ranges:
            facts = dict(facts)
            facts["axis_coverage_ppm"] = {("1H" if k == "h" else "13C"): list(v)
                                          for k, v in axis_ranges.items()}
        rep = SpectrumReport(
            spectrum_id=ref.id,
            kind=ref.kind,
            summary=str((report or {}).get("summary") or "") or (
                "budget exhausted before final report" if report is None else ""),
            functional_groups=_str_list((report or {}).get("functional_groups")),
            fragments=_str_list((report or {}).get("fragments")),
            evidence=_str_list((report or {}).get("evidence")),
            observations=observations,
            uncertainties=_str_list((report or {}).get("uncertainties")),
            confidence=_confidence((report or {}).get("confidence")),
            skills_used=skills_used,
            facts=facts,
            candidate_constraints=candidate_constraints,
            metrics={
                "size_bytes": ref.size_bytes,
                "trace_chars": trace_chars,
                "model_calls": model_calls,
                "steps": len(trace),
                "deep_enabled": self.deep,
                "deep_review_started": deep_review_started,
                "deep_review_completed": deep_review_completed,
                "deep_draft_forced": deep_draft_forced,
                "wall_seconds": round(perf_counter() - started, 6),
                **{f"llm_{k}": v for k, v in usage.items()},
            },
        )
        if rec is not None:
            rec.log(ref.id, "report", report=rep.main_view(),
                    skills_used=skills_used, metrics=rep.metrics)
        shell.close()
        return rep, {"ref": ref.public_view(), "trace": trace, "skills_used": rep.skills_used,
                     "report": rep.to_dict(), "usage": usage}


def _str_list(value: Any, limit: int = 20) -> list[str]:
    """Coerce a model-written list field; a bare string is one item, other
    non-list values (null, numbers, objects) are dropped instead of crashing."""
    if isinstance(value, str):
        value = [value] if value.strip() else []
    if not isinstance(value, list):
        return []
    return [str(x) for x in value if x is not None][:limit]


def _confidence(value: Any) -> float:
    try:
        return max(0.0, min(1.0, float(value)))
    except (TypeError, ValueError):
        return 0.0
