"""Verifier sub-agents A_ver and the deterministic cross-check (Section 3.3).

- ``run_cross_check`` runs the cross-check skill script on the raw spectra
  (no model turn) with the same reference code as the analyzers and
  reconciles quantities several spectra share: H budget, exchangeable H,
  carbon classes and the C-F merged carbon count.
- ``verify_candidates`` starts one verifier per candidate, in parallel: a
  separate code agent in a sandboxed workspace with the reports, the
  candidate, its binding to the 2D rows, its skill and the source of its
  scripts, and Bash/Read/Write/Edit tools.  It sees no raw spectrum, tries to
  refute its candidate row by row, and ends with one <verdict> XML element.
"""

from __future__ import annotations

import copy
import json
import os
from concurrent.futures import ThreadPoolExecutor
from typing import Any, Optional

from .workspace import Workspace
from .llm import ChatHistory, OpenAIChat, attach_reasoning, extract_json
from .prompts import READ_TOOL_DESCRIPTION, READ_TOOL_PARAMETERS
from .skills import render_skill

_TOOLS = [
    {"type": "function", "function": {
        "name": "Bash",
        "description": "Run a Bash command in the workspace (Python 3 with numpy and RDKit).",
        "parameters": {"type": "object", "properties": {"command": {"type": "string"}},
                       "required": ["command"], "additionalProperties": False}}},
    {"type": "function", "function": {
        "name": "Read", "description": READ_TOOL_DESCRIPTION,
        "parameters": READ_TOOL_PARAMETERS}},
    {"type": "function", "function": {
        "name": "Write",
        "description": "Create or overwrite a workspace file (relative path) with its full text.",
        "parameters": {"type": "object", "properties": {
            "file_path": {"type": "string"}, "content": {"type": "string"}},
            "required": ["file_path", "content"], "additionalProperties": False}}},
    {"type": "function", "function": {
        "name": "Edit",
        "description": "Replace old_string with new_string in a workspace file.",
        "parameters": {"type": "object", "properties": {
            "file_path": {"type": "string"}, "old_string": {"type": "string"},
            "new_string": {"type": "string"}, "replace_all": {"type": "boolean"}},
            "required": ["file_path", "old_string", "new_string"],
            "additionalProperties": False}}},
]

_SYSTEM = """You are a {ROLE} in a spectroscopic structure-elucidation system.

# Environment
 - Every Bash command runs in your workspace root (no `cd` needed). Python 3
   with numpy and RDKit is available; there is no network.
 - Your skill card (also in `SKILL.md`) and the complete source of its
   scripts (in `skill/scripts/`) are in the first user message. Run the
   script the card names first; its output is the measurement.
 - Tool results contain only the tool's output; a non-zero exit is reported
   as `Exit code N`.

# Rules
 - Write your own code for every number; report only what your commands
   printed. Several Bash calls in one turn run in order.
 - Each turn has an output limit of {TURN_TOKENS} tokens, thinking included.
   Keep the thinking of one turn well below it and end the turn with a tool
   call or the final answer.
 - There is no step limit, but the card's script does most of the work: a
   good answer needs only a few commands. When done, reply with no tool
   call and exactly one XML element in the format of the skill card (no
   Markdown fence, no prose around it).
"""


def _turn_tokens() -> tuple[int, int]:
    stated = int(os.environ.get("SPECODEX_MAIN_STATED_TOKENS", "8000"))
    real = int(os.environ.get("SPECODEX_MAIN_MAX_TOKENS", "24000"))
    return stated, real


class CodeAgentRun:
    """One tool-using conversation that ends with one XML element."""

    def __init__(self, llm: Any, role: str, brief: str, shell: Workspace,
                 recorder=None, actor: str = "aux", cancel_event=None, parse=None):
        self.llm = copy.copy(llm) if isinstance(llm, OpenAIChat) else llm
        if isinstance(self.llm, OpenAIChat):
            self.llm.empty_retries = False
        stated, self.max_tokens = _turn_tokens()
        system = _SYSTEM.replace("{ROLE}", role).replace("{TURN_TOKENS}", str(stated))
        self.hist = ChatHistory([{"role": "system", "content": system},
                                 {"role": "user", "content": brief}])
        self.shell, self.recorder, self.actor = shell, recorder, actor
        # final-answer parser: the fixed XML format, JSON as a fallback
        self.parse = parse or (lambda text: None)
        self.cancel_event = cancel_event
        self.usage = {"prompt_tokens": 0, "completion_tokens": 0, "total_tokens": 0}
        self.turns = 0
        self.tool_calls = 0

    def _log(self, kind: str, **fields: Any) -> None:
        if self.recorder is not None:
            self.recorder.log(self.actor, kind, **fields)

    def _execute(self, name: str, args: dict[str, Any]) -> str:
        args = args if isinstance(args, dict) else {}
        if name == "Bash":
            result = self.shell.run(str(args.get("command") or ""))
            self._log("shell", command=args.get("command", ""), output=result.output,
                      ok=result.ok)
            return result.output
        path = str(args.get("file_path") or args.get("path") or "")
        if name == "Read":
            result = self.shell.read_file(path, args.get("offset"), args.get("limit"))
            self._log("read_file", path=path, offset=args.get("offset"),
                      limit=args.get("limit"), output=result.output, ok=result.ok)
            return result.output
        if name == "Write":
            return self.shell.write_file(path, args.get("content")).output
        if name == "Edit":
            return self.shell.edit_file(path, [{
                "op": "replace", "old": args.get("old_string"),
                "new": args.get("new_string"),
                "replace_all": bool(args.get("replace_all", False))}]).output
        return f"unknown tool {name!r}; available tools are Bash, Read, Write, Edit"

    def run(self) -> dict[str, Any]:
        idle = 0          # consecutive turns without a tool call or a final answer
        while True:
            if self.cancel_event is not None and self.cancel_event.is_set():
                return {"error": "cancelled"}
            if idle >= 8:   # loop guard: thinking stays on, the run ends instead
                return {"error": "no tool call or final XML element in 8 consecutive turns"}
            try:
                response = self.llm.complete(
                    self.hist.messages, tools=_TOOLS,
                    max_tokens=self.max_tokens, max_budget=self.max_tokens,
                    reasoning_effort=os.environ.get("SPECODEX_MAIN_REASONING_EFFORT", "low"),
                    reasoning_keep_last=1, disable_thinking=False)
            except Exception as exc:
                return {"error": f"{type(exc).__name__}: {exc}"[:500]}
            self.turns += 1
            for key in self.usage:
                self.usage[key] += int((response.get("usage") or {}).get(key, 0) or 0)
            calls = response.get("tool_calls") or []
            text = str(response.get("text") or "")
            reasoning = str(response.get("reasoning") or "")
            self._log("llm_turn", response=text, reasoning=reasoning,
                      usage=response.get("usage", {}), n_calls=len(calls))
            if calls:
                idle = 0
                ids = [str(c.get("id") or f"call-{self.turns}-{i}") for i, c in enumerate(calls)]
                self.hist.add_assistant(attach_reasoning({
                    "role": "assistant", "content": text,
                    "tool_calls": [{"id": i, "type": "function", "function": {
                        "name": c.get("name"), "arguments": json.dumps(
                            c.get("arguments") or {}, ensure_ascii=False)}}
                        for i, c in zip(ids, calls)]}, reasoning), pending_ids=ids)
                outputs = []
                for call in calls:
                    self.tool_calls += 1
                    out = self._execute(str(call.get("name") or ""), call.get("arguments") or {})
                    outputs.append(out if len(out) <= 7000 else out[:6500] + "\n<truncated>")
                self.hist.answer_many(outputs)
                continue
            answer = self.parse(text) or extract_json(text)
            if isinstance(answer, dict) and answer:
                return answer
            idle += 1
            capped = (response.get("finish_reason") == "length" or int(
                (response.get("usage") or {}).get("completion_tokens", 0) or 0)
                >= int(self.max_tokens * 0.98))
            content = text or "<empty response>"
            if capped and reasoning.strip():
                content = "[analysis so far, cut at the output limit]\n" + reasoning.strip()[-12000:]
            self.hist.add_assistant(attach_reasoning(
                {"role": "assistant", "content": content}, reasoning))
            self.hist.add_user(
                "Output token limit reached. Continue thinking directly from where your "
                "analysis stopped (no apology, no recap); when it reaches a decision, end "
                "the turn with a tool call or the final XML element."
                if capped else
                "Your reply had no tool call and no final XML element. Continue with a "
                "tool call, or return the final XML element now.")


def _workspace(skill: Any, input_spectra, reports, extra_files: dict[str, Any]):
    shell = Workspace(
        mode="main", skill_text=str(getattr(skill, "body", "") or ""),
        skill_dirs=[skill.path] if getattr(skill, "path", None) else None,
        input_spectra=input_spectra)
    shell.update_main_context(None, reports)
    for name, value in extra_files.items():
        shell._atomic_text(shell.root / name, json.dumps(value, ensure_ascii=False, indent=2))
    shell._snapshot_protected()
    for name in extra_files:
        path = (shell.root / name).resolve()
        if path.is_file():
            shell._protected[path] = path.read_bytes()
    return shell


def run_cross_check(llm, reports, input_spectra, formula: Optional[str], skill,
                    recorder=None, cancel_event=None) -> dict[str, Any]:
    """Run the cross-check skill script on the raw spectra (no model turn).

    The script calls the same functions the analyzers ran, so the
    reconciliation is deterministic; its source goes into the main agent
    context with the result (``cross_check_source``)."""
    shell = _workspace(skill, input_spectra, reports, {})
    try:
        cmd = "python3 skill/scripts/cross_check.py --json cross_check.json"
        if formula:
            cmd += f" --formula {formula}"
        run = shell.run(cmd + " > /dev/null")
        if recorder is not None:
            recorder.log("cross_check", "shell", command=cmd, output=run.output, ok=run.ok)
        try:
            result = json.loads((shell.root / "cross_check.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            result = {"error": "cross_check.py failed: " + run.output[-800:]}
        result["_diagnostics"] = {"turns": 0, "tool_calls": 1,
                                  "usage": {"prompt_tokens": 0, "completion_tokens": 0,
                                            "total_tokens": 0}}
        return result
    finally:
        shell.close()


def cross_check_source(skill) -> str:
    """Source of the cross-check script, for the main agent context."""
    path = os.path.join(getattr(skill, "path", "") or "", "scripts", "cross_check.py")
    try:
        from .modalities import render_code
        return render_code(open(path, encoding="utf-8").read())
    except OSError:
        return ""


def _verify_one(llm, candidate, reports, input_spectra, formula, cross_check, skill,
                recorder, cancel_event) -> dict[str, Any]:
    from .binding import bind_candidate
    try:
        binding = bind_candidate(candidate["smiles"], reports)
    except Exception as exc:  # binding is an aid; the verifier still runs
        binding = {"available": False, "reason": f"{type(exc).__name__}: {exc}"[:300]}
    extra = {"candidate.json": candidate, "binding.json": binding}
    if cross_check:
        extra["cross_check.json"] = cross_check
    # No raw spectra: the verifier judges the reports, cross check and
    # binding; re-reading the spectra is the analyzers' job.
    shell = _workspace(skill, [], reports, extra)
    try:
        brief = (f"Verify candidate {candidate['id']} (SMILES {candidate['smiles']}) "
                 f"against the evidence. "
                 + (f"MS formula: {formula}. " if formula else "")
                 + "Follow the skill card below: run its script once, read its table "
                 "(row resolution included), return the <verdict> XML.\n\n" + render_skill(skill))
        from .xml_format import parse_verdict
        agent = CodeAgentRun(llm, "adversarial candidate verifier", brief, shell,
                             recorder=recorder, actor=f"verifier_{candidate['id']}",
                             cancel_event=cancel_event, parse=parse_verdict)
        result = agent.run()
    finally:
        shell.close()
    verdict = str(result.get("verdict") or "").lower()
    if verdict not in {"refuted", "uncertain", "consistent"}:
        verdict = "uncertain" if not result.get("error") else "error"
    hard = list(result.get("hard_conflicts") or [])
    two_d = [c for c in hard if str(c.get("check", "")).lower().split(":")[0]
             in ("hmbc", "cosy", "hmbc_rows", "cosy_rows", "2d", "row")]
    if verdict == "refuted" and (not hard or (len(two_d) == len(hard) and len(two_d) < 2)):
        # A refutation must name its hard conflict, and one unexplained 2D
        # row is not enough: on the dev traces a single strong NO PAIR row
        # also hit 9/136 correct structures, two hit none.
        verdict = "uncertain"
    try:
        score = max(0.0, min(1.0, float(result.get("score", 0.0))))
    except (TypeError, ValueError):
        score = 0.0
    return {"id": candidate["id"], "smiles": candidate["smiles"], "verdict": verdict,
            "binding": _binding_summary(binding),
            "score": score,
            "hard_conflicts": list(result.get("hard_conflicts") or [])[:20],
            "soft_conflicts": list(result.get("soft_conflicts") or [])[:20],
            "supported": list(result.get("supported") or [])[:20],
            "fix_hint": str(result.get("fix_hint") or "")[:600],
            "error": result.get("error", ""),
            "diagnostics": {"turns": agent.turns, "tool_calls": agent.tool_calls,
                            "usage": agent.usage}}


def _binding_summary(binding: dict[str, Any]) -> dict[str, Any]:
    if not binding.get("available"):
        return {"available": False, "reason": binding.get("reason", "")}
    out = {}
    if binding["hmbc"]["reported"]:
        out["hmbc_explained"] = f"{binding['hmbc']['explained']}/{binding['hmbc']['reported']}"
        out["hmbc_unexplained_strong"] = binding["hmbc"]["unexplained_strong"]
    if binding["cosy"]["reported"]:
        out["cosy_unexplained"] = len(binding["cosy"]["unexplained"])
    out["hsqc_unbound"] = len(binding["hsqc"]["unbound"])
    out["hsqc_class_mismatch"] = len(binding["hsqc"].get("class_mismatch") or [])
    return out


def verify_candidates(llm, candidates, reports, input_spectra, formula, cross_check,
                      skill, recorder=None, cancel_event=None) -> list[dict[str, Any]]:
    """Run one adversarial verifier per candidate, concurrently."""
    if not candidates:
        return []
    with ThreadPoolExecutor(max_workers=len(candidates)) as pool:
        futures = [pool.submit(_verify_one, llm, c, reports, input_spectra, formula,
                               cross_check, skill, recorder, cancel_event)
                   for c in candidates]
        out = []
        for candidate, fut in zip(candidates, futures):
            try:
                out.append(fut.result())
            except Exception as exc:
                out.append({"id": candidate["id"], "smiles": candidate.get("smiles", ""),
                            "verdict": "error", "score": 0.0, "hard_conflicts": [],
                            "error": f"{type(exc).__name__}: {exc}"[:500]})
    return out
