"""Model backends.

`OpenAIChat` talks to any OpenAI-compatible chat-completions endpoint and is
shared by all agents (retries, reasoning-history compaction, token usage).
"""

from __future__ import annotations

import json
import random
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Optional

from .config import (DEFAULT_LLM_BASE_URL, llm_api_key, llm_base_url, llm_model, llm_timeout,
                     llm_max_retries, llm_wire_api,
                     reasoning_effort as reasoning_effort_fn)


class LLMError(RuntimeError):
    """Transport-layer failure with a retry/fallback classification.

    kind:
      "protocol"          — deterministic request error (HTTP 400 invalid
                            request, broken tool-call pairing, ...).  Fail
                            FAST: resending the same history can only fail
                            again (runs_v20 lesson: 400 -> 'retry without
                            tools' -> same 400 -> case killed).
      "tools_unsupported" — the backend rejected the `tools` feature itself;
                            falling back to the plain-JSON protocol is the
                            legitimate response.
      "transient"         — retryable exhaustion (429/5xx/timeouts after
                            max_retries).
    """

    def __init__(self, message: str, *, kind: str):
        super().__init__(message)
        self.kind = kind


def _classify_http_error(code: int, detail: str, had_tools: bool) -> str:
    low = detail.lower()
    if had_tools and code == 400 and (
            ("tool" in low or "function" in low)
            and any(w in low for w in ("unknown", "unsupported", "unexpected",
                                       "unrecognized", "not supported",
                                       "invalid parameter", "unknown field"))):
        return "tools_unsupported"
    return "protocol"


class ChatHistory:
    """Append-only chat history with a HARD tool-call pairing invariant:
    every assistant tool_call is answered by a role=tool message before the
    next request is built.  This replaces hand-rolled single-pending-id
    bookkeeping, which (a) silently dropped parallel tool_calls and (b) sent
    a role=user message after an assistant tool_call on any slip — the
    deterministic HTTP 400 'tool_calls must be followed by tool messages'
    that killed 25/25 runs_v20 cases.

    The loop never touches ids: it appends the assistant turn with ALL
    tool_calls queued, and every queued id is answered with its own result.
    """

    def __init__(self, messages: Optional[list[dict[str, Any]]] = None):
        self.messages: list[dict[str, Any]] = list(messages or [])
        self._pending: list[str] = []

    def add_user(self, content: str) -> None:
        self.messages.append({"role": "user", "content": content})

    def add_assistant(self, msg: dict[str, Any],
                      pending_ids: Optional[list[str]] = None) -> None:
        self.messages.append(msg)
        self._pending.extend(pending_ids or [])

    def answer(self, content: str) -> None:
        """Answer the oldest unanswered tool_call; when nothing is pending
        this is a plain instruction and goes as a user message."""
        if self._pending:
            self.messages.append({"role": "tool",
                                  "tool_call_id": self._pending.pop(0),
                                  "content": content})
        else:
            self.add_user(content)

    def answer_many(self, contents: list[str]) -> None:
        """Answer pending tool calls in their original request order."""
        if len(contents) > len(self._pending):
            raise ValueError("more tool results than pending tool calls")
        for content in contents:
            self.messages.append({"role": "tool",
                                  "tool_call_id": self._pending.pop(0),
                                  "content": content})

    def skip_unanswered(self, reason: str) -> None:
        """Safety fallback: drain any tool ids left unanswered by an
        executor error or an intentionally rejected mixed action set."""
        while self._pending:
            self.messages.append({"role": "tool",
                                  "tool_call_id": self._pending.pop(0),
                                  "content": reason})

    @staticmethod
    def repair_pairing(messages: list[dict[str, Any]]) -> list[dict[str, Any]]:
        """Return a transport-safe copy with tool calls paired in place.

        A few OpenAI-compatible gateways validate the serialized history more
        strictly than the local planner.  In particular, a stale compression
        or a model-emitted parallel call can leave one assistant ``tool_calls``
        turn without the corresponding contiguous ``role=tool`` messages.
        Repair only the transport copy: preserve every existing result and
        insert a small placeholder for an actually missing id before the next
        non-tool message.  This prevents a late HTTP 400 from discarding an
        otherwise complete spectrum report.
        """
        # Rebuild the transport copy. Some gateways reject a tool result that
        # is separated from its assistant call by a compression/user turn.
        # Preserve results, but make each assistant -> contiguous tool block
        # explicit; demote genuinely orphaned results to ordinary context.
        source = [dict(m) for m in messages]
        repaired: list[dict[str, Any]] = []
        consumed: set[int] = set()
        for i, msg in enumerate(source):
            if i in consumed:
                continue
            calls = msg.get("tool_calls") or []
            if msg.get("role") != "assistant" or not calls:
                if msg.get("role") == "tool":
                    repaired.append({"role": "user", "content":
                                     "Tool result (orphaned in history): "
                                     + str(msg.get("content", ""))})
                else:
                    repaired.append(msg)
                continue
            repaired.append(msg)
            ids = [c.get("id") for c in calls if c.get("id")]
            found: dict[str, dict[str, Any]] = {}
            for j in range(i + 1, len(source)):
                nxt = source[j]
                if j in consumed:
                    continue
                if (j > i + 1 and nxt.get("role") == "assistant"
                        and nxt.get("tool_calls")):
                    break
                if nxt.get("role") == "tool" and nxt.get("tool_call_id") in ids:
                    found.setdefault(str(nxt.get("tool_call_id")), nxt)
                    consumed.add(j)
            for tcid in ids:
                repaired.append(found.get(tcid, {
                    "role": "tool", "tool_call_id": tcid,
                    "content": "<missing tool result; continue>",
                }))
        return repaired


class OpenAIChat:
    def __init__(
        self,
        model: str,
        base_url: str = DEFAULT_LLM_BASE_URL,
        api_key: Optional[str] = None,
        timeout: int = 600,
        max_retries: int = 10,
        wire_api: str = "auto",
        empty_retries: bool = True,
    ):
        self.model = model
        # ``max_retries`` bounds transport retries (429/5xx/timeouts).
        # ``empty_retries`` controls the separate recovery for a reply that
        # spent the whole budget on reasoning: callers with their own rescue
        # turn (the main agent) disable it but keep transport retries.
        self.empty_retries = empty_retries
        self.base_url = base_url.rstrip("/")
        self.api_key = api_key or llm_api_key()
        self.timeout = timeout
        self.max_retries = max_retries
        # Keep one public client class for the scaffold.  The SDK-backed
        # Responses transport is selected with SPECODEX_LLM_WIRE_API.
        if wire_api == "auto":
            detected = llm_wire_api()
            self.wire_api = detected
        else:
            self.wire_api = wire_api
        if self.wire_api not in {"chat", "responses"}:
            raise ValueError("wire_api must be chat or responses")
        self._responses_client = None

    @classmethod
    def from_env(cls) -> "OpenAIChat":
        model = llm_model()
        if not model:
            raise RuntimeError("SPECODEX_LLM_MODEL is not set")
        return cls(model=model, base_url=llm_base_url(),
                   timeout=llm_timeout(), max_retries=llm_max_retries(),
                   wire_api=llm_wire_api())

    @staticmethod
    def _compact_reasoning(messages: list[dict[str, str]],
                            keep_last: Optional[int]) -> list[dict[str, str]]:
        # token-compaction (cost agent, analysis_cost.md): with thinking on,
        # reasoning_content piles up to 84% of the main agent prompt by
        # round 14.  Keep the field present (the gateway once 400'd on
        # missing reasoning_content) but stub old turns' values — probe
        # verified a stub value is accepted.  Work on a COPY: the transport
        # layer must never mutate the caller's conversation history
        # (code-review A4 — the in-place rewrite was an invisible
        # side-effect on the agent loop's own memory).
        if keep_last is None:
            return messages
        compacted = [dict(m) for m in messages]
        seen = 0
        for msg in reversed(compacted):
            if msg.get("role") != "assistant":
                continue
            seen += 1
            if seen > keep_last and "reasoning_content" in msg:
                msg["reasoning_content"] = "[reasoning truncated]"
        return compacted

    def _build_body(self, messages: list[dict[str, str]], budget: int,
                    disable_thinking: bool, tools: Optional[list[dict]],
                    reasoning_effort: Optional[str],
                    nudge: Optional[str]) -> dict[str, Any]:
        body: dict[str, Any] = {
            "model": self.model,
            # the nudge rides the REQUEST only — the caller's history
            # must not accumulate one scolding per truncated reply.
            "messages": (messages + [{"role": "user", "content": nudge}]
                         if nudge else messages),
            "max_tokens": budget,
        }
        if tools:
            body["tools"] = tools
            body["tool_choice"] = "auto"
        if disable_thinking:
            # escape hatch only: the proxy honors this switch on SOME
            # backends; reasoning_effort is honored everywhere and at
            # least halves the thinking budget on non-compliant ones.
            body["thinking"] = {"type": "disabled"}
            body["reasoning_effort"] = "low"
        else:
            # DEFAULT: thinking ON with a generous budget.  The agent
            # loops append the returned reasoning_content back into the
            # conversation history (see attach_reasoning()), so the
            # model builds on its own analysis instead of re-deriving
            # from bare conclusions every turn.  Per-role override:
            # The main agent's assembly reasoning can spiral into
            # exhaustive fragment enumeration at high (v13: 85-95k
            # chars/turn, 40k-token truncations), so it runs medium
            # while analyzers stay high.
            body["reasoning_effort"] = (reasoning_effort or reasoning_effort_fn())
        return body

    @staticmethod
    def _parse_choice(data: dict[str, Any]) -> dict[str, Any]:
        msg = data["choices"][0]["message"]
        content = msg.get("content") or ""
        tool_calls = []
        for tc in msg.get("tool_calls") or []:
            fn = (tc or {}).get("function") or {}
            try:
                args = json.loads(fn.get("arguments") or "{}")
            except json.JSONDecodeError:
                args = {"_raw": fn.get("arguments")}
            tool_calls.append({"id": tc.get("id"), "name": fn.get("name"),
                               "arguments": args if isinstance(args, dict) else {"_raw": args}})
        return {
            "text": content,
            "reasoning": msg.get("reasoning_content") or "",
            "usage": data.get("usage", {}),
            "tool_calls": tool_calls,
        }

    def complete(self, messages: list[dict[str, str]], max_tokens: int = 20000,
                 disable_thinking: bool = False,
                 reasoning_keep_last: Optional[int] = None,
                 tools: Optional[list[dict]] = None,
                 reasoning_effort: Optional[str] = None,
                 max_budget: int = 80000) -> dict[str, Any]:
        messages, tools = _model_view(messages, tools)
        if self.wire_api == "responses":
            return self._complete_responses(
                messages, max_tokens=max_tokens,
                disable_thinking=disable_thinking,
                reasoning_keep_last=reasoning_keep_last,
                tools=tools, reasoning_effort=reasoning_effort,
                max_budget=max_budget)
        messages = self._compact_reasoning(messages, reasoning_keep_last)
        # Validate/repair only the request copy.  The planner's authoritative
        # history remains untouched so tool ids and trace bookkeeping stay
        # consistent across retries and parallel branches.
        messages = ChatHistory.repair_pairing(messages)
        data = None
        last_exc: Optional[Exception] = None
        budget = max_tokens
        empty_retries = 0
        nudge: Optional[str] = None
        # If a reasoning model exhausts a turn without emitting content or a
        # tool call, the retry is a recovery turn, not another opportunity to
        # deliberate indefinitely.  Drop to low effort so the model must
        # serialize the candidate/final answer it already considered.
        retry_reasoning_effort = reasoning_effort
        spent = {"prompt_tokens": 0, "completion_tokens": 0, "total_tokens": 0}

        def with_spent(parsed: dict[str, Any]) -> dict[str, Any]:
            # Discarded empty attempts still cost tokens; report them.
            usage = dict(parsed.get("usage") or {})
            for key, value in spent.items():
                usage[key] = int(usage.get(key, 0) or 0) + value
            parsed["usage"] = usage
            return parsed

        for attempt in range(1, self.max_retries + 1):
            body = self._build_body(messages, budget, disable_thinking, tools,
                                    retry_reasoning_effort, nudge)
            req = urllib.request.Request(
                f"{self.base_url}/chat/completions",
                data=json.dumps(body).encode(),
                headers={
                    "Content-Type": "application/json",
                    **({"Authorization": f"Bearer {self.api_key}"} if self.api_key else {}),
                },
            )
            try:
                data = self._post(req)
            except urllib.error.HTTPError as exc:
                detail = exc.read().decode(errors="replace")[:500]
                # transient upstream problems (channel down, rate/key limits)
                # are worth retrying; hard request errors are not.
                retryable = exc.code in (408, 409, 425, 429, 500, 502, 503, 504) or (
                    exc.code == 403 and "limit" in detail.lower())
                if not retryable or attempt >= self.max_retries:
                    kind = ("transient" if retryable else
                            _classify_http_error(exc.code, detail,
                                                 had_tools=tools is not None))
                    raise LLMError(
                        f"LLM endpoint returned HTTP {exc.code}: {detail}",
                        kind=kind) from exc
                last_exc = exc
                # 429 windows on the shared gateway last minutes, not seconds:
                # back off patiently (15/30/45... capped 120s) instead of
                # stampeding the RPM limiter with rapid retries (new_100 ds
                # retry: 64/78 cases died inside the old 255s total window).
                retry_after = exc.headers.get("Retry-After") if exc.headers else None
                try:
                    wait_s = float(retry_after) if retry_after else min(15 * attempt, 120)
                except ValueError:
                    wait_s = min(15 * attempt, 120)
                time.sleep(min(wait_s, 180) + random.uniform(0, 3))
                continue
            except Exception as exc:  # timeouts, connection resets: retry
                last_exc = exc
                if attempt < self.max_retries:
                    time.sleep(min(2 ** attempt, 20) + random.uniform(0, 1))
                continue
            if not isinstance(data, dict) or not data.get("choices"):
                # 200 with an error body (gateway quota/route errors).
                last_exc = RuntimeError(f"response without choices: {str(data)[:300]}")
                data = None
                if attempt < self.max_retries:
                    time.sleep(min(5 * attempt, 60))
                continue
            choice = data["choices"][0]
            parsed = self._parse_choice(data)
            parsed["finish_reason"] = choice.get("finish_reason")
            content = parsed["text"]
            tool_calls = parsed["tool_calls"]
            # reasoning models can burn the whole budget on thinking and
            # return empty content (finish_reason=length).  v13 lesson
            # (mol_000024): silent retries reproduce the SAME 40k-token
            # reasoning spiral — two empty 40k turns burned 50 min.  So:
            # retry once with an explicit wrap-up nudge, then escalate the
            # budget (doubling, capped by the caller's max_budget — the
            # main agent keeps it low because ONE giant turn can eat a
            # whole case's wall clock; v15 mol_000065: 75 min for 50k tok).
            if (self.empty_retries and not content and not tool_calls
                    and choice.get("finish_reason") == "length"
                    and (empty_retries < 1 or budget < max_budget)
                    and attempt < self.max_retries):
                # This attempt is discarded; its tokens were still spent.
                for key in spent:
                    spent[key] += int((parsed.get("usage") or {}).get(key, 0) or 0)
                if empty_retries < 1:
                    empty_retries += 1
                    retry_reasoning_effort = "low"
                    nudge = ("Your previous reply hit the output-token limit "
                             "and returned NOTHING. Switch to a short "
                             "refinement turn: emit one candidate SMILES and "
                             "call check, or emit the final JSON now. Stop "
                             "enumerating possibilities.")
                    time.sleep(2)
                    continue
                budget = min(budget * 2, max_budget)
                empty_retries = 0
                nudge = None
                continue
            return with_spent(parsed)
        if data is None:
            raise LLMError(
                f"LLM endpoint unreachable after {self.max_retries} attempts: {last_exc}",
                kind="transient")
        # every attempt came back empty (reasoning exhaustion): return the
        # empty response instead of raising; callers treat it as an invalid
        # action and recover instead of killing the whole run.
        parsed = self._parse_choice(data)
        parsed["finish_reason"] = (data["choices"][0] or {}).get("finish_reason")
        parsed.pop("tool_calls", None)
        return with_spent(parsed)

    @staticmethod
    def _responses_input(messages: list[dict[str, Any]]) -> list[dict[str, Any]]:
        """Translate the scaffold's ChatHistory into Responses input items.

        Responses represents tool turns as ``function_call`` and
        ``function_call_output`` items, rather than Chat Completions' nested
        ``tool_calls``/``role=tool`` messages.  Keeping this conversion at the
        transport boundary lets the existing planner and pairing invariants
        stay unchanged.
        """
        result: list[dict[str, Any]] = []
        for msg in messages:
            role = msg.get("role")
            if role == "tool":
                result.append({
                    "type": "function_call_output",
                    "call_id": msg.get("tool_call_id", ""),
                    "output": str(msg.get("content", "")),
                })
                continue
            calls = msg.get("tool_calls") or []
            if role == "assistant" and calls:
                # A single assistant turn may contain parallel calls.
                if msg.get("content"):
                    result.append({"role": "assistant",
                                   "content": str(msg["content"])})
                for tc in calls:
                    fn = tc.get("function") or {}
                    args = fn.get("arguments", {})
                    if not isinstance(args, str):
                        args = json.dumps(args, ensure_ascii=False)
                    result.append({
                        "type": "function_call",
                        "call_id": tc.get("id", ""),
                        "name": fn.get("name", ""),
                        "arguments": args,
                    })
                continue
            if role in {"system", "developer", "user", "assistant"}:
                content = msg.get("content", "")
                # Strings are accepted by the SDK, but explicit typed content
                # avoids the proxy confusing Chat and Responses payloads.
                ctype = "output_text" if role == "assistant" else "input_text"
                result.append({"role": role, "content": [{
                    "type": ctype, "text": str(content)
                }]})
            else:
                result.append({"role": "user", "content": [{
                    "type": "input_text", "text": str(msg)
                }]})
        return result

    @staticmethod
    def _responses_tools(tools: Optional[list[dict[str, Any]]]) -> Optional[list[dict[str, Any]]]:
        if not tools:
            return None
        converted: list[dict[str, Any]] = []
        for tool in tools:
            if tool.get("type") != "function":
                converted.append(tool)
                continue
            # Chat schema: {type:function, function:{name,...}}
            # Responses schema: {type:function, name,...}.
            fn = tool.get("function") or {}
            item = {"type": "function", **fn}
            converted.append(item)
        return converted

    @staticmethod
    def _responses_usage(usage: Any) -> dict[str, int]:
        if usage is None:
            return {"prompt_tokens": 0, "completion_tokens": 0,
                    "total_tokens": 0}
        def value(name: str) -> int:
            try:
                return int(getattr(usage, name, 0) or 0)
            except (TypeError, ValueError):
                return 0
        return {"prompt_tokens": value("input_tokens"),
                "completion_tokens": value("output_tokens"),
                "total_tokens": value("total_tokens")}

    def _complete_responses(self, messages: list[dict[str, Any]], *,
                            max_tokens: int, disable_thinking: bool,
                            reasoning_keep_last: Optional[int],
                            tools: Optional[list[dict]],
                            reasoning_effort: Optional[str],
                            max_budget: int) -> dict[str, Any]:
        """Call a Responses endpoint through the official SDK.

        The roll provider requires ``store=false`` and ``stream=true``.  The
        SDK handles SSE framing; this method only reduces typed events to the
        scaffold's stable ``text/reasoning/tool_calls/usage`` result shape.
        """
        try:
            from openai import OpenAI
        except ImportError as exc:  # pragma: no cover - deployment guard
            raise LLMError("Responses transport requires the openai Python SDK",
                           kind="protocol") from exc
        messages = self._compact_reasoning(messages, reasoning_keep_last)
        messages = ChatHistory.repair_pairing(messages)
        client = self._responses_client
        if client is None:
            client = OpenAI(base_url=self.base_url, api_key=self.api_key,
                            timeout=self.timeout, max_retries=0)
            self._responses_client = client
        effort = reasoning_effort or reasoning_effort_fn()
        kwargs: dict[str, Any] = {
            "model": self.model,
            "input": self._responses_input(messages),
            "store": False,
            "stream": True,
            "max_output_tokens": min(max_tokens, max_budget),
        }
        if tools:
            kwargs["tools"] = self._responses_tools(tools)
            kwargs["tool_choice"] = "auto"
        if not disable_thinking and effort:
            kwargs["reasoning"] = {"effort": effort}
        last_exc: Optional[Exception] = None
        for attempt in range(1, self.max_retries + 1):
            try:
                stream = client.responses.create(**kwargs)
                text_parts: list[str] = []
                tool_calls: dict[str, dict[str, Any]] = {}
                usage: dict[str, int] = {"prompt_tokens": 0,
                                         "completion_tokens": 0,
                                         "total_tokens": 0}
                for event in stream:
                    etype = getattr(event, "type", "")
                    if etype == "response.output_text.delta":
                        text_parts.append(str(getattr(event, "delta", "")))
                    elif etype == "response.output_item.added":
                        item = getattr(event, "item", None)
                        if getattr(item, "type", None) == "function_call":
                            key = str(getattr(item, "id", None)
                                      or getattr(item, "call_id", ""))
                            tool_calls[key] = {
                                "id": getattr(item, "call_id", None)
                                      or getattr(item, "id", None),
                                "name": getattr(item, "name", ""),
                                "arguments": {},
                                "_raw_arguments": str(getattr(item, "arguments", "") or ""),
                            }
                    elif etype == "response.function_call_arguments.delta":
                        key = str(getattr(event, "item_id", ""))
                        if key not in tool_calls:
                            tool_calls[key] = {"id": key, "name": "",
                                               "arguments": {}, "_raw_arguments": ""}
                        tool_calls[key]["_raw_arguments"] += str(
                            getattr(event, "delta", ""))
                    elif etype == "response.output_item.done":
                        item = getattr(event, "item", None)
                        if getattr(item, "type", None) == "function_call":
                            key = str(getattr(item, "id", None)
                                      or getattr(item, "call_id", ""))
                            call = tool_calls.setdefault(key, {
                                "id": getattr(item, "call_id", None)
                                      or getattr(item, "id", None),
                                "name": getattr(item, "name", ""),
                                "arguments": {}, "_raw_arguments": ""})
                            call["id"] = getattr(item, "call_id", None) or call["id"]
                            call["name"] = getattr(item, "name", None) or call["name"]
                            raw = str(getattr(item, "arguments", "") or call["_raw_arguments"])
                            call["_raw_arguments"] = raw
                    elif etype == "response.completed":
                        response = getattr(event, "response", None)
                        usage = self._responses_usage(getattr(response, "usage", None))
                parsed_calls = []
                for call in tool_calls.values():
                    raw = call.pop("_raw_arguments", "")
                    try:
                        args = json.loads(raw or "{}")
                    except json.JSONDecodeError:
                        args = {"_raw": raw}
                    parsed_calls.append({"id": call.get("id"),
                                        "name": call.get("name"),
                                        "arguments": args if isinstance(args, dict) else {"_raw": args}})
                return {"text": "".join(text_parts), "reasoning": "",
                        "usage": usage, "tool_calls": parsed_calls}
            except Exception as exc:
                last_exc = exc
                status = getattr(exc, "status_code", None)
                retryable = status in (408, 409, 425, 429, 500, 502, 503, 504) or status is None
                if not retryable or attempt >= self.max_retries:
                    kind = "transient" if retryable else "protocol"
                    raise LLMError(f"Responses SDK request failed: {exc}", kind=kind) from exc
                # same patient backoff as the chat transport: shared-gateway
                # 429 windows last minutes
                time.sleep(min(15 * attempt, 120))
        raise LLMError(f"Responses SDK request failed: {last_exc}", kind="transient")

    def _post(self, req: urllib.request.Request, redirects: int = 4) -> dict[str, Any]:
        """POST with manual redirect handling: urllib turns 301/302 into GET
        and raises on 307/308, so re-issue the POST to the new Location."""
        url = req.full_url
        for _ in range(redirects + 1):
            req.full_url = url
            open_url = urllib.request.urlopen
            try:
                with open_url(req, timeout=self.timeout) as resp:
                    return json.loads(resp.read().decode())
            except urllib.error.HTTPError as exc:
                if exc.code in (301, 302, 303, 307, 308) and exc.headers.get("Location"):
                    url = urllib.parse.urljoin(url, exc.headers["Location"])
                    continue
                raise
        raise RuntimeError("too many redirects from LLM endpoint")


def _model_view(messages, tools):
    """System/user text and tool descriptions as the model sees them:
    conditional markers resolved and, in a spectrum-subset run, every
    mention of a switched-off spectrum removed (modalities.render). Tool
    results and assistant turns are data and pass unchanged."""
    from .modalities import render
    out = []
    for msg in messages:
        if msg.get("role") in ("system", "user") and isinstance(msg.get("content"), str):
            msg = {**msg, "content": render(msg["content"])}
        out.append(msg)
    if tools:
        view = []
        for tool in tools:
            fn = tool.get("function") if isinstance(tool, dict) else None
            if isinstance(fn, dict) and isinstance(fn.get("description"), str):
                tool = {**tool, "function": {**fn, "description": render(fn["description"])}}
            view.append(tool)
        tools = view
    return out, tools


def extract_json(text: str) -> Optional[dict[str, Any]]:
    """Best-effort extraction of one JSON object from model output."""
    if not text:
        return None
    start = text.find("{")
    if start < 0:
        return None
    depth = 0
    for i in range(start, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                try:
                    return json.loads(text[start : i + 1])
                except json.JSONDecodeError:
                    return None
    return None


def attach_reasoning(msg: dict[str, Any], reasoning: str) -> dict[str, Any]:
    """Attach reasoning_content to an assistant history message as its own
    FIELD — the gateway requires exactly this in thinking mode ("The
    `reasoning_content` in the thinking mode must be passed back to the
    API", HTTP 400 otherwise).  Content stays clean; the reasoning rides
    as a separate field, mirroring the response's message shape.
    """
    r = (reasoning or "").strip()
    if r:
        msg["reasoning_content"] = r
    return msg


def salvage_dsml_invoke(text: str) -> Optional[dict[str, Any]]:
    """DeepSeek occasionally emits its native DSML tool-call markup as raw
    text instead of structured tool_calls:

        <｜｜DSML｜｜invoke name="conclude">
        <｜｜DSML｜｜parameter name="result" string="true">{...}</parameter>

    Salvage the action instead of burning rounds on "invalid JSON" nudges
    (mol_000010 v2: three well-formed concludes were lost this way and the
    run ended with an empty forced answer).  Works for any invoke name —
    main agent (Agent/conclude) and analyzer (python/submit) alike.
    """
    if not text:
        return None
    m = re.search(r'invoke name="(\w+)"', text)
    if not m:
        return None
    action: dict[str, Any] = {"action": m.group(1)}
    # close on the parameter's OWN closing tag only — ASCII </parameter> or
    # DSML-flavoured </｜｜DSML｜｜parameter>.  A lazy "</anything>" match is
    # wrong: the payload JSON itself can contain "</" (the mandated
    # <SMILES>...</SMILES> wrapper), which truncated the payload mid-string
    # and silently dropped it (found by test_dsml_invoke_salvage).
    for pm in re.finditer(
            r'parameter name="([^"]+)"[^>]*>(.*?)'
            r'</(?:｜｜DSML｜｜)?parameter\s*>',
            text, re.S):
        raw = pm.group(2).strip()
        try:
            action[pm.group(1)] = json.loads(raw)
        except (ValueError, TypeError):
            action[pm.group(1)] = raw
    return action
