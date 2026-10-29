"""Cost and accuracy of evaluation runs (Figures 3-5, Tables 2-3).

``trace_stats`` reads ``traces/*.events.jsonl`` of a run and returns, per
agent role, the mean LLM turns, tool calls (shell + file operations), prompt
and completion tokens and the largest prompt (context length).  Roles:
``main`` (main agent), ``analyzer:<kind>``, ``verifier``, ``cross_check``.
Means are per molecule (main, verifier) or per analyzer run
(re-examinations included).  ``report`` prints it together with the paper
metrics of ``eval_results.jsonl``.
"""

from __future__ import annotations

import collections
import glob
import json
import os
import statistics

from . import metrics
from .evaluation import load_results


def role_of(actor: str, case_id: str, kinds: dict) -> str:
    if actor == "main_agent":
        return "main"
    if actor.startswith("verifier"):
        return "verifier"
    if actor == "cross_check":
        return "cross_check"
    if actor.startswith(case_id):
        return "analyzer:" + kinds.get(actor, actor[len(case_id) + 1:] or "hnmr")
    return ""


def case_stats(path: str) -> dict:
    case_id = os.path.basename(path).split(".")[0]
    events = []
    for line in open(path, encoding="utf-8"):
        try:
            events.append(json.loads(line))
        except ValueError:
            continue
    kinds = {e["actor"]: e.get("kind_of_spectrum") for e in events
             if e.get("kind") == "analyzer_start"}
    roles = collections.defaultdict(lambda: collections.Counter())
    runs = collections.Counter(role_of(e["actor"], case_id, kinds) for e in events
                               if e.get("kind") == "analyzer_start")
    verifiers = set()
    for e in events:
        role = role_of(str(e.get("actor", "")), case_id, kinds)
        if not role:
            continue
        r = roles[role]
        kind = e.get("kind")
        if kind == "llm_turn":
            u = e.get("usage") or {}
            r["turns"] += 1
            r["prompt_tokens"] += u.get("prompt_tokens") or 0
            r["completion_tokens"] += u.get("completion_tokens") or 0
            r["max_prompt"] = max(r["max_prompt"], u.get("prompt_tokens") or 0)
            r["reasoning_chars"] += len(e.get("reasoning") or "")
            if role == "verifier":
                verifiers.add(e["actor"])
        elif kind in ("shell", "file_operation"):
            r["tool_calls"] += 1
            r["shell" if kind == "shell" else "file_ops"] += 1
            if kind == "shell" and not e.get("ok", True):
                r["failed_shell"] += 1
    for role, n in runs.items():
        roles[role]["runs"] = n
    if "verifier" in roles:
        roles["verifier"]["runs"] = len(verifiers)
    return {"id": case_id, "roles": {k: dict(v) for k, v in roles.items()}}


FIELDS = ("runs", "turns", "tool_calls", "failed_shell", "prompt_tokens",
          "completion_tokens", "max_prompt")


def trace_stats(run_dir: str, ids=None) -> dict:
    files = sorted(glob.glob(os.path.join(run_dir, "traces", "*.events.jsonl")))
    stats = [case_stats(f) for f in files]
    if ids:
        stats = [s for s in stats if s["id"] in ids]
    out = {"n_cases": len(stats), "roles": {}}
    all_roles = sorted({r for s in stats for r in s["roles"]})
    for role in all_roles:
        per = [s["roles"].get(role, {}) for s in stats]
        if role.startswith("analyzer:"):
            per = [p for p in per if p.get("runs")]
            if not per:              # events of an actor with no analyzer_start
                continue
            # per analyzer run
            row = {f: statistics.mean(p.get(f, 0) / (p.get("runs") or 1) for p in per)
                   for f in FIELDS if f not in ("runs", "max_prompt")}
            row["max_prompt"] = statistics.mean(p.get("max_prompt", 0) for p in per)
            row["runs"] = statistics.mean(p.get("runs", 0) for p in per)
        else:
            row = {f: statistics.mean(p.get(f, 0) for p in per) for f in FIELDS}
        out["roles"][role] = row
    tot = [sum(r.get("completion_tokens", 0) + r.get("prompt_tokens", 0)
               for r in s["roles"].values()) for s in stats]
    out["total_tokens_per_case"] = statistics.mean(tot) if tot else 0
    calls = sorted(sum(r.get("tool_calls", 0) for r in s["roles"].values()) for s in stats)
    out["tool_calls_median_p90"] = (statistics.median(calls), calls[int(0.9 * (len(calls) - 1))]) if calls else (0, 0)
    tot.sort()
    out["tokens_median_p90"] = (statistics.median(tot), tot[int(0.9 * (len(tot) - 1))]) if tot else (0, 0)
    out["completion_tokens_per_case"] = statistics.mean(
        sum(r.get("completion_tokens", 0) for r in s["roles"].values()) for s in stats) if stats else 0
    out["tool_calls_per_case"] = statistics.mean(
        sum(r.get("tool_calls", 0) for r in s["roles"].values()) for s in stats) if stats else 0
    out["turns_per_case"] = statistics.mean(
        sum(r.get("turns", 0) for r in s["roles"].values()) for s in stats) if stats else 0
    return out


def report(run_dir: str, ids=None) -> dict:
    """Print the paper metrics and the per-role cost of one run."""
    rows = load_results(run_dir)
    ids = list(ids) if ids else sorted(rows)
    m = metrics.paper_metrics(rows, ids)
    s = trace_stats(run_dir, set(ids))
    print(f"== {run_dir}  molecules={m['n']} (missing {m['missing']})  "
          + "  ".join(f"{label}={m[label]:.3f}" for label, _ in metrics.PAPER_METRICS)
          + f"  connectivity={m['connectivity']}/{m['n']}")
    print(f"   turns/molecule={s['turns_per_case']:.1f}  "
          f"tool_calls/molecule={s['tool_calls_per_case']:.1f}  "
          f"tokens/molecule={s['total_tokens_per_case'] / 1e6:.2f}M "
          f"(completion {s['completion_tokens_per_case'] / 1e3:.1f}k)")
    if s["roles"]:
        print(f"   {'role':16s} {'runs':>5s} {'turns':>6s} {'tools':>6s} "
              f"{'prompt_k':>9s} {'compl_k':>8s} {'max_ctx_k':>9s}")
    for role, r in s["roles"].items():
        print(f"   {role:16s} {r['runs']:5.1f} {r['turns']:6.1f} {r['tool_calls']:6.1f} "
              f"{r['prompt_tokens'] / 1e3:9.1f} {r['completion_tokens'] / 1e3:8.1f} "
              f"{r['max_prompt'] / 1e3:9.1f}")
    return {"metrics": m, "cost": s}
