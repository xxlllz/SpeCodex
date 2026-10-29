"""Evaluation over a case manifest (Section 4).

A manifest is a JSONL file with one molecule per line::

    {"id": "mol_1", "smiles": "<reference>", "files": ["h_nmr_curve/mol_1.csv", ...]}

``smiles`` is used only for scoring; relative ``files`` are resolved against
the manifest's directory.  HMBC and COSY files that sit next to the HSQC
folder (``hmbc_curve_noisy/<id>_hmbc.csv``, ``cosy_curve_noisy/<id>_cosy.csv``)
are added automatically.

Each molecule runs in its own forked process.  ``evaluate`` writes
``eval_results.jsonl`` (one row per molecule, see ``metrics.score``) and
``traces/<id>.json`` (every agent's turns, commands and reports) into the
output directory; a rerun skips finished molecules and repeats failed ones.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from time import perf_counter
from typing import Iterable, Optional

from . import metrics
from .files import identify_file
from .modalities import active
from .pipeline import SpeCodex
from .settings import Settings
from .trace import TraceRecorder

QUESTION = "Infer the molecular structure and give the SMILES."


# ------------------------------------------------------------------ cases
def load_cases(manifest: str) -> list[dict]:
    """Cases of a manifest with absolute file paths, HMBC/COSY added and
    only the spectra of the current setting (``SPECODEX_MODALITIES``)."""
    root = os.path.dirname(os.path.abspath(manifest))
    with open(manifest, encoding="utf-8") as fh:
        cases = [json.loads(line) for line in fh if line.strip()]
    keep = set(active())
    for case in cases:
        files = []
        for path in case.get("files", []):
            path = str(path)
            if not os.path.isabs(path):
                path = next((p for p in (os.path.join(root, path), path) if os.path.isfile(p)),
                            os.path.join(root, path))
            files.append(path)
        hsqc = next((p for p in files if "/hsqc_curve/" in p), None)
        for kind in ("hmbc", "cosy"):
            if hsqc and not any(f"/{kind}" in p for p in files):
                stem = os.path.basename(hsqc)[:-len(".csv")]
                cand = os.path.join(os.path.dirname(os.path.dirname(hsqc)),
                                    f"{kind}_curve_noisy", f"{stem}_{kind}.csv")
                if os.path.isfile(cand):
                    files.append(cand)
        # IR is part of the dataset export but not used by SpeCodex.
        files = [p for p in files if "/ir/" not in p]
        missing = [p for p in files if not os.path.isfile(p)]
        if missing:
            raise ValueError(f"case {case.get('id')}: missing spectrum file {missing[0]}")
        case["files"] = [p for p in files if identify_file(p).kind in keep]
    return cases


def read_ids(spec: Optional[str]) -> Optional[list[str]]:
    """``"a,b,c"`` or a file with one id per line (or comma separated)."""
    if not spec:
        return None
    text = open(spec).read() if os.path.isfile(spec) else spec
    return [t for t in text.replace(",", "\n").split() if t]


def load_results(out_dir: str) -> dict[str, dict]:
    path = os.path.join(out_dir, "eval_results.jsonl")
    rows: dict[str, dict] = {}
    if os.path.isfile(path):
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    row = json.loads(line)
                    rows[str(row["id"])] = row    # a rerun of a case replaces it
    return rows


# ----------------------------------------------------- trace post-processing
def _candidate_test_results(events: list[dict]) -> list[dict]:
    """Read model-authored candidate test results from the trace."""
    found: list[dict] = []
    for event in events:
        if event.get("kind") != "candidate_test_wave_end":
            continue
        for value in event.get("results") or []:
            if isinstance(value, dict) and str(value.get("candidate") or "").strip():
                found.append(value)
    return found


def _model_candidate_pool(events: list[dict]) -> tuple[int, list[str]]:
    """Size and SMILES of the main agent's last candidate pool."""
    count, found = 0, []
    for event in events:
        if event.get("kind") not in {"candidate_generation_diagnostics", "main_end"}:
            continue
        diagnostics = event.get("diagnostics") or {}
        if isinstance(diagnostics.get("candidate_pool_count"), int):
            count = diagnostics["candidate_pool_count"]
        values = diagnostics.get("candidate_pool")
        if event.get("kind") == "candidate_generation_diagnostics" and isinstance(values, list):
            # Each diagnostics event is a complete snapshot of the pool.
            found = [str(item["smiles"]).strip() for item in values
                     if isinstance(item, dict) and str(item.get("smiles") or "").strip()]
    return count, found


def _rank_candidates(pred: str, verifier_candidates: list[dict],
                     model_candidates: list[str]) -> list[str]:
    """Keep the submitted answer first, then distinct scored alternatives."""
    scored = sorted(enumerate(verifier_candidates), key=lambda item: (
        -float(item[1]["score"]) if isinstance(item[1].get("score"), (int, float))
        else float("inf"), item[0]))
    ordered = ([pred] if pred else []) + [str(row.get("candidate") or "")
                                           for _, row in scored] + model_candidates
    ranked, seen = [], set()
    for candidate in ordered:
        key = metrics.canonical(candidate)
        if key and key not in seen:
            seen.add(key)
            ranked.append(candidate)
    return ranked


def _read_events(recorder: TraceRecorder) -> list[dict]:
    events = recorder.to_list()
    if recorder.path and os.path.isfile(recorder.path):
        try:
            with open(recorder.path, encoding="utf-8") as fh:
                events = [json.loads(line) for line in fh if line.strip()]
        except (OSError, ValueError):
            pass
    return events


# ---------------------------------------------------------------- one case
def run_case(case: dict, settings: Settings, trace_dir: str,
             case_timeout: Optional[float] = None) -> tuple[dict, dict]:
    """Run SpeCodex on one case in a forked process and score it."""
    t0 = perf_counter()
    events_path = os.path.join(trace_dir, f"{case['id']}.events.jsonl")
    # A rerun reuses the case id: stale events or a stale molecule_spec.json
    # from an earlier run must not leak into this one.
    for stale in (events_path, os.path.join(trace_dir, f"{case['id']}.molecule_spec.json")):
        try:
            os.unlink(stale)
        except FileNotFoundError:
            pass
    recorder = TraceRecorder(events_path)
    ctx = mp.get_context("fork")
    queue = ctx.Queue(maxsize=1)

    def child():
        try:
            agent = SpeCodex(settings.llm(), settings.skill_pool(),
                             recorder=recorder, unbounded=True)
            result, _ = agent.run(case["files"], QUESTION)
            queue.put(("ok", result.predicted_smiles, result.metrics, result.confidence))
        except BaseException as exc:
            queue.put(("error", type(exc).__name__, str(exc), None))

    # A thread cannot be killed in CPython; a process (and its sandboxed
    # children) can, so a timed-out case stops making API calls.
    worker = ctx.Process(target=child, name=f"specodex-{case['id']}", daemon=True)
    worker.start()
    worker.join(timeout=case_timeout)
    confidence = None
    if worker.is_alive():
        worker.terminate()
        worker.join(timeout=5)
        if worker.is_alive():
            worker.kill()
            worker.join()
        pred, run_metrics = "", {"error": f"timeout: molecule exceeded {case_timeout}s",
                                 "status": "timeout"}
    else:
        try:
            status, value, detail, confidence = queue.get(timeout=5)
        except Exception as exc:
            status, value, detail, confidence = "error", type(exc).__name__, str(exc), None
        if status == "ok":
            pred, run_metrics = value, dict(detail or {})
        else:
            pred, run_metrics = "", {"error": f"{value}: {detail}", "status": "error"}
            confidence = None
    queue.close()

    events = _read_events(recorder)
    pool_count, pool = _model_candidate_pool(events)
    ranked = _rank_candidates(pred, _candidate_test_results(events), pool)
    gold = case["smiles"]
    row = {"id": case["id"], "gold": gold, "pred": pred, **metrics.score(gold, pred)}
    row.update({
        "top_k_exact": {f"top_{k}": any(metrics.canonical(x) == metrics.canonical(gold)
                                        for x in ranked[:k]) for k in (1, 3, 5)},
        "candidate_count": pool_count or len(ranked),
        "confidence": confidence,
        "spectra": sorted({identify_file(p).kind for p in case["files"]}),
        "seconds": round(perf_counter() - t0, 2),
        "metrics": run_metrics,
    })
    trace = {"id": case["id"], "gold": gold, "pred": pred,
             "correct": row["correct"], "events": events}
    return row, trace


# ----------------------------------------------------------------- driver
def evaluate(manifest: str, out_dir: str, settings: Optional[Settings] = None,
             ids: Optional[Iterable[str]] = None, workers: int = 1,
             case_timeout: Optional[float] = None) -> dict:
    """Evaluate SpeCodex on the cases of ``manifest`` (or the given ``ids``)
    and return the paper metrics over them."""
    settings = (settings or Settings()).apply()
    cases = load_cases(manifest)
    by_id = {str(c["id"]): c for c in cases}
    wanted = list(ids) if ids else list(by_id)
    missing = [i for i in wanted if i not in by_id]
    if missing:
        raise ValueError(f"unknown case ids: {missing[:5]}")
    trace_dir = os.path.join(out_dir, "traces")
    os.makedirs(trace_dir, exist_ok=True)
    done = {i for i, r in load_results(out_dir).items()
            if (r.get("metrics") or {}).get("status") not in {"timeout", "error"}}
    todo = [by_id[i] for i in wanted if i not in done]
    if todo:
        settings.skill_pool()   # fail early on a missing skills directory
    out_path = os.path.join(out_dir, "eval_results.jsonl")
    with open(out_path, "a", encoding="utf-8") as out, \
            ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        futures = {ex.submit(run_case, c, settings, trace_dir, case_timeout): c["id"]
                   for c in todo}
        for fut in as_completed(futures):
            try:
                row, trace = fut.result()
            except Exception as exc:  # scoring bug: keep the batch going
                row = {"id": futures[fut], "gold": "", "pred": "", "correct": False,
                       "metrics": {"status": "error",
                                   "error": f"{type(exc).__name__}: {exc}"[:1000]}}
                trace = {"id": futures[fut], "events": [], "error": row["metrics"]["error"]}
            out.write(json.dumps(row, ensure_ascii=False) + "\n")
            out.flush()
            with open(os.path.join(trace_dir, f"{row['id']}.json"), "w", encoding="utf-8") as fh:
                json.dump(trace, fh, ensure_ascii=False, indent=2)
            tan = row.get("tanimoto")
            verdict = ("no output" if not row.get("pred") else "connectivity match"
                       if row.get("connectivity_match") else
                       f"tanimoto {tan:.3f}" if tan is not None else "unscored")
            print(f"{row['id']}: {verdict}  pred={row.get('pred')!r}", flush=True)
    return metrics.paper_metrics(load_results(out_dir), wanted)
