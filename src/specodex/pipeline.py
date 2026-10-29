"""SpeCodex pipeline (Section 3.1, Eqs. 1-5).

``SpeCodex`` is the controller around the agents; it does no chemistry
itself.  It identifies the input spectrum files, starts the main agent
(:class:`~specodex.main_agent.MainAgent`, run by ``MainWorkflow``) and executes
its ``Task`` calls: one analyzer sub-agent (:class:`~specodex.analyzer.Analyzer`)
per requested spectrum, in parallel.  The main agent's selected graph is
serialized to SMILES and returned with the run diagnostics.
"""

from __future__ import annotations

import copy
import os
import threading
from concurrent.futures import (ThreadPoolExecutor, as_completed, wait,
                                TimeoutError as FutureTimeout)
from time import perf_counter
from typing import Any, Optional

from .analyzer import Analyzer
from .config import (analyzer_max_steps, candidate_graph_repair_rounds,
                     modality_timeout, sandbox_timeout)
from .constraints import build_constraints
from .files import identify_inputs
from .llm import OpenAIChat
from .main_agent import MainWorkflow, _main_require_candidate_pool
from .models import FinalResult, SpectrumReport
from .modalities import verifier_enabled
from .skills import SkillPool, render_skill

# One analyzer per modality: 1H, 13C, MS/MS, HSQC, HMBC and COSY.
MAX_PARALLEL_SPECTRA = 6


def _main_skill_content(pool: SkillPool) -> str:
    """The main-agent skill k_main, rendered for the main agent's workspace.

    Modality skills stay with their analyzers; the main agent works from the
    reports.  Empty in the no-skill ablation."""
    cards = [skill for skill in pool.skills if skill.kind == "main"]
    if not cards:
        return ""
    return (
        "Main-agent skill (main-agent instructions; read and follow this card):\n"
        + "\n\n---\n\n".join(
            f"[{skill.id}] {skill.title}\n{render_skill(skill)}" for skill in cards)
    )


def _modality_dispatch_question() -> str:
    """The first-pass task q_m of every analyzer.

    The main agent chooses *which* spectra to dispatch; the controller fixes
    the quantitative extraction contract so that it does not depend on how
    the model phrases its question."""
    return (
        "[[if skills]]Run the script named in section 1 of your skill card on the raw file "
        "and report its table: that table is the measurement. Fill the facts "
        "fields of the card's Report section from it.[[else]]Write your own Python "
        "(numpy/scipy) to read the raw file and extract the measurements below; "
        "fill the facts fields listed in the system prompt from its output.[[end]] "
        "Do not solve the molecule; record unresolved items in uncertainties.\n"
        "[[if ms]]MS: precursor m/z, molecular formula, RDBE, fragments with formulas "
        "and loss compositions (these files have no isotope envelope).\n[[end]]"
        "1H: every cluster's shift, nH, multiplicity, J, and total H.\n"
        "13C: every line, raw and C-F-merged counts.\n"
        "[[if hsqc]]HSQC: every H-C row. [[end]][[if hmbc]]HMBC: every H-C row. [[end]]"
        "[[if cosy]]COSY: every H-H pair and the spin systems.[[end]]\n"
        "A spectrum report is a handoff ledger, not a complete structure."
    )


def _followup_question(question: str) -> str:
    """A re-examination request of the main agent.  It keeps the first-pass
    rules: the skill script is the measurement, and a quantity the spectrum
    cannot measure is answered as such instead of being fitted."""
    return (
        "Targeted follow-up from the main agent:\n" + question.strip() + "\n\n"
        "[[if skills]]Rules (same as the first pass): answer from the output of the script in "
        "section 1 of your skill card (run it once, with its documented options "
        "only). Do not write your own peak picking, fitting or numpy analysis.[[else]]"
        "Rules: answer from numbers your own code extracts from the raw file.[[end]] If "
        "the question asks for a quantity this spectrum cannot measure (e.g. H "
        "count per carbon from HSQC intensities, multiplicity from 13C), answer "
        "\"not measurable from this spectrum\" in uncertainties and stop. Return the "
        "<report> XML after at most 3 commands."
    )


def _clamp01(v: Any) -> float:
    try:
        return max(0.0, min(1.0, float(v)))
    except (TypeError, ValueError):
        return 0.0


class SpeCodex:
    """Elucidate one molecule from its raw spectrum files."""

    def __init__(
        self,
        llm: OpenAIChat,
        pool: Optional[SkillPool] = None,
        max_workers: int = MAX_PARALLEL_SPECTRA,
        recorder=None,
        cancel_event=None,            # threading.Event: run-level timeout kill
        unbounded: bool = False,
        **analyzer_kwargs,
    ):
        if llm is None:
            raise ValueError("SpeCodex needs an LLM client")
        self.pool = pool or SkillPool()
        self.llm = llm
        self.max_workers = max_workers
        self.recorder = recorder
        self.cancel_event = cancel_event
        self.analyzer_kwargs = analyzer_kwargs
        self.analyzer_kwargs.setdefault(
            "max_steps", 100_000 if unbounded else analyzer_max_steps())
        self.analyzer_kwargs.setdefault("sandbox_timeout", sandbox_timeout())

    def run(self, paths: list[str],
            question: str = "Infer the molecular structure.") -> tuple[FinalResult, dict[str, Any]]:
        started = perf_counter()
        refs = identify_inputs(paths)  # which spectra, from the file heads only
        if not refs:
            raise ValueError("no input spectra")
        analyzer = Analyzer(self.pool, llm=self.llm, recorder=self.recorder,
                            cancel_event=self.cancel_event, **self.analyzer_kwargs)
        trajectories: dict[str, Any] = {}
        reports: list[SpectrumReport] = []
        ref_by_id = {r.id: r for r in refs}

        def dispatch(spectrum_ids, analyzer_question):
            """Task(role=spectrum_subagent): run the requested analyzers."""
            if (not isinstance(spectrum_ids, list) or not spectrum_ids
                    or any(not isinstance(sid, str) or sid not in ref_by_id
                           for sid in spectrum_ids)):
                raise ValueError("spectrum_ids must name assigned input ids")
            if not isinstance(analyzer_question, str) or not analyzer_question.strip():
                raise ValueError("question must specify the analyzer's task")
            jobs = [ref_by_id[sid] for sid in dict.fromkeys(spectrum_ids)]
            first_pass = not reports
            effective_question = (_modality_dispatch_question()
                                  if first_pass else _followup_question(analyzer_question))
            if self.recorder:
                self.recorder.log("main_agent", "dispatch", spectrum_ids=spectrum_ids,
                                  question=effective_question,
                                  question_source=("first_pass" if first_pass
                                                   else "main_agent_followup"))
            completed = self._dispatch(jobs, effective_question, analyzer, trajectories)
            replacements = {r.spectrum_id: r for r in completed}
            reports[:] = [r for r in reports if r.spectrum_id not in replacements]
            reports.extend(completed)
            return [r.to_dict() for r in completed]

        # Deterministic constraints the controller enforces on the saved
        # graph (the MS formula fixes the atom budget once MS is reported).
        cons = build_constraints(
            next((r.path for r in refs if r.kind == "ms"), None), [],
            cnmr_path=next((r.path for r in refs if r.kind == "cnmr"), None))
        spec_path = os.environ.get("SPECODEX_MOLECULE_SPEC")
        trace_path = getattr(self.recorder, "path", None)
        if not spec_path and trace_path:
            suffix = ".events.jsonl"
            stem = trace_path[:-len(suffix)] if trace_path.endswith(suffix) else trace_path
            spec_path = stem + ".molecule_spec.json"
        workflow = MainWorkflow(
            self.llm, [], cons.to_dict(),
            main_skill=_main_skill_content(self.pool),
            recorder=self.recorder, cancel_event=self.cancel_event,
            max_repairs=candidate_graph_repair_rounds(),
            spec_path=spec_path,
            input_spectra=[(r.id, r.path) for r in refs],
            dispatch=dispatch, question=question,
            require_candidate_pool=_main_require_candidate_pool(default="1"),
            # The cross-check script and the verifier sub-agents have their
            # own skills (kinds cross_check / verifier).
            aux_skills={s.kind: s for s in self.pool.skills
                        if s.kind == "cross_check"
                        or (s.kind == "verifier" and verifier_enabled())},
            # The main-agent skill folder (unit tests, scorer) is staged
            # under ./skill/; its source is in the rendered card above.
            skill_dir=next((s.path for s in self.pool.skills
                            if s.kind == "main" and getattr(s, "path", None)), None))
        output = workflow.run()
        usage = dict(workflow.usage)
        usage["candidate_tests"] = output["diagnostics"]["candidate_tests"]
        result = self._parse_conclusion(output["result"], question)
        result.metrics.update(
            main_status=output["status"],
            selected_iteration=output["selected_iteration"],
            main_diagnostics=output["diagnostics"],
            verification=output["verification"],
            status="completed" if output["status"] == "accepted" else output["status"])
        if self.recorder:
            self.recorder.log("pipeline", "conclude", result=output["result"],
                              status=output["status"], graph=output["graph"])

        order = {ref.id: i for i, ref in enumerate(refs)}
        reports.sort(key=lambda r: (order.get(r.spectrum_id.split("#")[0], 0),
                                    "#" in r.spectrum_id))
        result.spectra = [r.main_view() for r in reports]
        result.metrics.update({
            "n_spectra": len(refs),
            "n_analyzed": len(reports),
            "abstained": not bool(str(result.predicted_smiles or "").strip()),
            "total_file_bytes": sum(r.size_bytes for r in refs),
            "total_trace_chars": sum(r.metrics.get("trace_chars", 0) for r in reports),
            "total_model_calls": sum(r.metrics.get("model_calls", 0) for r in reports),
            "wall_seconds": round(perf_counter() - started, 6),
            **{f"main_{k}": v for k, v in usage.items()},
        })
        return result, {"reports": trajectories, "candidate_generation": output}

    @staticmethod
    def _parse_conclusion(d: dict[str, Any], question: str) -> FinalResult:
        return FinalResult(
            question=question,
            spectra=[],
            conclusion=str(d.get("conclusion", "")),
            predicted_smiles=str(d.get("predicted_smiles", "")),
            functional_groups=[str(x) for x in d.get("functional_groups", [])][:30],
            fragments=[str(x) for x in d.get("fragments", [])][:30],
            conflicts=[str(x) for x in d.get("conflicts", [])][:30],
            confidence=_clamp01(d.get("confidence")),
        )

    def _dispatch(self, refs, question, analyzer, trajectories) -> list[SpectrumReport]:
        """Run one analyzer per spectrum in parallel and collect the reports."""
        if not refs:
            return []
        out = []
        # Each analyzer gets its own cancellation event, so a slow spectrum
        # (with SPECODEX_MODALITY_TIMEOUT set) cannot hold back the others.
        local_events: dict[str, threading.Event] = {}

        def analyze_one(ref):
            one = copy.copy(analyzer)
            event = threading.Event()
            local_events[ref.id] = event
            one.cancel_event = event
            return one.analyze(ref, question)

        ref_by_id = {ref.id: ref for ref in refs}
        ex = ThreadPoolExecutor(max_workers=min(self.max_workers, len(refs)))
        futures = {ex.submit(analyze_one, ref): ref.id for ref in refs}
        deadline = modality_timeout()
        try:
            if deadline > 0:
                done, pending = wait(futures, timeout=deadline)
                for fut in done:
                    rep, traj = self._analyzer_result(fut, futures[fut], ref_by_id)
                    trajectories[rep.spectrum_id] = traj
                    out.append(rep)
                if pending:
                    for fut in pending:
                        event = local_events.get(futures[fut])
                        if event is not None:
                            event.set()
                        fut.cancel()
                    if self.recorder is not None:
                        self.recorder.log(
                            "pipeline", "modality_deadline",
                            timeout_seconds=deadline,
                            completed=[futures[f] for f in done],
                            cancelled=[futures[f] for f in pending])
            else:
                for fut in as_completed(futures):
                    rep, traj = self._analyzer_result(fut, futures[fut], ref_by_id)
                    trajectories[rep.spectrum_id] = traj
                    out.append(rep)
        except FutureTimeout:
            for fut, sid in futures.items():
                if not fut.done():
                    event = local_events.get(sid)
                    if event is not None:
                        event.set()
                    fut.cancel()
        finally:
            ex.shutdown(wait=deadline <= 0, cancel_futures=True)
        return out

    def _analyzer_result(self, fut, spectrum_id, ref_by_id):
        """An analyzer's report, or an explicit failed report on error."""
        try:
            return fut.result()
        except Exception as exc:
            ref = ref_by_id[spectrum_id]
            if self.recorder is not None:
                self.recorder.log("pipeline", "analyzer_error", spectrum_id=spectrum_id,
                                  error=f"{type(exc).__name__}: {exc}"[:1000])
            rep = SpectrumReport(
                spectrum_id=spectrum_id, kind=ref.kind,
                summary=f"analyzer failed: {type(exc).__name__}: {str(exc)[:300]}",
                metrics={"analyzer_failed": True})
            return rep, {"ref": ref.public_view(), "trace": [], "error": str(exc)[:1000]}
