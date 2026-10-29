"""Main agent A_main (Section 3.3, "Main Workflow").

One persistent code-agent conversation per molecule.  The main agent checks
which spectrum files exist, dispatches the analyzers with one ``Task`` call
(Eq. 1), receives their reports and the deterministic cross-check, writes the
evidence matrix and a pool of candidate molecular graphs (Eq. 3), runs the
cross-spectrum unit tests of its skill on every candidate, asks the verifier
sub-agents to refute them (``Task`` with role ``candidate_verifier``, Eq. 4),
and selects the unrefuted candidate that passes all tests (Eq. 5).  The
selected graph is kept in ``molecule_spec.json`` and serialized with RDKit.

``MainAgent`` owns the conversation and the tool loop; ``MainWorkflow``
drives it and records checkpoints of the saved graph.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import re
from time import perf_counter
from typing import Any

from .constraints import _formula_delta
from .molecule_graph import graph_from_candidate
from .formula_utils import normalize_formula
from .llm import ChatHistory, OpenAIChat, attach_reasoning, extract_json
from .molecule_spec_store import MoleculeSpecStore
from .workspace import Workspace
from .prompts import READ_TOOL_DESCRIPTION, READ_TOOL_PARAMETERS


def _main_max_tokens() -> int:
    # Real per-turn output cap (thinking included) sent to the API.  A turn
    # cut at this cap continues its thinking in the next turn (Claude-Code
    # style); thinking is never switched off.
    return max(512, int(os.environ.get("SPECODEX_MAIN_MAX_TOKENS", "24000")))


def _main_stated_tokens() -> int:
    # Per-turn limit announced in the system prompt.  Deliberately smaller
    # than the real cap: the model aims for short turns, and a turn that runs
    # over the announced number still has headroom instead of being cut.
    return max(512, int(os.environ.get("SPECODEX_MAIN_STATED_TOKENS", "8000")))


def _main_thinking() -> bool:
    """The main agent thinking switch (on by default; SPECODEX_MAIN_THINKING=0 turns
    it off).  Dev runs without thinking were fast but never correct."""
    return os.environ.get("SPECODEX_MAIN_THINKING", "1").strip().lower() in {
        "1", "true", "on", "yes"}


def _main_nothink_max_tokens() -> int:
    return max(512, int(os.environ.get("SPECODEX_MAIN_NOTHINK_MAX_TOKENS", "12000")))


def _limit(name: str) -> float | None:
    """Optional experiment cap.  Unset, empty or 0 means no limit: by default
    the model decides when the session ends."""
    value = os.environ.get(name, "").strip().lower()
    if not value or value in {"0", "none", "off", "unlimited", "inf"}:
        return None
    number = float(value)
    return int(number) if number.is_integer() else number


def _over(count: float, name: str) -> bool:
    cap = _limit(name)
    return cap is not None and count >= cap


def _main_step_budget() -> float | None:
    return _limit("SPECODEX_MAIN_STEP_BUDGET")


def _main_wall_budget() -> float | None:
    return _limit("SPECODEX_MAIN_WALL_BUDGET")


def _main_grace_seconds() -> float:
    """Time after an (optional) wall budget for the final turns."""
    return max(60.0, float(os.environ.get("SPECODEX_MAIN_GRACE_SECONDS", "300")))


def _main_test_budget() -> float | None:
    return _limit("SPECODEX_MAIN_TEST_BUDGET")


def _main_spec_write_budget() -> float | None:
    return _limit("SPECODEX_MAIN_SPEC_WRITE_BUDGET")


_MAKE_POOL_LIMIT = 3     # candidate batches per main agent session


def _main_enumeration_budget() -> float | None:
    return _limit("SPECODEX_MAIN_ENUM_BUDGET")


def _elapsed_over(started: float, extra: float = 0.0) -> bool:
    wall = _main_wall_budget()
    return wall is not None and perf_counter() - started >= wall + extra


_ENUM_PATTERN = re.compile(r"\b(rdkit|Chem\.|MolFromSmiles|CalcMolFormula)\b")


def _is_enumeration_command(command: str) -> bool:
    """A model-authored RDKit script outside the canonical candidate test."""
    return bool(_ENUM_PATTERN.search(command)) and "test_candidate" not in command


# A make_pool.py batch run (not `sed`/`cat`/`grep` of the file, not --help).
_MAKE_POOL_RUN = re.compile(
    r"(?:^|[\s;&|(])python[0-9.]*\s+(?:\S*/)?make_pool\.py\s+(?!-h\b|--help\b|\d*[<>])[^\s;&|<>]")


def _runs_make_pool(command: str) -> bool:
    return bool(_MAKE_POOL_RUN.search(command))


from .modalities import unit_test_enabled  # noqa: E402

_TEST_RUNNER = re.compile(
    r"(?:^|[\s;&|(])(?:python3?\s+-m\s+(?:pytest|unittest)|pytest|py\.test)\b")


def _runs_candidate_test(command: str) -> bool:
    """True when the command executes a test runner (not just reads a test).

    ``cat tests/test_candidate.py`` or ``sed -n 1,40p tests/...`` only look at
    the file and must not consume the test budget or reset a passed state.
    """
    return bool(_TEST_RUNNER.search(str(command or "")))


def _main_reasoning_keep_last() -> int:
    # 0 made every turn re-derive the whole analysis from scratch; hard cases
    # then hit the 32k cap on ~40% of turns with no tool call and timed out.
    # One turn keeps continuity without the prompt growth of keeping three.
    return max(0, int(os.environ.get("SPECODEX_MAIN_REASONING_KEEP_LAST", "1")))


def _main_reasoning_effort() -> str:
    # Thinking remains enabled; this lower per-turn effort prevents DeepSeek
    # from consuming the entire graph-serialization budget before emitting
    # the required JSON object.  Callers can raise it explicitly for ablations.
    return os.environ.get("SPECODEX_MAIN_REASONING_EFFORT", "low")


def _main_require_candidate_pool(default: str = "0") -> bool:
    """Whether the graph test must compare a model-authored candidate pool."""
    value = os.environ.get("SPECODEX_MAIN_REQUIRE_CANDIDATE_POOL", default)
    return value.strip().lower() not in {"", "0", "false", "off", "no"}


_GRAPH_SYSTEM = """You are the main agent of a spectroscopic structure-elucidation system. You
receive one unknown pure organic compound as a set of @@N_SPECTRA@@ spectra
(@@SPECTRA_LIST@@) and must deliver its structure as one
molecule graph in `molecule_spec.json`. You work like a coding agent in a
persistent workspace: you dispatch single-spectrum analyzers, read their
reports, write files, run your own scripts and tests, and finish with a short
<summary> XML element.

All natural-language text you write (files, tests, tool arguments, summary)
is in English. Keep JSON field names, atom ids, file paths, and SMILES as is.

# Environment
 - The workspace root is the current directory of every Bash command (mounted
   at /workspace inside the sandbox). Bash needs no `cd`.
[[if skills]] - Workspace contents: `SKILL.md` (your main agent skill card: chemistry rules
   and cross-spectrum audits; read it before building candidates),
   `skill/scripts/` (batch screener make_pool.py, scorer, test template;
   their full source is in SKILL.md under "Script source": do not cat or
   sed them),
   `spectra.json` (the input spectrum inventory: id, file name and kind),
   `reports.json` (analyzer reports, written after dispatch), and the
   files you create.[[else]] - Workspace contents: `spectra.json` (the input
   spectrum inventory: id, file name and kind), `reports.json` (analyzer reports, written after dispatch), and the files
   you create. There is no script library, scorer or test template:
   write the code you need yourself.[[end]]
 - Tool results contain only the tool's own output. A non-zero Bash exit is
   reported as `Exit code N`. Controller checks about molecule_spec.json
   (graph validity, formula mismatch, rejected calls) appear inside the result
   of the call that caused them. Treat them as facts, not suggestions.
 - Python 3 with numpy and RDKit is available. There is no network.

# Tools
 - `Task(spectrum_ids, question, role)`: dispatch spectrum analyzers. Each analyzer sees
   only its own raw spectrum[[if skills]] and skill card[[end]] and returns one report.[[if skills]] When all
   reports are in, the controller runs the deterministic cross-check script
   (its source is shown with the result) on the raw spectra and returns its
   output (also in `cross_check.json`): H budget,[[if hsqc]] exchangeable H, CH3/CH2/CH
   class of every HSQC carbon,[[end]] C-F merged carbon count and conflicts with the
   reports. Use its numbers over a single analyzer's. Classes it marks
   `unresolved` are yours to decide from the 1H integrals.
 [[if verifier]]- `Task(question, role: "candidate_verifier")`: one independent adversarial
   verifier agent per candidate in candidate_pool.json, run in parallel.
   Each tries to refute its candidate against every report row and returns a
   verdict (refuted / uncertain / consistent), hard conflicts and a fix hint
   (also in `candidate_verification.json`).[[end]][[end]]
 - `Bash(command)`: run your scripts[[if unittest]] and the candidate test[[end]].
 - `Read(file_path, offset, limit)`: numbered lines of one file, a page at a
   time; when the result names a next offset the file continues. Bash output
   is cut at about 4000 characters, so read [[if skills]]SKILL.md and [[end]]reports.json with Read.
 - `Write(file_path, content)`: write the complete text of one file.
 - `Edit(file_path, old_string, new_string, replace_all)`: exact replacement.
 - WORKSPACE PATHS: Read, Write and Edit take paths relative to the workspace root
   (`molecule_spec.json`[[if unittest]], `tests/test_candidate.py`[[end]]); absolute paths such as
   `/workspace/x` are rejected.
 - One response may contain several tool calls; they run in the listed order
   and each gets its own result.

# Session plan and stopping rules
There is no step, time, test, or write limit: you decide when the session
ends. Ending it is your responsibility, so work toward a decision rather than
toward more checks.
  1. Dispatch: ONE `Task` call whose `spectrum_ids` is the complete input
     inventory. If a report is missing or failed, one follow-up Task for
     only those ids. Then read reports.json.
[[if skills]]  2. Write `evidence_matrix.json`, including `decisions`: the structural
     questions the rows leave open (see Candidates). Then write ONE
     `batch.json` with every combination of decision options (up to 20
     SMILES, each with its `decisions`) and run
     `python3 skill/scripts/make_pool.py batch.json --expand` (--expand also
     screens the positional isomers of the best entry; every candidate
     contains the `fixed` cross_check.json fragments; the first decision is
     the core ring system, at least two cores): one run gives every
     entry's formula delta, DBE, FAIL/CHECK rows and score, and writes
     candidate_pool.json with the best 2-4. Do not check formulas with your
     own RDKit snippets or write your own SMILES-to-graph code. Copy the
     best pool graph to molecule_spec.json.
[[if unittest]]  3. `mkdir -p tests && cp skill/scripts/test_candidate.py tests/` and run it:
     it runs `skill/scripts/score_candidates.py` on the pool and writes
     candidate_selection.json. Do not write your own scorer.
[[end]][[if verifier]]  4. Call `Task` with role candidate_verifier. Drop refuted candidates. If
     all are refuted, build new candidates for the part the hard conflicts
     point at, and verify the new pool.
[[end]]  5. Copy the selected ([[if verifier]]not refuted, [[end]]best-supported) graph to
     molecule_spec.json[[if unittest]], rerun the test[[end]], return the final summary.[[else]]  2. Write `evidence_matrix.json`, including `decisions`: the structural
     questions the rows leave open (see Candidates). Build candidates for
     the decision combinations, check each candidate's formula and DBE with
     your own RDKit code, and write candidate_pool.json with the best 2-4
     formula-valid candidates as graphs. Copy the best graph to
     molecule_spec.json.
  3. Write `tests/test_candidate.py`. For every candidate in the pool it
     checks valence, formula and total H, scores how well the candidate
     explains the report rows, writes candidate_selection.json
     (`selected_id`, `scores`) and asserts molecule_spec.json is the
     selected graph. Run it with `python3 -m pytest -q tests/test_candidate.py`.
  4. Copy the selected graph to molecule_spec.json, rerun the test, return
     the final summary.[[end]]
Stop rules:
[[if unittest]]  - Rerun the test only after a real graph change.
[[end]]  - A tie or a remaining uncertainty is not a reason to continue: select the
    best-scoring candidate and list the uncertainty in `conflicts`.
  - Once molecule_spec.json is valid[[if unittest]] and the test passes[[end]], stop calling tools
    and submit. No cosmetic or "reassurance" edits.
  - Each turn has an output limit of {TURN_TOKENS} tokens, thinking
    included. A turn whose thinking reaches the limit ends with no action
    and is wasted. Keep the thinking of one turn well below it: decide the
    next step, then end the turn with a tool call or the final summary.
    Never copy report rows or 1H clusters into your thinking:
    they are in reports.json[[if skills]] / cross_check.json[[end]]; write conclusions into
    evidence_matrix.json and refer to row ids.
  - If the controller rejects a summary, fix the stated problem; if you
    still decide to stop, send the summary again and it is accepted with the
    open problem recorded.

# Evidence rules
 - The raw spectra are not in your workspace: each is processed by its
   analyzer, and the analyzer reports are the measured evidence. If a row
   is unclear or two reports conflict, ask the owning analyzer one targeted
   question with Task.
 - Analyzer group labels and `candidate_constraints` are single-spectrum
   hypotheses. Only `present`/`absent` constraints are claims, and an
   `absent` claim is valid only inside that spectrum's `axis_coverage_ppm`.
   Re-derive functional groups across spectra[[if skills]] with the audits in SKILL.md[[else]] yourself[[end]].
[[if ms]] - MS FORMULA IS FIXED: `target_formula` (from the MS analyzer, carried by the
   controller) is binding. Never overrule it, edit it, or call the MS data a
   mixture. If the NMR reading fits another formula, the NMR assignment is
   what must be revised. Editing target_formula is a protocol violation; the
   controller restores it.[[else]] - NO MOLECULAR FORMULA IS GIVEN. Derive the
   formula yourself from the NMR evidence (1H integral total, 13C line count
   and symmetry, heteroatom shifts, exchangeable H) and keep it consistent
   across all candidates; `target_formula` in molecule_spec.json is yours to
   set[[if skills]], and make_pool.py screens against the formula you set there (or
   `--target`)[[end]].[[end]]
 - Precedence: [[if ms]]formula and [[end]]valence > [[if hsqc]]direct HSQC attachment and CH/CH2/CH3
   class > [[end]][[if hmbc|cosy]]COSY/HMBC paths > [[end]]1H/13C shift preferences[[if ms]] > fragments[[end]].
[[if skills]] - BATCH ENUMERATION, NOT TRIAL AND ERROR: screen all decision
   combinations in one make_pool.py batch (at most 20 SMILES, each naming
   its decision options). Its `delta` column says what a formula-invalid
   entry has too many or too few (e.g. `+CH2`); fix those entries and
   screen at most two more batches (the controller refuses a fourth). If no batch gives a formula-valid
   candidate without FAIL, a group assignment in the matrix is wrong.[[else]] - ENUMERATE, NOT TRIAL AND ERROR: check all decision combinations in
   one script run that prints each candidate's formula and DBE. If none is
   formula-valid, a group assignment in the matrix is wrong.[[end]]

# Candidates
 - Build candidates by enumerating structural decisions, not from the first
   plausible scaffold. First list in `evidence_matrix.json` under
   `decisions` every question the rows leave open, each with its options
   and the rows that bear on it, e.g. which atom a group is attached to
   (N vs C vs O), substituent position (ortho/meta/para, ring position),
   ring size / ring fusion / order of rings, open chain vs ring, which carbonyl
   type (ester, amide, ketone, acid), tautomer. Then build the pool as
   combinations so that every option of every decision appears in at least
   one candidate (the most likely combination first). Atom renaming or a
   distant change is not a decision.[[if hsqc]] A methyl HSQC row proves a methyl
   carbon, not its C/N/O/S neighbour. A 1H cluster outside the HSQC window
   [[if skills]](cross_check `outside_hsqc_coverage_1h`) [[end]]can be NH/NH2/OH: keep a
   heteroatom-H option in the decisions when the formula has N or O.[[else]] A methyl
   1H singlet proves a methyl, not its C/N/O/S neighbour. A 1H cluster may be
   NH/NH2/OH: keep a heteroatom-H option in the decisions when the formula has
   N or O.[[end]]
 - candidate_pool.json is `{"candidates": [entry, ...]}` (a bare list is also
   accepted). Entry: `{"id":"candidate_A","topology_family":"...","graph":{"atoms":[],"bonds":[]},"evidence":{...}}`.
   Only `id` and a valid `graph` are checked by the controller; the evidence
   object is for your own reasoning. Replace the weakest family instead of
   piling up near-duplicates.
[[if unittest]] - candidate_selection.json is `{"selected_id": "...", "scores": {...}}`.
 - The controller accepts a passing test when: tests/test_candidate.py
   passes, the pool has two or more different valid molecules, and
   molecule_spec.json equals the selected candidate's graph.

# Candidate test
[[if skills]]`tests/test_candidate.py` is a copy of `skill/scripts/test_candidate.py`
(source in SKILL.md). It runs `skill/scripts/score_candidates.py`, which for
every candidate checks valence and connectivity, formula and total H
(FAIL = hard rejection), [[if cnmr]]the class counts (carbon classes vs 13C lines[[if hsqc]],
exchangeable H, H-bearing classes vs HSQC carbons, CH3/CH2/CH[[end]]: CHECK, each
lowers the score)[[else]]and how much MS fragment intensity it explains[[end]][[if hsqc]] and binds every reported 2D row to the candidate's
atoms; a 2D row no shift assignment explains (NO PAIR) lowers the score[[end]]. It writes
candidate_selection.json (tested_ids, scores, rejected_ids, reasons,
selected_id) and asserts molecule_spec.json is the selected graph. Run it
with `python3 -m pytest -q tests/test_candidate.py`; the controller reruns it
and reports CANDIDATE TEST STATUS. Do not edit the scorer or the test; if
you disagree with the selection, change the pool (or select a different
candidate in candidate_selection.json and say why in `conflicts`).[[else]]`tests/test_candidate.py` is yours (session plan step 3). Run it with
`python3 -m pytest -q tests/test_candidate.py`; the controller reruns it and
reports CANDIDATE TEST STATUS.[[end]][[else]] - There is no candidate test in this session: compare the candidates
   yourself and copy the selected graph into molecule_spec.json.[[end]]

# molecule_spec.json
 - JSON object with `target_formula`, `atoms` (stable unique `id`,
   `element`; optional `aromatic`, `charge`, `isotope`, `h` = explicit H
   count, which disables implicit H on that atom) and `bonds` (`from`, `to`,
   `order` = single/double/triple/aromatic; existing, distinct endpoints,
   each edge once). Do not add H atom nodes; RDKit infers implicit H.
 - Example shape: `{"target_formula":"C2H6O","atoms":[{"id":"c1","element":"C"},{"id":"c2","element":"C"},{"id":"o1","element":"O"}],"bonds":[{"from":"c1","to":"c2","order":"single"},{"from":"c2","to":"o1","order":"single"}]}`
 - FINAL SUBMISSION CONTRACT: the `atoms` and `bonds` arrays are authoritative
   and are the final answer; the controller derives the SMILES from them.
   Trial SMILES in Bash output, `history`, tests, or prose are ignored.
 - After each write the controller returns the graph result. If it reports a
   graph error or `formula_mismatch` (target, current, required_delta), the
   next spec edit must fix exactly that. `repeated_graph: true` means you
   resubmitted an unchanged graph.
 - Prefer local Edits that keep atom ids stable; several known corrections go
   in one ordered batch of Write/Edit calls.

# Final message
After molecule_spec.json is valid[[if unittest]] and the candidate test has passed[[end]], reply
with no tool call and exactly one XML element (no Markdown fence):
{SUMMARY_FORMAT}
`<smiles>` is optional; if present it must be the canonical SMILES of the
saved graph. A summary is rejected while
the spec is missing[[if unittest]], invalid, or untested[[else]] or invalid[[end]]. Never cite a gold structure, hidden
label, or case-specific answer as evidence.
"""

# DeepSeek reasoning turns sometimes spend the entire completion budget in
# ``reasoning_content`` when the requested graph is only described in prose.
# Give the model a native structured action to call after thinking.  The
# controller still validates and serializes the returned graph; this tool is
# only an output channel, never a chemistry oracle.
_GRAPH_TOOLS = [
    {"type": "function", "function": {"name": "Bash",
     "description": "Run a Bash command in the current workspace to run scripts, run tests, or check the saved molecule_spec.json. Use Read to view a file and Write or Edit to persist revisions.",
     "parameters": {"type": "object", "properties": {
         "command": {"type": "string"}},
         "required": ["command"], "additionalProperties": False}}},
    {"type": "function", "function": {"name": "Read",
     "description": READ_TOOL_DESCRIPTION,
     "parameters": READ_TOOL_PARAMETERS}},
    {"type": "function", "function": {"name": "Write",
    "description": "Create or completely rewrite a file with its full text: molecule_spec.json (the atoms/bonds graph as JSON text), evidence_matrix.json, candidate_pool.json, candidate_selection.json, or tests/test_candidate.py. Use this for a scaffold rebuild; Edit is for local edits. file_path must be relative to the workspace root (no absolute paths). Never change target_formula.",
     "parameters": {"type": "object", "properties": {
         "file_path": {"type": "string"},
         "content": {"type": "string", "description": "Complete file text"},
     }, "required": ["file_path", "content"], "additionalProperties": False}}},
    {"type": "function", "function": {"name": "Edit",
     "description": "Edit a file using exact old_string/new_string replacement. Use multiple Edit calls for separate regions. file_path must be relative to the workspace root (no absolute paths). Never change target_formula.",
     "parameters": {"type": "object", "properties": {
         "file_path": {"type": "string"},
         "old_string": {"type": "string"},
         "new_string": {"type": "string"},
         "replace_all": {"type": "boolean"},
     }, "required": ["file_path", "old_string", "new_string"], "additionalProperties": False}}},
]

_AGENT_TOOL = {"type": "function", "function": {
    "name": "Task",
    "description": "Dispatch a task to the single-spectrum analyzers identified in the input inventory. Before molecule_spec.json is written, make one call containing the complete inventory id list; the controller runs that batch concurrently. The first-pass question must require quantitative modality-specific extraction: MS molecular ion/formula/DBE/fragments; 1H NMR every shift/multiplicity/J/integration and total H; 13C NMR every carbon shift and carbonyl/heteroatom/aliphatic regions; HSQC every one-bond H-C pair with CH/CH2/CH3 assignment; HMBC every long-range H-C pair with 2J/3J interpretation; COSY the complete H-H coupling network. Report measured numbers and flag ambiguities. Use a later targeted call for a missing or contradictory report, or for a candidate review pass after candidate_pool.json exists. [[if skills]][[if verifier]]With role candidate_verifier (no spectrum_ids needed), the controller starts one independent adversarial verifier agent per candidate in candidate_pool.json, in parallel; each tries to refute its candidate row by row against all reports and returns a verdict (refuted / uncertain / consistent) with hard conflicts. [[end]]Each analyzer sees only its own raw spectrum and skills;[[else]]Each analyzer sees only its own raw spectrum;[[end]] returned reports update reports.json.",
    "parameters": {"type": "object", "properties": {
        "spectrum_ids": {"type": "array", "items": {"type": "string"}, "minItems": 1},
        "question": {"type": "string"},
        "role": {"type": "string", "enum": ["spectrum_subagent", "candidate_verifier"]}},
        "required": ["question"],
        "additionalProperties": False}}}


def _agent_tool_without_verifier() -> dict:
    """The Task tool when no verifier skill is loaded (no-skill ablation)."""
    tool = json.loads(json.dumps(_AGENT_TOOL))
    tool["function"]["parameters"]["properties"]["role"]["enum"] = ["spectrum_subagent"]
    return tool


def _payload(text: str) -> dict | None:
    """Find a file operation in plain/fenced JSON."""
    decoder = json.JSONDecoder()
    values = [extract_json(text or "")]
    for offset, char in enumerate(text or ""):
        if char == "{":
            try:
                values.append(decoder.raw_decode(text[offset:])[0])
            except ValueError:
                pass
    for value in values:
        if not isinstance(value, dict):
            continue
        for candidate in [value] + [value.get(k) for k in ("result", "arguments", "payload")]:
            if not isinstance(candidate, dict):
                continue
            operation = str(candidate.get("operation") or candidate.get("op") or candidate.get("action") or "")
            if operation in {"shell", "Bash", "read_file", "write_file", "edit_file",
                             "Read", "Write", "Edit", "Agent", "Task"}:
                operation = {"Bash": "shell", "Read": "read_file", "Write": "write_file",
                             "Edit": "edit_file", "Task": "Agent"}.get(operation, operation)
                return {**candidate, "operation": operation}
            # Preserve an explicitly requested but unsupported operation so
            # the controller can return a precise protocol error.  In
            # particular, the removed ``analyze`` action must not silently
            # degrade into a generic empty turn: the model needs to see which
            # operations are available and retry with ``Agent``.
            if operation:
                return {**candidate, "operation": operation}
    return None


def _text_edit_list(operation: dict[str, Any]) -> list[dict[str, Any]] | None:
    """Normalize Claude-Code old_string/new_string to workspace edit records."""
    if isinstance(operation.get("old_string"), str):
        new = operation.get("new_string")
        if not isinstance(new, str):
            return None
        return [{"op": "replace", "old": operation["old_string"],
                 "new": new, "replace_all": operation.get("replace_all", False)}]
    edits = operation.get("edits") or operation.get("patch")
    return edits if isinstance(edits, list) else None


def _smiles_tag(text: str) -> str | None:
    """Extract one explicit ``<SMILES>...</SMILES>`` final answer tag."""
    matches = re.findall(r"<SMILES>\s*(.*?)\s*</SMILES>", text or "",
                         flags=re.IGNORECASE | re.DOTALL)
    if len(matches) != 1:
        return None
    value = matches[0].strip()
    return value or None


def _canonical_smiles(value: str) -> str:
    """Canonicalize a model-presented SMILES for graph consistency checks."""
    try:
        from rdkit import Chem
        mol = Chem.MolFromSmiles(str(value or ""))
        return Chem.MolToSmiles(mol, canonical=True) if mol is not None else ""
    except Exception:
        return ""


def _summary_payload(text: str) -> dict | None:
    """Extract the <summary> XML (or a JSON summary / one SMILES tag)."""
    from .xml_format import parse_summary
    xml = parse_summary(text or "")
    if xml is not None:
        return xml
    tagged = _smiles_tag(text)
    if tagged is not None and not extract_json(text or ""):
        return {"conclusion": "SMILES returned from the validated molecule graph",
                "predicted_smiles": tagged, "confidence": 0.6,
                "conflicts": [], "functional_groups": [], "fragments": [],
                "_smiles_tag": True}
    value = extract_json(text or "")
    if not isinstance(value, dict):
        return None
    if value.get("operation") or value.get("op") or value.get("action"):
        return None
    if not ({"conclusion", "confidence"} & set(value)):
        return None
    return value


def _pool_candidates(pool: Any) -> list[dict[str, Any]]:
    """candidate_pool.json may be a list or {"candidates": [...]}."""
    items = pool.get("candidates") if isinstance(pool, dict) else pool
    return [item for item in items or [] if isinstance(item, dict)] \
        if isinstance(items, list) else []


def _row_key(conflict: Any) -> tuple:
    """The first two shifts quoted in a conflict's row, e.g. "H 6.407 -> C 162.98"
    -> (6.4, 163.0); trailing numbers (intensities, J values) are ignored."""
    text = str(conflict.get("row") or conflict.get("evidence") or "") \
        if isinstance(conflict, dict) else str(conflict)
    return tuple(round(float(x), 1) for x in re.findall(r"\d+\.\d+", text)[:2])


def _mark_shared_conflicts(results: list[dict[str, Any]]) -> None:
    """A hard conflict cited against every candidate does not discriminate.

    mol_000179: one strong HMBC row refuted all three candidates, including
    the correct one.  Such rows are moved to ``shared_conflicts``; a candidate
    refuted only by shared rows becomes ``uncertain``.
    """
    scored = [r for r in results if r.get("verdict") != "error"]
    if len(scored) < 2:
        return
    keys = [{_row_key(c) for c in r.get("hard_conflicts") or [] if _row_key(c)}
            for r in scored]
    shared = set.intersection(*keys) if all(keys) else set()
    if not shared:
        return
    for r in scored:
        own, common = [], []
        for c in r.get("hard_conflicts") or []:
            (common if _row_key(c) in shared else own).append(c)
        r["hard_conflicts"], r["shared_conflicts"] = own, common
        if r.get("verdict") == "refuted" and not own:
            r["verdict"] = "uncertain"


def _minimal_graph_gate(smiles: str, expected_formula: str | None) -> dict[str, list[str]]:
    """Final immutable serialization gate owned by the controller.

    Spectral interpretation and functional-group scoring belong to the model's
    Shell/unit tests.  The controller only checks that the derived string is a
    single RDKit-valid molecule and, when MS supplied a formula, that the
    formula is exact.  This prevents a malformed or formula-inconsistent file
    from being exported without silently reintroducing a hidden verifier.
    """
    out: dict[str, list[str]] = {"violations": [], "warnings": []}
    if not str(smiles or "").strip():
        out["violations"].append("SMILES is empty")
        return out
    try:
        from rdkit import Chem
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            out["violations"].append("SMILES is not RDKit-parseable")
            return out
        if len(Chem.GetMolFrags(mol)) != 1:
            out["violations"].append("graph contains disconnected components")
        actual = CalcMolFormula(mol)
        if expected_formula and normalize_formula(actual) != normalize_formula(expected_formula):
            out["violations"].append(
                f"formula {actual} != target formula {expected_formula}")
    except Exception as exc:
        out["violations"].append(f"final RDKit serialization check failed: {exc}")
    return out


def _reported_formula(reports: list[dict[str, Any]]) -> str | None:
    """Return one model-reported MS formula for the independent gate."""
    formulas: set[str] = set()
    for report in reports:
        facts = report.get("facts") if isinstance(report, dict) else None
        if not isinstance(facts, dict):
            continue
        value = str(facts.get("molecular_formula") or "").strip()
        match = re.search(r"\b(C[0-9]+H[0-9]+(?:[A-Z][a-z]?[0-9]*)*)\b", value)
        if match:
            # A bounded deep-review pass may deliberately retract the first
            # draft while leaving its old machine field in place for audit.
            # Never promote that stale fragment formula back into the graph
            # ledger.  The corrected report must either provide the parent
            # formula or leave the field unresolved.
            text = " ".join(str(report.get(k) or "") for k in
                            ("summary", "uncertainties", "conflicts"))
            lower = text.lower()
            token = match.group(1).lower()
            if ("retract" in lower or "not established" in lower or
                    "unresolved" in lower) and token in lower:
                continue
            formulas.add(match.group(1))
    return next(iter(formulas)) if len(formulas) == 1 else None


def _report_has_evidence(report: Any) -> bool:
    """Whether a worker report contains usable evidence for the main agent."""
    if not isinstance(report, dict):
        return False
    metrics = report.get("metrics") if isinstance(report.get("metrics"), dict) else {}
    if metrics.get("analyzer_failed"):
        return False
    summary = str(report.get("summary") or "").strip().lower()
    if summary and not summary.startswith("analyzer failed"):
        return True
    if any(report.get(key) for key in
           ("observations", "facts", "functional_groups", "fragments")):
        return True
    try:
        return float(report.get("confidence", 0.0) or 0.0) > 0.0
    except (TypeError, ValueError):
        return False


def _unrefuted_binding_claims(report_gate: dict[str, list[str]],
                              summary: dict[str, Any] | None) -> list[str]:
    """Promote silently dropped committed report claims to a final failure."""
    conflicts = summary.get("conflicts", []) if isinstance(summary, dict) else []
    conflict_text = " ".join(str(item) for item in conflicts).lower()
    out: list[str] = []
    for warning in report_gate.get("warnings", []):
        if not str(warning).startswith("evidence-binding:"):
            continue
        labels = re.findall(r"'([^']+)'", str(warning))
        label = labels[0].lower() if labels else ""
        reasoned = (label and label in conflict_text and
                    any(word in conflict_text for word in
                        ("refut", "counter", "contradict", "inconsistent", "rejected")))
        if not reasoned:
            out.append(str(warning) +
                       " — final summary must include a reasoned counterevidence/refutation in conflicts")
    return out


class MainAgent:
    """The single model-owned main agent for one molecule.

    ``SpeCodex``/``SpeCodex`` dispatches the analyzers and
    owns scheduling.  This class owns the chemistry conversation: it keeps one
    persistent chat history while editing the same ``molecule_spec.json``.
    The graph editor owns the persistent molecule specification.
    """

    def __init__(self, llm, reports, constraints, main_skill="", recorder=None,
                 cancel_event=None, spec_path=None, input_spectra=None,
                 dispatch=None, question="Infer the molecular structure.",
                 require_candidate_pool: bool | None = None, aux_skills=None,
                 skill_dir=None):
        self.llm = copy.copy(llm) if isinstance(llm, OpenAIChat) else llm
        # Return reasoning-only responses to this persistent conversation:
        # the action-rescue turn below handles them, so the transport must not
        # silently re-run a 32k-token reasoning turn.  Transport retries
        # (429/5xx/timeouts, with backoff) stay enabled.
        if isinstance(self.llm, OpenAIChat):
            self.llm.empty_retries = False
        self.reports, self.constraints = reports, dict(constraints or {})
        self.expected_formula = str(
            self.constraints.get("ms_formula") or "").strip() or None
        self.main_skill, self.recorder = main_skill, recorder
        self.cancel_event = cancel_event
        self.dispatch = dispatch
        self.question = question
        # Real production runs have a complete staged spectrum inventory. In
        # that mode candidate evidence must be a structured ledger; lightweight
        # unit fixtures may continue using compact evidence strings.
        self.strict_candidate_ledger = bool(input_spectra)
        self.spec_path = str(spec_path or os.environ.get(
            "SPECODEX_MOLECULE_SPEC", "molecule_spec.json"))
        self.store = MoleculeSpecStore(self.spec_path, self.expected_formula)
        # The main agent sees which spectra exist, not their contents; the
        # analyzers (and the cross-check script) process the raw files.
        self.shell = Workspace(mode="main", skill_text=main_skill,
                               input_spectra=input_spectra, inventory_only=True,
                               skill_dirs=[skill_dir] if skill_dir else None)
        self.required_spectrum_ids = set(self.shell.spectrum_ids)
        self.dispatched_spectrum_ids: set[str] = set()
        self.received_spectrum_ids: set[str] = {
            str(report.get("spectrum_id")) for report in self.reports
            if (isinstance(report, dict) and report.get("spectrum_id")
                and _report_has_evidence(report))
        }
        self.shell.update_main_context(constraints, reports)
        self.usage = dict(prompt_tokens=0, completion_tokens=0, total_tokens=0)
        # Resolve the effective setting once.  The production controller may
        # require a candidate pool even when the environment default is the
        # lightweight ablation value; diagnostics must report the actual
        # setting used by this agent rather than re-reading a different default.
        self.require_candidate_pool = (_main_require_candidate_pool()
                                       if require_candidate_pool is None
                                       else bool(require_candidate_pool))
        self._session_started = perf_counter()
        self.diagnostics = dict(model_calls=0, parse_errors=0,
                                empty_action_turns=0,
                                malformed_action_turns=0, api_errors=0,
                                protocol_violations=0,
                                shell_calls=0, read_calls=0, file_operations=0,
                                candidate_test_runs=0,
                                candidate_test_passes=0,
                                candidate_pool_count=0,
                                candidate_pool_selected_id="",
                                candidate_review_calls=0,
                                dispatch_calls=0,
                                tool_steps=0, enumeration_calls=0, spec_writes=0,
                                verification_calls=0, cross_check_turns=0,
                                length_limit_turns=0,
                                enumeration_blocked=0, budget_blocked=0,
                                required_spectrum_ids=sorted(self.required_spectrum_ids),
                                dispatched_spectrum_ids=[],
                                received_spectrum_ids=sorted(self.received_spectrum_ids),
                                wall_seconds=0.0,
                                candidate_pool_required=self.require_candidate_pool)
        self._last_self_checks: list[dict[str, Any]] = []
        # A formula/valence check is not a multi-spectrum validation.  Each
        # saved graph must have a model-authored test that loads the current
        # molecule_spec.json and the staged evidence before the controller
        # accepts a final summary.
        self._candidate_test_attempted = False
        self._candidate_test_passed = False
        self._candidate_selection_passed = False
        self._passed_spec_hash = ""
        self._summary_rejections = 0
        self._partial_msgs: list[int] = []
        self.aux_skills = dict(aux_skills or {})
        self.input_spectra = list(input_spectra or [])
        self.cross_check: dict[str, Any] | None = None
        self._verified_pool_hash = ""
        self._length_streak = 0
        # Keep the main agent model's reasoning and tool results across graph
        # revisions.  Rebuilding a two-message prompt for every revision made
        # the agent forget why an earlier edit failed and encouraged no-op
        # copies of the same graph.
        self._history: ChatHistory | None = None
        self._operations_since_graph = 0
        self._missing_action_turns = 0

    def _refresh_formula_ledger(self) -> None:
        """Adopt the MS formula as soon as the first worker reports.

        Graph mode starts before dispatch so the main agent model can issue the
        required Agent call.  Once reports arrive, update the controller gate
        and MoleculeSpecStore immediately instead of waiting until the final
        acceptance pass.
        """
        reported = _reported_formula(self.reports)
        if not reported:
            # If the latest MS report explicitly retracted the formula that
            # initialized this ledger, do not keep validating every later
            # graph against that stale fragment composition.
            for report in self.reports:
                if str(report.get("kind", "")).lower() != "ms":
                    continue
                text = " ".join(str(report.get(k) or "") for k in
                                ("summary", "uncertainties", "conflicts"))
                if ("retract" in text.lower() or
                        "not established" in text.lower()):
                    self.expected_formula = None
                    self.constraints.pop("ms_formula", None)
                    self.store.set_expected_formula(None)
                    break
            return
        if self.expected_formula != reported:
            self.expected_formula = reported
            self.store.set_expected_formula(reported)
        self.constraints["ms_formula"] = reported

    def close(self) -> None:
        self.shell.close()

    def _spec_write_budget_spent(self) -> bool:
        """The write cap stops endless rewrites of a valid graph, but never
        blocks the repair of a saved graph that does not serialize."""
        if not _over(self.diagnostics["spec_writes"], "SPECODEX_MAIN_SPEC_WRITE_BUDGET"):
            return False
        return not self._saved_graph_error(self.store.snapshot())

    def _pool_hash(self) -> str:
        try:
            return hashlib.sha256(
                (self.shell.root / "candidate_pool.json").read_bytes()).hexdigest()
        except OSError:
            return ""

    def _run_cross_check(self) -> dict[str, Any] | None:
        """Run the cross-spectrum consistency agent once, after all reports."""
        skill = self.aux_skills.get("cross_check")
        if skill is None or self.cross_check is not None:
            return None
        from .verifier import run_cross_check
        result = run_cross_check(self.llm, self.reports, self.input_spectra,
                                 self.expected_formula, skill, recorder=self.recorder,
                                 cancel_event=self.cancel_event)
        diagnostics = result.pop("_diagnostics", {})
        self.diagnostics["cross_check_turns"] = diagnostics.get("turns", 0)
        for key in self.usage:
            self.usage[key] += int((diagnostics.get("usage") or {}).get(key, 0) or 0)
        self.cross_check = result
        path = self.shell.root / "cross_check.json"
        self.shell._atomic_text(path, json.dumps(result, ensure_ascii=False, indent=2))
        self.shell._protected[path.resolve()] = path.read_bytes()
        if self.recorder:
            self.recorder.log("main_agent", "cross_check", result=result)
        return result

    def _verify_pool(self) -> str:
        """One adversarial verifier per candidate in candidate_pool.json."""
        try:
            pool = json.loads((self.shell.root / "candidate_pool.json").read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            return json.dumps({"error": "write candidate_pool.json first: " + str(exc)})
        candidates, invalid = [], []
        for entry in _pool_candidates(pool):
            cid = str(entry.get("id") or "").strip() or f"candidate_{len(candidates) + 1}"
            try:
                smi = graph_from_candidate(entry.get("graph"),
                                           expected_formula=self.expected_formula)
            except Exception as exc:
                invalid.append({"id": cid, "verdict": "refuted",
                                "hard_conflicts": [{"check": "graph", "reason": str(exc)[:300]}]})
                continue
            candidates.append({"id": cid, "smiles": smi, "graph": entry.get("graph")})
        from .verifier import verify_candidates
        results = verify_candidates(self.llm, candidates, self.reports, self.input_spectra,
                                    self.expected_formula, self.cross_check,
                                    self.aux_skills["verifier"], recorder=self.recorder,
                                    cancel_event=self.cancel_event)
        for item in results:
            for key in self.usage:
                self.usage[key] += int(((item.get("diagnostics") or {}).get("usage") or {})
                                       .get(key, 0) or 0)
        results = invalid + results
        _mark_shared_conflicts(results)
        self.diagnostics["verification_calls"] += 1
        self.diagnostics["verification"] = [
            {"id": r["id"], "verdict": r.get("verdict"), "score": r.get("score")}
            for r in results]
        self._verified_pool_hash = self._pool_hash()
        path = self.shell.root / "candidate_verification.json"
        self.shell._atomic_text(path, json.dumps(results, ensure_ascii=False, indent=2))
        if self.recorder:
            self.recorder.log("main_agent", "candidate_verification", results=results)
        compact = [{k: r.get(k) for k in ("id", "smiles", "verdict", "score",
                                          "hard_conflicts", "shared_conflicts", "fix_hint",
                                          "error") if r.get(k)}
                   for r in results]
        return ("CANDIDATE VERIFICATION (one independent adversarial verifier per "
                "candidate; full results in candidate_verification.json):\n"
                + json.dumps(compact, ensure_ascii=False)
                + "\nSelect a candidate that is not refuted. A row in `shared_conflicts` "
                  "contradicts EVERY candidate, so it does not discriminate between them "
                  "and may be a misread or artifact: ask the owning analyzer to recheck it "
                  "with Task instead of rebuilding for it. If candidates are refuted by "
                  "their own (not shared) hard conflicts, those name the part of the "
                  "structure that is wrong: build new candidates for it and verify them.")

    def _spec_hash(self) -> str:
        path = self.shell.root / "molecule_spec.json"
        try:
            return hashlib.sha256(path.read_bytes()).hexdigest()
        except OSError:
            return ""

    def _sync_workspace_spec(self) -> None:
        """Expose the saved spec to shell checks without normalizing its text."""
        if not self.store.exists:
            return
        target = self.shell.root / "molecule_spec.json"
        self.shell._atomic_text(target, self.store.path.read_text(encoding="utf-8"))

    def _pull_workspace_spec(self, before: str | None) -> dict[str, Any] | None:
        """Persist a Shell edit as a real checkpoint in the refinement loop.

        Shell owns its working file. Never restore the pre-command spec over
        an edited file; even invalid JSON is saved and returned as feedback so
        the model can repair it with another command.
        """
        path = self.shell.root / "molecule_spec.json"
        after = path.read_text(encoding="utf-8") if path.is_file() else None
        if after == before:
            return None
        violation = ""
        if after is None:
            self.store.path.unlink(missing_ok=True)
            graph, smi, error = {}, "", "molecule_spec.json was removed"
        else:
            try:
                parsed_after = json.loads(after)
            except ValueError:
                parsed_after = None
            violation = self._target_formula_violation(parsed_after)
            if violation:
                self.diagnostics["protocol_violations"] += 1
                parsed_after["target_formula"] = self.expected_formula
                after = json.dumps(parsed_after, ensure_ascii=False, indent=2) + "\n"
                self.shell._atomic_text(path, after)
            self.shell._atomic_text(self.store.path, after)
            try:
                spec = json.loads(after)
                if not isinstance(spec, dict):
                    raise ValueError("molecule_spec.json must contain an object")
                graph = {"atoms": spec.get("atoms") or [],
                         "bonds": spec.get("bonds") or []}
                smi = graph_from_candidate(graph, expected_formula=self.expected_formula)
                error = ""
            except Exception as exc:
                graph = locals().get("graph", {})
                smi, error = "", str(exc)
        result = {"graph": graph, "smiles": smi, "graph_error": error,
                  "operation_error": False, "operation": {"operation": "shell"},
                  "rationale": "shell edited molecule_spec.json", "unresolved": [],
                  "self_checks": list(self._last_self_checks),
                  "spec_path": self.spec_path}
        if violation:
            result["protocol_violation"] = violation
        mismatch = self._formula_mismatch(graph) if graph else None
        if mismatch:
            result["formula_mismatch"] = mismatch
        return result

    @staticmethod
    def _is_spec_operation(operation: dict[str, Any]) -> bool:
        path = str(operation.get("path") or "molecule_spec.json")
        return os.path.basename(path) == "molecule_spec.json"

    @staticmethod
    def _parse_graph_call_batch(calls: list[dict[str, Any]]) -> list[dict[str, Any]] | None:
        """Normalize a pure file-edit batch, or return None for any other mix.

        A batch qualifies only when every call is a write_file/edit_file on a
        graph artifact and at least one call touches molecule_spec.json, so
        the batch always ends with a graph result to return.
        """
        parsed_calls: list[dict[str, Any]] = []
        touches_spec = False
        for call in calls:
            args = call.get("arguments") or {}
            parsed = args if isinstance(args, dict) else _payload(str(args))
            if not isinstance(parsed, dict):
                return None
            parsed = dict(parsed)
            if not parsed.get("operation"):
                parsed["operation"] = call.get("name")
            if "path" not in parsed and "file_path" in parsed:
                parsed["path"] = parsed["file_path"]
            parsed["operation"] = {"Bash": "shell", "Write": "write_file",
                                    "Edit": "edit_file"}.get(
                                        parsed.get("operation"),
                                        parsed.get("operation"))
            name = str(parsed.get("operation") or parsed.get("op") or "")
            path = str(parsed.get("path") or "molecule_spec.json")
            if os.path.isabs(path):
                return None
            normalized_path = path.replace("\\", "/")
            while normalized_path.startswith("./"):
                normalized_path = normalized_path[2:]
            allowed = (os.path.basename(normalized_path) == "molecule_spec.json"
                       or normalized_path in {
                           "candidate_pool.json", "candidate_selection.json",
                           "tests/test_candidate.py", "test_candidate.py"})
            if name not in {"write_file", "edit_file"} or not allowed:
                return None
            touches_spec = (touches_spec
                            or os.path.basename(normalized_path) == "molecule_spec.json")
            parsed_calls.append(parsed)
        return parsed_calls if touches_spec else None

    def _apply_graph_call_batch(self, parsed_calls: list[dict[str, Any]],
                                call_ids: list[str], attempt_no: int) -> dict[str, Any] | None:
        """Apply an ordered batch of persistent file calls.

        A single model turn may update the graph, candidate artifacts, and
        candidate test together. Calls remain sequential so a later edit sees
        the earlier write. Batches containing Shell or Agent calls are run
        one call at a time by ``repair`` instead.
        """
        last_result: dict[str, Any] | None = None
        batch_violations: list[str] = []
        for index, parsed in enumerate(parsed_calls):
            self.diagnostics["file_operations"] += 1
            is_spec = self._is_spec_operation(parsed)
            if is_spec and self._spec_write_budget_spent():
                self.diagnostics["budget_blocked"] += 1
                for pending_id in call_ids[index:]:
                    self._append_tool_result(
                        f"Not executed: molecule_spec.json was already written "
                        f"{self.diagnostics['spec_writes']} times (limit "
                        f"{_main_spec_write_budget()}). Keep the saved graph, run the "
                        "test if it has not passed, and return the final summary.",
                        [pending_id])
                break
            if is_spec:
                self.diagnostics["spec_writes"] += 1
                violation = self._spec_write_violation(parsed)
                result = self.store.apply(parsed)
                if violation:
                    result = {**result, "protocol_violation": violation}
                    batch_violations.append(violation)
                last_result = result
                self._sync_workspace_spec()
            elif parsed.get("operation") == "write_file":
                shell_result = self.shell.write_file(
                    str(parsed.get("path")), parsed.get("content"))
                result = {"ok": shell_result.ok, "output": shell_result.output,
                          "operation_error": not shell_result.ok,
                          "graph": last_result.get("graph", {}) if last_result else {},
                          "smiles": last_result.get("smiles", "") if last_result else "",
                          "graph_error": last_result.get("graph_error", "") if last_result else ""}
            else:
                shell_result = self.shell.edit_file(
                    str(parsed.get("path")), _text_edit_list(parsed))
                result = {"ok": shell_result.ok, "output": shell_result.output,
                          "operation_error": not shell_result.ok,
                          "graph": last_result.get("graph", {}) if last_result else {},
                          "smiles": last_result.get("smiles", "") if last_result else "",
                          "graph_error": last_result.get("graph_error", "") if last_result else ""}
            repeated_graph = bool(result.get("repeated_graph", False))
            graph_response = {
                "ok": bool(result.get("ok", not result.get("operation_error"))),
                "path": str(parsed.get("path") or "molecule_spec.json"),
                "output": result.get("output", ""),
                "smiles": result.get("smiles", ""),
                "graph_error": result.get("graph_error", ""),
                "operation_error": result.get("operation_error", False),
                "repeated_graph": repeated_graph,
                "batch_index": index + 1,
                "batch_size": len(parsed_calls),
            }
            if is_spec:
                mismatch = self._formula_mismatch(result.get("graph"))
                if mismatch:
                    graph_response["formula_mismatch"] = mismatch
                if result.get("protocol_violation"):
                    graph_response["protocol_violation"] = result["protocol_violation"]
            if result.get("graph_error"):
                graph_response["repair_instruction"] = (
                    "The saved graph did not serialize. Use the detailed atom diagnostics "
                    "above to change the offending atom or bond, then submit the revised "
                    "atoms/bonds JSON. Do not treat a trial SMILES as a repair.")
            if repeated_graph:
                graph_response["progress_instruction"] = (
                    "This graph is structurally identical to the previous invalid graph. "
                    "It was saved for inspection, but it made no progress; the next graph "
                    "must change the reported atom/bond neighborhood.")
            if index < len(call_ids):
                self._append_tool_result(json.dumps(graph_response, ensure_ascii=False),
                                         [call_ids[index]])
            if self.recorder:
                self.recorder.log(
                    "molecule_spec", "file_operation",
                    iteration=attempt_no,
                    operation=parsed.get("operation") or parsed.get("op"),
                    spec_path=result.get("spec_path", self.spec_path),
                    graph_error=result.get("graph_error", ""),
                    smiles=result.get("smiles", ""),
                    edits=len(parsed.get("edits") or []),
                    batch_index=index + 1,
                    batch_size=len(parsed_calls))
            if result.get("operation_error"):
                # A later edit may depend on an atom/bond that the failed
                # operation was supposed to create. Leave the saved state
                # intact and pair all remaining calls with a skipped result.
                for pending_id in call_ids[index + 1:]:
                    self._append_tool_result(
                        "Skipped: an earlier file operation in this batch failed. "
                        "Inspect its diagnostic and re-plan the remaining graph edits.",
                        [pending_id])
                break

        if last_result is None:
            return None
        if not last_result.get("operation_error"):
            self._operations_since_graph = 0
        self._missing_action_turns = 0
        return {
            "graph": last_result["graph"],
            "smiles": last_result["smiles"],
            "graph_error": last_result["graph_error"],
            "operation_error": bool(last_result.get("operation_error", False)),
            "repeated_graph": bool(last_result.get("repeated_graph", False)),
            "rationale": str(parsed_calls[-1].get("reason") or
                              parsed_calls[-1].get("changes") or
                              "ordered graph edit batch"),
            "unresolved": list(parsed_calls[-1].get("unresolved") or []),
            "self_checks": list(self._last_self_checks),
            "operation": {"operation": "batch", "calls": parsed_calls},
            "protocol_violation": " ".join(batch_violations),
            "spec_path": last_result.get("spec_path", self.spec_path),
        }

    @staticmethod
    def _graph_formula(graph: Any) -> str:
        """Return the RDKit formula for a graph, or an empty string if invalid."""
        if not isinstance(graph, dict) or not graph.get("atoms"):
            return ""
        try:
            from rdkit import Chem
            from rdkit.Chem.rdMolDescriptors import CalcMolFormula

            smi = graph_from_candidate(graph)
            mol = Chem.MolFromSmiles(smi)
            return CalcMolFormula(mol) if mol is not None else ""
        except Exception:
            return ""

    def _saved_graph_error(self, spec: dict[str, Any]) -> str:
        """Return the controller serialization error for the saved JSON.

        A saved file can exist even when its atoms/bonds do not form a valid
        RDKit graph. Expose that error so the model can inspect and repair
        the saved file before submitting its final summary.
        """
        if not self.store.exists:
            return ""
        graph = {"atoms": spec.get("atoms") or [],
                 "bonds": spec.get("bonds") or []}
        try:
            graph_from_candidate(graph, expected_formula=self.expected_formula)
        except Exception as exc:
            return str(exc)
        return ""

    def _formula_mismatch(self, graph: Any) -> dict[str, Any] | None:
        """Explicit target/current/delta record when the graph formula is wrong."""
        if not self.expected_formula:
            return None
        current = self._graph_formula(graph)
        if current and normalize_formula(current) == normalize_formula(self.expected_formula):
            return None
        return {
            "target_formula": self.expected_formula,
            "current_formula": current or "unknown (graph does not serialize)",
            "required_delta": (_formula_delta(self.expected_formula, current) if current
                               else "rebuild the graph and count every atom"),
            "instruction": ("The graph formula does not equal the MS target formula. "
                            "Add or remove exactly the atoms in required_delta, or "
                            "rebuild the scaffold. The target formula is fixed."),
        }

    def _target_formula_violation(self, spec: Any) -> str:
        """Return a violation message when the model changed target_formula."""
        if not self.expected_formula or not isinstance(spec, dict):
            return ""
        written = str(spec.get("target_formula") or "").strip()
        if not written or normalize_formula(written) == normalize_formula(self.expected_formula):
            return ""
        return (f"PROTOCOL VIOLATION: target_formula was changed to {written}. "
                f"The MS formula {self.expected_formula} is fixed and must not be "
                "edited or overridden; the controller restored it. Change the "
                "atoms and bonds to match it instead.")

    def _spec_write_violation(self, operation: dict[str, Any]) -> str:
        """Detect a Write/Edit that tries to replace target_formula."""
        name = str(operation.get("operation") or "")
        if name == "write_file":
            from .molecule_spec_store import _coerce_spec_content
            violation = self._target_formula_violation(
                _coerce_spec_content(operation.get("content")))
        else:
            new_text = str(operation.get("new_string") or "")
            match = re.search(r'"target_formula"\s*:\s*"([^"]*)"', new_text)
            violation = (self._target_formula_violation(
                {"target_formula": match.group(1)}) if match else "")
        if violation:
            self.diagnostics["protocol_violations"] += 1
        return violation

    def _dispatch_requirement(self) -> str:
        if self.dispatch is None or not self.required_spectrum_ids:
            return ""
        missing_dispatch = sorted(self.required_spectrum_ids - self.dispatched_spectrum_ids)
        missing_reports = sorted(self.required_spectrum_ids - self.received_spectrum_ids)
        if not missing_dispatch and not missing_reports:
            return (" All spectrum ids have been dispatched. You may now persist "
                    "or revise molecule_spec.json.")
        notes = []
        if missing_dispatch:
            notes.append("not yet dispatched: " + ", ".join(missing_dispatch))
        if missing_reports:
            notes.append("no returned report yet: " + ", ".join(missing_reports))
        return (" MANDATORY DISPATCH: before writing or rewriting molecule_spec.json, "
                "make one Task call containing every missing spectrum id and "
                "ensure each report is present in reports.json (" + "; ".join(notes) + "). "
                "The controller runs the batch concurrently; use a later call "
                "only for a failed or contradictory report.")

    def _candidate_pool_status(self, current_smiles: str) -> str:
        """Check only what the final answer depends on.

        At least two candidates with valid graphs, a selection naming one of
        them, and molecule_spec.json equal to the selected graph.  Container
        shape, ledger fields and score formats are the model's business: the
        stricter schema checks cost whole sessions of format guessing.
        """
        if not self.require_candidate_pool:
            return ""
        try:
            pool = json.loads((self.shell.root / "candidate_pool.json").read_text(encoding="utf-8"))
            selection = json.loads(
                (self.shell.root / "candidate_selection.json").read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError) as exc:
            return ("write candidate_pool.json and candidate_selection.json first ("
                    + str(exc) + ")")
        candidates = _pool_candidates(pool)
        if len(candidates) < 2:
            return ("candidate_pool.json needs at least two candidates, each "
                    '{"id": ..., "graph": {"atoms": [...], "bonds": [...]}}')
        pool_smiles: list[dict[str, str]] = []
        for candidate in candidates:
            candidate_id = str(candidate.get("id") or "").strip()
            try:
                smi = graph_from_candidate(candidate.get("graph"),
                                           expected_formula=self.expected_formula)
            except Exception as exc:
                return f"candidate {candidate_id or '?'} has an invalid graph: {exc}"
            pool_smiles.append({"id": candidate_id, "smiles": smi})
        if len({item["smiles"] for item in pool_smiles}) < 2:
            return "the candidates in candidate_pool.json are all the same molecule"
        selected_id = str((selection or {}).get("selected_id") or "").strip() \
            if isinstance(selection, dict) else ""
        selected = next((item for item in pool_smiles if item["id"] == selected_id), None)
        if selected is None:
            return ('candidate_selection.json needs "selected_id" naming a candidate '
                    "in candidate_pool.json")
        if _canonical_smiles(selected["smiles"]) != _canonical_smiles(current_smiles):
            return (f"molecule_spec.json differs from the selected candidate {selected_id}; "
                    "copy its graph into molecule_spec.json")
        self.diagnostics["candidate_pool_count"] = len(candidates)
        self.diagnostics["candidate_pool_selected_id"] = selected_id
        self.diagnostics["candidate_pool"] = pool_smiles
        return ""

    def _review_candidates(self, focus: str = "") -> str:
        """Run an independent cross-spectrum reviewer with complete context.

        The reviewer has a separate conversation and receives reports,
        constraints, the evidence matrix, the current graph, and every
        candidate graph.  Its output is validated before the main agent can use it.
        """
        pool_path = self.shell.root / "candidate_pool.json"
        try:
            pool = json.loads(pool_path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            return json.dumps({"review_valid": False,
                               "error": "candidate_pool.json is missing or invalid: " + str(exc)})
        candidates = _pool_candidates(pool)
        candidate_ids = [str(x.get("id") or "") for x in candidates
                         if isinstance(x, dict) and x.get("id")]
        evidence_matrix = None
        matrix_path = self.shell.root / "evidence_matrix.json"
        if matrix_path.is_file():
            try:
                evidence_matrix = json.loads(matrix_path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                evidence_matrix = None
        current_spec = None
        if self.store.exists:
            try:
                current_spec = self.store.snapshot()
            except Exception:
                current_spec = None
        context = {
            "constraints": self.constraints,
            "reports": self.reports,
            "evidence_matrix": evidence_matrix,
            "candidate_pool": pool,
            "current_graph": current_spec,
            "focus": str(focus or "Compare every candidate against all available evidence."),
        }
        system = """You are an independent molecular-structure candidate reviewer.
You are not the main agent builder and not a single-spectrum analyzer. Use only the
structured context supplied by the user. Compare every candidate against all
available spectra jointly. Formula, atom and hydrogen budgets, valence, direct
HSQC ownership, and impossible COSY or HMBC paths are hard conflicts. Shifts and
uncertain long-range distances are soft evidence. Never invent a replacement
molecule and never select the first candidate. Return ONLY one complete JSON
object, with no prose, markdown, or reasoning outside JSON:
{"review_valid":true,"candidate_reviews":[{"id":"candidate_A","evidence_hits":[],"evidence_misses":[],"hard_conflicts":[],"unresolved_rows":[],"per_modality":{},"score":0.0}],"recommended_id":"","missing_families":[],"shared_failures":[],"reason":""}
There must be exactly one candidate_reviews entry for every candidate id in the
candidate_pool. Every row should cite a spectrum_id and measured fact when
available. If all candidates share a failed topology family, put that in
missing_families and shared_failures and leave recommended_id empty. Do not
force a recommendation. The caller receives only this final JSON object: keep
all candidate comparisons inside candidate_reviews and do not return reasoning,
tool traces, raw spectrum dumps, partial attempts, or markdown."""
        messages = [{"role": "system", "content": system},
                    {"role": "user", "content": json.dumps(context, ensure_ascii=False)}]

        def parse_and_validate(result: dict[str, Any]) -> dict[str, Any] | None:
            text = str(result.get("text") or "")
            parsed = extract_json(text)
            if not isinstance(parsed, dict):
                return None
            reviews = parsed.get("candidate_reviews")
            if parsed.get("review_valid") is not True or not isinstance(reviews, list):
                return None
            by_id = {str(x.get("id") or ""): x for x in reviews
                      if isinstance(x, dict) and x.get("id")}
            if set(by_id) != set(candidate_ids):
                return None
            required = ("evidence_hits", "evidence_misses", "hard_conflicts",
                        "unresolved_rows")
            for item in by_id.values():
                if any(not isinstance(item.get(key), list) for key in required):
                    return None
                try:
                    float(item.get("score"))
                except (TypeError, ValueError):
                    return None
            ordered_reviews = [by_id[candidate_id] for candidate_id in candidate_ids]
            return {
                "review_valid": True,
                "candidate_reviews": ordered_reviews,
                "recommended_id": (str(parsed.get("recommended_id") or "")
                                    if str(parsed.get("recommended_id") or "") in candidate_ids
                                    else ""),
                "missing_families": (parsed.get("missing_families")
                                      if isinstance(parsed.get("missing_families"), list)
                                      else []),
                "shared_failures": (parsed.get("shared_failures")
                                     if isinstance(parsed.get("shared_failures"), list)
                                     else []),
                "reason": str(parsed.get("reason") or ""),
            }

        parsed = None
        last_error = ""
        audit_attempts = []
        for attempt in range(2):
            try:
                result = self.llm.complete(
                    messages if attempt == 0 else [
                        {"role": "system", "content": system +
                         "\nThis is a repair attempt. Output the complete JSON object now."},
                        {"role": "user", "content": json.dumps({
                            "candidate_ids": candidate_ids,
                            "required_schema": {
                                "review_valid": True,
                                "candidate_reviews": "one entry per candidate id",
                                "required_entry_arrays": ["evidence_hits", "evidence_misses",
                                                          "hard_conflicts", "unresolved_rows"],
                                "numeric_score": True,
                            },
                            "context": context,
                        }, ensure_ascii=False)}],
                    max_tokens=24000, disable_thinking=False, max_budget=24000)
                self.diagnostics["candidate_review_calls"] += 1
                parsed = parse_and_validate(result)
                audit_attempts.append({"attempt": attempt + 1,
                                       "text": str(result.get("text") or ""),
                                       "validated": parsed is not None,
                                       "usage": copy.deepcopy(result.get("usage") or {})})
                if parsed is not None:
                    break
                last_error = "reviewer response failed the fixed JSON schema"
            except Exception as exc:
                last_error = str(exc)
                audit_attempts.append({"attempt": attempt + 1,
                                       "error": last_error,
                                       "validated": False})

        if parsed is None:
            parsed = {
                "review_valid": False,
                "candidate_reviews": [],
                "recommended_id": "",
                "missing_families": [],
                "shared_failures": ["candidate reviewer returned invalid JSON"],
                "reason": last_error[:1000],
            }
        review_path = self.shell.root / "candidate_reviews.json"
        try:
            self.shell._atomic_text(review_path,
                                    json.dumps(parsed, ensure_ascii=False, indent=2))
        except OSError:
            pass
        try:
            self.shell._atomic_text(
                self.shell.root / "candidate_reviews.audit.json",
                json.dumps({"attempts": audit_attempts}, ensure_ascii=False, indent=2))
        except OSError:
            pass
        return json.dumps(parsed, ensure_ascii=False)

    def _record_candidate_test(self, command: str, result: Any,
                               before_spec: str | None = None) -> str:
        """Record a candidate-test run.

        When the model runs a test runner, the controller reruns the canonical
        ``tests/test_candidate.py`` itself, so a piped/masked command or a
        differently named file cannot fake a pass and the model never has to
        guess a command format.  Assertions stay model-owned; the controller
        adds only the candidate-pool essentials (see _candidate_pool_status).
        """
        if not _runs_candidate_test(command):
            return ""
        self._candidate_test_attempted = True
        self._candidate_test_passed = False
        self._candidate_selection_passed = False
        self.diagnostics["candidate_test_runs"] += 1
        canonical = self.shell.root / "tests" / "test_candidate.py"
        if not canonical.is_file():
            return ("CANDIDATE TEST STATUS: FAIL (tests/test_candidate.py does not exist; "
                    "write the candidate test at exactly that path).")
        check = self.shell.run("python3 -m pytest -q -p no:cacheprovider tests/test_candidate.py")
        if not check.ok:
            tail = "\n".join(check.output.strip().splitlines()[-6:])
            return "CANDIDATE TEST STATUS: FAIL (tests/test_candidate.py failed:\n" + tail + ")"
        current_smiles = ""
        try:
            current = json.loads((self.shell.root / "molecule_spec.json").read_text(encoding="utf-8"))
            current_smiles = graph_from_candidate({"atoms": current.get("atoms") or [],
                                                   "bonds": current.get("bonds") or []})
        except Exception as exc:
            return ("CANDIDATE TEST STATUS: FAIL (molecule_spec.json is not a valid graph: "
                    f"{exc}).")
        pool_error = self._candidate_pool_status(current_smiles)
        if pool_error:
            return "CANDIDATE TEST STATUS: FAIL (" + pool_error + ")."
        self._candidate_test_passed = True
        self._candidate_selection_passed = bool(self.require_candidate_pool)
        self._passed_spec_hash = self._spec_hash()
        self.diagnostics["candidate_test_passes"] += 1
        return ("CANDIDATE TEST STATUS: PASS for the current molecule_spec.json. "
                "If you are done, reply with the final summary.")

    def _begin_turn(self, prompt: str, attempt_no: int) -> None:
        """Start or extend the one persistent main agent conversation."""
        # One task message only, like a Code-Agent session. Later iterations
        # continue from the last tool result; controller feedback travels
        # inside the result of the tool call that caused it.
        if self._history is None:
            from .xml_format import SUMMARY_FORMAT
            system = _GRAPH_SYSTEM.replace("{TURN_TOKENS}", str(
                _main_stated_tokens() if _main_thinking() else _main_nothink_max_tokens())
            ).replace("{SUMMARY_FORMAT}", SUMMARY_FORMAT)
            self._history = ChatHistory([
                {"role": "system", "content": system},
                {"role": "user", "content": prompt},
            ])

    def _keep_partial_analysis(self, analysis: str) -> None:
        """Show a cut-off turn's analysis to the next turn as assistant text."""
        last = self._history.messages[-1] if self._history else None
        text = analysis.strip()
        if not last or last.get("role") != "assistant" or not text:
            return
        last["content"] = "[analysis so far, cut at the output limit]\n" + text
        self._partial_msgs.append(len(self._history.messages) - 1)

    def _shrink_partial_analyses(self) -> None:
        """After the model acted again, keep only the tail of earlier cut-off
        analyses so they do not fill the context."""
        for index in self._partial_msgs:
            msg = self._history.messages[index]
            content = str(msg.get("content") or "")
            if len(content) > 1600:
                msg["content"] = ("[earlier analysis cut at the output limit; last part]\n..."
                                  + content[-1500:])
        self._partial_msgs = []

    def _append_assistant(self, response: dict[str, Any]) -> list[str]:
        """Record a model response with native tool-call pairing intact."""
        if self._history is None:
            self._history = ChatHistory()
        calls = response.get("tool_calls") or []
        if not calls:
            msg = {"role": "assistant", "content": response.get("text", "")}
            if response.get("reasoning"):
                attach_reasoning(msg, str(response.get("reasoning") or ""))
            self._history.messages.append(msg)
            return []
        # Preserve every native call so the following tool results can be
        # paired correctly. Ordered graph-edit batches are executed
        # sequentially by ``repair``; they are never run in parallel because
        # later edits intentionally depend on earlier edits.
        tool_calls = []
        for index, call in enumerate(calls):
            call_id = str(call.get("id") or f"main agent-call-{len(self._history.messages)}-{index}")
            tool_calls.append({"id": call_id,
                               "type": "function", "function": {
                                   "name": call.get("name"),
                                   "arguments": json.dumps(
                                       call.get("arguments") or {},
                                       ensure_ascii=False)}})
        msg = {"role": "assistant", "content": response.get("text", ""),
               "tool_calls": tool_calls}
        if response.get("reasoning"):
            attach_reasoning(msg, str(response.get("reasoning") or ""))
        self._history.messages.append(msg)
        return [call["id"] for call in tool_calls]

    def _append_tool_result(self, result: str, call_ids: list[str],
                            *, truncate: bool = True) -> None:
        if self._history is None:
            return
        result = str(result or "")
        if truncate and len(result) > 7000:
            result = result[:6500] + "\n<truncated>"
        if call_ids:
            self.diagnostics["tool_steps"] += 1
            self._history.messages.append({"role": "tool",
                                           "tool_call_id": call_ids[0],
                                           "content": result})
        else:
            self._history.add_user("TOOL RESULT:\n" + result)

    def repair(self, graph, smiles, feedback, attempt_no):
        if graph is None and smiles:
            raise ValueError("spec repair requires the original graph, not a SMILES seed")
        if graph is not None and not self.store.exists:
            self.store.seed_graph(graph)
        self._sync_workspace_spec()
        self._last_self_checks = []
        # A passed test stays valid while molecule_spec.json is byte-identical
        # to the graph it ran against; any change to the spec invalidates it.
        if self._candidate_test_passed and self._passed_spec_hash != self._spec_hash():
            self._candidate_test_passed = False
            self._candidate_test_attempted = False
        prompt = ""
        if self._history is None:
            # Keep the task query small.  The persistent system prompt owns
            # the execution protocol, tool order, evidence requirements and
            # final JSON contract; the user query only identifies the task and
            # the staged input paths, like a Code-Agent invocation.
            prompt = (
                "Identify the molecule represented by the input spectra and "
                "produce the final molecule_spec.json answer. Input spectrum "
                "inventory (id -> file and kind; also in spectra.json):\n"
                + json.dumps(self.shell.inventory, ensure_ascii=False)
            )
        self._begin_turn(prompt, attempt_no)
        # Several short turns let the model run a self-authored check before
        # editing the spec.  The old two-call loop made shell/file tools
        # effectively unusable because it expected the edit immediately.
        missing_action_turns = self._missing_action_turns
        # Keep the model free to inspect evidence, while preventing an
        # unconstrained Shell/reasoning loop from consuming every repair turn
        # without leaving a persistent graph. This is a reminder/serialization
        # pressure, not a phase and does not remove any tool.
        operations_since_graph = self._operations_since_graph

        def ready_to_construct() -> bool:
            return (self.dispatch is None or not self.required_spectrum_ids or
                    (self.required_spectrum_ids.issubset(self.dispatched_spectrum_ids)
                     and self.required_spectrum_ids.issubset(self.received_spectrum_ids)))

        # Keep the same tools throughout the conversation. The model chooses
        # when to read, write, test or ask a worker for clarification.
        tools = [*_GRAPH_TOOLS]
        if self.dispatch is not None or "verifier" in self.aux_skills:
            tools.append(_AGENT_TOOL if "verifier" in self.aux_skills else _agent_tool_without_verifier())
        # Budget normal evidence work and leave room to act on a late reminder
        # or reasoning-only response. The case wall budget remains in force.
        max_turns = max(6, int(os.environ.get("SPECODEX_MAIN_MAX_TURNS", "12")))
        # Multi-call turns that are not a pure file-edit batch run one call
        # at a time through the ordinary single-call path below. Queued calls
        # do not consume model turns.
        pending_calls: list[tuple[dict[str, Any], str]] = []

        def skip_pending(reason: str) -> None:
            for _, pending_id in pending_calls:
                self._append_tool_result(reason, [pending_id])
            pending_calls.clear()

        retry = -1
        deferred: dict[str, Any] | None = None
        while pending_calls or retry + 1 < max_turns:
            if deferred is not None and not pending_calls:
                return deferred
            self._operations_since_graph = operations_since_graph
            self._missing_action_turns = missing_action_turns
            if self.cancel_event is not None and self.cancel_event.is_set():
                skip_pending("Skipped: the run was cancelled.")
                return None
            if pending_calls:
                queued_call, queued_id = pending_calls.pop(0)
                response = {"text": "", "tool_calls": [queued_call]}
                calls = [queued_call]
                active_call_ids = [queued_id]
                parsed = None
                queued = True
            else:
                queued = False
                retry += 1
                messages = self._history.messages
                started = perf_counter()
                self.diagnostics["model_calls"] += 1
            # DeepSeek can spend the entire structured-action turn in
            # reasoning_content and return no tool call. Preserve those
            # thinking turns, then switch only the local serialization retry
            # to an action-only request so a considered graph is not lost.
            # Successful evidence/check turns still need chemistry reasoning
            # for the following edit. Rescue only consecutive missing actions,
            # not the third normal Shell/file step in a useful workflow.
            # One normal turn remains available after the reminder for a
            # targeted check. If the model still performs another broad
            # operation, use an action-only recovery turn to make the pending
            # checkpoint happen instead of spending the whole repair budget.
            draft_due = (not self.store.exists and ready_to_construct()
                         and _over(self.diagnostics["tool_steps"], "SPECODEX_MAIN_DRAFT_STEP"))
            if _elapsed_over(self._session_started, _main_grace_seconds()):
                skip_pending("Skipped: the session time limit was reached.")
                return None
            # One empty (reasoning-only) turn is enough: the next request is an
            # action-only turn. Same when the draft deadline or time is up.
            action_rescue = (missing_action_turns >= 1 or draft_due
                             or _elapsed_over(self._session_started))
            # Thinking stays on after a truncated turn (Claude-Code style): the
            # model gets a "wrap up now" user message instead of a different
            # request mode.
            # Thinking stays on in every turn, including after a cut turn:
            # an action-only turn without thinking produced placeholder
            # actions (e.g. an empty <summary>) on the hard cases.
            thinking = _main_thinking()
            turn_tokens = _main_max_tokens() if thinking else _main_nothink_max_tokens()
            if not queued:
                try:
                    response = self.llm.complete(
                        messages,
                        max_tokens=turn_tokens,
                        max_budget=turn_tokens,
                        reasoning_effort=_main_reasoning_effort(),
                        reasoning_keep_last=_main_reasoning_keep_last(),
                        disable_thinking=not thinking,
                        tools=tools)
                except Exception as exc:
                    self.diagnostics["api_errors"] += 1
                    if self.recorder:
                        self.recorder.log("main_agent", "api_error", error=str(exc),
                                          iteration=attempt_no)
                    return None
                finally:
                    self.diagnostics["wall_seconds"] += perf_counter() - started
                for key in self.usage:
                    self.usage[key] += int((response.get("usage") or {}).get(key, 0))
                call_ids = self._append_assistant(response)
                active_call_ids = call_ids
                parsed = _payload(response.get("text") or "")
                calls = response.get("tool_calls") or []
            if len(calls) > 1:
                file_batch = self._parse_graph_call_batch(calls)
                if file_batch is not None and not ready_to_construct():
                    self.diagnostics["protocol_violations"] += 1
                    for call_id in active_call_ids:
                        self._append_tool_result(
                            "Batch not executed: collect all required spectrum reports "
                            "before editing molecule_spec.json. "
                            + self._dispatch_requirement(), [call_id])
                    continue
                if self.recorder:
                    self.recorder.log(
                        "main_agent", "llm_turn", round=attempt_no,
                        retry=retry, response=response.get("text", ""),
                        reasoning=response.get("reasoning", ""),
                        usage=response.get("usage", {}),
                        parsed={"operation": "batch" if file_batch is not None
                                else "sequence", "count": len(calls)})
                if file_batch is not None:
                    batch = self._apply_graph_call_batch(
                        file_batch, active_call_ids, attempt_no)
                    if batch is not None:
                        return batch
                    continue
                # Shell, Agent and file calls in one turn run in order, each
                # with its own tool result, exactly as if sent one per turn.
                pending_calls.extend(zip(calls, active_call_ids))
                continue
            if parsed is None and len(calls) == 1:
                args = calls[0].get("arguments") or {}
                parsed = args if isinstance(args, dict) else _payload(str(args))
                if isinstance(parsed, dict) and not parsed.get("operation"):
                    parsed = {"operation": calls[0].get("name"), **parsed}
            if self.recorder and not queued:
                self.recorder.log("main_agent", "llm_turn", round=attempt_no,
                                  retry=retry, response=response.get("text", ""),
                                  reasoning=response.get("reasoning", ""),
                                  usage=response.get("usage", {}), parsed=parsed)
            if parsed is None:
                summary = _summary_payload(response.get("text") or "")
                text_now = str(response.get("text") or "").strip()
                if summary is None and text_now and not calls and self.store.exists:
                    # Like a Code-Agent session: a reply without a tool call
                    # is the model deciding it is done.
                    summary = {"conclusion": text_now[:2000], "confidence": 0.5,
                               "conflicts": [], "functional_groups": [], "fragments": []}
                if summary is not None:
                    if not self.store.exists:
                        self._append_tool_result(
                            "A final summary is premature: save the first structural "
                            "hypothesis to molecule_spec.json with Write first.", active_call_ids)
                        continue
                    tests_spent = _over(self.diagnostics["candidate_test_runs"],
                                        "SPECODEX_MAIN_TEST_BUDGET")
                    insisted = self._summary_rejections >= 1
                    if (unit_test_enabled() and (not self._candidate_test_passed
                            or self._passed_spec_hash != self._spec_hash())
                            and not tests_spent and not insisted):
                        self._summary_rejections += 1
                        self._append_tool_result(
                            "Summary rejected: the current molecule_spec.json has "
                            "not passed a model-authored multi-spectrum candidate "
                            "test. Write/run the test and repair the graph if it "
                            "fails.",
                            active_call_ids)
                        continue
                    if ("verifier" in self.aux_skills and not insisted
                            and self._pool_hash()
                            and self._verified_pool_hash != self._pool_hash()):
                        self._summary_rejections += 1
                        self._append_tool_result(
                            "Summary rejected: the current candidate_pool.json has not "
                            "been verified. Call Task with role candidate_verifier, then "
                            "select a candidate that is not refuted.", active_call_ids)
                        continue
                    spec_now = self.store.snapshot()
                    graph_now = {"atoms": spec_now.get("atoms") or [],
                                 "bonds": spec_now.get("bonds") or []}
                    try:
                        smiles_now = graph_from_candidate(
                            graph_now, expected_formula=self.expected_formula)
                        error_now = ""
                    except Exception as exc:
                        smiles_now, error_now = "", str(exc)
                    if not smiles_now and not insisted:
                        self._summary_rejections += 1
                        self._append_tool_result(
                            "Summary rejected because molecule_spec.json is not a "
                            "valid serializable graph. Repair the saved file with "
                            "Edit before summarizing.", active_call_ids)
                        continue
                    presented_smiles = str(summary.get("predicted_smiles") or "").strip()
                    if presented_smiles:
                        presented_canonical = _canonical_smiles(presented_smiles)
                        if ((not presented_canonical
                                or presented_canonical != smiles_now) and not insisted):
                            self._summary_rejections += 1
                            self._append_tool_result(
                                "Summary rejected: the presented SMILES is invalid or "
                                "does not match the SMILES derived from the saved "
                                "molecule_spec.json. Derive it again from the current "
                                "atoms and bonds and return exactly "
                                "<SMILES>...</SMILES>.", active_call_ids)
                            continue
                    try:
                        from .constraints import check_report_groups_consistency
                        report_gate_now = check_report_groups_consistency(
                            self.reports, smiles_now)
                        binding_errors = _unrefuted_binding_claims(
                            report_gate_now, summary)
                    except Exception as exc:
                        report_gate_now = {"violations": [], "warnings":
                                           [f"report audit unavailable: {exc}"]}
                        binding_errors = []
                    if (report_gate_now.get("violations") or binding_errors) and not insisted:
                        self._summary_rejections += 1
                        self._append_tool_result(
                            "Summary rejected: the saved JSON conflicts with report evidence. "
                            "Repair the graph or put explicit reasoned counterevidence in "
                            "the final conflicts array.\n" + json.dumps(
                                list(report_gate_now.get("violations") or []) + binding_errors,
                                ensure_ascii=False),
                            active_call_ids)
                        continue
                    if active_call_ids:
                        self._append_tool_result(
                            "Summary received; no file operation was requested.",
                            active_call_ids)
                    return {"graph": graph_now, "smiles": smiles_now,
                            "graph_error": error_now, "operation_error": False,
                            "done": True,
                            "rationale": str(summary.get("conclusion") or "final summary"),
                            "unresolved": list(summary.get("conflicts") or []),
                            "operation": {}, "summary": summary,
                            "self_checks": list(self._last_self_checks),
                            "spec_path": self.spec_path}
            if parsed is None and not calls and (
                    response.get("finish_reason") == "length"
                    or int((response.get("usage") or {}).get("completion_tokens", 0) or 0)
                    >= int(turn_tokens * 0.98)):
                # The turn hit the per-turn output limit before any action.
                self.diagnostics["parse_errors"] += 1
                self.diagnostics["length_limit_turns"] += 1
                self._length_streak += 1
                missing_action_turns += 1
                # Continuation as in Claude Code: keep the partial analysis in
                # the conversation as visible assistant text, then ask the model
                # to resume from where it stopped.
                self._keep_partial_analysis(str(response.get("reasoning") or ""))
                self._history.add_user(
                    "Output token limit reached. Your analysis so far is in your "
                    "previous message. Continue thinking directly from where it "
                    "stopped: no apology, no recap, do not restate earlier facts. "
                    "When the analysis reaches a decision, end the turn with a tool "
                    "call or the final summary.")
                continue
            if parsed is None:
                self.diagnostics["parse_errors"] += 1
                missing_action_turns += 1
                if not str(response.get("text") or "").strip() and not calls:
                    self.diagnostics["empty_action_turns"] += 1
                else:
                    self.diagnostics["malformed_action_turns"] += 1
                operations_since_graph += 1
                self._append_tool_result(
                    ("No executable operation was returned. Continue from "
                     "your previous thinking; emit exactly one Bash, Read, "
                     "Write, Edit, or Task call, or the final <summary> XML now."
                     if action_rescue else
                     "No executable operation was returned. Continue from the "
                     "reasoning already in this conversation; emit one Bash, Read, "
                     "Write, Edit, or Task call, or the final <summary> XML."),
                    active_call_ids)
                continue
            missing_action_turns = 0
            self._length_streak = 0
            if self._partial_msgs:
                self._shrink_partial_analyses()
            operation_name = str(parsed.get("operation") or parsed.get("op") or "")
            if "path" not in parsed and "file_path" in parsed:
                parsed["path"] = parsed["file_path"]
            # Public Claude-Code-style tool name; keep the internal operation
            # label stable for traces and legacy replay code.
            if operation_name == "Bash":
                operation_name = "shell"
                parsed["operation"] = "shell"
            elif operation_name == "Read":
                operation_name = "read_file"
                parsed["operation"] = "read_file"
            elif operation_name == "Write":
                operation_name = "write_file"
                parsed["operation"] = "write_file"
            elif operation_name == "Edit":
                operation_name = "edit_file"
                parsed["operation"] = "edit_file"
            elif operation_name == "Task":
                operation_name = "Agent"
                parsed["operation"] = "Agent"
            # Compare after normalizing the public Claude-Code names to the
            # stable internal operation labels used by the executor.
            allowed = {"shell", "read_file", "write_file", "edit_file"}
            if self.dispatch is not None or "verifier" in self.aux_skills:
                allowed.add("Agent")
            if operation_name not in allowed:
                self.diagnostics["protocol_violations"] += 1
                public = {"shell": "Bash", "read_file": "Read", "write_file": "Write",
                          "edit_file": "Edit", "Agent": "Task"}
                expected = ", ".join(sorted(public[n] for n in allowed))
                self._append_tool_result(
                    f"Unsupported operation: available tools are {expected}; "
                    f"your {operation_name or 'unknown'} operation was not executed.",
                    active_call_ids)
                continue
            out_of_budget = (_over(self.diagnostics["tool_steps"], "SPECODEX_MAIN_STEP_BUDGET")
                             or _elapsed_over(self._session_started))
            if (out_of_budget
                    and (operation_name == "Agent"
                         or (operation_name in {"write_file", "edit_file"}
                             and not self._is_spec_operation(parsed)
                             and "test_candidate" not in str(parsed.get("path") or "")))):
                self.diagnostics["budget_blocked"] += 1
                operations_since_graph += 1
                self._append_tool_result(
                    "Not executed: the step/time budget is spent. Save molecule_spec.json, "
                    "run tests/test_candidate.py, or return the final summary.",
                    active_call_ids)
                continue
            if operation_name == "Agent":
                try:
                    role = str(parsed.get("role") or "").strip()
                    if role in {"candidate_verifier", "candidate_reviewer"} and \
                            "verifier" in self.aux_skills:
                        result_text = self._verify_pool()
                        self._append_tool_result(result_text, active_call_ids, truncate=False)
                        continue
                    if role == "candidate_reviewer":
                        result_text = self._review_candidates(str(parsed.get("question") or ""))
                        # Task handbacks use a fixed final-summary protocol. Do not
                        # append the ordinary graph-edit reminder to this JSON.
                        self._append_tool_result(result_text, active_call_ids)
                        continue
                    if self.dispatch is None:
                        raise ValueError("no analyzers are available in this session; "
                                         "use role candidate_verifier")
                    requested_ids = [str(sid) for sid in (parsed.get("spectrum_ids") or [])]
                    missing = sorted(self.required_spectrum_ids - self.received_spectrum_ids)
                    if missing and not self.dispatched_spectrum_ids:
                        # First dispatch covers every spectrum without a report:
                        # workers run in parallel, so asking for them one at a
                        # time only serializes the wait (mol_000168: 6 Task calls,
                        # 29 min before main agent had all reports).
                        requested_ids = list(dict.fromkeys(requested_ids + missing))
                    new_reports = self.dispatch(
                        requested_ids, parsed.get("question"))
                    self.dispatched_spectrum_ids.update(requested_ids)
                    self.received_spectrum_ids.update(
                        str(report.get("spectrum_id")) for report in new_reports
                        if (isinstance(report, dict) and report.get("spectrum_id")
                            and _report_has_evidence(report)))
                    self.diagnostics["dispatched_spectrum_ids"] = sorted(
                        self.dispatched_spectrum_ids)
                    self.diagnostics["received_spectrum_ids"] = sorted(
                        self.received_spectrum_ids)
                    # Supersede the current report for a rechecked spectrum;
                    # previous versions remain in the persistent chat/trace.
                    merged = {r.get("spectrum_id"): r for r in self.reports}
                    merged.update({r["spectrum_id"]: r for r in new_reports})
                    self.reports = list(merged.values())
                    self._refresh_formula_ledger()
                    self.shell.update_main_context(None, self.reports)
                    self._candidate_test_passed = False
                    self._candidate_test_attempted = False
                    self._candidate_selection_passed = False
                    self.diagnostics["dispatch_calls"] += 1
                    result_text = json.dumps(new_reports, ensure_ascii=False)
                    if (not self.store.exists and self.required_spectrum_ids
                            and self.required_spectrum_ids.issubset(
                                self.dispatched_spectrum_ids)
                            and self.required_spectrum_ids.issubset(
                                self.received_spectrum_ids)):
                        result_text += (
                            "\n\nALL REQUIRED SPECTRUM REPORTS RECEIVED. Every spectrum "
                            "has been analyzed by its analyzer; these reports (also in "
                            "reports.json) are the complete measured evidence. If a row is "
                            "unclear or two reports conflict, ask the owning analyzer with "
                            "Task. Proceed to evidence_matrix.json and the candidate pool.")
                        cross = self._run_cross_check()
                        if cross is not None:
                            from .verifier import cross_check_source
                            source = cross_check_source(self.aux_skills.get("cross_check"))
                            result_text += (
                                "\n\nCROSS-SPECTRUM CHECK (output of skill/scripts/"
                                "cross_check.py on the raw spectra, also in "
                                "cross_check.json; it takes precedence over a single "
                                "analyzer's count or class):\n"
                                + json.dumps({k: v for k, v in cross.items()
                                              if k != "hnmr_clusters"}, ensure_ascii=False)
                                + ("\n\nSource of cross_check.py (it imports the same "
                                   "hnmr_analyze / cnmr_lines / grid_peaks / ms_summary "
                                   "functions the analyzers ran):\n```python\n"
                                   + source + "\n```" if source else ""))
                except (TypeError, ValueError) as exc:
                    result_text = "Dispatch rejected: " + str(exc)
                except Exception as exc:  # worker/LLM failure: keep the session
                    result_text = ("Dispatch failed: " + type(exc).__name__ + ": "
                                   + str(exc)[:500] + ". Retry Task for the missing ids "
                                   "once, or proceed with the reports already received.")
                self._append_tool_result(result_text, active_call_ids,
                                                 truncate=False)
                continue
            if operation_name == "read_file":
                # Read has no side effect; like a non-test Bash call it is
                # refused once the step/time budget is spent.
                if out_of_budget:
                    self.diagnostics["budget_blocked"] += 1
                    operations_since_graph += 1
                    self._append_tool_result(
                        "Not executed: the step/time budget is spent. Save molecule_spec.json, "
                        "run tests/test_candidate.py, or return the final summary.",
                        active_call_ids)
                    continue
                path = str(parsed.get("path") or "")
                result = self.shell.read_file(path, parsed.get("offset"), parsed.get("limit"))
                self.diagnostics["read_calls"] += 1
                if self.recorder:
                    self.recorder.log("main_agent", "read_file",
                                      iteration=attempt_no, path=path,
                                      offset=parsed.get("offset"), limit=parsed.get("limit"),
                                      output=result.output, ok=result.ok)
                self._append_tool_result(result.output, active_call_ids)
                continue
            if (operation_name in {"write_file", "edit_file"}
                    and os.path.isabs(str(parsed.get("path") or ""))):
                self.diagnostics["protocol_violations"] += 1
                operations_since_graph += 1
                bad_path = str(parsed.get("path") or "")
                relative = bad_path[len("/workspace/"):] if bad_path.startswith("/workspace/") \
                    else os.path.basename(bad_path)
                self._append_tool_result(
                    f"Not executed: absolute path {bad_path!r} is not allowed. "
                    f"Write/Edit paths are relative to the workspace root; use {relative!r}.",
                    active_call_ids)
                continue
            if (operation_name in {"write_file", "edit_file"}
                    and self._is_spec_operation(parsed)
                    and self.dispatch is not None
                    and self.required_spectrum_ids
                    and (not self.required_spectrum_ids.issubset(
                        self.dispatched_spectrum_ids)
                         or not self.required_spectrum_ids.issubset(
                             self.received_spectrum_ids))):
                self.diagnostics["protocol_violations"] += 1
                self._append_tool_result(
                    "Protocol violation: molecule_spec.json cannot be written "
                    "until Task has been called for every input spectrum id. "
                    + self._dispatch_requirement(), active_call_ids)
                continue
            if operation_name == "shell":
                command = str(parsed.get("command") or "")
                runs_test = _runs_candidate_test(command)
                if runs_test and not unit_test_enabled():
                    operations_since_graph += 1
                    self._append_tool_result(
                        "Not executed: there is no candidate test in this session. "
                        "Compare the candidates yourself, copy the selected graph into "
                        "molecule_spec.json and return the final summary.", active_call_ids)
                    continue
                if (runs_test and _over(self.diagnostics["candidate_test_runs"],
                                        "SPECODEX_MAIN_TEST_BUDGET")):
                    self.diagnostics["budget_blocked"] += 1
                    operations_since_graph += 1
                    self._append_tool_result(
                        f"Not executed: the candidate test already ran "
                        f"{self.diagnostics['candidate_test_runs']} times (limit "
                        f"{_main_test_budget()}). Select the best tested candidate and "
                        "return the final summary.", active_call_ids)
                    continue
                if out_of_budget and not runs_test:
                    self.diagnostics["budget_blocked"] += 1
                    operations_since_graph += 1
                    self._append_tool_result(
                        "Not executed: the step/time budget is spent. Save molecule_spec.json, "
                        "run tests/test_candidate.py, or return the final summary.",
                        active_call_ids)
                    continue
                if _runs_make_pool(command):
                    # Batch limit kept by the controller (the model once
                    # deleted a workspace counter to get more batches).
                    if self.diagnostics.get("make_pool_runs", 0) >= _MAKE_POOL_LIMIT:
                        self.diagnostics["budget_blocked"] += 1
                        operations_since_graph += 1
                        self._append_tool_result(
                            f"Not executed: make_pool.py already screened {_MAKE_POOL_LIMIT} "
                            "batches. Select from candidate_pool.json, run "
                            "tests/test_candidate.py and record what is unexplained in "
                            "conflicts.", active_call_ids)
                        continue
                    self.diagnostics["make_pool_runs"] = self.diagnostics.get("make_pool_runs", 0) + 1
                if _is_enumeration_command(command):
                    if _over(self.diagnostics["enumeration_calls"], "SPECODEX_MAIN_ENUM_BUDGET"):
                        self.diagnostics["enumeration_blocked"] += 1
                        operations_since_graph += 1
                        self._append_tool_result(
                            "Not executed: RDKit trial scripts are capped at "
                            f"{_main_enumeration_budget()} per session. Do not enumerate "
                            "SMILES to hit the formula. Revisit evidence_matrix.json and the "
                            "cross-spectrum group audits, ask an analyzer with Task, or test the "
                            "existing candidate pool with tests/test_candidate.py.",
                            active_call_ids)
                        continue
                    self.diagnostics["enumeration_calls"] += 1
                workspace_spec = self.shell.root / "molecule_spec.json"
                before = (workspace_spec.read_text(encoding="utf-8")
                          if workspace_spec.is_file() else None)
                candidate_path = self.shell.root / "tests" / "test_candidate.py"
                before_candidate = (candidate_path.read_text(encoding="utf-8")
                                    if candidate_path.is_file() else None)
                result = self.shell.run(command)
                self.diagnostics["shell_calls"] += 1
                test_status = self._record_candidate_test(command, result, before)
                after_candidate = (candidate_path.read_text(encoding="utf-8")
                                   if candidate_path.is_file() else None)
                if (before_candidate != after_candidate
                        and "CANDIDATE TEST STATUS: PASS" not in test_status):
                    self._candidate_test_passed = False
                    self._candidate_test_attempted = False
                    self._candidate_selection_passed = False
                    test_status += (
                        "\nCANDIDATE TEST STATUS: FAIL (the canonical test changed "
                        "without a successful rerun against its new contents).")
                self._last_self_checks.append({"command": command,
                                               "output": result.output,
                                               "ok": result.ok,
                                               "candidate_test": test_status})
                if self.recorder:
                    self.recorder.log("main_agent", "shell",
                                      iteration=attempt_no, command=command,
                                      output=result.output, ok=result.ok)
                after_text = (workspace_spec.read_text(encoding="utf-8")
                              if workspace_spec.is_file() else None)
                shell_spec_block = ""
                if after_text != before:
                    if not ready_to_construct():
                        shell_spec_block = (
                            "molecule_spec.json change reverted: collect all required "
                            "spectrum reports first." + self._dispatch_requirement())
                    elif self._spec_write_budget_spent():
                        shell_spec_block = (
                            f"molecule_spec.json change reverted: it was already written "
                            f"{self.diagnostics['spec_writes']} times (limit "
                            f"{_main_spec_write_budget()}).")
                    if shell_spec_block:
                        self.diagnostics["budget_blocked"] += 1
                        if before is None:
                            workspace_spec.unlink(missing_ok=True)
                        else:
                            self.shell._atomic_text(workspace_spec, before)
                    else:
                        self.diagnostics["spec_writes"] += 1
                checkpoint = self._pull_workspace_spec(before)
                if ready_to_construct():
                    operations_since_graph += 1
                spec_notes = ""
                if checkpoint is not None:
                    if checkpoint.get("protocol_violation"):
                        spec_notes += checkpoint["protocol_violation"] + "\n\n"
                    if checkpoint.get("formula_mismatch"):
                        spec_notes += ("FORMULA MISMATCH: " + json.dumps(
                            checkpoint["formula_mismatch"], ensure_ascii=False) + "\n\n")
                # Only facts about this command: its output, the candidate-test
                # verdict when it ran the test, and what happened to
                # molecule_spec.json if the command changed it.
                facts = [result.output]
                if runs_test:
                    facts.append(test_status)
                if shell_spec_block:
                    facts.append(shell_spec_block)
                if spec_notes:
                    facts.append(spec_notes.strip())
                self._append_tool_result("\n\n".join(facts), active_call_ids)
                if checkpoint is not None:
                    self._operations_since_graph = 0
                    self._missing_action_turns = 0
                    if self.recorder:
                        self.recorder.log("molecule_spec", "file_operation",
                                          operation="shell", spec_path=self.spec_path,
                                          graph_error=checkpoint["graph_error"],
                                          smiles=checkpoint["smiles"])
                    # The rest of this turn's calls still run (the model
                    # planned them together); the checkpoint is returned after.
                    if pending_calls:
                        deferred = checkpoint
                        continue
                    return checkpoint
                continue
            if operation_name in {"write_file", "edit_file"} and not self._is_spec_operation(parsed):
                if operation_name == "write_file":
                    result = self.shell.write_file(str(parsed.get("path") or ""),
                                                   parsed.get("content"))
                else:
                    result = self.shell.edit_file(str(parsed.get("path") or ""),
                                                  _text_edit_list(parsed))
                self.diagnostics["file_operations"] += 1
                if result.ok and str(parsed.get("path") or "").replace("\\", "/") in {
                        "tests/test_candidate.py", "./tests/test_candidate.py", "test_candidate.py"}:
                    self._candidate_test_passed = False
                    self._candidate_test_attempted = False
                if self.recorder:
                    self.recorder.log("main_agent", "file_operation",
                                      iteration=attempt_no,
                                      operation=operation_name,
                                      path=str(parsed.get("path") or ""),
                                      output=result.output, ok=result.ok)
                operations_since_graph += 1
                self._append_tool_result(result.output, active_call_ids)
                continue
            if self._spec_write_budget_spent():
                self.diagnostics["budget_blocked"] += 1
                operations_since_graph += 1
                self._append_tool_result(
                    f"Not executed: molecule_spec.json was already written "
                    f"{self.diagnostics['spec_writes']} times (limit "
                    f"{_main_spec_write_budget()}). Keep the saved graph, run the test "
                    "if it has not passed, and return the final summary.", active_call_ids)
                continue
            self.diagnostics["spec_writes"] += 1
            self.diagnostics["file_operations"] += 1
            violation = self._spec_write_violation(parsed)
            result = self.store.apply(parsed)
            if not result.get("operation_error"):
                self._operations_since_graph = 0
            else:
                self._operations_since_graph = operations_since_graph + 1
            self._missing_action_turns = 0
            self._sync_workspace_spec()
            repeated_graph = bool(result.get("repeated_graph", False))
            graph_response = {
                "smiles": result.get("smiles", ""),
                "graph_error": result.get("graph_error", ""),
                "operation_error": result.get("operation_error", False),
                "repeated_graph": repeated_graph,
            }
            mismatch = self._formula_mismatch(result.get("graph"))
            if mismatch:
                graph_response["formula_mismatch"] = mismatch
            if violation:
                graph_response["protocol_violation"] = violation
            if result.get("graph_error"):
                graph_response["repair_instruction"] = (
                    "The saved graph did not serialize. Use the detailed atom diagnostics "
                    "above to change the offending atom or bond, then submit the revised "
                    "atoms/bonds JSON. Do not treat a trial SMILES as a repair.")
            if repeated_graph:
                graph_response["progress_instruction"] = (
                    "This graph is structurally identical to the previous invalid graph. "
                    "It was saved for inspection, but it made no progress; the next graph "
                    "must change the reported atom/bond neighborhood.")
            self._append_tool_result(json.dumps(graph_response, ensure_ascii=False), active_call_ids)
            if self.recorder:
                self.recorder.log("molecule_spec", "file_operation",
                                  operation=parsed.get("operation") or parsed.get("op"),
                                  spec_path=result.get("spec_path", self.spec_path),
                                  graph_error=result.get("graph_error", ""),
                                  smiles=result.get("smiles", ""),
                                  edits=len(parsed.get("edits") or []))
            spec_checkpoint = {"graph": result["graph"], "smiles": result["smiles"],
                    "graph_error": result["graph_error"],
                    "operation_error": bool(result.get("operation_error", False)),
                    "repeated_graph": repeated_graph,
                    "rationale": str(parsed.get("reason") or parsed.get("changes") or
                                      parsed.get("operation") or "file operation"),
                    "unresolved": list(parsed.get("unresolved") or []),
                    "self_checks": list(self._last_self_checks),
                    "operation": parsed, "spec_path": result.get("spec_path", self.spec_path),
                    "protocol_violation": violation}
            if pending_calls:
                deferred = spec_checkpoint
                continue
            return spec_checkpoint
        if deferred is not None:
            return deferred
        self._operations_since_graph = operations_since_graph
        self._missing_action_turns = missing_action_turns
        return None


# Backwards-compatible name used by existing traces and tests.  New code
# should refer to the role explicitly as MainAgent.
class MainWorkflow:
    """Refine one working graph, saving only checkpoints of its trajectory.

    ``max_repairs=None`` removes the iteration ceiling. Repeated identical
    outputs still terminate as stalled, not as successful verification.
    """

    def __init__(self, llm, reports, constraints, main_skill="", recorder=None,
                 cancel_event=None, max_repairs=5, spec_path=None,
                 input_spectra=None, dispatch=None,
                 question="Infer the molecular structure.",
                 require_candidate_pool: bool | None = None, aux_skills=None,
                 skill_dir=None):
        self.editor = MainAgent(llm, reports, constraints, main_skill,
                                    recorder, cancel_event, spec_path=spec_path,
                                    input_spectra=input_spectra,
                                    dispatch=dispatch, question=question,
                                    require_candidate_pool=require_candidate_pool,
                                    aux_skills=aux_skills, skill_dir=skill_dir)
        self.constraints = dict(constraints or {})
        self.recorder, self.cancel_event = recorder, cancel_event
        self.max_repairs = max_repairs
        self.usage = dict(prompt_tokens=0, completion_tokens=0, total_tokens=0)

    def run(self):
        try:
            return self._run()
        finally:
            # Always remove the workspace, also when the model loop raises.
            self.editor.close()

    def _run(self):
        current = None
        history, seen = [], []
        feedback = {"instruction": "Create one graph from the full evidence ledger."}
        iteration, repeats = 0, 0
        status = "running"
        same_error_streak = 0
        last_graph_error = ""
        while self.max_repairs is None or iteration < self.max_repairs:
            if self.cancel_event is not None and self.cancel_event.is_set():
                status = "cancelled"
                break
            # Optional experiment caps only (unset by default).
            step_cap = _main_step_budget()
            if step_cap is not None and self.editor.diagnostics["tool_steps"] >= step_cap + 15:
                status = "step_budget"
                break
            if _elapsed_over(self.editor._session_started, _main_grace_seconds()):
                status = "time_budget"
                break
            iteration += 1
            action_count = sum(self.editor.diagnostics[key] for key in
                               ("shell_calls", "file_operations", "dispatch_calls"))
            proposal = self.editor.repair(current.get("graph") if current else None,
                                          "", feedback, iteration)
            if proposal is None:
                # A bounded chunk of successful tool work is not a repeated
                # graph or an idle model. Keep the conversation going, subject
                # to the configured iteration/case budget.
                new_action_count = sum(self.editor.diagnostics[key] for key in
                                       ("shell_calls", "file_operations", "dispatch_calls"))
                repeats = 0 if new_action_count > action_count else repeats + 1
                if _elapsed_over(self.editor._session_started) and self.editor.store.exists:
                    # The model had its post-budget turns; the saved spec stands.
                    status = "time_budget"
                    break
                if repeats >= 3:
                    status = "stalled"
                    break
                continue
            if proposal.get("done"):
                history.append({"iteration": iteration,
                                "parent": current.get("iteration") if current else None,
                                **proposal, "violations": [],
                                "self_checks": proposal.get("self_checks", []),
                                "repeated": False})
                status = "summary_requested"
                break
            fingerprint = proposal["smiles"] or json.dumps(proposal["graph"], sort_keys=True)
            # Copying a previously tested candidate back into the spec is
            # legitimate; only resubmitting the graph just saved is a repeat.
            repeated = bool(seen) and fingerprint == seen[-1]
            seen.append(fingerprint)
            repeats = repeats + 1 if repeated else 0
            violations = []
            # Chemistry checks are model-owned: the model writes and runs a
            # unit test through Shell and then edits the same file. The
            # controller records graph serialization failures and repeated
            # states as repair feedback, but does not launch a hidden verifier
            # wave.
            if proposal.get("graph_error"):
                violations = [proposal["graph_error"]]
                if proposal["graph_error"] == last_graph_error:
                    same_error_streak += 1
                else:
                    same_error_streak = 1
                    last_graph_error = proposal["graph_error"]
            elif proposal.get("operation_error"):
                violations = [proposal["graph_error"]]
                same_error_streak = 0
                last_graph_error = ""
            else:
                same_error_streak = 0
                last_graph_error = ""
            mismatch = self.editor._formula_mismatch(proposal.get("graph"))
            if mismatch:
                violations.append(
                    f"formula mismatch: target {mismatch['target_formula']}, "
                    f"current {mismatch['current_formula']}, "
                    f"required_delta {mismatch['required_delta']}")
            if proposal.get("protocol_violation"):
                violations.append(proposal["protocol_violation"])
            if repeated:
                violations.append("the same graph was emitted again")
            record = {"iteration": iteration, "parent": current.get("iteration") if current else None,
                      **proposal, "violations": violations,
                      "self_checks": proposal.get("self_checks", []),
                      "repeated": repeated}
            history.append(record)
            if self.recorder:
                self.recorder.log("pipeline", "candidate_graph_step", **record)
            feedback = {"violations": violations,
                        "repeated_graph": repeated, "changes": proposal["rationale"],
                        "recent_attempts": [{"iteration": r["iteration"],
                                             "changes": r["rationale"],
                                             "violations": r["violations"]} for r in history[-4:]]}
            if repeated:
                feedback["controller_hard_requirement"] = (
                    "The previous atom/bond graph was already emitted and made no "
                    "progress. Keep the detailed diagnostic, then change the "
                    "reported atom/bond neighborhood in the next graph. Recompute "
                    "the target element counts before emitting."
                )
            if same_error_streak >= 3 and proposal.get("graph_error"):
                feedback["progress_requirement"] = (
                    "The same graph validation error has persisted for three "
                    "revisions. Stop broad rewrites: inspect the named atom's "
                    "neighbors and make one targeted bond/atom correction, or "
                    "submit a different complete scaffold that resolves it."
                )
            # An invalid edit must not destroy a hard-valid checkpoint. Its
            # failed graph remains in feedback so the model can repair that
            # exact operation instead of guessing what was rejected.
            current = {**proposal, "iteration": iteration}
        if status == "running" and self.max_repairs is not None:
            status = "repair_limit"
        for key in self.usage:
            self.usage[key] = self.editor.usage[key]
        # The last persisted molecule_spec.json is the only submission.  Do
        # not resurrect an earlier valid checkpoint after the model has made a
        # later invalid edit; that would make the scored answer differ from
        # the artifact visible in the workspace.
        final_spec = self.editor.store.snapshot()
        final_graph = {"atoms": final_spec.get("atoms") or [],
                       "bonds": final_spec.get("bonds") or []}
        final_error = ""
        final_smiles = ""
        try:
            final_smiles = graph_from_candidate(final_graph)
        except Exception as exc:
            final_error = str(exc)
        final_summary = {}
        if current:
            final_summary = current.get("summary") or {}
        if history and history[-1].get("summary"):
            final_summary = history[-1].get("summary") or final_summary
        chosen = None
        if final_smiles and not final_error:
            chosen = {
                "graph": final_graph, "smiles": final_smiles,
                "graph_error": "", "operation_error": False,
                "rationale": str((final_summary or {}).get("conclusion")
                                  or (current or {}).get("rationale")
                                  or "final molecule_spec.json checkpoint"),
                "unresolved": list((final_summary or {}).get("conflicts") or []),
                "summary": final_summary,
            }
        elif self.editor.store.exists:
            chosen = {"graph": final_graph, "smiles": "",
                      "graph_error": final_error or "molecule_spec.json is invalid",
                      "operation_error": False, "rationale": "final molecule_spec.json is invalid",
                      "unresolved": [], "summary": final_summary}
        verdict = {}
        if chosen and chosen.get("smiles"):
            expected_formula = self.editor.expected_formula or _reported_formula(self.editor.reports)
            hard = _minimal_graph_gate(chosen["smiles"], expected_formula)
            try:
                from .constraints import check_report_groups_consistency
                report_gate = check_report_groups_consistency(
                    self.editor.reports, chosen["smiles"])
                hard["violations"].extend(report_gate.get("violations") or [])
                hard["violations"].extend(_unrefuted_binding_claims(
                    report_gate, chosen.get("summary") or {}))
                hard["warnings"].extend(report_gate.get("warnings") or [])
            except Exception as exc:
                hard["warnings"].append(f"independent report audit unavailable: {exc}")
            verdict = {"status": "completed" if not hard.get("violations") else "rejected",
                       "violations": list(hard.get("violations") or []),
                       "warnings": list(hard.get("warnings") or [])}
            if hard.get("violations"):
                status = "hard_gate_failed"
            elif status == "summary_requested":
                status = "accepted"
        else:
            if self.editor.store.exists and final_error:
                reason = "final molecule_spec.json is invalid: " + final_error
            elif not self.editor.store.exists:
                reason = ("molecule_spec.json was not created before the execution "
                          "budget or stall limit; shell_calls="
                          f"{self.editor.diagnostics.get('shell_calls', 0)}, "
                          "reasoning-only/empty turns="
                          f"{self.editor.diagnostics.get('empty_action_turns', 0)}")
            elif (self.editor.diagnostics.get("empty_action_turns", 0)
                    and not self.editor.diagnostics.get("file_operations", 0)):
                reason = ("model returned reasoning-only turns and never emitted "
                          "write_file/edit_file; molecule_spec.json was never created")
            else:
                reason = "no serializable graph"
            verdict = {"status": "rejected", "violations": [reason]}
            status = "hard_gate_failed"
        try:
            summary = (chosen or {}).get("summary") or {}
            summary_confidence = max(0.0, min(1.0, float(
                summary.get("confidence", 0.6))))
        except (TypeError, ValueError):
            summary_confidence = 0.6
        summary_groups = summary.get("functional_groups", []) if isinstance(summary, dict) else []
        summary_fragments = summary.get("fragments", []) if isinstance(summary, dict) else []
        result = {
            "conclusion": (chosen["rationale"] if chosen else "No molecule spec was produced."),
            "predicted_smiles": chosen["smiles"] if chosen else "",
            "functional_groups": [str(item) for item in summary_groups
                                  if isinstance(item, (str, int, float))][:30],
            "fragments": [str(item) for item in summary_fragments
                          if isinstance(item, (str, int, float))][:30],
            "conflicts": (list(chosen.get("unresolved", [])) if chosen else [])
                         + list(verdict.get("violations") or [])
                         + ([] if status == "accepted" else [f"Graph refinement ended with status={status}; unresolved structure."]),
            "confidence": summary_confidence if status == "accepted" else 0.0,
        }
        output = {"result": result, "status": status, "history": history,
                  "selected_iteration": iteration if chosen and chosen.get("smiles") else None,
                  "graph": chosen["graph"] if chosen else None,
                  "diagnostics": {"iterations": iteration, "candidate_tests": 0,
                                  **self.editor.diagnostics},
                  "candidate_test_diagnostics": {"model_calls": 0, "reason": "model-owned shell/tests"},
                  "verification": verdict}
        if self.recorder:
            self.recorder.log("pipeline", "candidate_generation_diagnostics",
                              diagnostics=output["diagnostics"])
            self.recorder.log("main_agent", "candidate_test_diagnostics",
                              diagnostics=output["candidate_test_diagnostics"])
            self.recorder.log("main_agent", "main_end", status=status,
                              selected_iteration=output["selected_iteration"], result=result)
        return output
