"""Command line: ``specodex <command>`` (or ``python -m specodex <command>``).

    specodex run      FILE [FILE ...]            one molecule -> SMILES
    specodex eval     --cases CASES --out DIR    SpeCodex on a case manifest
    specodex direct   --cases CASES --out DIR    direct-prompting baseline
    specodex report   DIR [DIR ...]              paper metrics, turns and tokens

Model options (all commands that call a model): --model, --base-url,
--api-key; they default to SPECODEX_LLM_MODEL / SPECODEX_LLM_BASE_URL /
SPECODEX_LLM_API_KEY.
"""

from __future__ import annotations

import argparse
import json
import sys

from .settings import PRESETS, SPECTRA, Settings, parse_spectra

ABLATIONS = ("none", "no_skills", "no_unit_tests", "no_verifiers")


def _model_args(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("model")
    g.add_argument("--model", help="backbone of every agent (e.g. DeepSeek-V4.1-Flash)")
    g.add_argument("--base-url", help="OpenAI-compatible endpoint, e.g. https://host/v1")
    g.add_argument("--api-key", help="API key (prefer SPECODEX_LLM_API_KEY)")


def _setting_args(p: argparse.ArgumentParser, agents: bool = True) -> None:
    g = p.add_argument_group("setting")
    g.add_argument("--spectra", default="6",
                   help=f"preset {'/'.join(k for k in PRESETS if k != 'all')} "
                        f"or a comma list of {','.join(SPECTRA)} (default: 6)")
    if not agents:
        return
    g.add_argument("--ablation", choices=ABLATIONS, default="none",
                   help="remove one component (Section 4.4)")
    g.add_argument("--skills", help="skills directory (default: skills/)")
    g.add_argument("--no-sandbox", action="store_true",
                   help="run commands without the OS sandbox (debugging only)")


def _settings(a: argparse.Namespace) -> Settings:
    parse_spectra(a.spectra)   # validate before any work starts
    ablation = getattr(a, "ablation", "none")
    return Settings(model=a.model, base_url=a.base_url, api_key=a.api_key,
                    skills=getattr(a, "skills", None), spectra=a.spectra,
                    use_skills=ablation != "no_skills",
                    use_unit_tests=ablation != "no_unit_tests",
                    use_verifiers=ablation != "no_verifiers",
                    sandbox=not getattr(a, "no_sandbox", False))


def cmd_run(a) -> int:
    from .api import elucidate
    result = elucidate(a.files, _settings(a), trace_path=a.trace)
    if a.json:
        print(json.dumps(result.to_dict(), ensure_ascii=False, indent=1, default=str))
    else:
        print(result.predicted_smiles)
    return 0 if result.predicted_smiles else 1


def _print_metrics(m: dict) -> None:
    from .metrics import PAPER_METRICS
    print(f"\n{m['n']} molecules ({m['missing']} missing): "
          + "  ".join(f"{label} {m[label]:.3f}" for label, _ in PAPER_METRICS)
          + f"  connectivity {m['connectivity']}/{m['n']}")


def cmd_eval(a) -> int:
    from .evaluation import evaluate, read_ids
    m = evaluate(a.cases, a.out, _settings(a), ids=read_ids(a.ids), workers=a.workers,
                 case_timeout=a.timeout * 60 if a.timeout else None)
    _print_metrics(m)
    return 0


def cmd_direct(a) -> int:
    from .direct_prompting import direct_prompting
    from .evaluation import read_ids
    m = direct_prompting(a.cases, a.out, _settings(a), ids=read_ids(a.ids),
                         workers=a.workers, preprocessing=a.preprocessing,
                         max_tokens=a.max_tokens)
    _print_metrics(m)
    return 0


def cmd_report(a) -> int:
    from .evaluation import read_ids
    from .stats import report
    out = {run: report(run, read_ids(a.ids)) for run in a.runs}
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(out, fh, indent=1)
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="specodex", description="SpeCodex: structure elucidation from raw spectra "
        "with evolving code agents.")
    sub = ap.add_subparsers(dest="command", required=True)

    p = sub.add_parser("run", help="predict the SMILES of one molecule from its raw spectra")
    p.add_argument("files", nargs="+", help="raw spectrum files of one molecule")
    p.add_argument("--trace", help="write every agent's events to this JSONL file")
    p.add_argument("--json", action="store_true", help="print the full result as JSON")
    _model_args(p)
    _setting_args(p)
    p.set_defaults(fn=cmd_run)

    for name, fn, helptext in (
            ("eval", cmd_eval, "run SpeCodex on a case manifest and score it"),
            ("direct", cmd_direct, "direct-prompting baseline on a case manifest")):
        p = sub.add_parser(name, help=helptext)
        p.add_argument("--cases", required=True, help="case manifest (JSONL: id, smiles, files)")
        p.add_argument("--out", required=True, help="output directory (reruns resume)")
        p.add_argument("--ids", help="subset: comma list of ids or a file with one per line")
        p.add_argument("--workers", type=int, default=10, help="molecules in parallel")
        _model_args(p)
        _setting_args(p, agents=name == "eval")
        if name == "eval":
            p.add_argument("--timeout", type=float,
                           help="minutes per molecule (default: no limit, as in the paper)")
        else:
            p.add_argument("--preprocessing", choices=("spectrallm_orig", "spectrallm"),
                           default="spectrallm_orig",
                           help="SpectraLLM notebook as released, or with the ppm axis "
                                "read from each file (default: spectrallm_orig)")
            p.add_argument("--max-tokens", type=int, default=32000)
        p.set_defaults(fn=fn)

    p = sub.add_parser("report", help="paper metrics and per-role turns/tokens of runs")
    p.add_argument("runs", nargs="+", help="output directories of eval or direct")
    p.add_argument("--ids", help="restrict to these ids (missing ones score zero)")
    p.add_argument("--json", help="also write the numbers to this file")
    p.set_defaults(fn=cmd_report)
    return ap


def main(argv=None) -> int:
    a = build_parser().parse_args(argv)
    try:
        return a.fn(a)
    except ValueError as exc:
        print(f"specodex: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
