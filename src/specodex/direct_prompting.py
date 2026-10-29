"""Direct-prompting baselines (Section 4.1, upper block of Table 2).

The spectra of a molecule are converted into peak lists with the released
SpectraLLM preprocessing (github.com/OPilgrim/SpectraLLM,
script/msd_preprocess.ipynb), placed in the SpectraLLM prompt, and the LLM
answers with a SMILES string.  No agent, no tools, no workspace.

- 1H / 13C: ``scipy.signal.find_peaks`` on the curve, shifts with intensities;
- HSQC: centres of the annotated cross peaks (``hsqc/<id>.csv``), intensity nH;
- MS/MS: m/z and intensity pairs, without ion formulas;
- HMBC / COSY (not covered by SpectraLLM): centres of the noisy simulated
  cross peaks before rasterization (the ``.parquet.json`` sidecars);
- peaks below a relative intensity of 0.1 are dropped from all lists.

``preprocessing="spectrallm_orig"`` follows the notebook as written (ppm axis
12-0 for 1H and 220-0 for 13C whatever the file spans, 1H curve not
normalised); ``"spectrallm"`` reads the ppm axis from each file and
normalises the 1H curve to its maximum, as the notebook already does for 13C.
An answer that cannot be parsed into a valid SMILES is scored as incorrect.
"""

from __future__ import annotations

import csv
import json
import os
import re
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from time import perf_counter
from typing import Iterable, Optional

from . import metrics
from .evaluation import load_results
from .settings import Settings, parse_spectra

PREPROCESSING = ("spectrallm_orig", "spectrallm")
SYSTEM = ("You are a chemist. Given the description of spectras extracted from a compound, "
          "you are skilled at analyzing these spectra to infer whether the compound contains "
          "certain fragments or functional groups, and then combining those information to "
          "deduce which compound these spectra correspond to, and accurately provide the "
          "SMILES of the compound.")
NAME = {"cnmr": "Carbon-13 Nuclear Magnetic Resonance", "hnmr": "Proton Nuclear Magnetic Resonance",
        "hsqc": "Heteronuclear Single Quantum Coherence", "ms": "Mass spectrum data",
        "hmbc": "Heteronuclear Multiple Bond Correlation", "cosy": "Correlation Spectroscopy"}
_ANSWER = re.compile(r"##\s*SMILES\s*:\s*[`*]*([^\s`*]+)")


def _rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def _join(vals):
    return ",".join(str(round(v, 2)) for v in vals)


def _curve_peaks(path, kind, preprocessing):
    import numpy as np
    from scipy.signal import find_peaks
    a = np.genfromtxt(path, delimiter=",", skip_header=1)
    x, y = a[:, 0], a[:, 1]
    if preprocessing == "spectrallm_orig":
        x = np.linspace(12, 0, len(y)) if kind == "hnmr" else np.linspace(220, 0, len(y))
        if kind == "cnmr":
            y = y / (y.max() or 1.0)
    else:
        y = y / (y.max() or 1.0)
    idx, _ = find_peaks(y)
    return [(float(x[i]), float(y[i])) for i in idx]


def spectrum_text(kind: str, cid: str, data: str, preprocessing: str) -> str:
    if kind in ("hnmr", "cnmr"):
        sub = "h_nmr_curve" if kind == "hnmr" else "c_nmr_curve"
        pk = [(p, i) for p, i in _curve_peaks(f"{data}/{sub}/{cid}.csv", kind, preprocessing)
              if i >= 0.1]
        key = "H-shifts" if kind == "hnmr" else "C-shifts"
        d = {key: _join(p for p, _ in pk), "Intensities": _join(i for _, i in pk)}
    elif kind == "hsqc":
        rows = _rows(f"{data}/hsqc/{cid}.csv")
        pk = [((float(r["h_min"]) + float(r["h_max"])) / 2,
               (float(r["c_min"]) + float(r["c_max"])) / 2, float(r["nH"])) for r in rows]
        pk = [p for p in pk if p[2] >= 0.1]
        d = {"H-shifts": _join(p[0] for p in pk), "C-shifts": _join(p[1] for p in pk),
             "Intensities": _join(p[2] for p in pk)}
    elif kind == "ms":
        pk = [(float(r["mz"]), float(r["intensity"])) for r in _rows(f"{data}/msms/{cid}.csv")]
        pk = [p for p in pk if p[1] >= 0.1]
        d = {"mzs": _join(p[0] for p in pk), "Intensities": _join(p[1] for p in pk)}
    elif kind == "hmbc":
        side = json.load(open(f"{data}/hmbc_curve_noisy/{cid}_hmbc.csv.parquet.json"))["hmbc_peaks"]
        pk = [p for p in side if p["intensity"] >= 0.1]
        d = {"H-shifts": _join(p["1H"] for p in pk), "C-shifts": _join(p["13C"] for p in pk),
             "Intensities": _join(p["intensity"] for p in pk)}
    elif kind == "cosy":
        side = json.load(open(f"{data}/cosy_curve_noisy/{cid}_cosy.csv.parquet.json"))["cosy_peaks"]
        pk = [p for p in side if p.get("type") != "diagonal" and p["intensity"] >= 0.1]
        d = {"H-shifts": _join(p["1H_a"] for p in pk), "H-shifts-2": _join(p["1H_b"] for p in pk),
             "Intensities": _join(p["intensity"] for p in pk)}
    else:
        raise ValueError(kind)
    return NAME[kind] + " " + json.dumps(d)


def build_prompt(cid: str, kinds, data: str, preprocessing: str) -> str:
    return ("Given multiple spectra, they are "
            + ", ".join(spectrum_text(k, cid, data, preprocessing) for k in kinds)
            + ". All of these spectra are determined by the same compound,  with the wavenumber "
            "postions in reciprocal centimeters as Wavenumbers, the energy postions in eV as Energies "
            "and corresponding intensities as Intensities. Based on the information provided by "
            "these spectra, predict which compound the spectra correspond to and give the SMILES "
            "of that compound. Please answer strictly in the format ##SMILES: ."
            "\nThe answer must be one valid SMILES of a single neutral molecule; an answer that "
            "cannot be parsed counts as wrong.")


def parse_answer(text: str) -> str:
    found = [m.rstrip(".,;") for m in _ANSWER.findall(text or "")]
    return found[-1] if found else ""


def ask(llm, prompt: str, max_tokens: int, retries: int = 1):
    """One answer; at most one format-only follow-up when the reply holds no
    parsable SMILES (no chemistry hint).  Still none -> scored as wrong."""
    from rdkit import Chem
    messages = [{"role": "system", "content": SYSTEM}, {"role": "user", "content": prompt}]
    usage = {"prompt_tokens": 0, "completion_tokens": 0}
    calls, smiles, last = 0, "", {}
    for _ in range(1 + retries):
        last = llm.complete(messages, max_tokens=max_tokens)
        calls += 1
        for k in usage:
            usage[k] += (last.get("usage") or {}).get(k) or 0
        smiles = parse_answer(last.get("text"))
        if smiles and "." not in smiles and Chem.MolFromSmiles(smiles) is not None:
            break
        smiles = ""
        messages += [{"role": "assistant", "content": last.get("text") or "(no answer)"},
                     {"role": "user", "content": "Your reply must end with one line ##SMILES: "
                      "<SMILES> holding one valid SMILES of a single neutral molecule. Give it now."}]
    return smiles, usage, calls, last


def direct_prompting(manifest: str, out_dir: str, settings: Optional[Settings] = None,
                     ids: Optional[Iterable[str]] = None, workers: int = 10,
                     preprocessing: str = "spectrallm_orig",
                     max_tokens: int = 32000) -> dict:
    """Run the baseline on the cases of ``manifest``; the spectrum files are
    read from the manifest's directory.  Returns the paper metrics."""
    if preprocessing not in PREPROCESSING:
        raise ValueError(f"preprocessing must be one of {PREPROCESSING}")
    settings = (settings or Settings()).apply()
    kinds = parse_spectra(settings.spectra)
    data = os.path.dirname(os.path.abspath(manifest))
    gold = {}
    with open(manifest, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                case = json.loads(line)
                gold[str(case["id"])] = case["smiles"]
    wanted = list(ids) if ids else list(gold)
    os.makedirs(os.path.join(out_dir, "traces"), exist_ok=True)
    out_path = os.path.join(out_dir, "eval_results.jsonl")
    # Resume: keep answered rows; a transport error is retried, not scored.
    kept = [r for r in load_results(out_dir).values() if not r.get("error")]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.writelines(json.dumps(r, ensure_ascii=False) + "\n" for r in kept)
    done = {r["id"] for r in kept}
    llm = settings.llm()
    lock = threading.Lock()

    def one(cid):
        t0 = perf_counter()
        prompt = build_prompt(cid, kinds, data, preprocessing)
        try:
            smiles, usage, calls, last = ask(llm, prompt, max_tokens)
            err = ""
        except Exception as exc:  # keep the batch going; the row records it
            smiles, usage, calls, last = "", {}, 0, {}
            err = f"{type(exc).__name__}: {exc}"[:500]
        row = {"id": cid, "gold": gold[cid], "pred": smiles, **metrics.score(gold[cid], smiles),
               "method": "direct_prompting", "preprocessing": preprocessing,
               "spectra": list(kinds), "model": llm.model,
               "seconds": round(perf_counter() - t0, 1), "usage": usage, "n_calls": calls,
               "error": err}
        with open(os.path.join(out_dir, "traces", f"{cid}.json"), "w") as fh:
            json.dump({"id": cid, "system": SYSTEM, "prompt": prompt,
                       "reasoning": last.get("reasoning", ""), "response": last.get("text", ""),
                       "usage": usage, "error": err}, fh, ensure_ascii=False, indent=1)
        with lock, open(out_path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(row, ensure_ascii=False) + "\n")
        tan = row["tanimoto"]
        print(f"{cid}: {'tanimoto %.3f' % tan if tan is not None else 'no valid SMILES'} "
              f"pred={smiles!r}{' ERROR ' + err if err else ''}", flush=True)

    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        for fut in as_completed([ex.submit(one, i) for i in wanted if i not in done]):
            fut.result()
    return metrics.paper_metrics(load_results(out_dir), wanted)
