# SpeCodex

## Install

```bash
git clone <this repository> && cd SpeCodex
pip install -e .          # Python >= 3.10, Linux
```

Run the commands from the repository root (the skills are read from
`skills/`), or pass `--skills <repository>/skills`.

The sandbox uses unprivileged user namespaces (`unshare`). On a host without
them, add `--no-sandbox` (no isolation; for debugging only).

All agents use one OpenAI-compatible chat-completions endpoint:

```bash
export SPECODEX_LLM_BASE_URL=https://<endpoint>/v1
export SPECODEX_LLM_API_KEY=<key>
export SPECODEX_LLM_MODEL=DeepSeek-V4.1-Flash     # or GLM-5.3-Flash
```

`--model`, `--base-url` and `--api-key` override these on the command line.

## Usage

One command, `specodex`, with four subcommands (`specodex <cmd> --help` lists all options):

```bash
# one molecule: raw files in, SMILES out
specodex run h_nmr.csv c_nmr.csv hsqc.csv msms.csv x_hmbc.csv x_cosy.csv [--trace trace.jsonl]

# SpeCodex on a case manifest, scored against the reference structures
specodex eval --cases cases.jsonl --out runs/specodex_6spec --workers 10

# direct-prompting baseline (SpectraLLM preprocessing and prompt)
specodex direct --cases cases.jsonl --out runs/direct_6spec --model <model>

# Tanimoto / cosine / MACCS / Fraggle, turns and tokens per agent role
specodex report runs/specodex_6spec runs/direct_6spec [--ids ids.txt]
```

Settings shared by `run`, `eval` and `direct`:

| Option | Paper |
|---|---|
| `--spectra 2` / `3` / `4` / `6` | ¹H+¹³C / +HSQC / +MS/MS / +HMBC+COSY (Table 2) |
| `--spectra ms`, `cnmr`, `hnmr`, `hsqc` | single spectra (Table 3) |
| `--ablation no_skills` / `no_unit_tests` / `no_verifiers` | ablations (Section 4.4) |
| `--skills DIR` | another skill set (default `skills/`) |

The remaining settings follow Section 4.1: thinking at low effort, 24k tokens
per main-agent and verifier turn, 16k per analyzer turn, 120 s per sandbox
command, and no limit on turns, tool calls or tokens per molecule.

### Input

A case manifest is a JSONL file, one molecule per line; `smiles` is used only
for scoring and relative paths are resolved against the manifest's directory:

```json
{"id": "mol_1", "smiles": "CCO", "files": ["h_nmr_curve/mol_1.csv", "c_nmr_curve/mol_1.csv", "msms/mol_1.csv", "hsqc_curve/mol_1.csv"]}
```

| Spectrum | File | Columns |
|---|---|---|
| ¹H NMR, ¹³C NMR | `h_nmr_curve/<id>.csv`, `c_nmr_curve/<id>.csv` | `ppm,intensity` (continuous curve) |
| HSQC | `hsqc_curve/<id>.csv` | `h_ppm,c_ppm,intensity` (non-zero cells of the 2D matrix) |
| HMBC | `hmbc_curve_noisy/<id>_hmbc.csv` | `h_ppm,c_ppm,intensity` |
| COSY | `cosy_curve_noisy/<id>_cosy.csv` | `h1_ppm,h2_ppm,intensity` |
| MS/MS | `msms/<id>.csv` | `mz,intensity[,formula]` |

HMBC and COSY files in `hmbc_curve_noisy/` and `cosy_curve_noisy/` next to
`hsqc_curve/` are added automatically.
For `specodex run`, the kind of each file is recognised from its name and
header.

### Output

`eval` and `direct` write `eval_results.jsonl` (one row per molecule: the
prediction, the four similarities, connectivity match, formula, cost) and
`traces/` (every turn, command and report of every agent) into `--out`. A
rerun with the same `--out` skips finished molecules and repeats failed ones.

### Python

```python
from specodex import Settings, elucidate, evaluate

result = elucidate(files, Settings(model="DeepSeek-V4.1-Flash", spectra="6"))
print(result.predicted_smiles)

metrics = evaluate("cases.jsonl", "runs/specodex_6spec",
                   Settings(spectra="4", use_unit_tests=False), workers=10)
```

## Code

```
src/specodex/
  cli.py, api.py, settings.py   command line, Python entry points, run settings
  pipeline.py      SpeCodex: runs one molecule, executes the Task calls
  main_agent.py    main agent A_main: evidence matrix, candidate pool, unit tests, selection
  analyzer.py      analyzer sub-agent A_ana, one per raw spectrum
  verifier.py      verifier sub-agents A_ver and the deterministic cross-check
  workspace.py     per-agent workspace and sandbox (Bash / Read / Write / Edit)
  prompts.py       analyzer prompt and tool schemas
  molecule_graph.py, molecule_spec_store.py   editable molecular graph -> RDKit SMILES
  constraints.py, probes.py                   deterministic constraints from the raw files
  evaluation.py, metrics.py, stats.py         evaluation, similarity metrics, cost statistics
  direct_prompting.py                         direct-prompting baseline
skills/            main, verifier, cross_check, h_nmr, c_nmr, hsqc, hmbc, cosy, ms
```
