---
id: cross_check.domain
kind: cross_check
title: Deterministic cross-spectrum check
---
# Cross-spectrum check (run by the controller, no model turn)

After every spectrum report is in, the controller runs

    python3 skill/scripts/cross_check.py --json cross_check.json --formula <MS formula>

on the raw spectra. The script calls the same functions the spectrum
analyzers ran (`hnmr_analyze.py`, `cnmr_lines.py`, `grid_peaks.py`,
`ms_summary.py`, copies in this folder) and reconciles them:

- `formula`, `dbe`; `h_budget`: 1H integrals fitted to the formula H (and a
  free-unit fit for comparison);
- `carbon_classes`: every HSQC carbon as CH3 / CH2 / CH / unresolved
  (sp2 >= 95 ppm = CH; two H sites on one sp3 carbon = CH2; integral a
  multiple of 3 = CH3; a 1H cluster shared by several carbons = unresolved);
- `exchangeable_h`: 1H clusters inside the HSQC proton window with no carbon
  (NH/OH; a lower bound) and `outside_hsqc_coverage_1h`;
- `carbon_count`: raw and merged 13C lines (C-F multiplets merged),
  quaternary estimate;
- `conflicts`: numbers that differ from the analyzer reports.

Its JSON and the script source are returned to the main agent with the
dispatch result and written to `cross_check.json`.
