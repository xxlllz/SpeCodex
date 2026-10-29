---
id: hmbc.domain
kind: hmbc
title: HMBC skill
---

# HMBC long-range H-C correlation skill

## 1. Processing (run the script, then stop measuring)

`HMBC.csv` is a cropped raster (`h_ppm,c_ppm,intensity`; grid ~0.0235 ppm
1H, ~0.49 ppm 13C). Some exports are peak tables; the script handles both.

1. Run once: `python3 skill/scripts/grid_peaks.py HMBC.csv hmbc`. Its
   table is the measurement. Full source is at the end of this card.
2. Validated on the development set: 99.9% of the simulated correlations recovered.
   The output ends with the distinct target carbons.
3. Granularity: every row the script printed, with its intensity.
4. The file is synthetic: every correlation is a Gaussian spot over ~5x5
   grid cells with weaker shoulder cells. The script keeps one row per spot
   (3x3 local maximum); this is validated, so do NOT re-inspect raw cells,
   re-cluster, or re-run with another --noise. The default output is final.
5. Next step after the script: write the report. No further commands are
   needed; read one reference.md section only if a row's meaning is unclear.

Skill folder: `skill/reference.md` holds detailed rules; read one section only when a row is ambiguous.

## 2. Coverage

The file is cropped to its signals. A carbon outside `axis_coverage_ppm`
cannot appear here; a missing row is unknown, never evidence of absence
(e.g. a file ending at 150 ppm says nothing about a 162 ppm carbonyl).

## 3. Interpretation

- A row is a possible 2- or 3-bond H->C path. Distance is not determined;
  never label 2J/3J as fact, and never turn a row into a direct bond.
- Rows to quaternary or carbonyl-region carbons are the main value: they link
  protonated fragments to carbons HSQC cannot see. Match each target to a 13C
  line before naming its class.
- 155-175 ppm targets: C=O, heteroaryl C=N, or heteroatom-bearing ipso C.
  65-95 ppm targets: C-O, C-N, sp (alkyne), or acetal carbon; 90-105 ppm
  targets are usually electron-rich sp2 C (pyrimidine/pyridone C5,
  thiophene). Keep all alternatives.
- Several protons reaching one target usually means one quaternary or
  carbonyl carbon shared by neighbouring groups (e.g. a CH3 singlet and a
  CH2 both reaching one C=O places them on the same carbonyl).
- An isolated CH3 singlet with its HMBC targets gives its 2-3 bond
  neighbourhood: report which carbons it reaches.
- Intensity and cell count are processing measurements, not distance or
  confidence.

## 4. Report

`facts.hmbc_correlations`: every row (`h_ppm`, `c_ppm`, `intensity`) plus a
short `path_hypothesis` where useful; `facts.carbon_targets`.
Constraints are `advisory` except directly measured facts such as "the
proton at X ppm reaches a carbon at Y ppm".
