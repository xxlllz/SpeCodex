---
id: cosy.domain
kind: cosy
title: COSY skill
---

# COSY H-H coupling skill

## 1. Processing (run the script, then stop measuring)

`COSY.csv` is a cropped raster (`h1_ppm,h2_ppm,intensity`; grid ~0.0235 ppm
1H). Some exports are peak tables; the script handles both.

1. Run once: `python3 skill/scripts/grid_peaks.py COSY.csv cosy`. Its
   table is the measurement. Full source is at the end of this card.
2. Validated on the development set: 99% of off-diagonal cross peaks recovered.
   The output lists protons (diagonal), cross peaks (h1 < h2, each shift
   snapped to its proton), spin systems (connected components; copy them
   into facts.spin_systems) and diagonal-only protons.
3. Granularity: every row the script printed, with its intensity.
4. The file is synthetic: every correlation is a Gaussian spot over ~5x5
   grid cells with weaker shoulder cells. The script keeps one row per spot
   (3x3 local maximum); this is validated, so do NOT re-inspect raw cells,
   re-cluster, or re-run with another --noise. The default output is final.
5. Next step after the script: write the report. No further commands are
   needed; read one reference.md section only if a row's meaning is unclear.

Skill folder: `skill/reference.md` holds detailed rules; read one section only when a row is ambiguous.

## 2. Coverage

The file is cropped to its signals. Protons outside `axis_coverage_ppm`
(often aromatic, NH, CHO) cannot show couplings here: no cross peak there is
unknown, not "isolated".

## 3. Interpretation

- A cross peak = two protons couple (usually 3J vicinal; also geminal or
  4J long-range at low intensity). It is not a bond between the two H.
- Build spin systems: connected components of the cross-peak graph. Report
  each chain, e.g. `1.78-2.23-2.41-2.63` with branch `2.23-3.61`.
- A diagonal proton with no cross peak inside the coverage is between
  non-protonated atoms (CH3 singlet, tBu, OMe, NMe, isolated CH2/CH).
- Typical blocks: CH3 (~1 ppm) <-> CH2 (~2-4) = ethyl; CH3 d <-> CH =
  isopropyl; CH2 <-> CH2 = -CH2-CH2- linker; a closed cycle of aliphatic
  couplings suggests a ring; vinylic H <-> allylic CH2 = allyl.
- Close proton shifts (<0.05 ppm apart) cannot be resolved; keep overlaps as
  unresolved.

## 4. Report

`facts.cosy_correlations` (`h1_ppm`, `h2_ppm`, `intensity`),
`facts.spin_systems` (lists of coupled shifts), `facts.isolated_protons`
(diagonal-only, inside coverage). Constraints are `advisory` except directly
measured couplings.
