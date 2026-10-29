---
id: hsqc.domain
kind: hsqc
title: HSQC skill
---

# HSQC direct H-C correlation skill

## 1. Processing (run the script, then stop measuring)

`HSQC.csv` is a cropped raster (`h_ppm,c_ppm,intensity`; grid ~0.0235 ppm
1H, ~0.49 ppm 13C). Some exports are peak tables; the script handles both.

1. Run once: `python3 skill/scripts/grid_peaks.py HSQC.csv hsqc`. Its
   table is the measurement. Full source is at the end of this card.
2. Validated on the development set: 99% of annotated H-C pairs recovered. The
   output groups H sites per carbon (`other_h_on_same_c` = diastereotopic CH2
   or two overlapped carbons).
3. Granularity: every row the script printed, with its intensity.
4. The file is synthetic: every correlation is a Gaussian spot over ~5x5
   grid cells with weaker shoulder cells. The script keeps one row per spot
   (3x3 local maximum); this is validated, so do NOT re-inspect raw cells,
   re-cluster, or re-run with another --noise. The default output is final.
5. Next step after the script: write the report. No further commands are
   needed; read one reference.md section only if a row's meaning is unclear.

Skill folder: `skill/reference.md` holds detailed rules; read one section only when a row is ambiguous.

## 2. Coverage

These files are cropped to the region that contains signals; the axis range
is not an instrument window. In most cases the 13C axis stops below 150 ppm.
A carbon outside `axis_coverage_ppm` (C=O, quaternary, many aromatic C) is
invisible here: never report it as absent.

## 3. Interpretation

- One row = one direct H-C attachment. It does not establish a C-C bond, the
  heteroatom neighbour, ring position, or substitution pattern.
- Two H sites on one carbon (`same_carbon_other_h`) support a diastereotopic
  CH2; it can also be two overlapped carbons. Check against the 1H integrals.
- CH/CH2/CH3 class needs the 1H integration of that H shift; intensity and
  cell count are not proton counts.
- Carbon-shift priors overlap and only rank hypotheses: <40 ppm alkyl; 40-65
  C-N, C-S, CH next to C=O or aryl; 55-90 C-O or C-N; 90-160 aromatic/alkene CH.
- A protonated carbon at 90-105 ppm (H 5.5-7.3) is an electron-rich sp2 CH (pyrimidine/pyridone C5-H, thiophene, furan, enamine, ortho/para to O or N) in 30/33 dev cases; an acetal O-CH-O / N-CH-O (THP anomeric CH) sits at 85-90 ppm with H 5.7-6.0 and an O-CH2 at 60-72 ppm. Report the sp2 CH reading first.
- Methyl rows (dev ranges): O-CH3 51-58 / H 3.3-4.0; N-CH3 (amine, amide,
  azole) and CH3SO2 27-42 / H 2.3-4.2; Ar-CH3, CH3C(=O), CH3S 13-26 /
  H 2.1-2.8; C(sp3)-CH3 H < 2.0. State the range the row falls in.
- A 1H signal (from the 1H report) inside the HSQC coverage with no HSQC row
  is an exchangeable NH/NH2/OH candidate. Say this explicitly for each one.
- Two H sites at 4.6-5.4 ppm on one carbon near 110-120 ppm plus a CH at
  5.5-6.5 ppm = terminal alkene block; keep N-, O-, and C-allyl alternatives.

## 4. Report

`facts.one_bond_hc_correlations`: every row with `h_ppm`, `c_ppm`,
`intensity`, `assignment` (`CH`, `CH2`, `CH3`, or `unresolved`).
`facts.protonated_carbon_count`. Constraints: `present` only for directly
measured attachments (e.g. "at least N protonated carbons", "aromatic CH
present"); any absence or heteroatom claim is `advisory`.

## 5. Short reminders

The intensity column is not calibrated: it gives no proton count. The row
count is a lower bound on observed protonated-carbon environments. Aromatic
rows alone never write a monosubstituted-phenyl conclusion.
