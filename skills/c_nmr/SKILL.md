---
id: c_nmr.domain
kind: cnmr
title: 13C NMR skill
---

# 13C NMR skill

## 1. Processing (run the script, then stop measuring)

`CNMR.csv` (`ppm,intensity`, -20 to 230 ppm, grid 0.025 ppm, stick-like
lines; no solvent, no CDCl3, no TMS).

1. Run once: `python3 skill/scripts/cnmr_lines.py CNMR.csv --fluorine N`
   (N = number of F in the formula, 0 if none). Its table (ppm, relative
   height, region, C-F multiplet membership) and the merged carbon count are
   the measurement. Full source is at the end of this card.
2. Validated on the development set: without F the line count equals the number of
   carbon symmetry classes in 160/193 cases (else 1-3 short: overlap). With
   F the merged count equals the classes in 15/47 and is within +-1 in 36/47:
   treat C-F merging as a hypothesis and list the multiplets it used.
3. Granularity: line ppm (3 decimals), rel height, region, C-F multiplets,
   raw and merged counts. Nothing finer.
4. Allowed check (usually none): one re-run with `--mhz` or a different
   `--fluorine` when the multiplets do not fit the formula.
5. Forbidden: Lorentzian area fits, integrating lines to count carbons,
   re-picking with other thresholds. Heights are not quantitative.

Skill folder: `skill/reference.md` holds detailed shift tables and failure-derived rules; read one section only when a signal is ambiguous.

## 2. Counting and symmetry

- `line_count` <= distinct carbon environments <= formula C. Report
  "N lines for M formula carbons". A deficit is overlap first; claim
  symmetry only with a structural reason (para-disubstituted ring: 4 lines
  for 6 C; equivalent methyls; matching 1H doubling).
- Tall lines (`rel_height` >= ~2) can be several equivalent carbons
  (C(CH3)3, gem-dimethyl, symmetric ring CH). Heights are not quantitative.
- With F in the formula, C-F carbons appear as close doublets (J_CF): merge
  pairs < 1 ppm apart before counting; CF3 is a quartet near 115-130.
- `facts.aromatic_c_count` = lines at 100-165 ppm; it must be >= aromatic H.

## 3. Shift map (ranges overlap; report every plausible class)

| ppm | classes |
|---|---|
| < 15 | cyclopropyl CH/CH2 (4.8-15), CH3-C#C (~4), terminal CH3 of a chain (10-15) |
| 15-40 | CH3, CH2, CH; tBu CH3 27-29; C-quaternary of C-tBu 34-36 |
| 40-60 | N-CH/N-CH2/N-CH3 (N-Me 30-47), CH next to C=O, OMe (51-56) |
| 55-90 | C-O and C-N overlap; alkyne sp carbons (a pair, 65-95); O-C(CH3)3 78-83 |
| 90-105 | electron-rich aromatic/heteroaromatic CH (pyrimidine/pyridone C5, thiophene, furan, enamine): 30/33 dev cases; acetonide C(CH3)2 99-106 |
| 85-90 | acetal/anomeric O-CH-O or N-CH-O (THP), together with an O-CH2 60-72 |
| 100-125 | electron-rich aromatic/heteroaromatic CH, alkene =CH2, nitrile C#N (110-125, one carbon) |
| 115-150 | aromatic and alkene C |
| 148-168 | C=O (amide, urea, carbamate) OR heteroaryl C-N/C-O ipso: always both |
| 160-185 | acid, ester, amide, lactone C=O; N/S five-membered ring C=N/C-S (150-178) |
| > 195 | ketone/aldehyde only (never acid/ester/amide) |

## 4. Decision rules

- **Oxygen budget.** After placing C=O, the remaining O atoms cap how many
  55-90 lines can be C-O; the rest are C-N. OMe needs 13C 51-56 and a 1H 3H
  singlet 3.5-4.2.
- **Carbonyl count.** >195 is always C=O. 148-168 lines stay "C=O or
  heteroaryl ipso" until 1H (NH, O-CH2) or MS supports a carbonyl. With
  N >= 2 or S, place 150-178 ring carbons first. Never write "no carbonyl"
  while any 148-168 line is unexplained.
- **tert-Butyl ester / Boc.** Tall 27-29 + single 78-83 quaternary + C=O
  (165-173 ester, 152-156 Boc) = O-C(CH3)3. A lone 78-83 line next to a tall
  27-29 line is not an alkyne.
- **Alkyne.** Needs a pair of quaternary lines at 65-95 (no HSQC H), or a
  76-85 pair plus a 1H singlet 3.0-3.3 (terminal C#C-H). A single 95-105
  line with a tall 24-28 methyl line is an acetonide, not an alkyne.
- **Nitrile.** A weak 110-125 quaternary line in an N-rich, high-RDBE
  molecule must keep C#N as a candidate.
- **Cyclopropane.** Lines at 4.8-15 are cyclopropyl unless the formula has Si.
- **Sulfur** has no diagnostic 13C region; take S/SO2 from MS and IR.
- **N-allyl vs O-allyl.** With an allyl block in 1H, a 40-50 CH2 is N-allyl,
  65-75 is O-allyl.

## 5. Report

`facts.cnmr_signal_count`, `facts.carbon_shifts`, `facts.carbonyl_candidate_ppm`,
`facts.aromatic_c_count`, `facts.symmetry` ("N lines for M carbons" plus the
likely equivalent groups). Constraints: `present` only for what 13C proves on
its own (e.g. "ketone C=O >195", "carbon count >= N"); class choices inside
overlapping windows are `advisory`. The 13C axis covers the full range, so a
carbon absence here (e.g. "no line above 162 ppm") is a valid observation.

## 6. Short reminders

The 148-220 ppm region is the C=O / heteroaryl window: 148-168 is AMBIGUOUS
(C=O or heteroaryl ipso), >195 is ketone/aldehyde only.
