---
id: h_nmr.domain
kind: hnmr
title: 1H NMR skill
---

# 1H NMR skill

## 1. Processing (run the script, then stop measuring)

`HNMR.csv` (`ppm,intensity`, -2 to 10 ppm, step ~0.0012 ppm, 500 MHz; one
pure simulated compound, no solvent/water/TMS/impurity peaks).

1. Run once: `python3 skill/scripts/hnmr_analyze.py HNMR.csv`. Its table
   (centre, range, nH, multiplicity, J, err) is the measurement. Full source
   is at the end of this card. You do not see the formula; the cross-spectrum
   check re-runs it with `--total-h` set to the formula H.
2. Validated on the development set: total H exact in 63% (+1 in another 21%),
   per-signal nH 80%, multiplicity equal 67%; a committed (non-"m")
   multiplicity is wrong 13% of the time; "m" means unresolved, not wrong.
3. Granularity of the report: per cluster centre ppm, nH, multiplicity,
   J values the script printed, plus the blocks of section 3. Nothing finer.
4. Allowed checks (at most 2, each one command; usually none):
   `--cluster <ppm>` prints the lines and spacings of one cluster. Use it
   only for (a) a cluster whose multiplicity decides a coupling block
   (ethyl, isopropyl, CH2-CH2, trans/cis CH=CH), or (b) a nH that does not
   fit the formula. Report "m" clusters as "m" with their range.
5. Forbidden: lineshape fitting, deconvolution/NNLS, second-order (AB/roof)
   analysis, simulating multiplets by hand, re-integrating with other
   parameters to chase one proton. Unresolved overlap goes to
   `uncertainties`; HSQC/COSY and the main agent resolve it.

Skill folder: `skill/reference.md` holds detailed shift tables and failure-derived rules; read one section only when a signal is ambiguous.

## 2. Shift and J reference (ranges overlap; keep all plausible readings)

| ppm | environment |
|---|---|
| 0.0-0.8 | cyclopropyl CH/CH2 (no ordinary alkyl H below ~0.85) |
| 0.8-1.5 | R-CH3, R-CH2-R |
| 1.3-2.2 | CH branch, allylic, cyclobutyl CH2 (1.7-2.2) |
| 1.8-2.6 | C(=O)-CH, Ar-CH3, S-CH3, C#C-CH3 |
| 2.2-3.2 | N-CH, N-CH3, S-CH |
| 3.2-3.6 | sharp 1H s: terminal C#C-H or Ar-SH |
| 3.0-4.5 | O-CH, N-CH, NH2 (exchangeable) |
| 4.3-5.5 | =CH2, benzylic O-CH2 |
| 5.3-6.8 | electron-rich heteroaryl CH (pyrimidine/pyridone C5-H, thiophene), alkene CH, enol; THP anomeric N-CH-O 5.6-6.0 |
| 6.0-8.5 | aromatic CH |
| 8.3-9.2 | N-adjacent heteroaryl CH |
| 8-11 | amide/urea/sulfonamide NH, aldehyde CHO (only with 13C 180-205) |
| 5-9 | NH/NH2/OH can sit INSIDE the aromatic envelope or as a t/br s: never call a 1H cluster "aromatic CH" from shift alone; the cross check compares cluster nH with the HSQC CH count |

A doublet with J 9-10 Hz at 6.3-6.9 ppm is as often a 2-pyridone /
pyridine H3 (J34 9-10 Hz) as a cis alkene; report both readings.
| 9.5-16 | COOH, chelated OH/enol, heteroaryl NH |

J: 0.5-3 Hz long-range/meta; 6-8 Hz vicinal alkyl; 6-10 Hz ortho aromatic;
6-12 Hz cis alkene; 12-18 Hz trans alkene (wide doublets at 6.0-7.0 ppm with
J 15-18 Hz are trans CH=CH, not aromatic H).

## 3. Coupling blocks (report each as one unit)

- CH3 t + CH2 q with matching J = one ethyl. 6H d + 1H septet = isopropyl.
  Two coupled CH2 t = -CH2-CH2- (two-carbon linker).
- An isolated singlet CH3/CH2 sits between non-protonated atoms.
- 6H singlet 1.0-2.0 = gem-dimethyl C(CH3)2 (needs a quaternary C 25-40, or
  ~99-106 for an acetonide/Meldrum's acid, or ~75 for N/O-C(CH3)2).
  6H singlet 2.2-2.6 with a 13C ketone >195 = two COCH3. 6H s 2.2-3.1 = N(CH3)2.
- 9H singlet 1.0-1.7 = tert-butyl. Boc / tert-butyl ester: 13C ~28 (3C) +
  quaternary 78-83 + C=O (Boc 152-156, ester 165-173).
- Broad 10-12H envelope 1.0-1.9 + one methine = cyclohexyl ring.
- Morpholine: 4H t 3.5-3.9 (O-CH2, 13C 64-69) + 4H t 2.4-2.8 (N-CH2, 13C 45-55).
- Small rings: cyclopropyl multiplets 0.0-0.8 (13C < 12); cyclobutyl 1.7-2.2.
- A methine with far more lines than its H neighbours allow, or a CH3
  "triplet" with only one CH neighbour, signals 19F coupling (CH-CF3, CHF2);
  confirm with 13C C-F splitting before building an ethyl.

## 4. Methyl singlet decisions

- 3H s 2.4-2.6: COCH3 only with 13C >195; otherwise S-CH3 (needs S), Ar-CH3
  (~2.3), pyridine-CH3 (2.4-2.5), or N-CH3 (13C 25-45). Decide by 13C,
  formula, and HMBC, not by shift.
- 3H s 3.5-4.2 + 13C 51-56 = OMe (51-53 methyl ester, 54-56 aryl-OMe).
  Without that 13C, spend the O elsewhere.
- 3H d 2.7-3.0, J 4-5 Hz = CONH-CH3 (requires N-H and C=O on that N) or an
  enamine C=C-NHCH3 (C=C partner in 13C, no C=O on N).

## 5. Heteroatom-adjacent H and exchangeable H

- A 1H shift never proves the attached heteroatom. Label every 3.0-5.0 ppm
  cluster with all readings it supports, e.g. "O-CH2 / N-CH2 / NH2".
  O-CH needs a 13C 60-80 partner; N-CH has 40-60; NH/NH2/OH has no HSQC
  carbon at all. Name the needed check for the main agent.
- 2H at 4.0-4.3 t without a 13C 60-80 partner is N-CH2, not O-CH2.
  2H singlet 5.3-5.8 with 13C 40-50 = Ar-CH2-N bridge, not NH2.
- Ester O-CH2: q 4.1-4.4 with CH3 t. Benzyloxy O-CH2-Ar: 2H s 4.9-5.3, 13C 64-70.
- Terminal =CH2: two non-equivalent H with small geminal J (0-3 Hz); a 2H
  cluster with an internal ~10-11 Hz spacing is first an internal CH=CH.
- Singlet 8-11 + 13C C=O 160-185 + N in formula = amide/carbamate NH candidate.
  Singlet above 7 ppm with no sp2 carbon in 13C is NH/OH/COOH, not CH.
- Aliphatic NH/OH may be broad or missing; absence does not exclude them.
  If total H is short of the formula, report unresolved exchangeable H.

## 6. Aromatic budget

- `aromatic_h_count` = sum of nH in 6.0-9.5 ppm, excluding NH candidates.
- Para-disubstituted: two 2H AA'BB' doublets, J 8-9. 5H complex =
  monosubstituted phenyl only if 13C supports it; naphthalene, quinoline,
  and fused heteroaromatics also give 5-7 H. Integration fixes the count:
  a 15H envelope is up to three phenyls (trityl needs a 13C sp3 C at 85-95).
- 2,6-disubstituted pyridine: ~6.5 d + ~7.6 dd; when aromatic H exceeds one
  benzene, consider pyridine/pyrimidine before adding another benzene.
- A substitution pattern fixes the ring, not which substituents are on it.

## 7. Final checks

Compare `total_H` with the formula H (a ~2x shortfall with clean small
integers suggests 2-fold symmetry: double each signal). Each cluster may
support only one group. Report `facts.hnmr_total_integration`,
`facts.aromatic_h_count`, `facts.coupling_blocks`, `facts.alkene_blocks`,
`facts.exchangeable_h_candidates`. Constraints: `present` only for features
this spectrum proves alone (a 9H singlet, an ethyl block, aromatic H count);
heteroatom attachment and exchangeable assignments are `advisory`.

## 8. Short reminders

A tall sharp singlet is real signal, never water. Any
methyl singlet remains ambiguous between C-, N-, O-, and S-attachment until 13C, HMBC, and the
formula decide. Unexplained H versus the formula = exchangeable candidates.
