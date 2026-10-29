---
id: ms.domain
kind: ms
title: MS/MS skill
---

# MS/MS skill

## 1. Processing (run the script, then stop measuring)

`MS.csv` (`mz,intensity,formula`; one pure simulated compound).

1. Run once: `python3 skill/scripts/ms_summary.py MS.csv`. It prints the
   precursor ([M+H]+ = highest ion >= 0.5% of base), neutral mass, the file
   formula of that row in Hill order with RDBE, all neutral formulas within
   8 ppm (nitrogen rule applied), and the top 15 fragments with the formula
   recomputed from m/z and the loss composition (first entry = [M+H]+ minus
   the fragment ion; then other sub-formulas of the parent). Full source is
   at the end of this card.
2. Validated on the development set: the parent formula the script
   prints equals the true formula (from the strongest high-m/z row, or from
   a weak ion exactly C4H8 above it: a tert-butyl ester/Boc whose [M+H]+
   lost isobutene in the source; the script prints this case). Report the
   parent formula it prints, never the lower one.
3. Granularity: precursor, formula, RDBE, elements, the fragment table and
   loss matches the script printed.
4. These files have NO isotope envelope (no M+1/M+2 rows): report
   `ms_isotope_pattern: "not present in file"` and do not search for it.
5. Loss compositions are already enumerated by the script: do not write
   your own enumeration. Next step after the script: write the report. One
   re-run with `--elements` / `--neutral-mass` only when the precursor row
   has no formula.

Skill folder: `skill/reference.md` holds the loss tables and failure-derived rules; read one section only when a loss is ambiguous.

## 2. Formula, RDBE, elements

- RDBE = C - (H + X)/2 + N/2 + 1 (X = halogens). Report it.
- Nitrogen rule: odd nominal neutral mass = odd N.
- Every element in any fragment formula (F, Cl, Br, I, S, P) is in the
  molecule (these files have no isotope rows).
- Fragment formulas in the file are ion compositions; some rows are
  inconsistent with their m/z by +-1-3 H. Trust m/z: recompute when a row
  disagrees by more than 0.01 Da.
- A fragment whose RDBE exceeds the molecule's RDBE (e.g. C7H7+ in an RDBE-3
  molecule) is mis-annotated or noise; never use it as evidence.

## 3. Neutral losses (composition clues, never connectivity)

Compute loss = precursor m/z - fragment m/z and match within 0.01 Da.
Confusable pairs: 27.995 CO vs 28.031 C2H4; 42.011 CH2CO vs 42.047 C3H6;
43.990 CO2 vs 44.026 C2H4O; 31.018 OCH3 vs 31.042 CH5N.

| loss | composition | supports (necessary, not sufficient) |
|---|---|---|
| 15.023 | CH3 | a methyl (OMe, NMe, SMe, Ar-CH3, tBu) |
| 17.027 | NH3 | primary amine / amide NH2 |
| 18.011 | H2O | alcohol, acid; also carbonyl rearrangement |
| 27.995 | CO | ketone, lactam, aryl ether, heteroarene |
| 42.011 | CH2CO | acetyl / acetamide |
| 43.990 | CO2 | acid, carbamate, lactone, 1,3-dicarbonyl |
| 56.063 | C4H8 | tert-butyl ester or Boc (isobutene) when strong |
| 63.962 / 79.957 | SO2 / SO3 | sulfone, sulfonamide / sulfonate |
| 100.052 | C5H8O2 | Boc (C4H8 + CO2) |
| 84.058 | C5H8O | THP / dihydropyran loss (with 13C ~98 + O-CH2 ~67) |

Rules: H2O, OH, CO2 alone never prove OH/COOH: an H2O loss from an
N-rich [M+H]+ (pyridone, amide, lactam) is common. Do not list "hydroxyl"
in functional_groups from an H2O loss; put it in uncertainties. C4H8 as base peak or top-3
loss with O2 available = "tert-butyl ester/Boc candidate". A loss
composition can come from two groups on different atoms; do not name a
chain length from one loss.

## 4. Diagnostic ions (need +-0.01 Da and a sub-formula of the precursor)

77.039 C6H5+ phenyl (unreliable here), 91.054 C7H7+ benzyl or methyl-aryl,
105.034 C7H5O+ benzoyl. Cyclic-amine iminium CnH2nN+ (56.050, 70.065,
84.081, 98.096) shows an N-containing ring/chain composition only; 84 is
equally piperidine or 2-methylpyrrolidine. A heteroaromatic core name stays
tentative unless an intact core ion and a substituent-loss series agree.

## 5. Report

`facts.molecular_formula` (Hill order, bare token), `facts.neutral_mass`,
`facts.adduct`, `facts.rdbe`, `facts.element_union`, top fragments with
formulas and losses, and `facts.fragment_group_map` (which heteroatoms
co-occur in one fragment). Constraints: `present` only for the formula,
elements and RDBE; every loss-based group is `advisory`.
Never propose a full structure from MS alone.

## 6. Short reminders

The precursor m/z of [M+H]+ minus 1.00728 IS the molecular weight (neutral
monoisotopic mass). The element union of all annotated fragments,
INCLUDING halogens and S, is the element inventory. Fill `facts.molecular_formula` and
never leave it blank when the precursor row carries a formula. Apply the
Nitrogen rule to every candidate.
