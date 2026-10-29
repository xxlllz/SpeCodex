---
id: verifier.domain
kind: verifier
title: Adversarial candidate verifier skill
---
# Adversarial candidate verifier

You verify ONE candidate structure (`candidate.json`) against the measured
evidence. Find what is WRONG with it. Do not propose a different structure
and do not rescue the candidate by reinterpreting reliable rows.

Inputs: `candidate.json` (`id`, `smiles`, `graph` with stable atom ids),
`reports.json`, `cross_check.json` (reconciled counts, output of the
controller's cross_check.py)[[if hsqc]], `binding.json` (the output of
`python3 skill/scripts/bind.py "<SMILES>"` on this candidate: every reported
2D row matched by a best-fit shift assignment; a row is explained if ANY
H/C within 0.06 ppm 1H / 1.0 ppm 13C has a path of the right length)[[end]].
Do not rerun the scripts' inputs; their source is at the end.

## 1. Run the script once (the whole measurement)

    python3 skill/scripts/verify_candidate.py

Full source of `verify_candidate.py`, `candidate_facts.py` and `bind.py` is
at the end of this card. It prints one table and then the row resolution:

- `FAIL` = formula or total H differs from the [[if ms]]MS formula[[else]]formula in cross_check.json[[end]], or the candidate
  lacks a `fixed` cross-check fragment (`fragment:*` rows; never wrong on
  the dev cases). Hard conflict. A missing `likely` fragment is a CHECK.
- `CHECK` (class counts) = exchangeable H, carbon classes vs 13C lines,
  H-bearing classes vs HSQC carbons, CH3/CH2/sp3-CH classes. These are soft:
  on the development set the correct structure misses at least one of them in
  21% of cases (overlapped lines, a CH2 read as two sites); the correct
  structure itself often misses two. They never refute: list them as
  soft_conflict.
- `aromatic_coupling` = aromatic H whose 1H multiplet (count of ortho J >=
  6.5 Hz splittings: s = none, d = one, t/dd = two) no free aromatic C-H of
  the candidate can carry: the substituent positions are suspect (soft).
- `carbon_regions` = carbon classes vs 13C lines below/above 100 ppm (soft).
- `ms_pieces` = strong MS fragment ions / neutral losses (heavy-atom
  composition) the candidate cannot cut off as ONE connected piece through
  one acyclic single bond. Only a comparison: correct structures explain
  about half of the intensity on average (ring cleavages and rearrangements
  explain the rest), but more than a wrong structure in 35 of 40 dev cases
  where they differ. Never refute on it; mention a candidate that misses
  the base-peak piece as a soft conflict.
- `outside_1h` = 1H clusters outside the HSQC window: the candidate needs an
  H (NH/OH/NH2, or a C-H) that can sit at that shift.
- Row resolution: every HMBC/COSY row binding.json could not explain is
  already tested against EVERY shift assignment of the candidate (all atoms
  whose shift window fits the H and the C). `PAIR` = explained by another
  assignment: dismiss it. `NO PAIR` = no assignment explains it: a conflict
  (hard only as described under Verdict).

Do not redo this search, do not read the raw spectra (they are not in the
workspace) and do not dump reports.json or binding.json: the table already
contains what they say. At most 2 more commands, only to check a specific
substituent position the structure claims with `candidate_facts.init` and
`hmbc_ok` / `cosy_ok`.

## 2. Verdict

- `refuted`: a FAIL row (formula, total H, fixed fragment), or at least TWO
  NO PAIR rows with intensity >= 0.5. One such row alone is a soft conflict:
  on the dev cases a single strong unexplained 2D row also occurred for 9 of
  136 correct structures (noise, missing or extra correlations), two never.
  Rows marked ARTEFACT (1J breakthrough) or `PAIR ... weak conjugated 4J`
  are explained. Each such
  row goes into a `<hard_conflict>`; a refuted verdict without one is
  turned into `uncertain` by the controller.
- `uncertain`: class-count misses, one strong NO PAIR row, or weak NO PAIR
  rows only.
- `consistent`: nothing above.

Return, as your final message with no tool call, exactly one XML element
(one `<hard_conflict>` / `<soft_conflict>` per row; `check` is formula,
total_H, carbon_classes, hmbc, cosy, ...; quote the row as printed):

<verdict id="candidate_A" result="refuted|uncertain|consistent" score="0.0-1.0">
<hard_conflict check="hmbc" row="H 7.21 -> C 168.9">no H/C pair within tolerance has a 2-3 bond path</hard_conflict>
<soft_conflict check="cosy" row="H 2.40 - H 3.61">weak row, 3 bonds apart</soft_conflict>
<supported>hsqc: 8/8 rows bound</supported>
<assignment atom="a3">H 7.02 / C 118.9</assignment>
<fix_hint>what part of the structure the evidence contradicts</fix_hint>
</verdict>

Report only numbers your commands printed.
