# 13C NMR Spectroscopy Skill — detailed reference

Read the section you need when SKILL.md points here or a signal is ambiguous.
Raw-processing steps live in SKILL.md section 1 and scripts/.

## A. Data contract, probe order, and reporting

### Data purity (absolute)
This is a SIMULATED spectrum of ONE pure compound. There are NO solvent, water, TMS, reference, or impurity signals. Every line your peak picker returns belongs to the molecule: never discard a line as water, solvent, or artifact. A 9H singlet is tert-butyl, never water; there is no CDCl3 at 77 ppm. A weak 74-78 ppm line is a real carbon, such as a chroman/acetal quaternary C-O or an sp carbon. Deleting it breaks the carbon budget. If a line is inconvenient, report its shift and let the main agent place it. Never write “CDCl3”, “solvent peak”, or “77 ppm artifact”.

## B. Shift map and carbon-type assignment

13C NMR measures magnetic environments: each chemically distinct carbon gives one signal. Unlike 1H NMR, peak count directly gives unique carbon environments; molecular symmetry reduces that count. Chemical shift (delta, ppm) reports the electronic environment, peak count reports distinct environments, and intensity is only roughly proportional to equivalent carbons and less reliable than 1H. The ordinary 13C range is 0-220 ppm:

| Range (ppm) | Reportable type and checks |
|---|---|
| -15 to -5 | Shielded C: organometallic, strained rings, some cyclopropanes |
| -5 to 5 | TMS/Si-C only when the formula supports reference or organosilicon |
| 5-28 | Alkyl CH3/C-CH3; a strong ~28 cluster can be tert-butyl/Boc C(CH3)3 with quaternary C ~80 |
| 22-50 | Alkyl CH2/CH, chains, cycloalkanes |
| 48-65 | C-N/C-O/CH-Cl; check 1H count and formula before calling OMe |
| 58-92 | Alcohol/ether/sugar/ester-side C-O |
| 65-90 | C≡C(sp) overlaps C-O; a PAIR here plus 1H 2-3.3 singlet and 0-10 ppm methyl supports an alkyne |
| 88-105 | Acetal/ketal O-C-O, including anomeric carbon |
| 95-125 | Alkene =CH and electron-rich/heteroaromatic Ar-C |
| 115-145 | Ar-C/=C, aromatic C-H, vinyl |
| 138-165 | Substituted Ar-C (C-N, C-O, C-C) |
| 148-178 | Ester/amide/acid C=O, Ar-C=N, heteroaryl ipso; always mark overlap |
| 172-198 | Acid/anhydride C=O, with aldehydes/conjugation sometimes down to ~180 |
| 180-205 | Aldehyde/ketone C=O; heteroaryl/conjugated aldehyde can be ~180 |

These ranges deliberately overlap: a peak in an overlap zone matches multiple carbon types, so report all plausible possibilities. Skeleton cues (not verdicts): 0-50 ppm only suggests alkane; 120-140 requires aromatic C; six unique aromatic lines can be monosubstituted benzene/asymmetric ring; a peak at 170 ppm plus one at 60 ppm suggests ester (C=O + O-CH2); a peak at 200 ppm suggests ketone or aldehyde. Benzene/monosubstituted/1,4-disubstituted rings give 1/4 (C1, C2/C6, C3/C5, C4)/3 lines. Acid and ester both ~170 (acid needs broad 1H OH); ketone/aldehyde commonly ~200-210/~190-205 plus 1H 9-10. Phenol Ar-C-OH ~155, Ar-C-H ~128.

### Coupling, symmetry, and exclusion rules
- **19F coupling:** when the formula contains F, aromatic C-F carbons split into close doublets (for example 117.5/117.7). MERGE doublets separated by <1 ppm before counting signals or unique carbons.
- If aliphatic signals are ALL DISTINCT (for example 10 different 19-65 ppm lines), explicitly report that this excludes piperazine (mirror plane, <=2 ring-carbon types) and symmetrically substituted rings. Prefer an unsymmetric ring/chain; do not manufacture symmetry from a 13C deficit.
- Carbon-count expansion: when estimating total carbons from signal count, expand EVERY equivalence class: a para-disubstituted benzene shows 4 signals for 6 C; a monosubstituted cyclopropyl's CH2 signal (5-10 ppm) represents 2 C. Expanding only some classes undercounts the molecule.
- N-CH3 shift map: tertiary-amine N-CH3 is 40-43 ppm; N-methylpiperidine is ~45-47; N-methylpyrrolidine is ~42-44. A ~41.7 ppm N-Me belongs on a BRIDGE nitrogen rather than a ring nitrogen unless 1H N-Me and the aliphatic CH count support otherwise.
- <12 ppm is the CYCLOPROPYL zone, never an ordinary methyl. In an N-containing molecule, the tallest 28-30 ppm aliphatic line with integral 2C is ring CH2 (piperidine C3/C5), not N-CH3; the molecule may have no methyls. Never write “two methyls” from a 2C-overlapped 28-30 signal.

### C-O versus C-N: spend the oxygen budget
Once MS supplies the formula, O atoms left after carbonyls cap how many 55-80 ppm lines may be C-O. Amine N-CH/N-CH2 occupies the SAME window: piperidine C2/C6 55-63, tertiary-amine N-CH 58-66, N-CH2-CH2-N ~54-60. Therefore keep every 55-80 line “C-O or C-N” until the budget is spent. one case has ONE O, so among 58.6/63.1/67.0 only 67.0 (cyclohexanol CH-OH) is C-O; 58.6/63.1 are C-N. one case 64.1 is pyrrolidine N-CH, not C-O. Report the whole set and O-budget arithmetic, never unsupported per-signal verdicts. A methoxy call requires BOTH 1H 3H singlet 3.5-4.2 and 13C 51-56; otherwise re-spend that oxygen as ether C-O (look for O-CH/O-CH2 at 65-80). For OMe, 13C 51-53 favors ester OMe, 54-56 aryl-OMe, and 30-45 N-Me; a 148-168 line near OMe is likely heteroaryl C-OMe ipso, not a second carbonyl.

N-allyl vs N-ethyl vs O-allyl: when 1H shows an allylic coupling block (terminal =CH2 + =CH-), a 40-50 ppm CH2 is preferentially N-allyl and a 65-75 ppm CH2 O-allyl; call N-ethyl only when the 12-16 ppm CH3 has no better home AND no allyl block exists. A bare "N-CH2 43 + CH3 13" pair in a molecule WITH vinyl evidence is not N-ethyl by default — that CH3 can be an independent ring/aryl methyl.

## C. Carbonyl windows and carbonyl-count discipline

Use one complete map: **>195 ketone/aldehyde; 160-185 acid/ester/amide; 148-168 obligatorily ambiguous**. A shift supplies a window-scoped observable, not a final functional group.

- **>195 ppm — ketone/aldehyde only.** Carbonyl above ~195 ppm is NEVER acid/ester/amide; those live at 160-185. A >195 C=O plus a 1H 3H singlet at 2.4-2.6 ppm is a METHYL KETONE (acetyl, Ar-CO-CH3): preserve the acetyl unit and forbid the main agent from relabeling it COOH/ester (202.8 + 2.58 s was previously miscalled carboxylic acid). Ketone versus aldehyde is commonly ~200-210 versus ~190-205 plus 1H 9-10 ppm. However, a 1H 9.5-10 singlet with 13C C=O near 182 can be heteroaryl aldehyde (e.g. pyrrole-2-carbaldehyde); do not require 192-220 before calling CHO.
- **160-185 ppm — acid/ester/amide region.** Acid, ester, amide, urea, carbamate, imide, lactone, and conjugated/aryl ketone classes overlap here. A lone 173-180 C=O is ketone/lactone until OH is proven; call COOH only with exchangeable 1H 10-13, broad IR O-H, or an MS CO2+OH loss pair. In a C/H/O-only formula, 173-180 C=O plus aryl C-O 150-156 means aryl ketone/lactone: xanthone/chromone C=O is 174-180. Ester and acid both show ~170; acid needs broad 1H OH. A ~170 line plus ~60 O-CH2 suggests ester but does not prove it.
- **148-168 ppm — obligatorily ambiguous.** Every line is “C=O or heteroaryl ipso”; amide/urea/carbamate C=O may be as low as ~148, so never require >165 to call one. Aza-aryl amide/cyclic urea (benzimidazolone) C=O is 151-162:'s two true carbonyls are 151.6/161.8 with nothing above 162. When MS formula contains O, “no 13C >162” NEVER excludes carbonyl: count every 148-168 line as a C=O candidate and use IR ~1650-1700 cm-1 plus oxygen count for adjudication. Conversely C-OMe/C-N/C-halogen heteroaryl ipso lines occupy this window. In an N-heteroaryl molecule, a lone 154-166 line defaults to heteroaryl C-N/C-O, not carbonyl: quinazoline/quinoline/indole/benzimidazole carbons live there. Any carbonyl claim needs TWO independent corroborations: (a) 1H-class evidence (ester OCH2 4.0-4.4, amide N-H, or aldehyde 9.5-10 with matching 13C 185-205) and (b) an MS acylium/carbonyl-consistent loss. DFT IR 1580-1920 bands, including's 1684, count as ZERO evidence either way. Without both corroborations, report “heteroaryl C-N/C-O at <ppm>” and carbonyl count = 0.
- **N/S-rich extension, 150-178 ppm.** N/S heteroaryl ring carbons can rise above 168: five-membered C=N/C-S (thiadiazole/triazole/isothiazole) at 150-178 is indistinguishable from C=O. With N>=2 or S, treat EVERY 150-180 line as “ring C=N/C-S or C=O”; place ring carbons first (a five-membered N2/S ring contributes 2 lines at 150-178), then assign remaining low lines (~150-158) as carbamate/amide C=O by exclusion. one case: 162.2/171.4 = thiadiazole ring, 154.2 = Boc C=O, 178.5 = acrylic COOH. Never quote a carbonyl count in an N/S-rich heteroaryl without this exclusion.
- In reports and VERIFY, the strongest absence statement is “no 13C signal above 162 ppm”, never “no carbonyl in the molecule”. While ANY 148-168 line is listed as aryl C-O/C-N, carbonyl count is UNRESOLVED and “no carbonyl” must not appear in functional_groups, facts, or summaries. A VERIFY report cannot demote another spectrum's positive evidence (IR C=O, 1H CHO): state only the observed 13C lines and let the main agent adjudicate.
- A 13C 163-170 carbonyl with N in the formula and no N-H in the 1H budget is a tertiary amide C=O, not an ester: check the N budget before spending the signal on ester. Alpha-keto amides/diketones can produce an IR band at ~1720 without an ester. Do not build imide/amide/ester/lactone on a lone 154-166 N-heteroaryl signal or DFT-IR band; if carbonyl count is zero, spend O as ethers/hydroxyls and N as heteroaryl/amine.

## D. Alkyne, acetal, and low-field traps

### Alkyne versus C-O/acetal (65-105 ppm)
A 0-10 ppm 13C line (e.g. 4.3) plus a 1H 3H singlet near 2.0 is CH3-C≡C- (prop-1-ynyl), not TMS/uncertain. Its sp carbons sit at 70-90, so 85.6/86.7/89.2 are not oxygenated C-O when that methyl exists. This requirement applies only to INTERNAL methyl alkynes. A terminal aryl alkyne has a 76-85 PAIR, NO 0-10 methyl, and 1H ≡C-H ~3.0-3.3. Before reading a 76-85 pair as C-O, inspect 1H 3.0-3.5; only without acetylenic H may it be two C-O lines.
- Isolated nitrile carbon: in a high-RDBE, N-rich molecule, a weak quaternary 110-125 ppm line must carry C#N as a candidate. A nitrile shows ONLY this one carbon (no second 65-95 sp carbon required), and IR absence of a ~2220 cm-1 band CANNOT exclude it. Before calling every 110-145 ppm signal aromatic, compare "N ring sp2 C + 1 C#N" against the RDBE and N budget.
- Two carbons at 78-80 ppm do NOT prove an O-C-O acetal: a true acetal/anomeric O-CH-O carbon sits at ~88-105 ppm. A 1H methine quartet coupled to a CH3 doublet assigns ONE 78-80 carbon to O-CH(CH3); a second deshielded methine (1H can reach ~6.2 ppm) may be a CH flanked by two/three ketone carbonyls.

Alkyne sp lines come in PAIRS at 65-95. A SINGLE weak quaternary 95-105 line is never alkyne: with one TALL 24-28 methyl line it is O-C(CH3)2-O acetonide/ketal (2,2-dimethyl-1,3-dioxolane/dioxinone;: 99.8 weak + 26.9 tallest). Equivalent methyls give one line ~2x a normal methyl. Require two 65-95 sp lines plus the applicable 0-10 methyl pattern before writing “alkyne”.
- A SINGLE 78-83 ppm line together with the tallest 27-29 ppm line (equivalent methyls) and a carbonyl at 150-175 is the O-C(CH3)3 quaternary of a tert-butyl ester or Boc group, not an alkyne: report "O-C(CH3)3 quaternary (tert-butyl ester/Boc candidate)". Never list "sp alkyne" for a lone 78-83 line.

### Low-field carbon and methyl accounting
- **Cyclopropane, 4.8-15 ppm.** A 4.8-8 line is cyclopropane CH2; no ordinary methyl/chain carbon lies there. The only sub-10 methyl is CH3-C≡C at ~4.3 with 1H ~2.0. Cyclopropane gives 2-3 protonated TALL lines over ~5-15 (CH2 4.8-9, CH 8-15):'s 5.20 is tallest at h=0.206; has 5.2/8.9/11.0. Never call them shielded methyls. Without Si in the formula, 4.8-15 means cyclopropyl; confirm 1H 0.2-0.8. Si-CH3 requires Si in the MS union/formula; Si is not invisible and is in formula enumeration.
- **Chain CH2, 19-23 ppm.** An unbranched chain has ONE terminal CH3 at 10-15; 19-23 next to it is penultimate CH2. n-Butyl: ~13.8 CH3 / ~20.5 CH2 / ~31 CH2 / ~47 N-CH2 or ~72 O-CH2. Thus ~14 + ~20-21 is one CH3 + one CH2, not two methyls.
- **tert-Butyl versus gem-dimethyl.** One 27-29 line can represent THREE equivalent methyls. Relative to a one-carbon methyl at ~14, a ~2.5-6x taller line means C(CH3)3. O-bound tert-butyl (Boc/OtBu) has weak quaternary 78-84 plus C=O 150-165; carbon-bound tert-butyl has quaternary 34-36. Weak 78-84 + tall 27-29 fits both Boc and 2,2-dimethylchroman/pyran: never demote a 9H 1H singlet to 6H by 13C alone; report the height ratio and let 1H decide. Real 9H/6H singlets at 1.0-1.7 ppm must be retained (simulated data has no water). Boc adds ~28 (3x CH3), ~80 quaternary, 153-156 carbamate C=O; gem-dimethyl adds quaternary C 25-40. A tall 6H singlet at 1.5-1.7 with ~26-27, quaternary ~99-106, and TWO ester/lactone C=O is isopropylidene acetal/Meldrum's acid C(CH3)2. Never dismiss a high-SNR cluster as artifact, solvent, or single point.

## E. Heteroatom blind spots

- A 100-105 ppm electron-rich heteroaromatic CH (pyrrole/indazole/
  azaindole class) identifies the CH CLASS only — it cannot fix the
  ring-N or halogen positions of a fused system. Report the class and
  keep regioisomer ambiguity; never let one such signal choose between
  indazole and azaindole.

Sulfur has no diagnostic 13C region. Never report “sulfonyl-consistent” or “sulfonamide” carbons: SO2 has no diagnostic 13C region, and thiophene/thioether C-S at 124-140 and aryl-SO2 at ~130-145 look ordinary. Obtain S/SO2 only from MS (element union, 64/80 Da losses) and IR (~1350/1150 cm-1); report S-bearing carbons as plain aromatic/aliphatic. Si-CH3 requires silicon in the MS element union or molecular formula; otherwise 4.8-15 lines are cyclopropane. Silicon is present in the formula_from_mass element table, so it is not “invisible”.

## F. Output discipline

13C measures chemical environments: each distinct carbon gives one line; intensity only roughly tracks equivalent carbons and is less reliable than 1H. Report each confirmed SNR cluster and its ppm-scoped alternatives. Never force a structure by deleting a weak line, shrinking the formula, merging resolved non-19F lines, or declaring a carbonyl absent from a shift window alone.



## Task-specific inference playbook

Apply the following decision order after producing the complete carbon ledger:

- Count carbon environments first, then reconcile symmetry, overlap, and missing sensitivity. Do not equate row count with molecular carbon count until the formula and duplicate-environment possibilities are checked.
- For a carbon in the 155–180 ppm region, branch among carbonyl, heteroaryl, and heteroatom-substituted sp2 carbon. Use IR, MS formula, proton HMBC paths, and neighboring carbon pattern before selecting one branch.
- For a carbon in the 65–105 ppm region, branch among C-O, C-N, acetal, alkyne, and other deshielded environments. Spend the available oxygen and nitrogen budget before calling it O-CH, O-C, or N-CH.
- A pair of sp or acetal-like carbons must be checked against terminal-alkyne proton evidence, HSQC multiplicity, and formula. Do not call every 70–90 ppm pair an ether or acetal.
- A low-field methyl carbon must remain compatible with methyl attached to carbon, oxygen, nitrogen, or sulfur until 1H, MS, HMBC, and elemental constraints resolve the neighbor.
- Use DEPT-like multiplicity or HSQC only as supporting type evidence. A quaternary or missing carbon is a coverage or overlap hypothesis unless the acquisition and complete axis support its absence.
