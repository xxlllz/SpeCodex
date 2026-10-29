# MS/MS (Tandem Mass Spectrometry) Skill — detailed reference

Read the section you need when SKILL.md points here or a signal is ambiguous.
Raw-processing steps live in SKILL.md section 1 and scripts/.

## A. Governing rule: composition ≠ connectivity
MS/MS measures precursor mass and collision fragments; fragments constrain
composition and co-occurrence, not connectivity. A fragment formula or neutral
loss is a bag of atoms, never proof of a ring size/type, chain, group location,
or named core. Thus m/z 84 is not automatically piperidine, a C6 fragment is
not automatically cyclohexyl, F3 is not automatically CF3, one core-ion
cluster is not a heteroaromatic core, and H2O/OH/CO2 loss is not proof that a
free OH, ester, or acid exists. Any core, ring, or skeleton name must be marked
**tentative** and state its independent confirmation condition. Never propose a
complete molecule, scaffold, or SMILES from MS/MS alone.

## B. Data purity, observables, and probe protocol
This is a SIMULATED spectrum of ONE pure compound: there are NO solvent,
water, TMS, reference, or impurity signals. Every ion your script lists belongs
to the molecule; never call one water, solvent, or artifact. A 9H singlet is a
tert-butyl, never water.

Key observables are precursor m/z, adduct, fragment m/z/intensity, and
formula/SMILES source annotations; every fragment formula is in the third column.
For [M+H]+, M = precursor - 1.0073; [M+Na]+,
M = precursor - 22.9892; [M-H]-, M = precursor + 1.0073. The precursor and
adduct are in `# precursor_mz=` and `# adduct=[M+H]+` headers.

1. Run skill/scripts/ms_summary.py FIRST for the precursor, neutral mass, F/Cl/Br/S
   element union, top fragments/losses. Header `# precursor_mz` IS molecular
   weight; never override it with a fragment guess or call it missing.
2. Run `formula_from_mass()`; report top and close runner-up. With annotated
   precursor formula is mandatory/never hand-derived; blank only if header is
   missing. The precursor row annotation is NEUTRAL despite protonated m/z:
   `` `365.132, C21N2O2SH20` means C21H20N2O2S = 364.1245 Da and
   m/z = 364.1245 + 1.0073. Do not subtract H from formula; subtract 1.0073 Da
   from m/z, cross-check `formula_from_mass()`, and apply nitrogen rule.
3. Use `window()`/`points()` only to zoom. Validate 15 CH3, 18 H2O, 28 CO,
   31 OCH3, 32 CH3OH, 44 CO2, 46 H2O+CO, 60 AcOH, and 162 hexose.
4. Report neutral mass/formula as hard facts. Diagnostic 77 phenyl, 91
   tropylium, 105 benzoyl require +-0.05 Da AND consistent losses. Report only
   loss/functional-group conclusions, not a complete structure.
5. `facts.fragment_group_map` is REQUIRED: for each major fragment state its
   groups/heteroatoms (e.g. “m/z 146 C8H6N2O carries C=O and BOTH N”). SAME-
   fragment groups are connected/one bond apart; groups NEVER co-occurring are
   on different halves. Formula says what exists; this map says what touches.

## C. Formula, element union, and RDBE budget
Enumerate CxHyNnOoSs... against neutral mass, typically within 5 ppm. Small
molecules (<250 Da) are usually unique at 5 ppm; medium (250-500 Da) have ~10
and need element constraints; large (>500 Da) need 10 ppm plus source annotations.
Formula element order is arbitrary: C7OH6, C7H6O, and C7H6O1 are identical;
parse letters/counts, never position. The annotated-element union is the
molecular inventory, including halogens and S.

For CHNO, RDBE = 1 + C - H/2 + N/2: <0 is impossible; =4 is benzene or
 equivalent; >=4 with aromatic fragments supports aromaticity. Apply the
nitrogen rule first/hard: odd nominal neutral mass = odd N, even = even N;
violations are wrong. Near-tie soft penalties (never hard rejection) are N/C
>0.4, O/C >1.0, RDBE/C >0.75 (aromatic-rich can reach ~0.9), RDBE > mass/20,
or C < mass/30 (heteroatom-rich can reach ~mass/40); strongly penalize no-C
N/O formulas.

RDBE counts every ring and pi bond, not a heteroatom ring. If IR has NO
carbonyl band, every RDBE unit is a ring or C=C: do not invent amide/lactam
C=O. A fragment RDBE likewise allows a cyclohexyl or aromatic ring anywhere;
`C11H22N`, RDBE 1, does not imply cyclic/tertiary amine. Keep a carbon/heteroatom budget;
composition is not assembly.

## D. Neutral-loss ledger: calculate before naming
Neutral loss = precursor m/z - fragment m/z. Printed labels are nominal
first-match guesses. Before citing one, require the claimed neutral exact mass
within 10 mDa of measured loss AND precursor formula minus fragment formula to
have the same composition. Confusable pairs: 27.995 CO vs 28.031 C2H4;
42.011 CH2CO vs 42.047 C3H6; 43.990 CO2 vs 44.026 C2H4O; 46.005 CH2O2 vs
46.042 C2H6O (ethanol/CH2CH2OH); 31.018 OCH3 vs 31.042 CH5N (N-methylamine,
check this first in N-containing formulas); and 60.021 C2H4O2 vs 60.058 C3H8O.
A measured loss must match its composition within 0.01 Da: 110.110 is not
C8H16 (112.125), so trust m/z over a bad annotation.

A loss composition is not a connected group: C8H16 can be C4H9 + C4H7 on
different heteroatoms (n-butoxy + cyclopropylmethyl), not octyl. Do not report
butyl/octyl from one loss without repeated 14.016 Da homologation steps across
several fragments. A strong 15.0235 Da loss at >=5% base intensity is a hard
methyl fact; a no-methyl scaffold is falsified, and “rearrangement” cannot
dismiss it in simulated data. A loss is necessary-not-sufficient evidence; its
typical source is a prior, not proof. If losses conflict, report both.

| Loss (Da) | Formula | Typical source | Also seen from |
|---|---|---|---|
| 15.024 | CH3 | Methyl group | aryl-OMe, N-Me, tBu cleavage |
| 17.003 | OH | Hydroxyl radical | carboxylic acids, phenols |
| 18.011 | H2O | Alcohol, carboxylic acid | cyclic ethers, sugars |
| 27.995 | CO | Carbonyl (ketone, quinone) | aromatic ethers, lactams |
| 28.031 | C2H4 | Ethyl group (ethyl ester/ether) | ethylamines |
| 31.018 | OCH3 | Methoxy group | methyl esters AND aryl methyl ethers |
| 32.026 | CH3OH | Methanol (methyl ester) | **aryl methyl ethers (anisoles!)**, methoxyheteroarenes |
| 42.011 | CH2CO | Ketene (acetyl group) | acetamides |
| 43.990 | CO2 | Carboxyl (-COOH) | carbonates, some lactones |
| 46.005 | CH2O2 | Formic acid (formate ester) | — |
| 60.021 | C2H4O2 | Acetic acid (acetate ester) | — |
| 63.962 | SO2 | Sulfone, sulfonate | sulfonamides |
| 79.957 | SO3 | Sulfate ester | sulfonic acids |
| 79.966 | HPO3 | Phosphate | — |
| 162.053 | C6H10O5 | Hexose sugar (glycosides) | |
| 176.032 | C6H8O6 | Glucuronic acid | |

Loss priors: 17/18 (OH/H2O) support alcohol/acid/hemiacetal; 28 CO supports
carbonyl, often ketone/quinone after ring opening; 44 CO2 supports acid/
carbonate; 31 OCH3 supports methoxy; sequential H2O + CO is loss 46 and can
support phenolic-acid fragmentation. None is standalone: H2O/OH/CO2 can
be rearrangements, and 28 also comes from aryl ethers, lactams, and
heteroarenes. CO2 43.990 is also common for 1,3-dicarbonyls, malonic esters,
Meldrum's-acid-type cyclic malonates, carbamates, and heteroaromatic/ether-rich
molecules; call -COOH only with CO2 + strong 17.003 OH AND IR O-H or
exchangeable 1H.

Weak 17.003/18.011 losses do not prove free OH: alpha-H ketones, diketones,
and amides produce them by enol/rearrangement. Require H2O as a strong top
loss, not <1% base, or an O left unexplained after C=O/ether assignments;
otherwise report “weak H2O loss (carbonyl rearrangement)”. In N-rich
amide/heteroaromatic molecules even strong H2O can be rearrangement water; require IR O-H/N-H or
exchangeable 1H before writing OH.

Loss 60.021 can be hydroxyl-rich/sugar-like/hemiacetal CHOH/CH2OH cleavage,
and 32.026 primary CH2OH/hemiacetal cleavage, not only acetate/methyl
ester/anisole. Before “acetate ester”, require 42.011 CH2CO or CH3CO series;
before any ester require CO loss 28 in an acyl series plus 13C/IR C=O. Strong
H2O with RDBE too low for carbonyls means “hydroxyl/polyol”, not acetate.
A 46.006 Da CH2O2 loss also marks free acid HCOOH loss/rearrangement, not
formate-ester proof: require an alcohol partner AND 1H formate singlet
~8.0-8.2 ppm, otherwise report “carboxylic acid”. A loss with both S + C + O
(~92 Da COS2, e.g. 91.939 Da), exactly 2 S and formula C=O, is a
1,2-dithiol-3-one (dithiolone), cyclic O=C-S-S, not open dithiocarbonate or
O-C(=S)-S; record it in `fragment_group_map`.

## E. Diagnostic fragments: arithmetic and core limits
Matching m/z alone is unsafe. Use ±0.003 Da (3 mDa) for high-resolution data;
otherwise a non-peptide 130.065 can be misidentified as tryptophan immonium
130.066. The diagnostic priors are:

| m/z | Ion | Structural meaning | False-positive risk |
|---|---|---|---|
| 77.04 | C6H5+ | Phenyl cation → benzene ring | Low—very specific |
| 91.05 | C7H7+ | Tropylium/benzyl → toluene/benzyl | **Medium**—other C7H7 isomers |
| 105.03 | C7H5O+ | Benzoyl → benzoic-acid derivative | Low |
| 120.08 | C8H10N+ | Phenylalanine immonium → Phe | **High** if not peptide |
| 130.07 | C9H8N+ | Tryptophan immonium → Trp | **High** if not peptide |
| 136.06 | C5H6N5+ | Adenine+H → nucleoside/nucleotide | **High** if not nucleotide |
| 147.04 | C9H7O2+ | Coumarin fragment → coumarin scaffold | Medium |
| 152.06 | C5H6N5O+ | Guanine+H → guanine nucleoside | **High** if not nucleotide |

Before naming a group from a fragment: (1) exact mass must match peak within
0.01 Da—phthalimide C8H4NO2+ is 146.024, never 160.039 (C9H6NO2+); (2) the
formula must be a sub-formula of precursor, checking carbon first. A C9 ion
cannot be C7 anisole or C8 phthalimide; methoxy-aryl also needs OCH3 = C1H3O1
beyond the ring. If either fails, report only the annotated formula (e.g.
“C9H6FO fragment”) and defer the group to the main agent.

C7H7+ at 91.055 is benzyl OR methyl-aryl, not phenyl proof. m/z 77 is
unreliable both ways here: phenyl golds show <=1%, non-phenyl compounds ~2%;
do not use it for or against phenyl. N + 2 O is not automatically nitro:
C14H12BrNO2 and C9H6NO2 may be lactam/amide C=O plus ether/second carbonyl.
Claim NO2 only with measured 45.993 Da NO2 or 29.998 Da NO loss within
0.01 Da. Do not treat sequential ~15.995 Da steps between inconsistently
annotated peaks (1-2 H protonation offsets) as nitro O-stripping.
A daughter->daughter 15.024 Da spacing is NOT molecular-methyl evidence:
only a precursor->fragment loss whose formula difference is CH3, or
independent 1H 3H methyl / 13C methyl evidence, commits a methyl to the
molecule.

A heteroaromatic core (benzothiazole, indole, coumarin, quinoline, etc.) is
**tentative** unless TWO independent series support an intact core ion AND a
substituent-loss series; one mid-mass cluster never certifies it—use 1H/13C.
A fused bicyclic proposal
(naphthalene, benzofuran, etc.) needs a C10+ aromatic ion; C6/C7 phenyl 77,
benzyl 91, or benzoyl 105 in a large formula means separate rings. State 1H/13C confirmation for
every tentative ring/core/skeleton name.
An iodinated C3N2 fragment (e.g. C3H2IN2+ at m/z 192.926) proves only
that I + 3C + 2N co-occur in one fragment: report "iodinated C3N2
ring, pyrazole/imidazole unresolved" and never name it
imidazolyl/pyrazolyl unless an N-N-retaining fragment (N2H2 or
hydrazine-specific loss) establishes the annular N-N bond.

## F. Iminium, amine, heterocycle, and N-Me discipline
Cyclic-amine iminium ions form CnH(2n+2)N+: 56.050 (C3H6N), 70.066
(C4H8N), 84.081 (C5H10N, piperidine), 98.096 (C6H12N), 112.112 (C7H14N).
Two peaks 14.016 (CH2) apart are one ring plus methyl/N-methyl homologation,
not two rings; call the +14 partner a methyl (N-methyl only when the smaller
is bare-ring iminium), and count another N-ring only from an unrelated iminium.
C5H10N+ m/z 84 is equally piperidinium and 2-methylpyrrolidinium: never write
piperidine from it alone. Hand the call to 1H (2-methylpyrrolidine CH3 doublet
~1.1 ppm) and 13C (~19 ppm CH3, two distinct N-CH).
A 84/98/112 iminium series (14.016 Da steps) likewise proves only an
N-containing homologous fragment series — NEVER a dimethylpiperidine
with methyl count or position; ring type and methyls need 1H/13C ring
evidence.
C5H11N2+ (m/z 99.092) or a 100.100 Da C5H12N2 loss is an N2-containing
C5 fragment, not piperazine: it is equally 4-aminopiperidine (or
another aminopiperidine/pyrrolidine isomer). Name the ring only with
the 1H piperidine block (4H m 2.8-3.0 + 4H m 1.5-1.7 + 1H m ~3.0)
plus an independent NH2 assignment.

Declare “N-methyl / tertiary N-Me” only if one annotated fragment provably
carries both N and extra CH3 in the SAME annotated formula; mass coincidence is
insufficient. Otherwise mark it tentative and require 1H's 2.6-3.0 ppm 3H
singlet.

## G. Methyl, OMe, tert-butyl, F3, sulfur, and halogen cautions

- A 56.062 Da C4H8 loss is isobutene-class chemistry, not proof of
  tert-butyl: tBu requires the 1H 9H singlet or 13C 27-29 (3C) + 78-82
  quaternary; otherwise report "C4H8 loss, isobutyl/tert-butyl
  unresolved". When C4H8 is the BASE peak or a top-3 loss and the formula
  has a C=O-capable O2, name it "C4H8 loss: tert-butyl ester/Boc candidate"
  so main agent can check the 9H singlet and the 78-83 ppm quaternary.
- CONSTRAINT EMISSION: `candidate_constraints` with mode `present` are only
  for groups the MS data alone proves (elements, halogen isotope patterns,
  exact formula). Loss-based hints such as H2O -> OH, CO2 -> COOH, or
  C4H8 -> tert-butyl must use mode `advisory`, never `present`. Never
  report a fragment whose RDBE exceeds the molecular RDBE (e.g. C7H7+
  tropylium in an RDBE-3 molecule) as structural evidence; list it in
  uncertainties as a mis-annotated or noise ion.
- A C4H6F3O loss (127.037 Da) or C4H7F3O+ (128.051) proves the
  composition only, not 4,4,4-trifluorobutoxy: name O-CH2CH2CH2-CF3
  only with a hydrogen-free CF3 carbon at 13C 115-125 ppm (~250-280 Hz
  C-F splitting) AND three matching 1H CH2 signals; otherwise keep
  "C4H6F3O fragment, connectivity undecided".
- m/z 135.044 (C8H7O2+) is an O2-rich aryl fragment, not a
  1,3-benzodioxole: the methylenedioxy ring requires 13C 95-105 ppm
  O-CH2-O acetal carbon AND a 1H 5.8-6.2 ppm OCH2 singlet.
In 13C 47-65, use 1H: OMe = 3H s 3.5-4.2; N-CH2 = 2H; N-CH3 = 3H
2.3-3.2; CH-Cl = 1H. A 3H s 2.2-2.6 with 13C 25-36 is secondary-amine
N-CH3 (especially IR N-H ~3150-3200 and iminium/amine base peak), never OMe.
Aryl-OMe requires BOTH 1H 3.5-4.2 (3H s) and 13C 51-56; otherwise spend O
as ether C-O and seek O-CH/O-CH2 at 65-80. A 3H s 2.4-2.6 is acetyl only
with ketone 13C >195; S-Me is 2.7-3.1 / 13C 38-44; 2.0-2.1 / 13C 15-16
beside C=C is vinyl methyl. A 3H doublet 2.7-3.0, J ~4-5 Hz, is CONH-CH3
and requires N-H/C=O; CH-CH3 doublet is 1.0-1.6.

Real 9H/6H singlets at 1.0-1.7 must be counted: tert-butyl/Boc has 13C
~28 (3x CH3), ~80 q C; Boc additionally 153-156 carbamate C=O. Gem-dimethyl
has q C 25-40. A 9H integration is never 6H. A tall 6H s 1.5-1.7 + 13C
~26-27, q ~99-106, and two ester/lactone C=O supports isopropylidene
acetal/Meldrum's-acid C(CH3)2. Never dismiss a high-SNR cluster.

F3 is not automatically CF3. Confirm CF3 only with a hydrogen-free C(F)3
carbon at 13C ~115-125 with ~250-280 Hz C-F splitting and NO CHF2 proton. A
1H signal ~4.5-6.5 ppm plus a 3H N-Me candidate means CHF2 + N-Me, not CF3 +
[nH]. A CF2 loss (49.997 Da) is not CF3 evidence; neutral CF3 is 68.995 Da.

A neutral loss containing BOTH sulfurs + C + O (~92 Da COS2), exactly 2 S and
C=O, is the 1,2-dithiol-3-one/dithiolone ring signature (cyclic O=C-S-S),
not an open dithiocarbonate; record it in `fragment_group_map`. Any fragment
formula containing Br/Cl/F/S proves that element is in the molecule; include
it in the formula.

MS alone NEVER commits methoxy: a measured 31.018 Da (CH3O) or
32.026 Da (CH3OH) loss proves only a CH3O/CH3OH-compatible
rearrangement, and even an OCH3-carrying fragment formula is
composition, not connectivity. Report "CH3O-compatible loss; OMe
unconfirmed — needs 1H 3.5-4.2 (3H s) + 13C 51-56" and hand it to
1H/13C.

## H. Carbonyl, aromatic, and other bonding checks
Keep amide/urea/carbamate C=O versus heteroaryl ipso at 148-168 ambiguous;
use MS N, 1H NH, and IR 1660-1680.
No 13C >162 does not rule out carbonyl. If IR >~1720 and O cannot all be
ethers/OH (each OMe needs 3H 3.5-4.2 + 13C 51-56), unplaced O is carbonyl.
In N-rich heteroaromatics (N>=4), IR 1640-1700 can be C=N. Carbonyl enters
the budget only with 1H evidence (ester O-CH2 4.0-4.4, amide N-H, aldehyde
+ 13C 185-205) or MS acylium; 13C 154-166 in an N-heteroaryl is C-N/C-O by
default, and DFT-IR proves nothing either way. If proven carbonyl count is
zero, use ethers/OH and heteroaryl/amine N.

A carbonyl >195 is ketone/aldehyde, never acid/ester/amide (160-185). >195
plus 1H 2.4-2.6 (3H s) is Ar-CO-CH3, never S-Me/Ar-Me. Aldehyde CHO at 9-10
needs 13C 180-205 (conjugated/heteroaryl can be ~180) or IR ~1720; otherwise
it is heteroaryl/amide/sulfonamide NH. Adjacent ketones 195-215 and <10 ppm
apart are directly bonded C(=O)-C(=O). If one is amide-window ~160-175 with
N-CH2 40-47, it is alpha-ketoamide R-C(=O)-C(=O)NR2, and the structure must
retain C(=O)C(=O).

Ar-O-CH2-Ar is 1H 5.0-5.2 (2H s, no ethyl partner), 13C 64-70; ester O-CH2
is quartet 4.1-4.4 with CH3 triplet. For 9H 1.40-1.50 + 13C ~28 and ~78-82,
carbamate C=O 152-156 / IR <=1710 is Boc on N (N-C(=O)-OtBu), while ester
C=O 165-173 / IR >=1730 is tert-butyl ester. With N in formula and carbonyl
below 165, use Boc, never C(=O)OC(CH3)3.

A 5H aromatic pattern supports monosubstituted phenyl; >5 H or many overlap
means fused/hetero/poly-substituted. Quinoline N-adjacent H is 8.3-9.2.
Naphthalene = 7 aromatic H / 10 aromatic C; phenyl + benzyloxy = 9-10 H /
12 C; >8 aromatic H cannot be one simple fused ring. A ring/core name remains
 tentative and requires the specified independent series plus 1H/13C confirmation.

Alkyne versus sugar/ether in 13C 65-105: a pair of sp-carbon signals 65-90
plus terminal-alkyne 1H singlet 2-3.3 supports alkyne; sugar/ethers give 3+
coupled CH-O protons 3.2-4.2. Internal alkyne has the sp pair ~91 and NO
terminal H. IR alkyne is unreliable and not required. A clean strong singlet
near 77 ppm is real: CDCl3/residual solvent/artifact is forbidden and it cannot
be a 1:1:1 CDCl3 triplet.

## I. Reporting stop rules
Every real high-SNR cluster, methyl, and 6H/9H integration must stay assigned;
never dismiss it as artifact, solvent, or a single point. Symmetry/weak peaks
can explain large-molecule signal/proton shortfalls, but not 2-3x formula
shrinkage: report counts and stop. Charged/exotic N-oxides, zwitterions, and
radicals are last resort and need direct MS evidence; “insufficient evidence”
is valid. Report neutral mass, formula, verified loss compositions, diagnostic
arithmetic, and functional-group conclusions only. Every named core/ring/
skeleton remains tentative with its independent fragment series or 1H/13C/IR
confirmation test; it never overrides formula, element union, or exact mass.

Alkyl chain-length claims from a loss series are composition-only:
report them as "up to Cn alkyl COMPOSITION; chain connectivity
tentative — main agent must verify against 1H aliphatic integration and
splitting before use". You cannot see 1H: never assert the chain as
fact, and downgrade to bare fragment formulas when the loss series is
the only evidence.


## Task-specific inference playbook

Follow this order for every candidate interpretation:

- Establish the precursor/adduct identity, exact mass tolerance, formula candidates, element union, and RDBE before naming fragments. Reject formulas that fail arithmetic or valence before using diagnostic language.
- For each prominent product, calculate the neutral loss and enumerate plausible formulas before naming the lost group. CO, CO2, H2O, NH3, and small hydrocarbon losses are composition clues, not unique functional-group proofs.
- Use nitrogen-containing fragments to support an amine or heterocycle only when the fragment formula, precursor formula, NMR proton pattern, and RDBE are compatible. An iminium-like fragment does not locate nitrogen by itself.
- Treat m/z 91 and other common aromatic fragments as scaffold support only. Combine them with aromatic 1H/13C counts and HMBC before selecting a phenyl or fused arene.
- A strong methyl-loss fragment supports a methyl-bearing substructure but does not distinguish OMe, NMe, SMe, aryl-methyl, or acetyl methyl without the other spectra.
- Use isotope spacing and exact mass to support sulfur, chlorine, bromine, or fluorine; never infer heteroatom identity from nominal mass or one weak fragment.
- Keep fragment connectivity separate from fragment composition. A formula-valid fragment can arise from multiple cleavages, so retain competing scaffold interpretations until NMR resolves them.
