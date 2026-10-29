# 1H NMR modality evidence skill v3 — detailed reference

Read the section you need when SKILL.md points here or a signal is ambiguous.
Raw-processing steps live in SKILL.md section 1 and scripts/.

### Integration sanity checks (immediately after your integration table)

Compare estimated total H with MS formula H. **Half-count trap:** if roughly HALF, the median unit collapsed on 2H clusters: halve the unit and re-derive every `est_H`; tell-tales include 3.0H for N(CH3)2 and 3.5H for a 7H aromatic set. If total is ~HALF but every estimate is a clean small integer (3.0/2.0/1.0), it is 2-fold symmetry, with each signal a PAIR of equivalent groups. 2.28 ppm “3H” = two equivalent Ar-CH3; 7.26 “2H” + 7.98 “1H” = 4H+2H of symmetric dimethyl-xanthone. Double every `est_H`; never report “only 6 H observed” or a mismatch when doubling closes formula.

## Shift and J reference

Ranges intentionally overlap; report all plausible environments until cross-spectrum evidence or atom budget decides.

| Range (ppm) | Environment / examples |
|---|---|
| 0.0-0.5 | TMS/M-H; cyclopropane, TMS reference, metal hydride |
| 0.5-1.2 | R-CH3, terminal -CH2-CH3 |
| 0.8-1.5 | R-CH2-R, aliphatic methylene |
| 1.3-2.2 | R3CH/=C-CH, branching point or allylic |
| 1.8-2.5 | C=O-CH/C#C-H, alpha-carbonyl or alkynyl |
| 2.3-3.2 | N-CH/S-CH, amines or thioethers |
| 2.8-4.0 | O-CH, alcohol/ether/ester oxygen side |
| 3.8-4.7 | O-CH/N-CH, deshielded O/N methylene |
| 4.3-5.2 | =CH2/O-CH-O, terminal alkene or acetal |
| 4.8-5.5 | =CH-, internal alkene |
| 5.3-6.8 | conjugated vinyl, enol, heteroaromatic =CH |
| 6.0-7.5 | Ar-H, benzene/electron-rich aromatic |
| 7.3-8.5 | Ar-H(EWG), adjacent -NO2/-C=O/-CN |
| 8.3-9.2 | Ar-H/HetAr, pyridine/pyrimidine N-adjacent H |
| 8.8-10.0 | CHO/NH; aldehyde or heteroaromatic/amide NH (CHO needs carbonyl) |
| 9.5-13.0 | COOH/OH, acid/chelated phenol/enol |
| 12.5-16.0 | enol-OH, strongly chelated/beta-diketone |

J: 0.5-3 Hz = long-range/meta/W (4-5 bond); 6-8 Hz = vicinal 3-bond alkyl H-C-C-H (delta <5 ppm); 6-10 Hz = ortho aromatic (delta 6.5-9 ppm); 6-12 Hz = cis alkene; 12-18 Hz = trans alkene. Doublet J 15-17 Hz = trans alkene; aromatic dd supports 1,2,4-substituted benzene. Wide doublets at 6.0-7.0 ppm with J~15-18 Hz are trans CH=CH, not aromatic H: put them only in `facts.alkene_blocks`.

## 3H singlet decision: acetyl vs SMe vs ArMe vs pyridine-Me (2.4-2.6 ppm)

A sharp 3H singlet at 2.4-2.6 ppm is decided by carbonyl, 13C, formula, and ring template—not by shift. Before calling any 2.2-2.6 ppm singlet “acetyl-type” or “aryl methyl,” require the corresponding carbonyl evidence for acetyl.

- **Acetyl/aryl methyl ketone:** 13C ketone >195 ppm (the broader methyl-ketone window is 190-215 ppm) makes the singlet `COCH3`; a >195 ppm C=O is never acid/ester/amide. Never rewrite it as S-CH3 or Ar-CH3.
- **S-Me:** without a ketone it can be thioether S-CH3; SMe needs no carbonyl partner but must pass formula S. Sulfinyl/sulfone S-CH3 is 2.7-3.1 ppm with 13C 38-44.
- **Ar-Me:** Ar-CH3 near ~2.3 needs no carbonyl, but all N atoms must then be accounted for elsewhere; do not invent a carbonyl to justify its shift.
- **Pyridine-Me:** 2.4-2.5 ppm with no carbonyl evidence is pyridine-CH3, not N-CH3 or acetyl. A 2,6-disubstituted pyridine template is ~6.5 ppm high-field d (H-5, ortho to N) + ~7.6 ppm dd, NOT a benzene pattern. If aromatic H exceeds one benzene's capacity, enumerate pyridine/pyrimidine FIRST and spend the leftover ring-N budget before adding a benzene.
- **N-Me:** every N-CH3, including N(CH3)2, is a singlet in 2.15-3.2 ppm. A 2.2-2.6 ppm 3H singlet with 13C 25-36 is N-CH3 on a secondary amine, especially with IR N-H ~3150-3200 and an MS iminium/amine base peak. If there is NO 13C above ~185 ppm and formula N, assign it to methylamine/methylamino N; check the CH5N 31.04 loss and do not put it on a ring. If no signal is present in 2.15-3.2 ppm, there is no N-methyl.

A 3H singlet at 1.8-2.3 ppm can be COCH3, SCH3, or CH3-C#C. A 3H singlet at 2.0-2.1 ppm with 13C 15-16 next to C=C is vinyl methyl CH3-CH=C. A s + ≥9H at 1.0-2.0 ppm is tert-butyl C(CH3)3; a s + 6H at 1.0-2.0 ppm is gem-dimethyl (not water).

A s + 6H at 2.2-3.1 ppm is N(CH3)2, ONE group—not two N-CH3 or OCH3. Aryl-OMe has 13C ~55 ppm and 1H 3.6-4.0 ppm. More generally, aryl-OMe REQUIRES 1H 3.5-4.2 (3H s) AND 13C 51-56; otherwise spend O as ether C-O (13C 65-80). OMe 13C 51-53 favors methyl ester, 54-56 aryl-OMe, N-Me 30-45. Loss 32 (CH3OH) favors methyl ester but also occurs from aryl-OMe, so is not decisive; loss 44 (CO2) means COOH, not ester OMe. A 148-168 ppm carbon beside OMe is likely heteroaryl C-OMe ipso, not a second C=O.

**N-methyl amide exception:** a 3H DOUBLET at 2.7-3.0 ppm with J~4-5 Hz is `CONH-CH3` coupled to amide N-H; the molecule MUST contain N-H and C=O. A CH-CH3 doublet is 1.0-1.6 ppm; never read 2.8 ppm as CH-CH3 on a tertiary amine, and do not let the main agent drop the required N-H.
**Enamine caveat:** the same 3H doublet at 2.7-3.0 ppm is an ENAMINE
`C=C-NHCH3` when the N substituent is a C=C carbon rather than a carbonyl —
an amide requires the C=O DIRECTLY on N (13C 160-185). Reading an
`R2C=C(NHMe)-C(CO2R)=CH` system as "N-methyl amide" invents a wrong
carbonyl frame (an acyclic enamine diester became an aromatic
"N-methyl amide"; check the 13C for the C=C partner first).
**6H acetyl extension:** a 6H singlet at 2.2-2.6 ppm with 13C ketone(s)
>195 ppm is TWO equivalent/overlapping COCH3, never gem-dimethyl — a
gem-dimethyl needs its own quaternary sp3 C (13C 25-40) and no carbonyl
home for the methyls (6H s 2.25 with 13C 200.07/204.72 were
two acetyl methyls).

## Aliphatic and heteroatom building blocks

- CH3 t 0.8-1.5 ppm + CH2 q 3.5-4.5 ppm, matching J 6-8 Hz, is one ethyl, never two groups. Isopropyl is a mandatory pair: 6H d J~7 Hz + 1H septet (7 sub-peaks) at ~2.5-3 ppm. A ~6H signal near 1.2 ppm (1.1-1.3 ppm) with only 1-2 sub-peaks and no septet is quaternary C(CH3)2 (two overlapping methyl singlets; 1.22 ppm est 5.9H = CCC(C)(C)C(=O)); never promote a random 1H multiplet.
- A real 6H singlet at 1.0-2.0 ppm is gem-dimethyl (Meldrum acid, chroman, tBu-ether), not water. A 9H singlet at 1.0-1.7 ppm is tert-butyl; integration outranks preference. Boc adds 13C ~28 + ~80 + ~155; gem-dimethyl adds quaternary C 25-40. A 6H singlet at 1.5-1.7 with 13C ~26-27, quaternary ~99-106, and two ester/lactone C=O is isopropylidene acetal/Meldrum's acid C(CH3)2.
- A 2H singlet at 4.5-5.3 ppm is benzylic OCH2, not water (check 13C ~70). At 4.9-5.3 ppm with aromatic H it is benzyloxy O-CH2-Ph, not =CH2: terminal =CH2 has TWO non-equivalent H, two dd signals with gem + cis/trans couplings. A 5.03 ppm singlet is never =CH2; only wide J~15-18 doublets at 6.0-7.0 ppm invoke the alkene rule.. Ar-O-CH2-aryl = 5.0-5.2 ppm, 2H s, no ethyl partner, 13C 64-70; ester O-CH2 = q 4.1-4.4 with CH3 t. Terminal =CH2 protons share only small geminal/long-range splitting (~0-3 Hz), because the opposite alkene carbon bears no H: a merged 2H cluster at 6.1-6.3 ppm containing a ~10-11 Hz internal spacing must FIRST be modeled as two overlapping, mutually coupled CH=CH protons, never defaulted to R2C=CH2 (6.174-6.227 ppm with ~10.8 Hz spacing was an internal CH=CH, misread as terminal =CH2).
- Morpholine = 4H t 3.5-3.9 ppm (2x O-CH2) + 4H t 2.4-2.8 ppm (2x N-CH2), plus an O-CH2-CH2-CH2-N linker (t 2H ~4.1, m 2H ~2.1). O-CH2 ~3.7 has 13C 64-69; N-CH2 has ~50-55 (piperazine N-CH2 45-55, 1H 2.4-3.0). Thus the pattern is morpholine N1CCOCC1; piperazine spends 2 N/0 O and has 8H N-CH2 as two 4H triplets at 2.4-3.6 ppm. Use 13C and O budget.
- An isobutyl-like block (2H d/t 4.0-4.2 + 6H d 0.8-1.1 + 1H m 1.8-2.4)
  is an isobutyl ESTER O-CH2 only with 13C 60-70 O-CH2 AND an ester C=O
  165-175; with 13C 44-60 and NOTHING at 60-100 it is N-CH2-CH(CH3)2
  ("definitive isobutyl ester" with no 13C 60-100 signal was
  an N-CH2).
- A 3H doublet at 1.0-1.5 + 1H quartet/multiplet at 3.8-4.2 proves CH3-CH
  coupling ONLY — not CH-O. The CH is O-bearing only with 13C 60-80 and
  independent O evidence; with 13C 50-60 plus a Boc triad (28-29 /
  78-82 / 152-156) prefer CH-N(Boc).
- Before committing to gem-dimethyl/tetramethyl "singlets" (6H/12H near
  1.2-1.3), check sub_peaks and multiplicity FIRST: in anilide/aryl-amine
  contexts the default is isopropyl doublets (6H d ~1.1-1.2 + septet),
  and an amide N-H at 8-9 ppm is never a "pyridine H".
- Complex 7-8-sub-peak multiplets at 0.2-0.8 ppm (est ~2H EACH) are cyclopropane CH2; no alkyl H is below 0.85 ppm. Its exclusive 1H zone is 0.0-0.7 ppm: two CH2 sets (~4H) + ~1.0 ppm methine = ONE; ~8H there = TWO. 13C <12 ppm (a methyl cannot be below ~12 ppm). N-cyclopropyl methine is 3-5 ppm next to N. CH 1.2-1.3 + N-CH2 3.3-3.7 = N-CH2-cyclopropyl (0.31/0.55 + 1.26 + 3.73); amide NH-CH2-cyclopropyl puts CH2 ~3.2-3.4 (3.36). Never call these shielded-chain/ring-current-folded signals.
- Broad 10-12H envelope 1.0-1.9 ppm + separate methine = cyclohexyl ring, not open chain. An open 15H chain needs 7+ consecutive C; check sp3-C budget first (cyclohexylmethyl error).
- Sharp 1H singlet 3.2-3.45 ppm = terminal alkyne C#C-H, not methine/N-CH2 (3.33 ppm). Confirm a PAIR of 13C sp signals ~65-90 ppm and spend 2 RDBE. ~76 ppm is not CDCl3: no solvent exists, and a clean strong singlet cannot be its 1:1:1 triplet. Internal alkyne has sp pair ~91 ppm with NO terminal H. Sugar/ether gives 3+ coupled CH-O protons at 3.2-4.2; IR alkyne is unreliable and not required.
- A 2H triplet at 2.2-2.6 ppm is alpha-carbonyl C(=O)-CH2 or benzylic Ar-CH2; shift alone cannot separate them, so REPORT BOTH assignments. Prefer C(=O)-CH2 only when the rest of the evidence requires adjacency — e.g. the triplet sits inside a CH3-CH2-CH2- chain AND 13C has a 160-185 carbonyl AND the O/N budget needs the amide/ester (2.393 t in a propyl chain with 13C 171.92 was butyramide C(=O)-CH2, misreported as "benzylic CH2"). A remote carbonyl elsewhere in the molecule NEVER upgrades a benzylic CH2.
- Anomalous sub-peak counts are an anomaly trigger for 19F coupling: a methine with far more sub-peaks than its proton neighbours allow (e.g. 14 sub-peaks with only a CH3 nearby), or a CH3 reading as a "triplet" whose only neighbour is ONE methine (an ethyl needs a 2H partner), is a coupling contradiction — suspect CH3-CH-CF3 or CH-CHF2 (19F splits like a proton). Confirm via 13C carbons split into regular C-F multiplets with large J_CF (the CF3 ~115-130 ppm window alone is NOT sufficient — it overlaps aromatic carbons) before committing any ethyl ("CH m 14 sub-peaks + CH3 t" was CH(CH3)-CF3, misread as an ethyl tail).
- Small-ring audit (extends the cyclopropane rule above): non-methyl CH/CH2 integration below ~1.3 ppm that is not part of an ethyl/isopropyl is a small-ring trigger. Cyclopropyl follows the 0.0-0.7 ppm zone + 13C <12 rules above; cyclobutane CH2 sits at 1.7-2.2 ppm — call it only with a 4-carbon sp3 budget, the RDBE for the ring, and no open-chain end groups. Accompanying a monosubstituted phenyl, also audit Ph-cyclopropyl (benzylic CH 1.7-2.1). Never file these as generic "aliphatic chain/ring CH2/CH" (cyclopropyl + cyclobutane + piperidine aliphatics were lumped into "ring system" and the small rings were lost).
- A 2H triplet at 4.0-4.3 ppm is O-CH2 ONLY with a 13C 60-80 partner; without it the default is N-CH2-CH2-N / N-CH2-CH2-Ar. The pair 2H t 4.0-4.3 + 2H m 2.6-2.9 is a TWO-carbon linker, never a three-carbon chain. The 9H block 4H m 2.8-3.0 + 4H m 1.5-1.7 + 1H m ~3.0 is a 4-substituted piperidine; when IR/13C leave an X-H unassigned, audit an exocyclic NH2 on it (the whole set was a 4-aminopiperidine + N-CH2CH2-N, read as an arylpropyl ether + pyrrolidine).
- A 2H singlet at 5.3-5.8 ppm is NEVER NH2 when IR shows no resolved X-H above ~3120 and the H budget closes: with a 13C 40-50 partner it is a deshielded bridge N-CH2-Ar / Ar-CH2-N between two (hetero)aromatics (5.5836 s 2H + 13C 44.23 was the inter-ring CH2, misread as NH2).
- A sharp 1H singlet at 3.2-3.6 ppm is a TWO-WAY ambiguity: terminal alkyne C#C-H or Ar-SH. Commit alkyne only with the 13C sp pair (65-95 ppm) + 2 RDBE; when the formula contains S and no sp pair exists, assign Ar-SH (3.453 s was benzenethiol SH, called terminal alkyne).
- A diastereotopic 2H pair at 4.4-4.8 ppm is not automatically O-CH2: cross-map its carbon. 13C 40-50 identifies N-CH2 on an aza-heteroaryl methyl (purine/pyrimidine-CH2-N can reach 4.5-4.8 in 1H); Ar-O-CH2 requires 13C 64-70. When the oxygen budget and an IR X-H band leave one O unplaced, prefer phenolic OH over an aryl ether built on a 40-50 ppm carbon (4.520/4.767 with 13C 43.61 was purinone-N-CH2, assembled into a phenoxy linker).
- NH2 audit before -CH2-CH2-: when IR shows a 3110-3275 cm-1 X-H band AND MS shows a 17.0265 Da NH3 loss, but 13C does NOT show two matching aliphatic CH2 lines, do NOT force two 2H clusters into a -CH2-CH2- linker — prefer assigning one of them (plus any broad/downfield H) as NH2/NH. A CH3 triplet without a 13C ethyl partner is an independent methyl (azole/aryl-CH3), not part of an ethyl chain.

## Aromatic, alkene, and pyridine budgets

Aromatic H MUST equal integrated H in 6.0-9.5 ppm; count per ring, not cluster, and cross-check aromatic C. A para-disubstituted benzene has two 2H AA'BB' doublets J~8-9 Hz; two para rings = 8H in 3-4 clusters (7.07/7.29/7.41 ppm = 2H+2H+4H). 2H+2H+1H is NOT one monosubstituted phenyl: it is an ortho-disubstituted AA'BB' ring (4H) plus isolated heteroaromatic CH.
A substitution pattern fixes ring topology, NOT substituent identity or inter-fragment bonds: para-AA'BB' doublets + cyclopropyl peaks (0.6-1.0 ppm) prove a para-disubstituted ring AND a cyclopropyl, never an Ar-cyclopropyl bond. Without cross-spectrum connectivity evidence, report the aromatic ring and the cyclopropyl as UNCONNECTED fragments.

“5 aromatic H” alone does not prove monosubstituted phenyl: naphthalene = 7 aromatic H/10 aromatic C, quinoline = 5-6H, and poly-substituted benzenes give 5-7H with overlapping multiplets. Count multiplets and require 13C 124-134 ppm. A cluster can contain 10-15H: report `est_H`, never textbook 5H. 7.334 ppm, 27 sub-peaks, est 15.0H = THREE monosubstituted phenyls; report `overlapping aromatic envelope, est ~15H = up to three phenyl rings` and let the main agent split it. The same rule bars upgrading any small cluster beyond its `est_H`: shape suggests a pattern, but integration fixes the count. Trityl requires 13C sp3 quaternary ~85-95 ppm; triaryl-ethylene has two sp2 quaternaries 135-150 ppm, no sp3 quaternary, and complex pattern. No ~90 ppm carbon = no trityl. At formula level, phenyl + benzyloxy = 9-10 aromatic H/12 aromatic C; when aromatic H exceeds 8, one fused ring cannot account for it.

N EQUIVALENT monosubstituted phenyls give a SIMPLE symmetric aromatic pattern (trityl/triphenyl methyl). A 15H envelope with 20+ sub-peaks is THREE DIFFERENT phenyls (e.g. triaryl-ethylene), never trityl; check `sub_peaks` before committing.

A symmetric 4H pattern at 7.7-7.95 ppm (two adjacent 2H multiplets), 2H singlet N-CH2 at 4.6-4.8 ppm, and two 13C C=O ~168 indicate phthalimide (isoindoline-1,3-dione); m/z 160.039 (C9H6NO2+) proves at most the subunit.

5.0-6.0 ppm is not automatically vinyl: sugar/cyclic-ether CH-O and alkyne-adjacent CH also occur; confirm C=C with 13C sp 65-90. Peaks only below 5 ppm suggest saturation (heteroatoms can hide rings/double bonds); 6.5-8.5 ppm suggests an aromatic ring, each costing 4 RDBE; 9-10 ppm is aldehyde OR exchangeable H, never aldehyde from shift alone.

## Carbonyl, exchangeable-H, and atom budgets

- Carbonyl >~195 ppm = ketone/aldehyde, never acid/ester/amide (160-185 ppm). Aldehyde CHO at 9.5-10.5 ppm requires 13C 180-205 ppm (heteroaryl/conjugated may be ~180) or IR ~1720 cm-1; without it report NH/COOH. This is also the required cross-evidence for any 9-10 ppm call.
- COOH = CO2 loss 44 + H2O loss 18 + downfield singlet 9-13 ppm (may be invisible); ester instead gives 32/60 losses. 13C ~160-175 fits both. H2O/OH/CO/CO2 losses alone do not prove free OH/ester/acid: rearrangements also give them, and 17/18 Da can be rearrangement or COOH OH.
- Amide/urea/carbamate C=O overlaps heteroaryl ipso C at 148-168 ppm. Resolve with MS N count, 1H NH candidates, IR 1660-1680 cm-1; NO 13C >162 NEVER rules it out. If IR >~1720 and O cannot all be ethers/OH (each OMe needs its OWN 3H 3.5-4.2 + 13C 51-56), unplaced O is carbonyl in 148-168. In N-rich heteroaromatics (N>=4), IR 1640-1700 can instead be ring C=N; do not use absence of a band above ~1720 as proof against amide.
- Never build imide/amide/ester/lactone on uncorroborated carbonyl: 13C 154-166 in an N-heteroaryl defaults C-N/C-O and DFT-IR proves nothing. Count C=O only with 1H evidence (ester OCH2 4.0-4.4, amide N-H, aldehyde + 13C 185-205) or MS acylium evidence. If count is ZERO, spend O as ethers/OH and N as heteroaryl/amine. A 13C 163-170 carbonyl with formula N and no 1H N-H is tertiary amide, not ester.
- Alpha-keto amides/diketones (13C >200 pairs) can give IR ~1720 without ester. Adjacent ketones at 195-215 ppm less than 10 ppm apart are directly bonded C(=O)-C(=O), never separated by vinyl/CH2/aryl. If one is ~160-175 with nearby N-CH2 40-47, it is alpha-ketoamide R-C(=O)-C(=O)NR2; final SMILES MUST contain `C(=O)C(=O)`.
- Boc vs tert-butyl ester: 9H singlet 1.40-1.50 + 13C ~28 (3C) + ~78-82 quaternary C-O; Boc = carbamate C=O 152-156 / IR <=1710 cm-1, tert-butyl ester = C=O 165-173 / IR >=1730 cm-1. With N and carbonyl below 165, use Boc on N (`N-C(=O)-OtBu`), never `C(=O)OC(CH3)3`.

Acidic/aromatic exchangeables (COOH, heteroaromatic NH, sulfonamide NH) usually appear as singlets ~8.5-13 ppm and must be integrated. Aliphatic OH/NH may be buried or absent; absence does NOT exclude them, and that call belongs to IR. If the proton budget is short, report unresolved exchangeable H. An isolated 1H singlet above 7 ppm with ZERO 13C sp2 (nothing 95-165 ppm) is COOH/OH/NH, not heteroaromatic CH; a fully aliphatic molecule cannot have that CH.

LABEL DISCIPLINE (mandatory before submitting): a 1H shift alone never proves an attached heteroatom. Any cluster at 3.0-5.0 ppm must be labelled with BOTH readings it supports, e.g. "O-CH2 / N-CH2 / NH2 (exchangeable) — needs HSQC carbon partner", unless this modality itself proves one. Never label a 3.5-4.5 ppm 2H cluster as O-CH2 only; NH2 of an alpha-amino ester or amine appears at 1.5-4.5 ppm and has no HSQC carbon. `candidate_constraints` with mode `present` are reserved for features this spectrum proves on its own (aromatic-H count, a 9H singlet, an ethyl coupling block); heteroatom attachments and exchangeable assignments must use mode `advisory`.

A downfield 1H singlet at 8-11 ppm together with a 13C 160-185 carbonyl is an amide/carbamate CONH candidate: report it as `amide NH candidate (13C <ppm> cross-support)` whenever the formula has an available N — never leave it as an unranked "heteroaryl CH/NH unconfirmed" (9.076 s + 13C 171.92 was butyramide CONH and the main agent dropped it). Rank heteroaryl CH first only when NO 13C carbonyl-window signal exists or the N budget is already closed.

**ATOM-BUDGET SELF-CHECK:** read MS formula and audit groups: never report absent elements (no O-CH2/OMe/OH in O-free formula; no S-CH3 without S). Proton counts must fit formula H: 8 aromatic H in an 8-H molecule leaves none for reported aliphatics; re-integrate, do not average contradictions..02/4.14 m in C8H8FN.

## Final submission gate

Before submitting, reconcile formula H, aromatic H versus aromatic C, all real clusters, unique ppm support, connected coupling blocks, exchangeable-H discrepancies, element/proton budgets, and RDBE. Re-integrate contradictions, retain every confirmed signal, and ensure every group fits the formula/H budget. Symmetry can make equivalent groups share one signal: two equivalent n-butyl chains at 0.92 t 6H + 2.24 m 4H with N(CH2CH3)2 and one C=O ~174 ppm remain possible.
