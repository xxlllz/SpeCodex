# HSQC direct H-C correlation ledger — detailed reference

Read the section you need when SKILL.md points here or a signal is ambiguous.
Raw-processing steps live in SKILL.md section 1 and scripts/.

## Interpretation and useful inference

Use the processed direct H-C table to produce chemically useful hypotheses, while keeping the measured pair separate from the hypothesis.

- One resolved spot is one observed protonated-carbon environment, not automatically one unique carbon atom. The observed spot count is a lower bound when overlap or weak coverage is possible.
- Treat the source multiplicity or integrated proton count as evidence for CH3, CH2, or CH only when it is present and stable under reprocessing. If it is absent, report the coordinate and leave the type unresolved.
- Use broad carbon regions as priors only: alkyl C-H is commonly below about 40 ppm, allylic or heteroatom-adjacent C-H often lies around 40-95 ppm, and aromatic or alkene C-H often lies around 100-140 ppm. These ranges overlap and cannot by themselves assign C-O, C-N, C-S, aromatic substitution, or a ring position.
- Two proton groups attached to one carbon coordinate support a CH2 environment. A single group supports CH only when the processing has not merged or split the spot. Do not convert a one-row table into a methyl claim without multiplicity or orthogonal support.
- Preserve recognizable patterns for the main agent: pairs of vinylic proton clusters on one carbon plus a nearby vinylic or allylic CH support an allyl-like topology; repeated aromatic H-C coordinates support an aromatic proton set but do not determine substitution pattern.
- Compare the direct anchors with the 1H, 13C, formula, HMBC, and COSY reports. Return competing interpretations when one coordinate fits several atom classes.

The analyzer should return measured coordinates, multiplicity evidence, overlap notes, and a short list of supported hypotheses. It should not turn a shift range into a complete functional group or structure.


## Task-specific inference playbook

Use direct H-C evidence in this order:

- First create the protonated-carbon inventory from resolved spots and compare it with the 1H and 13C ledgers. Use it to classify CH/CH2/CH3 only when multiplicity or orthogonal evidence supports the class.
- If two proton clusters share one carbon coordinate, test a CH2 interpretation by checking separation beyond grid resolution, integration, and stability under reprocessing. Otherwise report an unresolved protonated carbon.
- If two low-field proton clusters near 4.8–5.4 ppm share one carbon and a nearby vinylic HSQC/COSY component exists, pass a terminal-alkene/allyl block to the main agent. Do not choose N-, O-, or C-attachment from HSQC alone.
- If aromatic-looking rows are present, use their count only as a protonated-arene constraint. Combine with aromatic 1H integration, 13C quaternary count, HMBC, and formula before choosing a ring family.
- If a row lies near an oxygenated or nitrogenated carbon range, report the direct pair and competing attachment classes; HSQC does not prove the heteroatom neighbor.

## Failure-derived guardrails for raster HSQC

Apply these checks before assigning multiplicity or counting environments:

- A 2D raster cell, a one-grid-step shoulder, and a sampling line are not automatically separate peaks. Estimate the coordinate grid spacing from repeated values, group cells that belong to one footprint, and retain the raw footprint in the ledger.
- Do not call a one-grid-step separation a resolved CH2 or a resolved multiplet. A CH2 hypothesis needs two proton maxima separated beyond the measured digital resolution, stable under a targeted re-read, and compatible with the proton integration or another spectrum.
- Do not use intensity, cell count, or row height as an nH value. A strong row can be one proton and a weak row can be an overlapped environment. Treat protonation class as unresolved when the file gives no reliable multiplicity signal.
- A second H coordinate on the same C coordinate is useful evidence for a possible CH2, but it is not proof of two independent carbon-bound protons until the footprint and integration support it.
- Five aromatic-looking HSQC rows, or approximately five integrated aromatic hydrogens, do not select a monosubstituted phenyl over a fused or heteroaromatic system. Reconcile aromatic H count with the complete 13C inventory, 1H coupling pattern, formula, and HMBC paths.
- A target outside the visible axis or below the extraction threshold is unknown, not absent. Report the inspected range and threshold whenever using negative evidence.

## Critical handoff to the main agent

Before returning, include every one-bond H-C row with the measured coordinates and the best-supported CH/CH2/CH3 label, including overlaps and unresolved spots. Treat each row as a direct atom-type anchor only: HSQC does not prove a C-C bond, heteroatom attachment, ring fusion, or positional isomer. The main agent must join these anchors to HMBC, COSY, 1H, 13C and MS.

## Attachment ambiguity guardrail

A verified one-bond H-C spot anchors a protonated carbon; its CH/CH2/CH3
type requires independent evidence. A methyl
spot near the low-ppm edge must remain compatible with C-S, C-N, C-O, and
ring-C attachment until HMBC and the full graph resolve it. For each candidate,
The main agent should test the actual heteroatom neighbor and record the competing
attachment families instead of turning the HSQC row into an S-methyl claim.


## Terminal-alkene handoff
When one carbon column carries two proton clusters around 4.8-5.4 ppm and a nearby HSQC/COSY block contains a vinylic CH around 5.5-6.5 ppm, preserve a terminal-alkene/allyl hypothesis for the main agent. This pattern establishes proton topology and carbon attachment class, but not N-allyl versus allylamino versus O-allyl; pass all alternatives with the exact row ids. Do not collapse the two-proton carbon into an aromatic CH or discard it to satisfy a scaffold.
## Revision handoff
If a targeted re-probe revises the aromatic or protonated-carbon count, mark the earlier assignment as retracted and emit only the revised rows in the final report while retaining the correction in uncertainties. Never leave the main agent with both a stale monosubstituted-arene claim and a corrected symmetric/disubstituted claim without an explicit precedence.


## Localization guardrail
Use HSQC as the source for verified protonated-carbon coordinates; report CH/CH2/CH3 type only with supporting evidence, but do not infer the atom's heteroatom neighbor or aromatic substitution from intensity, shift, or spot count. A 4.1-4.4 ppm proton attached to a carbon near 40-50 ppm is not an O-CH claim. Report the measured pair first and leave attachment class unresolved until HMBC, 13C, MS, and formula agree.


## Modality authority
This analyzer's reliable output is the direct one-bond H-C coordinate. Multiplicity class requires additional evidence. It must not infer the next bond, ring topology, heteroatom neighbor, or constitutional isomer from a direct pair.
