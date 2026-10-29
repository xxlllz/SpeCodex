# HMBC long-range H-C correlation ledger — detailed reference

Read the section you need when SKILL.md points here or a signal is ambiguous.
Raw-processing steps live in SKILL.md section 1 and scripts/.

## Interpretation and useful inference

Use HMBC rows as graph-path evidence after the raw cells have been clustered. The useful product is a complete row-level path ledger, not a prose list of functional groups.

- A proton-to-carbon row supports a possible two- or three-bond path. It does not prove the exact bond order, distance, atom identity, or a direct C-C bond.
- Rows to carbonyl-region or quaternary-region targets are valuable anchors for connecting protonated fragments to non-protonated carbons. Compare each target against the 13C ledger and formula before calling it a carbonyl, heteroaryl ipso carbon, heteroatom-bearing carbon, or ring junction.
- Use direct HSQC anchors first when proposing paths from a proton to a carbon. A candidate path that leaves several high-confidence HMBC rows unexplained is a concrete conflict; a missing row is unknown unless coverage was explicitly inspected.
- Similar H-C rows can represent one clustered target or nearby distinct targets. Keep the raw cells, cluster rule, centroid, intensity, and member count so the main agent can revisit the decision.
- Intensity and cell count are processing measurements. They are not bond-distance labels, confidence scores, atom counts, or proof that a stronger row is a shorter path.
- For regioisomers, compare the exact proton and carbon coordinates row by row. Keep at least two attachment families when the same rows support both, and state which row would distinguish them.

Return every retained target with a supported path hypothesis, alternative assignment when needed, and explicit unexplained or unresolved rows. Do not invent a complete connectivity map from HMBC alone.


## Task-specific inference playbook

Use HMBC as a path comparison tool:

- Start from HSQC-anchored protonated carbons, then ask which carbonyl, quaternary, or heteroaryl targets each proton can reach through a plausible two- or three-bond path. Record the path hypothesis and its alternatives.
- For a carbonyl-region target, distinguish ester, amide, aldehyde/ketone, and conjugated or heteroaryl alternatives with 13C, IR, formula, and the proton pattern. HMBC shift alone does not decide the class.
- For a 65–95 ppm target, compare C-O, C-N, sp, and other deshielded-carbon paths. Do not turn a proton-to-target row into an O-CH or N-CH assignment without HSQC and formula support.
- For regioisomers, build a row-by-row path table. A candidate that cannot explain a high-confidence row is a concrete conflict; a missing row is not a conflict unless the full relevant window was inspected.
- When several protons reach one target, first test whether the target is one clustered quaternary or carbonyl environment before interpreting the rows as several independent bonds.

## Failure-derived guardrails for HMBC raster interpretation

Use this sequence for every reported long-range target:

1. Verify that the reported center corresponds to literal raw cells or a documented cluster of raw cells. A weighted center interpolated between grid rows is a derived coordinate, not a measured row; keep the source cells and do not describe it as an exact observation.
2. Collapse Gaussian lobes, mirror-like satellites, and adjacent grid rows into one correlation center when they share one measured H/C footprint. Count chemical centers, not non-zero pixels. Preserve the raw-cell count separately.
3. Distinguish H-column overlap from distinct proton environments. If two H centers fall inside the same multiplet or raster envelope, report one unresolved H region with alternatives rather than multiplying the number of correlations.
4. Treat 2J/3J as unresolved unless the acquisition or an orthogonal assignment establishes the distance. A long-range row supports a possible path, not a bond-distance label.
5. Treat 155–175 ppm targets as ambiguous carbon-region evidence. A target there may be carbonyl, heteroaryl, or heteroatom-substituted ipso carbon. Do not call it C=O from HMBC shift alone; require a compatible 13C observation or independent 1H/MS/IR evidence.
6. Treat 65–95 ppm targets as overlapping C-O, C-N, sp, and other deshielded carbon possibilities. A proton reaching one of these targets does not prove an O-CH or N-CH assignment.
7. Do not convert a target hit by several protons into a direct bond, a ring junction, or an atom identity. Compare the possible two- and three-bond paths against HSQC, 13C, formula, and valence at the main agent.
8. Use negative evidence only after scanning the full relevant H and C ranges. A missing row in a capped or incomplete region cannot reject a candidate.

The final HMBC ledger should contain literal source rows, clustered centers, cluster membership, unresolved distance, and a separate interpretation field. It must never report a large pixel count as a large number of chemical correlations.

## Critical handoff to the main agent

Before returning, preserve the full H-to-C correlation ledger, including weak or nearby targets, and attach only a hypothesis for 2J/3J distance. Mark whether a target is independently anchored, protonated, or unresolved. HMBC supports graph paths and quaternary connections; one row never proves a direct bond or a unique regioisomer, and missing coverage never refutes a bond.

## Candidate rejection guardrail

Use every preserved H-to-C row when comparing topology families. A candidate
that leaves a high-confidence row outside any plausible two- or three-bond path
must be marked as a concrete conflict and normally rejected. Do not erase or
call a row a raster artefact unless the report source, coordinate tolerance, or
another measured observation provides explicit counterevidence. HMBC cannot
alone prove a unique bond, but it can expose a candidate family that cannot
explain the observed path.


## Positional-isomer handoff
For regioisomeric candidates, require a row-by-row HMBC path comparison. A candidate may not win because it has the same formula, ring count, or broad functional groups; it must explain which proton reaches each high-confidence quaternary or heteroatom-bearing carbon and which alternative path fails. Preserve at least two positional families when the same shift-only evidence supports both, then use the exact H-C rows and independent HSQC anchors to rank them.
## Revision handoff
When a targeted column dump retracts an earlier carbonyl count or positional hypothesis, label the old claim as retracted and make the corrected row set authoritative. The main agent must use the latest row-by-row paths, including negative-path evidence, when ranking N/C attachment and regioisomer candidates.


## Raster and localization guardrail
Cluster adjacent raster cells and weak shoulders into one carbon target when they share a chemical-shift window; do not inflate the carbon count by treating grid companions as distinct carbons. Reconcile target columns against the 13C list before calling them distinct environments. HMBC supports a long-range H-to-C path, not an O-CH/O-C=O assignment: never label a protonated group as oxygenated from a shift or one correlation alone; HSQC and formula must support it. Keep raw rows in the ledger but separate clustered targets from raw pixels.


## Modality authority
This analyzer's reliable output is a verified long-range H-C row and its uncertainty. It must not convert a row into a unique bond, oxygen/nitrogen assignment, or complete connectivity map; the main agent joins paths across modalities.
