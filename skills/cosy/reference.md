# COSY H-H coupling ledger — detailed reference

Read the section you need when SKILL.md points here or a signal is ambiguous.
Raw-processing steps live in SKILL.md section 1 and scripts/.

## Interpretation and useful inference

Use the processed off-diagonal rows to build an undirected proton spin graph, while retaining the original directed measurements and diagonal rows.

- A verified off-diagonal edge supports coupling or a short proton-through-bond relationship. It does not assign carbon connectivity, heteroatom attachment, or a unique atom label.
- Remove diagonal rows from the edge graph but preserve them as an environment ledger. Merge mirror pairs into one edge only after confirming their coordinates within the observed tolerance.
- Connected components are the main useful inference. A contiguous component can support an alkyl chain, an allylic fragment, or an aromatic spin block; overlapping shifts and missing edges require alternative assignments.
- Two terminal-alkene proton environments connected to a vinylic or allylic proton support an allyl-like spin system. Keep N-allyl, O-allyl, allylamino, and ring-substituted attachment families open until HSQC, HMBC, formula, and 13C resolve the attachment.
- A same-carbon or geminal interpretation requires evidence beyond a large intensity or close coordinates. Use `unresolved` when the raw table cannot distinguish geminal from overlapping or mirror-related signals.
- A candidate that breaks several measured edges must be marked as a conflict in the main agent. A missing or weak edge is not proof that the corresponding bond is absent.

Return the full edge ledger, diagonal environment list, connected components, and partner alternatives. Do not replace measured rows with only a component name.


## Task-specific inference playbook

Use the proton spin graph for these cases:

- Build connected components only from off-diagonal edges between distinct diagonal centers. A component can support an alkyl, allylic, or aromatic spin block, but not a carbon or heteroatom assignment.
- If two terminal-alkene proton environments connect to a vinylic or allylic partner, pass an allyl-like spin system to the main agent and retain N-allyl, O-allyl, allylamino, and ring-substituted alternatives.
- If a candidate structure breaks multiple verified edges in one component, mark that as a concrete conflict. Do not erase an inconvenient edge merely because the candidate scaffold looks familiar.
- If a weak off-diagonal edge is separated from both diagonal envelopes and is reproduced symmetrically, keep it as a real candidate edge; if it lies inside one envelope or follows a fixed grid offset, classify it as unresolved raster structure.
- COSY cannot choose between positional isomers by itself. Use HMBC, HSQC, 13C, formula, and aromatic or alkene budgets to resolve the attachment.

## Failure-derived guardrails for COSY raster interpretation

Apply these checks before building the spin graph:

- First identify each diagonal multiplet envelope. Rows whose two coordinates remain inside the same envelope are self-correlation or raster structure, not edges between two proton environments.
- A candidate off-diagonal edge must connect two distinct diagonal centers and remain visible in a bounded cross-box after removing each center's own envelope. A row one or two grid steps from a diagonal center is not enough.
- Estimate the digital grid step explicitly. Uniform offsets such as 0.0235, 0.0470, or repeated multiples of one step are sampling structure unless a cross-box shows a separate center-to-center pattern. Do not turn grid spacing into a J value.
- Preserve mirror rows but collapse them to one undirected edge only after the two endpoints are distinct. A diagonal row is an environment, never an H-H coupling.
- Close proton centers whose multiplet envelopes overlap are not automatically coupled. When the envelope spans both centers, report unresolved overlap and do not create a spin edge.
- A weak edge should not be discarded solely for low intensity if it is separated from both diagonal envelopes and repeats symmetrically. Conversely, a strong row inside one envelope is not a real edge.
- An isolated proton is meaningful only after the full acquired axis and relevant partner windows have been inspected. If the axis is truncated, report the partner search as incomplete rather than claiming no coupling.
- COSY has two proton axes. It cannot directly assign a carbon, oxygen, nitrogen, ring position, or bond order. Use connected components as proton-path hypotheses and pass all alternatives to the main agent.

For each final edge record both endpoints, the diagonal-envelope bounds, the cross-box evidence, mirror status, and confidence. Keep unresolved and diagonal rows in separate arrays.

## Critical handoff to the main agent

Before returning, give the main agent the undirected off-diagonal spin graph, the diagonal environment list, geminal candidates, and connected components. Keep mirror rows, diagonal rows and off-diagonal couplings distinct. A coupled block supports a proton path, not a unique atom order or ring topology; preserve alternative assignments when shifts overlap or exchangeable signals are involved.

## Candidate rejection guardrail

Use the complete off-diagonal spin network to compare allyl and allylamino
families. COSY supports a proton path rather than a unique atom label, but a
candidate that requires breaking several measured coupled links must retain
that as an explicit conflict and lose rank. Do not dismiss an inconvenient
coupling as a raster artefact without a measured overlap or extraction reason.


## Allyl spin-system handoff
A connected COSY component containing two terminal-alkene protons and a vinylic/allylic partner must be passed to the main agent as an allyl-like spin system. A candidate that breaks multiple verified edges must lose rank or record numeric counterevidence. COSY does not choose the heteroatom attachment, so retain N-allyl, allylamino, O-allyl, and ring-substituted families until HSQC/HMBC resolves them.


## Modality authority
This analyzer's reliable output is the verified H-H edge list, geminal candidates, and connected proton spin components. It must not assign carbon connectivity, heteroatom attachment, ring topology, or a complete structure.
