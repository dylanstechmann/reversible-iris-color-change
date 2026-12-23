# Wave 12 — verubecestat native redocking (AI-assisted hobby research)

## Outcome: fail closed before docking

**Actual Vina docking runs: 0.** AutoDock Vina 1.2.7 / Meeko 0.8.0 were installed and interface-probed locally, but the structural gate stopped execution. No docking score, mode, contact recovery, or RMSD result is reported.

There are **12 exact blocker records**. Wholly unmodelled internal chain gaps are fail-closed: 7D2V A157-168; 7D5B A176-182; 7D5B A286-287; 7D5B A323-329. Declared loop-range completeness additionally identifies 7D2V LYS A9 (CG, CD, CE, NZ). Existing missing-heavy-atom blockers remain 7D2V GLN A73 (CB, CG, CD, OE1, NE2) and 7D5B ARG A28 (CZ, NE, NH1, NH2), LYS A86 (CE, NZ), GLN A89 (CG, CD, OE1, NE2). Separately, 7D5B ILE A134 and THR A245 each have complete A/B altlocs at 0.5/0.5 with direct native contacts: ILE A 134; THR A 245. A and B contact inventories are complete and separately keyed; shared blank-altloc atoms appear in each state inventory. No averaging or alphabetical A promotion is allowed, and the preparation reference remains unresolved.

PDB2PQR 3.8.0 attempted to rebuild GLN73 and 52 other heavy atoms during a retained BACE1 diagnostic. Modelled/homology repair is not allowed, so the diagnostic PDB/PQR was not accepted and no Vina run used it. BACE2 receptor preparation was not advanced after the gate failure.

## Scope and controls

Only verubecestat (CCD 66F; isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`) on BACE1 7D2V and BACE2 7D5B was in scope. Both native SDFs retained one deposited conformer, exact identity and deposited coordinate hashes. Hydrogenation added only hydrogens. Both PDBQTs passed embedded-SMILES/index-map, 31-atom/28-heavy+3-polar-H, ROOT/ENDROOT, three-BRANCH/ENDBRANCH, TORSDOF 3, exact input-index atom-type/coordinate and Meeko 45-atom SDF export/InChIKey/heavy-coordinate checks. SMILES IDX is validated as SMILES-index to PDBQT-index chemical/bond mapping, and H PARENT as parent-SMILES-index to PDBQT-hydrogen mapping against native N-H bonds. Every verifier invocation freshly reruns mk_export in a temporary directory and compares all native heavy coordinates, polar-H coordinates, exact exported atom/bond order, elements and stereo against the native input and retained export. They are diagnostic validated artifacts, not docking-ready receptors or an executed docking result. No other ligand/target was docked and no candidate was promoted.

The predeclared, non-owner-approved acceptance contract remains every seed with a same-frame symmetry-aware heavy-atom RMSD <=2.0 A mode and all required native catalytic-Asp contacts on both targets. Affinity scores are not pose validation. No RMSD, fitting, alignment, reference substitution, or success claim was made.

## Preparation and water variants

Five exact catalytic protonation states per target were defined, with two water states each. Unique full-key water identities are chain/resname/resseq/atom/altloc keys; duplicate oxygen/residue/altloc records are rejected. For 7D2V there are 9 displaced / 231 total chain-A waters; for 7D5B, 12 displaced / 355 total. Exact unique IDs are in `receptor_preparation.json`.

For 7D5B, chain D is deposited Xaperone (112 polymer residues) with 180 chain-D waters. Target-only preparation excludes Xaperone, its waters, 66F, ions and other heteroatoms. Xaperone is neither the target nor verubecestat.

Both boxes are cubic 26.0 A, centered on each native ligand all-heavy-atom centroid in its own deposited frame. Seeds remain [20261215, 20261216, 20261217, 20261218]; exhaustiveness 32, num_modes 40 and one CPU per run were predeclared. Five protonation states x two water states x four seeds x two targets gives 80 planned runs; **0 were executed**. No settings were reduced.

## Files and provenance

- `native_contacts.json` and `native-contact-reports/`: separate full A/B native contact inventories, shared blank-altloc atoms in each state, exact catalytic pairs and the same-frame RMSD contract.
- `receptor_preparation.json`: declared sequence-range completeness, chain gaps, exact altloc audit, Xaperone, protonation and unique water-ID variants.
- `ligand_preparation.json` and `prepared_ligand/`: native identity, PDBQT topology/index mapping and SDF roundtrip validation.
- `box_definitions.json`: exact centers and equal dimensions.
- `run_manifest.json` and `blockers.json`: identical ordered blocker lists, planned/actual counts and settings.
- `prepared_receptors/diagnostic/`: parsed but non-accepted PDB2PQR diagnostic artifacts.
- `provenance/`: exact versions, package hashes, commands and failures/logs; `scientific-driver-execution.log` is semantic zero-run evidence.
- `raw_outputs/no_docking_runs.json`: explicit absence of modes, scores and RMSD values with all blocker codes.

The production verifier CLI requires a receipt SHA-256 pin. The separate CI workflow carries the final literal release pin; in-process no-pin verification is only for temporary mutation tests.

This is a computational structural-control dossier only. It makes no affinity/selectivity, PMEL, pigmentation, iris, safety, oral-activity, dosing, regimen, human-use, animal-use or clinical claim.
