# Wave 12 — verubecestat native redocking (AI-assisted hobby research)

## Outcome: fail closed before docking

**Actual Vina docking runs: 0.** The exact native ligand PDBQT inputs were prepared, and AutoDock Vina 1.2.7 / Meeko 0.8.0 were installed and interface-probed locally, but the structural gate stopped execution. No docking score, mode, contact recovery, or RMSD result is reported.

The BACE1 blocker is **7D2V GLN A73**, a flap residue with deposited heavy atoms missing: CB, CD, CG, NE2, OE1. The BACE2 audit independently found unresolved **7D5B ARG A28** (native-contact residue; CZ, NE, NH1 and NH2 absent), **LYS A86** (flap; CE and NZ absent), and **GLN A89** (flap; CG, CD, OE1 and NE2 absent). Thus both deposited targets fail the gate. PDB2PQR 3.8.0 attempted to rebuild GLN73 and other missing heavy atoms during a retained BACE1 diagnostic preparation. Modelled/homology repair is not allowed, so that PQR/PDB was **not** accepted as a receptor and no Vina run used it. BACE2 receptor preparation was not advanced after the BACE1 either-side gate failure.

## Scope and controls

Only verubecestat (CCD 66F; isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`) on BACE1 7D2V and BACE2 7D5B was in scope. Both native SDFs retained one deposited conformer, exact identity and deposited coordinate hashes. Hydrogenation added only hydrogens; all 28 native heavy-atom coordinates per target were verified in the Meeko PDBQT inputs. No other ligand/target was docked and no candidate was promoted.

The predeclared, non-owner-approved acceptance contract remains every seed with a same-frame symmetry-aware heavy-atom RMSD <=2.0 A mode **and** all required native catalytic-Asp contacts on both targets. Affinity scores are not pose validation. No RMSD, fitting, alignment, reference substitution, or success claim was made.

## Preparation and water variants

Five exact catalytic protonation states per target were enumerated: both catalytic Asp residues deprotonated, plus each individual Asp monoprotonated separately at OD1 or OD2 with the other Asp deprotonated. Two water states were paired with each: all deposited target-chain A waters retained, or only native-ligand-proximal waters displaced using a 5.0 A rule. For 7D2V this defines 9 displaced / 231 total chain-A waters; for 7D5B, 12 displaced / 355 total. Exact IDs are in `receptor_preparation.json`.

For 7D5B, chain D is the deposited Xaperone (112 polymer residues) and chain D waters are separate. Target-only preparation excludes Xaperone, its waters, 66F, ions and other heteroatoms. Xaperone is neither the target nor verubecestat.

Both boxes are cubic 26.0 A, centered on each native ligand all-heavy-atom centroid in its own deposited frame. The four seeds remain [20261215, 20261216, 20261217, 20261218]; exhaustiveness 32, num_modes 40 and one CPU per run were predeclared. Five protonation states x two water states x four seeds x two targets gives 80 planned runs; **0 were executed** because the gate failed. No settings were reduced.

## Files and provenance

- `native_contacts.json`: exact native catalytic pairs, all 4.5 A native contact pairs, atom/residue IDs, distances and the same-frame RMSD contract.
- `receptor_preparation.json`: chain/construct/missing-residue/altloc audits, Xaperone handling, protonation and exact water-ID variants.
- `ligand_preparation.json` and `prepared_ligand/`: exact native input identities, hashes and PDBQT preparation records.
- `box_definitions.json`: realized target-defined centers and equal dimensions.
- `run_manifest.json` and `blockers.json`: planned/actual counts, settings, acceptance and precise blockers.
- `prepared_receptors/diagnostic/`: non-accepted PDB2PQR diagnostic artifacts; not docking receptors.
- `provenance/`: exact versions, package hashes, commands and complete installation/preparation failures/logs.
- `raw_outputs/no_docking_runs.json`: explicit absence of modes, scores and RMSD values.

This is a computational structural-control dossier only. It makes no affinity/selectivity, PMEL, pigmentation, iris, safety, oral-activity, dosing, regimen, human-use, animal-use or clinical claim.
