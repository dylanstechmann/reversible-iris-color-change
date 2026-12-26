# Wave 29 native-recognition and preparation-attribution audit

## Scope and status

Additive local-only audit of committed Wave27/Wave28 artifacts. No docking, network access, Colab, new coordinates, structures, protonation, waters, candidate runs, or candidate promotion occurred. `native_gate_cleared=false` and `candidate_promotion_allowed=false`.

Distance contacts are not H-bond validation.

The pre-existing `2.0 A` symmetry-aware heavy-atom RMSD plus six `4.0 A` catalytic contact gate is unchanged and is neither relaxed nor used as H-bond validation.

## Native ligand recognition

| Target | Reference heavy atoms | Explicit-H model | PDBQT atoms | Net charge | N8 | N9 |
|---|---:|---|---:|---:|---|---|
| 7D2V | 28 | 45 total atoms; 17 hydrogens (28 heavy + 17 H) | 31 | 0.0 | heavy-reference SDF 8 (explicit-H model atom 8) -> serial 10 `NA` (-0.240), 0 polar H | heavy-reference SDF 9 (explicit-H model atom 9) -> serial 16 `N` (-0.369), polar H serials 19,20 |
| 7D5B | 28 | 45 total atoms; 17 hydrogens (28 heavy + 17 H) | 31 | 0.0 | heavy-reference SDF 8 (explicit-H model atom 8) -> serial 10 `NA` (-0.240), 0 polar H | heavy-reference SDF 9 (explicit-H model atom 9) -> serial 16 `N` (-0.369), polar H serials 19,20 |

The explicit-H SDF model has 45 total atoms; 17 hydrogens (28 heavy + 17 H). Its first 28 atoms are the heavy reference atoms in the same order; PDBQT serial-to-heavy-reference and serial-to-explicit-H mappings are reported separately.

The third PDBQT polar hydrogen is serial 24 mapped to explicit-H model atom 42 (explicit-H model parent atom 19; parent heavy-reference SDF atom 19).

## Water recognition in the deposited frame

| Target | Chain-A HOH O rows | Full occupancy | Partial excluded | Zero occupancy | Selected displaced (<=5.0 A) | Raw selection matches policy |
|---|---:|---:|---:|---:|---:|---|
| 7D2V | 231 | 231 | 0 | 0 | 9 | true |
| 7D5B | 355 | 342 | 13 | 0 | 12 | true |

Selected water IDs are listed in `audit.json` and `mode_water_diagnostics.json`; no water coordinates or water structures are written.

## Mode-water diagnostics

Unique retained modes audited: 1540 (7D2V 310; 7D5B 1230). 7D5B state counts: AA 311, AB 309, BA 304, BB 306.

The four Wave27 BACE2 AA runs (311 modes) are byte-identical aliases of the Wave28 AA archive and are not counted twice. Distances use minimum water-oxygen to 28-heavy-atom ligand distance in the deposited raw frame, with no alignment, thresholds, clash labels, pass/fail labels, filtering, or ranking.

## Catalytic contact distances (7D5B)

| State | N9-ASP241 OD1 | N9-ASP241 OD2 | N8-ASP48 OD1 | N9-ASP48 OD1 | N8-ASP48 OD2 | N9-ASP48 OD2 |
|---|---:|---:|---:|---:|---:|---:|
| AA | 3.0415 | 2.8443 | 3.6143 | 2.8933 | 2.7329 | 3.5091 |
| AB | 3.0415 | 2.8443 | 3.6143 | 2.8933 | 2.7329 | 3.5091 |
| BA | 3.0415 | 2.8443 | 3.6143 | 2.8933 | 2.7329 | 3.5091 |
| BB | 3.0415 | 2.8443 | 3.6143 | 2.8933 | 2.7329 | 3.5091 |

All four ASP contact atoms are retained deposited atoms with PDBQT type `OA`, zero attached hydrogens, occupancy `1.00`, and zero coordinate delta through selected, hydrogenated, and PDBQT forms. No donor/acceptor or H-bond validation is performed.

## Preparation attribution

Preparation counts and identities are derived independently from raw atom-keyed comparisons of each state's `selected_input.pdb`, `hydrogenated.pdb`, and receptor `.pdbqt`, not from ledger headers. All four 7D5B states give the same reconciliation: 2798 retained heavy + 6 moved heavy (>0.001 A) = 2804 selected heavy; the hydrogenated receptor adds 56 heavy atoms, split into 55 rebuilt heavy + 1 OXT (PRO:397:OXT), for 2860 receptor heavy atoms. The hydrogenated PDB contains 2784 added hydrogens; the receptor PDBQT totals 3453 atoms = 2860 heavy + 593 polar hydrogen. Raw-derived moved, rebuilt, and OXT identities and counts agree with the preparation ledgers.

Attribution uses the committed hydrogenated PDB coordinates and is not a gate: rebuilt `LEU:126:CD1` = 4.2707 A and `LEU:126:CD2` = 6.0145 A; rebuilt atoms within 4.5 A: LEU:126:CD1; within 8.0 A: LEU:126:CD1, LEU:126:CD2; closest moved atom `HIS:61:CE1` = 11.1990 A; OXT `PRO:397:OXT` = 23.7177 A. This is distance attribution only: no donor/acceptor or H-bond validation is implied, and no BACE1 per-atom repair claim is made.

## Preserved gaps and blockers

3 BACE2 gaps (16 residues; 104 heavy atoms; 97 attached hydrogens; 208 atom-anchor bounds) remain `UNKNOWN`; certified gaps = 0.

| Gap | Sequence | Classification | Heavy atoms | Attached H |
|---|---|---|---:|---:|
| A176-182 | PVAGSGT | UNKNOWN | 40 | 39 |
| A286-287 | SE | UNKNOWN | 15 | 12 |
| A323-329 | MGAGLNY | UNKNOWN | 49 | 46 |

Receptor-state source status remains `PREPARATION_BLOCKED` with `acceptance_passed=false` and 19 unresolved independent structural blockers. Diagnostic repair is not included as an independent blocker. The 19 blockers include BACE1 7D2V chain-A range `A157-168` (`INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE`; 4 BACE1 blockers in total) alongside 15 BACE2 blockers; the exact blocker identities are enforced against the policy hypothesis list.

## No-action boundary

`network_access=false`, `colab_allowed=false`, `docking_executed=false`, `candidate_runs=0`, `new_coordinates_generated=false`, `new_structures_written=false`, `protonated_structures_generated=false`, `water_structures_generated=false`, `candidate_promotion_allowed=false`, and `native_gate_cleared=false`. Historical Wave27/Wave28 dossiers and notebook pins were not modified.

## Offline verification

The standalone stdlib-only verifier is `analysis/verify_bace_wave29_native_recognition_audit.py`. It requires an externally pinned `receipt.json` SHA-256, independently recomputes all values from raw pinned inputs, enforces policy hypotheses, and rejects coordinate arrays, structure-file extensions, absolute paths, runtime identifiers, and claim drift.

The generator itself does not execute the standalone verifier, mutation self-test, deterministic regeneration, or relocation check, and `mutation_catalog.json` stores mutation cases only, not execution results. Separate harnesses execute those checks: the focused tests run deterministic regeneration into a temporary destination and a real relocated-archive verification using all 87 declared inputs; `--self-test` executes the mutation catalog; CI runs standalone pinned verification and the unified verifier. `verification.json` distinguishes these separately executed checks from generation-time checks.
