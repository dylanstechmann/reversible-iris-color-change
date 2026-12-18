# Wave 16 frozen contract: bounded ESMFold2-to-PyRosetta 66F refinement

Date: 2026-12-17. Branch: `wave16-esmfold2-refinement-2026-12-17` from base `91c6232f70b73dff0900518728f50de70a11be9a`.

## Authorization and boundary
User authorized bounded PyRosetta refinement plus independent validation as the next structural step explicitly named after Wave 15; this is modeling authorization for this bounded refinement packet only, not docking authorization. Docking is not authorized or executed; no candidate promotion. All existing scientific constraints are preserved: no clinical, affinity, selectivity, PK, safety, reversibility, dosing, or human-use claims; redocking gates are not relaxed; the 19 Wave13 blockers are preserved unless separately evidenced.

## Frozen inputs (exactly four)
- `7D2V_seed20261221` (7D2V BACE1, input seed 20261221): `analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/7D2V_seed20261221/prediction.cif` bytes 282103 sha256 `b8bdf68abac70379d2b905fc4b5df0ca0718478c246c16126bc071a7c10644a3`
- `7D5B_seed20261219` (7D5B BACE2, input seed 20261219): `analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/7D5B_seed20261219/prediction.cif` bytes 256597 sha256 `29ce77edc0fd34ee870c89b088b43e7ba9665d0471453c390a70e1b8facfcfad`
- `7D5B_seed20261220` (7D5B BACE2, input seed 20261220): `analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/7D5B_seed20261220/prediction.cif` bytes 256597 sha256 `b4a58c3a0fa6c9dab69eef4c1ceb5f0a0588a4079ea8b9674f99d4e5573c238c`
- `7D5B_seed20261221` (7D5B BACE2, input seed 20261221): `analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/7D5B_seed20261221/prediction.cif` bytes 256597 sha256 `8294656072da2ada3b3535fadacdf944d9b7729b66c0d9eb6bb7a902c415b939`

Excluded failed ESMFold2 slots: `7D2V_seed20261219` (technical failure) and `7D2V_seed20261220` (complete-but-unvalidated technical-failure CIF sha256 `5e2a73414f0c6bceba5be030b2091e8e2affff55640ac9458c63a8169b971e6c`); neither admitted and ESMFold2 failures are not retried.

## Cap, attempts, and resource limits
- Exactly four inputs; `attempts_per_slot=1`, `retries_allowed=false`, `retry_count=0`; at most four refined outputs.
- Global model cap 30; prior consumed 6; planned refinement slots 4; if all four attempted consumed total 10 and remaining global cap 20. Cap policy: Each attempted refinement slot consumes one of the remaining 24 model slots (prior consumed 6 of 30). A trial marked NOT_ATTEMPTED_TOTAL_BUDGET is not counted as attempted; all four BACE inputs must be attempted unless total budget exhausts. Consumed total = 6 + attempted refinement slots; remaining = 30 - consumed total. No silent skipping.
- Per trial: 900 s wall, RssAnon <=8 GiB, VmRSS <=12 GiB, RLIMIT_AS 32 GiB, 0.25 s polling, 30 s wall grace, 15 s memory grace. Total budget <=3600 s for four trials; exhaustion status is explicit `NOT_ATTEMPTED_TOTAL_BUDGET`.

## Frozen environment pins
- PyRosetta environment `/tmp/bace-provisioning-smoke-20261216T2140Z/pyrosetta-venv/bin/python`, version `2026.29+releasequarterly.80a0635615`; wheel sha256 `bf5a3efc48386e644b18ec0a02ed172fde6fa62da0a0c933c6ab61ad34b46aa0`; license snapshot sha256 `41de5b13b7ddb64fab2dda1cb45581b9d4c1ee6be7bd3ad90f562288bcdcffa1`; provisioning receipt sha256 `086db88487a6c093f2b8f4aefde66fd75b9bae6c9ced82e78af3b154e65858a8`. Existing non-commercial research provisioning only; no credentials exposed.
- CCTBX/MMTBX `/tmp/bace-provisioning-smoke-20261216T2140Z/cctbx-env`: cctbx-base/chem_data 2026.11, Reduce2 3.25.4, Probe2 4.13.0; independent of PyRosetta; package/reference hashes sha256 `50732c055a3e1f7964590f2ab1ea5295c77848e3e5e1378f3d464b7e529aee6a`; Reduce2 fail-closed.
- RDKit `/tmp/bace-esmfold2-provision-2026-12-17/env/esmfold2/bin/python` version 2026.09.3; mandatory independent recomputation.
- Single declared scorefunction `ref2015_cart.wts` (sha256 `b2105111afb6329c5e47cad04c24b0e33b9e498639befe664c849aaceda5d097`), coordinate_constraint weight 1.0.
- Ligand params generated deterministically in preflight from pinned `66F_ideal.sdf` (sha256 `4614289193213b63d06d31ccc99dfb17162622f5c3b27ea00b2e7208801fcd89`) and pinned CCD atom table (sha256 `abffc71befcfb52db4cdc26381f57b3d42db2e4dcac56a4aa00a562b66d55876`); neutral CCD protomer, 28 heavy + 17 H; expected isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`; REMAP_PDB_ATOM_NAMES removed.

## Frozen protocol
- Fixed seed 20261222; options `-mute all -constant_seed -jran 20261222 -detect_disulf false`.
- CIF load bridge: CCTBX iotbx.cif_as_pdb converts the ESMFold2 prediction.cif to input.pdb before PyRosetta pose_from_file; the CIF->PDB bridge output preserves atom names/elements/coordinates at 3 decimals.
- Pose load: PyRosetta Pose with custom residue type set loaded from 66F.params (no REMAP_PDB_ATOM_NAMES), -detect_disulf false; default full-atom residue types add standard protein hydrogens; the 66F residue type carries neutral CCD protomer 17 H.
- Explicit disulfide pairs (label numbering): BACE1 7D2V [[178, 382], [240, 405], [292, 342]]; BACE2 7D5B [[159, 359], [218, 383], [270, 319]]. Setup: For each declared pair, add DISULFIDE variant to both CYS residues then Conformation.add_disulfide_bond(a,b); verify is_disulfide_bond and partner mapping; no coordinate shift allowed on setup; no other CYS present.
- Unresolved regions: BACE1 auth157-168 (label 180-191); BACE2 auth176-182 (label 164-170, includes auth179-182 GSGT), auth286-287 (label 274-275), auth323-329 (label 311-317), terminal ALA398 (label 386).
- Restraints: protein backbone N/CA/C/O harmonic sd 0.5 A; all 28 ligand 66F heavy atoms sd 0.1 A; all input heavy atoms of unresolved regions sd 0.05 A; coordinate_constraint weight 1.0; no deposited-coordinate restraints.
- MoveMap: protein bb and chi true; ligand atom-level all atoms true.
- Minimizer: one MinMover apply, Cartesian true, `lbfgs_armijo_nonmonotone`, tolerance 0.01, max_iter 500; no FastRelax/repacking/docking/Cartesian ensemble expansion/loop rebuilding/ligand sampling or translation/protonation or tautomer changes.
- Output: authoritative `refined.cif` preserves the exact input heavy-atom inventory and 20-column schema (chain A 416/386 residues, 66F chain L 28 heavy atoms; no H/OXT); coordinates updated 3 decimals; original B-factor/pLDDT copied; original pLDDT/PAE remain linked and are not accuracy evidence; `ros_minimized_full.pdb` retains full-atom trace.
- Atom origins use versioned extension `wave16-refinement-origin-extension/1`: ESMFold2 predictions are `predicted_hypothesis`, refined/moved output heavy atoms are `relaxed`, Rosetta-added hydrogens are `H`; never relabel predictions `observed_deposited`.

## Mandatory preflight before four BACE trials
All preflight attempts are logged. Required demonstrations before BACE refinement: 66F params generation/chemistry, tiny non-BACE fixture (1CRN + 66F) load/inventory/disulfides/scoring/minimizer/output/readback, and read/score-only BACE1/BACE2 loads (via CCTBX iotbx.cif_as_pdb bridge), inventory, 66F identity, explicit disulfides, scoring. Any ligand-aware loading, identity, or disulfide failure stops before BACE refinement and yields a blocked preflight packet (no protein-only or ligand-silent refinement).

## Frozen paired independent validation
Identical paired CCTBX/MMTBX validation on every unrefined input and every refined output: topology, continuity, closure, anchors, bonds, angles, chirality, cis_trans_omega, ramachandran, rotamer, cbeta, all_atom_clashes, ligand, water, observed_predicted_displacement. Modern ramalyze, rotalyze, cbetadev, chiral_validation, omegalyze, cablam, rama_z, mp_geo, five-class combined restraints, Clashscore2 with `ignore_missing_restraints=False` and explicit fail-closed Reduce2 preflight; no legacy holton aggregate gate. Independent 66F CCTBX geostd geometry/chirality and RDKit isomeric identity. Report paired deltas, per-residue/loop drift, ligand RMSD/centroid shift, catalytic dyad/contact descriptors, pocket clashes. No selection by native RMSD, native contacts, confidence, or Rosetta score; geometry improvement is not experimental accuracy and cannot clear blockers; all four outputs retained.

## Required final flags
`docking_eligible=false`, `eligible_states=0`, `docking_executed=false`, `candidate_promotion_allowed=false`, all 19 Wave13 blockers retained (`resolved_count=0`), `synthetic_criterion_owner_approved=false`, unchanged redocking gates: seeds 20261215-20261218, <=2.0 A same-frame symmetry-aware exact-mapped native heavy-atom RMSD plus all required contacts on both targets; no model called docking-ready based only on minimization or confidence.


## Review revision 2 (2026-12-18; executed trial history preserved, no rerun)

- **BACE1 terminal tails:** deposited-unobserved label ranges 1-17 (auth -22..-6, sequence `GSHMLPRETDEEPEEPG`) and 409-416 (auth 386..393, sequence `IPQTDEST`) were omitted from the executed tighter unresolved-region restraint list. The executed tight unresolved set was only 7D2V label 180-191 and 7D5B label 164-170/274-275/311-317/386-386. BACE1 terminal tails received only the global backbone N/CA/C/O sd=0.5 A restraint (sidechains unrestrained). This is preserved as execution truth; terminal-tail drift is reported separately from loop drift with per-range all-atom and backbone maxima.
- **Ligand geometry is not clean:** residual 66F refined dihedral outliers (5,0,6,6) and planarity outliers (0,1,1,1) remain. Validator execution and topology/chirality identity checks are distinct from geometry cleanliness; paired bond/angle/dihedral/chirality/planarity counts are reported and residual histogram/planarity outliers remain an explicit blocker/limitation.
- **Preflight failure history:** attempt 1 had 3 failed checks (`tiny_preflight`, `bace_7D2V_read_score`, `bace_7D5B_read_score`) from one AtomID JSON serialization defect (private `_root` AtomID left in payload). Only `tiny_preflight` was post-minimization/output; both BACE read/score failures occurred at final serialization without minimization or coordinate output. Retained correction: pop `_root` before serialization; final preflight 14/14 passed.
- **mp_geo** outlier lines are split into bond and angle restraint class counts plus a named combined total (7D2V refined: 1 bond + 6 angle lines).
- **Complete raw validation evidence:** all 200 validation-indexed artifacts are committed under raw `validation/`.
- **OXT:** explicit terminal OXT atom records (full atom trace coordinates, origin label `non_input_terminal_atom`, excluded from refined.cif) are included in the atom-origin ledger.
