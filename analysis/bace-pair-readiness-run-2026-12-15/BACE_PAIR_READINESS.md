# BACE2/BACE1 paired structural readiness

**Additive zero-docking wave: 2026-12-15.** This dossier contains experimental coordinate assets, exact identity checks, native reference poses, and a fail-closed plan for a future redocking wave. It is outside the unified 14-run / 85-output / 21-input-pin numerical accounting.

## Assets

- **11 human experimental mmCIF structures:** four exact same-ligand BACE1/BACE2 pairs (eight entries) plus singleton BACE1 controls NB-360 (7B1Q), AM-6494 (6PZ4), and CNP520 (6EQM).
- **11 deposited-frame native ligand SDF poses:** coordinates were copied from model 1 of each raw mmCIF after altloc/occupancy selection. CCD ideal templates supplied bond orders and stereochemistry. No conformer was generated.
- **Four exact pairs:** verubecestat 7D2V/7D5B (66F), compound22 6JSN/6JSZ (C7O), compound7 7D5A/7D5U (GX6), and compound6 7F1D/7F1G (0QQ). The macrocycle 6NV7/6UJ1 was deliberately not used because its CCD identities and BACE2 mutation differ.
- **14 ligand identity rows:** exact pair ligands, singleton controls, identity-only and close-analog controls, and two provisional neighbors.

| Pair | Mechanism | BACE1 | BACE2 | Exact identity check |
|---|---|---|---|---|
| verubecestat / 66F | nonselective_native_redocking_reference | 7D2V | 7D5B | YHYKUSGACIYRML-KRWDZBQOSA-N == YHYKUSGACIYRML-KRWDZBQOSA-N |
| compound22 / C7O | flap | 6JSN | 6JSZ | DZTJZUAOGBUBNK-HXUWFJFHSA-N == DZTJZUAOGBUBNK-HXUWFJFHSA-N |
| compound7 / GX6 | S2prime-water | 7D5A | 7D5U | GBDJTQDCHCBNSY-HSZRJFAPSA-N == GBDJTQDCHCBNSY-HSZRJFAPSA-N |
| compound6 / 0QQ | 10s-loop | 7F1D | 7F1G | LQVIUEMPEFSVOL-CPRIZNHFSA-N == LQVIUEMPEFSVOL-CPRIZNHFSA-N |

Every raw entry, polymer/nonpolymer entity, UniProt mapping, mutation count, expression host, Xaperone status, resolution, primary citation, CCD InChIKey, native atom set, template identity, and output round-trip was checked. Details and raw/reference hashes are in `structure_inventory.csv` and `reference-poses/`.

## Control panel and unresolved blockers

- **Pigment-active:** NB-360 and lanabecestat are biological comparators, not evidence that a docking score predicts pigmentation.
- **Pigment-sparing:** AM-6494, PF-06751979, CNP520, and JNJ-67569762 retain their source-specific model and duration limits. BACE2-IN-1/3l is a BACE2-selective biochemical control only.
- **No native-pose reference here:** PF-06751979, lanabecestat, and BACE2-IN-1/3l. PF-06751979 CCDC 1829109 is a small-molecule record, not a BACE complex.
- **Stereo:** lanabecestat and provisional neighbors CID57387166/CID67979311 remain `not_docking_ready` because unspecified stereochemistry remains. No neighbor inherits properties, activity, exposure, safety, reversibility, or iris selectivity.
- **Close analogs:** JNJ-67569762/compound12 (7N66) and BACE2 compound36 (7N4N) are different ligands and are not forced into an exact pair.
- **Preparation:** receptor altlocs/missing residues, catalytic-Asp protonation, Xaperone, explicit waters, ligand protonation/tautomer states, and equivalent boxes remain prospective fail-closed checks.

## Next action

Run **paired verubecestat native redocking first**. Proceed to compound22/flap, compound7/S2prime-water, and compound6/10s-loop pairs only if verubecestat passes on **both** targets. The proposed synthetic criterion is native heavy-atom symmetry-aware RMSD **<=2.0 A plus required contact recovery on both targets for every seed**; it is not owner-approved. All modes and failures must be retained. Any identity, coordinate, preparation, or either-target validation failure stops the wave.

## Claims deliberately not made

`docking_executed=false`, `docking_ready=false`, and `candidate_promotion_allowed=false`. No docking score, affinity, BACE selectivity, PMEL, pigmentation, iris efficacy, safety, oral activity, dose, regimen, or human-use claim is made. Native coordinates and hashes establish archived structural identity and software reproducibility, not biological validity.

## Provenance

Research Desk campaign `347ec4c4709c4541adba587da4e78375` under blueprint `e76067b152af423186516d038575e59b`; workbench source commit `6b53ce26f09ffa2bb0719815104c24ed3e2c95d1`. The commit-safe Desk index covers all 31 runs: 22 searches (19 complete/3 partial) and nine complete compound runs. Selected sanitized raw artifacts preserve original and stored hashes separately. The source audit is summarized without host paths, credentials, or emails.
