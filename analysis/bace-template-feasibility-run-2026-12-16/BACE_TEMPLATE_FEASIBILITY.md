# Wave 14 — BACE template/model feasibility

## Status: TEMPLATE_FEASIBILITY_BLOCKED

This offline additive AI-assisted hobby-research dossier inventories template feasibility only. **Generated models: 0; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0; candidate promotions: 0.** No coordinate modeling, receptor repair, docking, network access, package installation, or new structure download occurred.

All **19 Wave 13 blockers remain independently unresolved**. Wave 11-13 artifacts and receipts are preserved byte-for-byte; unified `14/85/21` receipt accounting is unchanged.

## Raw-mmCIF template coverage (7D2V A157-168)

No complete local donor covers all 12 residues, and A161-165 LNQSE are unobserved in every same-target deposit. Target-numbered fragment coverage is: **7D5A 0/12; 7F1D A157 only; 7B1Q A157-160; 6JSN A157-158/A168 via A181-182/A192; 6PZ4 A157/A166-168 via A218/A227-229; 6EQM A167-168**. These fragments cannot be called a native loop. Complete-loop donor count: **0**.

## Raw-mmCIF template coverage (7D5B)

- **A176-182:** zero same-target residue coverage in 6JSZ, 7D5U and 7F1G; complete-segment donors: **0**.
- **A286-287:** one atom-complete candidate, 7D5U S286-E287. Its maximum B factor is **177.44 A^2** with 15 positive-occupancy atoms at B >= 80. The exact GX6/water/immediate-flank context is recorded, not omitted; this candidate is **unvalidated**, not native target geometry.
- **A323-329:** 6JSZ only Y329; 7D5U partial L327/N328 plus complete Y329; 7F1G none. A323-326 are absent everywhere local. Complete-segment donors: **0**.

## Atom-donation candidates

- **BACE1:** LYS9, GLN73 and GLU310 have complete standard heavy-atom sets in 6EQM and 6PZ4. 7B1Q also has complete sets, with LYS9 complete alternate A/B states requiring explicit altloc handling; GLN73 and GLU310 are blank-altloc complete. Other same-target structures are partial as independently derived, not assumed. These are atom-donation candidates only, never validated rotamers or target-native coordinates.
- **BACE2:** no complete same-target donor exists for ARG28, TYR63, LYS86, GLN89 or GLU122. LEU126 CD1/CD2 donors are 6JSZ and 7F1G; LYS130 NZ donor is 6JSZ; THR340 donors are 6JSZ, 7F1G and 7D5U. Every candidate still requires local fitting, multiple states, geometry/clash/contact/water review. Author residue numbers and short motifs alone are never mapping evidence.

## Conditional future modeling contract — not executed

Atom-level origins must distinguish `observed_deposited`, `observed_deposited_altloc`, `unobserved_not_modeled`, `modeled_loop`, `modeled_sidechain`, `template_derived`, `relaxed`, `synthetic` and `H`. Observed atoms remain fixed unless separately labeled; missing native distances are null. The conditional cap is two template lineages x three modeling seeds: **6 7D2V models plus 6 per 7D5B AA/AB/BA/BB state = absolute cap 30**, with no docking Cartesian expansion. All failures and model spread must be retained.

Serious loop/sidechain modeling and independent MolProbity/PHENIX-class geometry validation are required: topology, continuity, closure, anchors, bonds, angles, chirality, cis-trans, Ramachandran, rotamer, Cbeta, all-atom clashes, ligand, water and observed-displacement checks. Package installation alone cannot activate modeling. No validated modeling+independent-validation toolchain is provisioned for Wave 14. PDB2PQR repair/debump is not internal-loop modeling or independent validation; RDKit/Gemmi/ProDy/scipy are not substitutes; Vina/Meeko are not modelers. This is not an exhaustive claim about tools outside the inspected/provisioned environment.

## Deposited state references and unchanged gates

State-specific deposited 66F ligand/contact/water references remain separate for AA, AB, BA and BB. The pinned Wave 13 verifier independently revalidates all four native-contact and water semantics before these references are accepted. Modeled contacts are never native-contact recovery. The other 13 altlocs remain unresolved; partial waters are excluded by identity; template waters are never target-native. The unchanged future redocking gates are same-frame symmetry-aware exact-mapped heavy-atom RMSD <=2.0 A for every seed [20261215, 20261216, 20261217, 20261218], all required native catalytic contacts on both targets, and no alignment/reference substitution/seed relaxation/affinity-as-pose-validation.

## Dossier and verification

- `template_coverage_inventory.json`, `atom_donation_inventory.json`: exact per-residue, per-altloc, occupancy/B-factor and context inventories recomputed from all 11 pinned raw mmCIF files.
- `target_template_mappings.json`, `source_provenance.json`, `historical-preservation.json`: full-construct/entity mappings, hashes and unchanged Wave 11-13 evidence.
- `model_uncertainty_policy.json`, `toolchain_inventory.json`, `state_reference_policy.json`, `blockers.json`, `run_manifest.json`: conditional contract, inspected-tool boundary, state-specific references, 19 unresolved blockers and exact zero counts.
- `receipt.json`: complete output and analysis-source hashes. The standalone verifier independently reparses raw structures and requires an external receipt SHA-256. Generation is standard-library/no-site-packages deterministic, validates disjoint output paths, stages in a sibling directory, and atomically replaces only a validated Wave 14 dossier. Adversarial tests cover mapping, occupancy, altloc, high-B/context, native-relabeling, coordinated Wave 13 state substitution, stale success, gate drift, safe output and clean regeneration.

**Claim boundary:** template feasibility is blocked. No models, eligible states, docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.
