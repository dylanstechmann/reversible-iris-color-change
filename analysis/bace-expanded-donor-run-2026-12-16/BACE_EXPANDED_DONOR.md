# Wave 15 — Expanded BACE donor evidence

## Status: EXPANDED_DONOR_MODELING_BLOCKED

This additive AI-assisted hobby-research packet inventories eight additional public raw mmCIF deposits outside the prior 11-structure corpus. **Generated models: 0; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0; candidate promotion: false; donor atoms copied into target models: 0.** No coordinate generation, receptor repair, donor-coordinate transfer, native-contact recovery inference, or docking occurred.

All **19 Wave 13 blockers remain independently unresolved**. Wave 13/14 manifests, receipts, artifact trees and modeling gates are pinned and unchanged. Atom-complete deposited coordinates are evidence of local atom coverage only, **not validated native-like templates**.

## 7D2V A157-168 expanded coverage

- **7MYI (1.25 A, ZQS/compound #6):** A/B157-168 each contain all standard heavy atoms for all 12 residues, including complete GLN163, at unit occupancy and with observed immediate flanks. This does not validate loop geometry in 7D2V.
- **7MYR (1.72 A, ZRD/compound #18) and 1FKN (1.90 A, 1OL inhibitor):** each independently contains complete A/B157-168 copies. Exact label/author maps, occupancies, altlocs, B factors and flanks are recomputed in `expanded_donor_coverage.json`.
- **5HU1 (1.50 A, 66F/verubecestat):** A/B author-numbered 218-229 map to target A157-168 by full-construct alignment. Both copies retain 11 atom-complete residues but GLN163-equivalent author GLN224 contains only N/CA/C/O/CB; **CD, CG, OE1 and NE2 remain unobserved**. Its GLN maximum deposited-heavy-atom B factor is 33.20 A^2. It is not a complete 66F-complex loop donor and no newer complete 66F complex is claimed.

## 7D5B expanded coverage

- **A176-182:** 4BFB A/B contain complete P176/V177/A178 only; G179/S180/G181/T182 are absent. 3ZKM, 3ZKN and 7N4N have no mapped segment residues. **A179-182 remain unobserved across every inspected expanded donor chain.**
- **A286-287:** 3ZKM and 3ZKN each contain complete A/B S286-E287. In 3ZKM, GLU287 has complete A and B alternate states at 0.50 occupancy each; no cross-altloc union is used. 4BFB also contains complete A/B copies (chain A deposited at 0.50 occupancy); 7N4N has neither residue. Half occupancy is recorded exactly and is neither promoted nor interpreted as validation. 4BFB chain-B S286/E287 are high-B donor-quality limited (SER286 Bmax 86.34 A^2, GLU287 Bmax 79.40 A^2; five atoms with B >= 80 A^2), which does not change the atom-completeness inventory.
- **A323-329:** 3ZKM, 3ZKN and 4BFB each contain complete A/B323-329. 7N4N contains only complete A Y329; M323/G324/A325/G326/L327/N328 remain absent. These coordinates remain donor-state-specific.

## Metadata, helper and state context

The eight hash-pinned RCSB files, exact URLs, UTC retrieval records, current mmCIF revision histories, accession titles, resolutions, mutation/expression-tag records, ligand inventories, helper chains and raw hashes are in `source_provenance.json`; no retrieval failed and the failure-retention policy records any future failed or partial retrieval rather than omitting it. Fab contexts (3ZKM/3ZKN), Xaperone contexts (4BFB/7N4N), inhibitor/apo and chain asymmetry are retained rather than normalized away. Waters, ligand poses, helper-induced conformational effects and alternate states remain unresolved blockers; no donor water or contact is target-native.

## Modeling and activation remain blocked

The Wave 14 atom-origin ledger and conditional contract are retained without expansion: serious loop and sidechain modeling plus independent MolProbity/PHENIX-class validation remain mandatory for topology, continuity, closure, anchors, bonds, angles, chirality, cis-trans, Ramachandran, rotamer, Cbeta, all-atom clashes, ligand, water and observed-displacement checks. **The validated modeler + independent-validator activation gate is not satisfied.** Package availability alone cannot activate modeling. The conditional cap remains 30 models, with all failures and model spread retained and no docking Cartesian expansion.

## Dossier and verification

`target_template_mappings.json` records full-construct Needleman-Wunsch maps and per-chain label/author identities. `expanded_donor_coverage.json` independently enumerates 29 donor-chain/region records with per-residue altloc completeness, zero occupancy, exact B-factor summaries and observed flanks. `model_uncertainty_policy.json`, `blockers.json`, `run_manifest.json` and `raw_outputs/no_models_or_docking.json` preserve every modeling, water/state and no-run boundary. `historical-preservation.json` carries Wave 11-14 tree pins and pinned Wave 13/14 semantic verification.

The standard-library generator is offline and deterministic; the standalone verifier independently reparses every target and expanded raw mmCIF, recomputes all mappings and coverage, requires an external receipt SHA-256, and rejects accession/hash/context/coverage substitutions, raw or metadata tampering, truncated outputs and contradictory success/model/docking claims. Focused adversarial tests include clean no-site-packages regeneration and immutable-history checks.

**Claim boundary:** expanded donor modeling is blocked. No donor atoms were copied, no native contacts were recovered, and no models, eligible states, docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.
