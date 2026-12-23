# Wave 13 — BACE receptor-state and completeness policy

## Status: PREPARATION_BLOCKED

This additive AI-assisted hobby-research dossier defines structural policy only. **Candidate local states: 4; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0.** No docking engine was invoked. Wave 12 remains historically `80 planned / 0 actual`; no executable 120/200-run matrix is introduced here.

There are **19 exact structural blocker records**. The retained Wave 12 PDB2PQR diagnostic is separate and contributes zero additional independent blockers.

## Raw completeness findings

- **7D2V:** 52 unobserved polymer heavy atoms across 15 partially observed chain-A residues; 37 wholly unobserved chain-A residues. Terminal segments are N-terminal A-22--6 expression tail and C-terminal A386-393; internal A157-168 remains blocking. Control-region partial blockers are A:LYS:9, A:GLN:73, A:GLU:310. Thus LYS9 and GLN73 are not the only inventoried defects: all 15 residues and 52 atoms are listed in `completeness_inventory.json`.
- **7D5B:** 55 unobserved polymer heavy atoms across 18 partially observed chain-A residues; 17 wholly unobserved chain-A residues. Internal gaps are A176-182, A286-287 and A323-329; C-terminal A398 is separate. Control-region partial blockers are A:ARG:28, A:TYR:63, A:LYS:86, A:GLN:89, A:GLU:122, A:LEU:126, A:LYS:130, A:THR:340. **LEU126 CD1/CD2 is restored to the blocker inventory.** GLU122 CD/OE1/OE2 and LYS130 NZ are blocking from observed control-box geometry, not from a hand-selected residue list. TYR63 and THR340 also enter through observed control-box geometry; ARG28 additionally has native contacts, LYS86 and GLN89 are in the flap.
- Missing atoms have no deposited coordinates and therefore no invented direct distances. Per-residue observed-heavy minima, observed-CA/centroid and observed-box records are explicitly labeled. Internal gaps record observed flanks/CA only; no distant-flank or contact-cutoff clearance is allowed. Conservative missing-segment envelopes and sensitivity controls are absent, so every internal gap remains blocking.

PDB2PQR's Wave 12 diagnostic added 53 heavy atoms: 52 correspond to the raw 7D2V deposited-unobserved partial-residue inventory and the other is synthetic terminal ASN385 OXT. It is not native and not an additional structural-defect count. No PDB2PQR/model-built/archived-alternate coordinate is admitted as native 66F-frame evidence.

## Altloc and native-contact controls

7D5B has **15 chain-A A/B altloc residues, 117 heavy-atom records per uniform state, 0 shared blank-altloc heavy atoms within those residues, complete expected atoms per state, and occupancy 0.5/0.5 throughout**. The 13 non-native-contact altloc residues are explicitly audited and remain unresolved; they are not called irrelevant. No coordinate averaging, alphabetical A promotion, 0.6/0.4 promotion, or matching-letter global-conformer inference is permitted.

ILE134 has 8 A-state and 1 B-state native-contact pairs; CD1–C3 minima are 3.6606/3.7172 A. THR245 has 14 pairs in each state, but equal counts are not equivalent chemistry: A uses CG2 with CG2–C20 minimum 3.3141 A; B uses OG1 with OG1–C20 minimum 3.4723 A.

The four local ILE134/THR245 combinations AA/AB/BA/BB have separate full native-contact and water-contact/clash inventories in `candidate-states/`. They are candidate deposited-altloc computational models, **not observed global conformers**, not all-A/all-B physical-coherence claims, and not eligible receptors.

## Water policy

- **7D2V:** 231 blank-altloc full-occupancy chain-A waters; 9 full-occupancy displacement records; 0 partial-occupancy waters.
- **7D5B:** 355 blank-altloc chain-A waters = 342 full occupancy + 13 occupancy 0.5. Partial residue IDs are exactly 501, 636, 684, 702, 756, 779, 798, 800, 801, 807, 821, 850, 854. The 12 full-occupancy displacement IDs are exactly 502, 534, 560, 571, 579, 580, 587, 648, 658, 727, 793, 797. Partial waters are excluded by full key in both candidate variants and never promoted to occupancy 1.0.
- **Xaperone:** chain D has 112 polymer residues, its separate deposited defects, and 180 waters. Target-only preparation excludes all chain-D polymer defects and waters.

Retained and displaced full-occupancy waters are separate sensitivity variants. Neither proves transferability. State-specific files retain exact water identities, occupancies, native-ligand contacts/clashes, candidate-receptor contacts/clashes, and retained/displaced/excluded membership.

## Admission and unchanged gates

Internal gaps, control-region partial residues, unresolved altloc chemistry/coherence and partial-water handling fail closed. Terminal tags/tails are classified separately rather than silently repaired or counted as internal gaps. Any future modeling must be separately labeled with an atom ledger, template provenance, multiple uncertainty states, geometry/clash checks, and unchanged redocking gates. Archived structures cannot silently supply native coordinates.

If docking later becomes eligible, every seed ([20261215, 20261216, 20261217, 20261218]) still requires a same-frame symmetry-aware exact-mapped native heavy-atom RMSD <=2.0 A and all required native catalytic contacts on both targets. No alignment, reference-pose substitution, all-seed relaxation, or affinity-as-pose-validation is allowed.

## Files, methods, and verification

- `policy.json`: explicit gap/altloc/water rules and claim boundaries.
- `completeness_inventory.json`: all partial atoms/residues, all gaps, observed geometry labels, and separate Xaperone defects.
- `altloc_inventory.json`, `native_contact_inventory.json`: all 15 altlocs and complete separate native-contact inventories.
- `water_policy.json`, `candidate-states/`: full water identities/variants and four state-specific audits.
- `blockers.json`, `candidate_state_index.json`, `run_manifest.json`: exact blockers, 4 candidates / 0 eligible / 0 executable / 0 actual.
- `diagnostic_repair.json`, `source_provenance.json`, `provenance/`: source/software pins, raw execution evidence and the separate 53=52+OXT diagnostic accounting.
- `receipt.json`: SHA-256 coverage for every generated file and analysis source.

Method context: wwPDB altloc/occupancy dictionary; qFit 3 (DOI 10.1002/pro.4001); correlated multiconformer discussion (eLife 90606); PDB2PQR official examples/algorithms; MODELLER missing-residue guidance; Fiser/Do/Sali (10.1110/ps.9.9.1753); Roberts/Mancera (10.1021/ci700285e); DockRMSD (10.1186/s13321-019-0362-7); PoseBusters (10.1039/D3SC04185A); MolProbity (10.1002/pro.3330). These citations do **not** validate these receptor states.

The standalone verifier independently reparses raw mmCIF and requires an external `--receipt-sha256`. Deterministic regeneration and adversarial tests cover deletion/substitution/truncation, A promotion, averaging, occupancy flips, LEU126 omission, whole-residue/zero occupancy, partial-water promotion, state-specific mutations, frame/reference substitution, stale success and contradictory counts.

**Claim boundary:** structural policy is defined. No docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen, or human/animal-use recommendation is established.
