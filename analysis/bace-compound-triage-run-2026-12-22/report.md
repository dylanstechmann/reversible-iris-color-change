# Wave 22 — BACE compound triage and Colab route

> **Historical native gate remains UNSATISFIED; the proxy redocking control failed.** The historical execution rule requires both targets and all seeds to pass; proxy redocking acceptance is `false`. All candidate screening, four-seed diagnostic repeatability and the assay calibration/control panel below were produced after this failed proxy control and are **`diagnostic_after_failed_proxy_control`**: `decision_grade=false`, `candidate_promotion_allowed=false`, `proxy_control_passed=false`, `historical_native_execution_rule_satisfied=false`, `candidate_proxy_results_decision_grade=false`. All 19 Wave13 blockers remain unresolved; no native gate was cleared. Vina scores are diagnostic scoring-function values, never measured affinity.

AI-assisted computational triage of existing SMILES-bearing inventories. No compound was purchased, no wet-lab assay was run, and no animal was used. Computation prioritizes compounds; it does not establish biological efficacy or animal dosing readiness.

**Registry counts:** 100 source rows -> 93 unique valid structures by full InChIKey; 7 duplicate rows; 0 missing/invalid rows; 72 docking-eligible; 21 excluded from docking. Library rows: 93.
**Docking-eligibility exclusions:** {"multicomponent_salt_no_silent_desalting": 2, "unspecified_stereochemistry": 19}.
**Historical Wave 12 count preserved unchanged:** 80 planned verubecestat native configurations / 0 actual native runs. New proxy-lane runs are counted separately.

## Source inventories and preservation

- `analysis/bace-pair-readiness-run-2026-12-15/ligand_identities.csv`: 14 rows, 14 valid rows, 0 duplicates, 0 missing/invalid; SHA-256 `ff68a42f4bf807894b251568231ea70837eba011238e087deed1d0bad43dc458`.
- `research/systemic-candidate-scout-2026-12-15/neighbor_inventory.csv`: 38 rows, 38 valid rows, 3 duplicates, 0 missing/invalid; SHA-256 `f462f58cf5265f12007eaef2102c789ac886c8acbcd3e1a99eb2178f761c7bbe`.
- `analysis/ocular-prodrug-library-2026-12-06/prodrug_library.csv`: 29 rows, 29 valid rows, 0 duplicates, 0 missing/invalid; SHA-256 `800defcb617c3322311fdee61b2e9684e07d2098b524004a2d2274436b66b51d`.
- `research/melanin-inhibition-theory-2026-12-06/candidates.csv`: 19 rows, 19 valid rows, 4 duplicates, 0 missing/invalid; SHA-256 `138df9bfa32249cff50546f83b5af787049e7ada4f99d178211dac5dfc98ab40`.

Original SMILES, source row numbers and source names are preserved in `candidate_library.csv`. No silent desalting, protonation/tautomer enumeration, stereo assignment, or biological-activity inheritance between structural neighbors was performed. Multi-component salts and unspecified-stereo structures are retained in the library but excluded from docking with explicit reasons.

## Ranking policy (predeclared before docking outcomes)

Property triage score: `round(pains_alerts*1.0 + brenk_alerts*0.25 + (1.0 - bace_ref_max_tanimoto)*0.75 + ophthalmic_envelope_dist*0.20 + (0.0 if lipinski_veber_like_pass else 1.0)*0.15 + max(0, rotatable_bonds - 8)*0.10 + max(0, heavy_atom_count - 35)*0.05 + abs(formal_charge)*0.10, 6)`. Ties: property score, full InChIKey, registry id. Screening cap `12`, four-seed diagnostic repeatability cap `4`, calibration-panel cap `4`. Screening selection requires `docking_eligible=true`; procurement/panel selection requires `pains_alerts=0` on both docked and fallback paths.

The BACE-reference Tanimoto term is a structural-context heuristic only and never an activity inheritance claim. Vina scoring-function values in the proxy lane are not measured affinity and are never used alone for promotion.

## Duplicates excluded

| Duplicate source row | Name | Kept registry id | Kept source | InChIKey |
|---|---|---|---|---|
| systemic_neighbor_inventory:2 | Lanabecestat | BCT0008 | bace_pair_ligand_identities:9 | `WKDNQONLGXOZRG-BOPKNSRXSA-N` |
| systemic_neighbor_inventory:5 | CID 57387166 | BCT0013 | bace_pair_ligand_identities:14 | `OYVJXWZSTBCONR-UHFFFAOYSA-N` |
| systemic_neighbor_inventory:12 | CID 67979311 | BCT0014 | bace_pair_ligand_identities:15 | `YTYDNLGBBFZDFG-UHFFFAOYSA-N` |
| melanin_inhibition_candidates:2 | thiamidol | BCT0052 | ocular_prodrug_library:4 | `WIDNAJNXDPHROL-UHFFFAOYSA-N` |
| melanin_inhibition_candidates:3 | 4-butylresorcinol | BCT0054 | ocular_prodrug_library:6 | `CSHZYWUPJWVTMQ-UHFFFAOYSA-N` |
| melanin_inhibition_candidates:8 | thiamidol_diacetate | BCT0055 | ocular_prodrug_library:7 | `YCGUJGPYJJFESN-UHFFFAOYSA-N` |
| melanin_inhibition_candidates:9 | thiamidol_dipivalate | BCT0058 | ocular_prodrug_library:10 | `KDMOGEJKYVZURH-UHFFFAOYSA-N` |

## Property-ranked library and docking screening selection

Top 15 valid structures in property-triage order:

| Rank | Registry | Source name | Inventory | Score | MW | cLogP | TPSA | PAINS | BRENK | BACE-ref Tanimoto | Docking eligible | Screening selected |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| 1 | BCT0004 | compound6 | bace_pair_ligand_identities | 0.156068 | 434.468 | 3.248 | 98.830 | 0 | 0 | 1.0000 (compound6) | true | true |
| 2 | BCT0005 | NB-360 | bace_pair_ligand_identities | 0.262387 | 449.408 | 3.577 | 113.390 | 0 | 0 | 1.0000 (NB-360) | true | true |
| 3 | BCT0001 | verubecestat | bace_pair_ligand_identities | 0.489831 | 409.418 | 1.417 | 117.750 | 0 | 0 | 1.0000 (verubecestat) | true | true |
| 4 | BCT0003 | compound7 | bace_pair_ligand_identities | 0.519885 | 453.424 | 3.324 | 113.390 | 0 | 1 | 1.0000 (compound7) | true | true |
| 5 | BCT0007 | CNP520 | bace_pair_ligand_identities | 0.533772 | 513.801 | 4.464 | 102.490 | 0 | 0 | 1.0000 (CNP520) | true | true |
| 6 | BCT0006 | AM-6494 | bace_pair_ligand_identities | 0.580755 | 473.505 | 2.701 | 111.720 | 0 | 1 | 1.0000 (AM-6494) | true | true |
| 7 | BCT0002 | compound22 | bace_pair_ligand_identities | 0.681629 | 511.576 | 2.646 | 136.630 | 0 | 0 | 1.0000 (compound22) | true | true |
| 8 | BCT0018 | CHEMBL5952724 | systemic_neighbor_inventory | 0.721642 | 378.451 | 3.695 | 73.390 | 0 | 0 | 0.1889 (verubecestat) | false | false |
| 9 | BCT0019 | CID 137641085 | systemic_neighbor_inventory | 0.758598 | 365.473 | 3.420 | 69.730 | 0 | 0 | 0.1845 (compound7) | false | false |
| 10 | BCT0061 | thiamidol_bis_dimethyl_carbamate | ocular_prodrug_library | 0.782978 | 420.491 | 3.525 | 101.070 | 0 | 0 | 0.1429 (compound22) | true | true |
| 11 | BCT0009 | PF-06751979 | bace_pair_ligand_identities | 0.813534 | 455.512 | 3.074 | 111.720 | 0 | 0 | 0.2800 (compound6) | true | true |
| 12 | BCT0021 | CID 57385372 | systemic_neighbor_inventory | 0.842903 | 408.933 | 4.518 | 72.860 | 0 | 0 | 0.1868 (verubecestat) | false | false |
| 13 | BCT0073 | kt939_bis_dimethyl_carbamate | ocular_prodrug_library | 0.880315 | 448.501 | 2.906 | 110.300 | 0 | 0 | 0.1837 (CNP520) | true | true |
| 14 | BCT0084 | thiamidol_cationic_amide | melanin_inhibition_candidates | 0.904443 | 321.402 | 2.502 | 85.690 | 0 | 0 | 0.1494 (verubecestat) | true | true |
| 15 | BCT0016 | CID 67979331 | systemic_neighbor_inventory | 0.922577 | 453.384 | 4.627 | 72.860 | 0 | 0 | 0.1596 (verubecestat) | false | false |

Screening selection (12 of cap 12): compound6 (BCT0004), NB-360 (BCT0005), verubecestat (BCT0001), compound7 (BCT0003), CNP520 (BCT0007), AM-6494 (BCT0006), compound22 (BCT0002), thiamidol_bis_dimethyl_carbamate (BCT0061), PF-06751979 (BCT0009), kt939_bis_dimethyl_carbamate (BCT0073), thiamidol_cationic_amide (BCT0084), Reticuline (BCT0049).

## Exploratory proxy docking lane (not validated native redocking)

The proxy lane explicitly uses repaired/proxy 7D2V/7D5B chain-A receptor states. All 19 Wave13 blockers, unmodeled gaps, 7D5B altloc A/B resolution and water choices remain limitations; `native_gate_cleared=false`. The lane is named `proxy_redocking` and is not `validated_native_redocking`. Required and native contact metrics are computed against the actual prepared proxy receptor heavy-atom coordinates (not raw mmCIF coordinates), with symmetry-aware maximization over the same ligand automorphisms used for RMSD.

### Proxy receptor preparation
- `7D2V` (BACE1): completed; raw `analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D2V.cif` SHA-256 `2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c`; selected heavy-atom rows 2935; altloc residues 0; PDB2PQR rebuilt heavy atoms (excluding OXT) 52; OXT added 1; hydrogens 2903; retained heavy atoms compared 2935; moved >0.001 A 8 (max 2.3919 A); receptor PDBQT atoms 3634. Waters excluded; gaps remain unmodeled; proxy repairs only.
- `7D5B` (BACE2): completed; raw `analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif` SHA-256 `0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f`; selected heavy-atom rows 2804; altloc residues 15; PDB2PQR rebuilt heavy atoms (excluding OXT) 55; OXT added 1; hydrogens 2784; retained heavy atoms compared 2804; moved >0.001 A 6 (max 2.4114 A); receptor PDBQT atoms 3453. Waters excluded; gaps remain unmodeled; proxy repairs only.

### Native-ligand proxy redocking control (66F)

Historical native execution rule: either-side failure => stop and do not interpret or promote candidates. Proxy control passed: `false`. Runs attempted/completed/failed: 8/8/0 (2 targets x 4 seeds; exhaustiveness 32, n_poses 40). Same-frame symmetry-aware heavy-atom RMSD cutoff 2.0 A; required catalytic contacts 6 per target at 4.0 A. Proxy acceptance under existing criteria: `false`; `historical_native_execution_rule_satisfied=false`; this never clears the native gate.

| Target | Runs completed | All seeds passed proxy criteria | Best RMSD (A) |
|---|---:|---|---:|
| 7D2V BACE1 | 4/4 | false | 1.0641 |
| 7D5B BACE2 | 4/4 | false | 0.9954 |

| Target | Seed | Modes | Best RMSD (A) | Required contacts (best-RMSD mode) | Passing modes | Proxy seed pass |
|---|---:|---:|---:|---:|---:|---|
| 7D2V | 20261215 | 40 | 1.0641 | 6/6 | 1 | true |
| 7D2V | 20261216 | 40 | 1.1006 | 5/6 | 0 | false |
| 7D2V | 20261217 | 40 | 1.1136 | 6/6 | 1 | true |
| 7D2V | 20261218 | 40 | 1.071 | 6/6 | 1 | true |
| 7D5B | 20261215 | 40 | 1.2209 | 5/6 | 0 | false |
| 7D5B | 20261216 | 40 | 0.9954 | 6/6 | 1 | true |
| 7D5B | 20261217 | 40 | 1.1243 | 1/6 | 0 | false |
| 7D5B | 20261218 | 39 | 1.1474 | 5/6 | 0 | false |

Per-seed detail is retained in `proxy_docking_results.json` with every mode, score, symmetry-aware RMSD, required-contact distance, native-contact recovery, reuse flag and pose SHA-256. All 64 retained pose sets were reused for this dossier rebuild; Vina was not executed during reuse, and per-run `reused_existing_pose=true` / `energies_unavailable_on_reuse=true` flags record that pose-total scores are derived from retained poses without inventing force-field components.

### Candidate proxy screening — DIAGNOSTIC ONLY after failed proxy control

Label: `exploratory_proxy_screening_diagnostic_after_failed_proxy_control_not_measured_affinity`; diagnostic status `diagnostic_after_failed_proxy_control`; `decision_grade=false`; `candidate_promotion_allowed=false`; `proxy_control_passed=false`; `historical_native_execution_rule_satisfied=false`; `candidate_proxy_results_decision_grade=false`.

Screening runs attempted/completed/failed: 24/24/0; compound count 12; seed 20261222.

| Registry | Name | BACE1 proxy Vina score | BACE2 proxy Vina score | BACE2-BACE1 delta | Diagnostic ranking score |
|---|---|---:|---:|---:|---:|
| BCT0004 | compound6 | -8.903 | -9.212 | -0.309 | 0.574268 |
| BCT0005 | NB-360 | -8.851 | -9.228 | -0.377 | 0.678187 |
| BCT0007 | CNP520 | -9.027 | -9.483 | -0.456 | 0.911322 |
| BCT0001 | verubecestat | -8.531 | -8.573 | -0.042 | 1.003881 |
| BCT0003 | compound7 | -9.736 | -8.836 | 0.9 | 1.129485 |
| BCT0002 | compound22 | -9.939 | -9.305 | 0.634 | 1.180979 |
| BCT0006 | AM-6494 | -10.099 | -8.51 | 1.589 | 1.342605 |
| BCT0009 | PF-06751979 | -8.212 | -8.101 | 0.111 | 1.415034 |
| BCT0061 | thiamidol_bis_dimethyl_carbamate | -6.857 | -7.236 | -0.379 | 1.497578 |
| BCT0073 | kt939_bis_dimethyl_carbamate | -7.063 | -7.422 | -0.359 | 1.567015 |
| BCT0049 | Reticuline | -7.833 | -7.698 | 0.135 | 1.601077 |
| BCT0084 | thiamidol_cationic_amide | -6.131 | -6.394 | -0.263 | 1.745343 |

### Four-seed diagnostic repeatability (cap 4; not validated confirmation)

Label: `exploratory_proxy_four_seed_diagnostic_repeatability_after_failed_proxy_control_not_measured_affinity`; prose name: four-seed diagnostic repeatability (not validated confirmation). Performed: `true`; runs attempted 32; diagnostic only after failed proxy control (`decision_grade=false`, `candidate_promotion_allowed=false`).

| Registry | Name | Seeds BACE1/BACE2 | Median BACE1 | Median BACE2 | Delta | Range | Diagnostic ranking score |
|---|---|---:|---:|---:|---:|---:|---:|
| BCT0004 | compound6 | 4/4 | -8.905 | -9.207 | -0.302 | 0.021 | 0.577043 |
| BCT0005 | NB-360 | 4/4 | -8.873 | -9.224 | -0.351 | 0.022 | 0.680987 |
| BCT0007 | CNP520 | 4/4 | -9.046 | -9.479 | -0.433 | 0.068 | 0.918797 |
| BCT0001 | verubecestat | 4/4 | -8.534 | -8.593 | -0.058 | 0.086 | 1.009556 |

New proxy-lane actual runs total: 64 attempted (64 completed, 0 failed); runs reused in final rebuild: 64; Vina runs executed in final rebuild: 0. Original observed toolchain: {"gemmi": "0.7.5", "meeko": "0.8.0", "pdb2pqr": "3.8.0", "rdkit": "2026.9.3", "vina": "1.2.7"}; current rebuild: {"actual_interpreter_patch_version_recorded_in": "noncanonical adjacent <dossier>.observed_runtime.json", "python_series_pin": "3.12", "receptor_preparation_tools_executed_in_this_rebuild": true, "reused_pose_runs_in_this_rebuild": 64, "vina_executed_for_pose_generation_in_this_rebuild": false, "vina_runs_executed_in_this_rebuild": 0}. Separate from historical Wave12 80 planned / 0 actual native runs.

## Assay calibration/control panel (previously procurement shortlist)

Evidence tier: `diagnostic_after_failed_proxy_control`. **No purchase was made.** This table is a **`assay_calibration_panel`** limited to purchase hypotheses for inexpensive biochemical assay calibration/controls; `commercial_availability_verified=false`, `vendor_quote_and_identity_purity_review_required=true`, `animal_ready=false`. It is not a set of new validated eye-drug candidates. All rows carry `diagnostic_status=diagnostic_after_failed_proxy_control`, `decision_grade=false`, `candidate_promotion_allowed=false`, `proxy_control_passed=false`, `historical_native_execution_rule_satisfied=false`, `candidate_proxy_results_decision_grade=false`.

| Rank | Registry | Name | Inventory | InChIKey | Score | Tier | Literature role | Purchase hypothesis |
|---:|---|---|---|---|---:|---|---|---|
| 1 | BCT0004 | compound6 | bace_pair_ligand_identities | `LQVIUEMPEFSVOL-CPRIZNHFSA-N` | 0.577043 | diagnostic_after_failed_proxy_control | exact paired BACE1/BACE2 structural control; no pigmentation role inferred | commercial purchase hypothesis for an inexpensive biochemical assay calibration/control panel (recombinant BACE2 concentration-response with BACE1 counter-screen); not animal-ready; not a validated eye-drug candidate |
| 2 | BCT0005 | NB-360 | bace_pair_ligand_identities | `BQFHTVUWPJXLOW-VQTJNVASSA-N` | 0.680987 | diagnostic_after_failed_proxy_control | literature dual BACE1/BACE2 inhibitor and PMEL/hair-depigmentation positive control | commercial purchase hypothesis for an inexpensive biochemical assay calibration/control panel (recombinant BACE2 concentration-response with BACE1 counter-screen); not animal-ready; not a validated eye-drug candidate |
| 3 | BCT0007 | CNP520 | bace_pair_ligand_identities | `PSBBWFNMHDUTRH-DLBZAZTESA-N` | 0.918797 | diagnostic_after_failed_proxy_control | BACE1-selective pigmentation-sparing comparator (umibecestat) | commercial purchase hypothesis for an inexpensive biochemical assay calibration/control panel (recombinant BACE2 concentration-response with BACE1 counter-screen); not animal-ready; not a validated eye-drug candidate |
| 4 | BCT0001 | verubecestat | bace_pair_ligand_identities | `YHYKUSGACIYRML-KRWDZBQOSA-N` | 1.009556 | diagnostic_after_failed_proxy_control | exact paired structural control; no selectivity inference from proxy scores | commercial purchase hypothesis for an inexpensive biochemical assay calibration/control panel (recombinant BACE2 concentration-response with BACE1 counter-screen); not animal-ready; not a validated eye-drug candidate |

## Laboratory handoff (separate receipted file)

See [`laboratory_handoff.md`](laboratory_handoff.md) for the low-budget staged sequence, literature roles, interpretation cautions and authoritative citations. No direct animal dosing is derived from computation. BCOP OECD TG437 and ICE TG438 are acute corneal irritation assays, not iris efficacy. Require qualified providers for human tissue and animal work.

## Staged handoff summary

1. **Vendor/QC:** identity, purity, certificates and quotes; no purchase made.
2. **Recombinant BACE2/BACE1 concentration-response:** plus interference/aggregation/aspartyl-protease controls; measured activity requires future assay.
3. **Pigmented-cell PMEL/melanin/viability/washout:** plus BACE2-dependence controls.
4. **Primary adult human iris stromal melanocytes or iris organ culture:** only after biochemical and cell signal; qualified providers/ethics required.
5. **Formulation/exposure/melanin-binding/ocular tolerance:** BCOP OECD TG437 and ICE TG438 are acute corneal irritation assays, not iris efficacy.
6. **IACUC-approved in vivo study with ARRIVE/3Rs:** only after earlier gates; species differences, slow/uncertain reversibility and gross iris color limitations apply. No animal dose or animal-ready claim.

## External model/resource state

- BioHub/CELLxGENE human iris expression evidence is reused only as committed transcript evidence (`analysis/bace-human-iris-expression-run-2026-12-17`); no new query was executed.
- Prior local BioHub ESMFold2 BACE hypotheses (`analysis/bace-esmfold2-hypotheses-run-2026-12-17`) are reused only as unvalidated structural hypotheses (4/6 successful models, 0 eligible receptor states); confidence is not accuracy.
- NVIDIA Boltz-2 and OMTx adapters exist in the sibling repository, but there is no saved live inference for this campaign and neither was executed by this wave. Predicted affinity is not measured. No credentials or sibling files were copied into this repository.

## Claim boundaries

No claim is made for biological efficacy, measured BACE inhibition/selectivity, PMEL, pigmentation, iris activity, reversibility, safety, animal dosing readiness, or clinical use. See `laboratory_handoff.md`, `external_resources.json`, `proxy_docking_results.json` and `receipt.json` for machine-readable claim flags and provenance.
