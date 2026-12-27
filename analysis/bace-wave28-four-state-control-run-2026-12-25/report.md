# Wave28 four-state BACE2 native-ligand control

- Status: `four_state_control_completed_with_state_failures`
- AA reconstruction smoke byte-identical to pinned `acc58a5913d9f05c21ac310f315d80145e1905dbb151b9d2cec2bffe55d8aecc`: `true`.
- State/seed artifact runs folded into report: `16` (reused Wave27 AA `4`, new AB/BA/BB `12`).
- Produced/retained modes derived from artifacts: produced=`1230`, retained=`1230`, all_modes_retained=`true`.

## Derived per-state failure mechanisms from all retained modes

| State | Reused | Seeds passed | Modes produced | Modes retained | any_rmsd_le2 | any_all_six_contacts | any_joint | rmsd_capable_modes | contact_capable_modes | contact_capable_rmsd_range_angstrom | failure_mechanism |
|---|---|---|---|---|---|---|---|---|---|---|---|
| AA | true | 0/4 | 311 | 311 | true | false | false | 6 | 0 | null | contacts_incomplete_with_rmsd_capable_modes |
| AB | false | 0/4 | 309 | 309 | true | false | false | 4 | 0 | null | contacts_incomplete_with_rmsd_capable_modes |
| BA | false | 0/4 | 304 | 304 | true | false | false | 6 | 0 | null | contacts_incomplete_with_rmsd_capable_modes |
| BB | false | 0/4 | 306 | 306 | true | true | false | 8 | 4 | [3.9572, 4.2468] | rmsd_above_2A_with_contact_capable_modes |

- AA seed 20261215: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- AA seed 20261216: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- AA seed 20261217: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- AA seed 20261218: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- AB seed 20261215: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- AB seed 20261216: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- AB seed 20261217: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- AB seed 20261218: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- BA seed 20261215: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- BA seed 20261216: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=1; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- BA seed 20261217: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- BA seed 20261218: failure_mechanism=contacts_incomplete_with_rmsd_capable_modes; any_rmsd_le2=true; any_all_six_contacts=false; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=0; contact_capable_rmsd_range_angstrom=null
- BB seed 20261215: failure_mechanism=rmsd_above_2A_with_contact_capable_modes; any_rmsd_le2=true; any_all_six_contacts=true; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=1; contact_capable_rmsd_range_angstrom=[4.2239, 4.2239]
- BB seed 20261216: failure_mechanism=rmsd_above_2A_with_contact_capable_modes; any_rmsd_le2=true; any_all_six_contacts=true; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=1; contact_capable_rmsd_range_angstrom=[4.2468, 4.2468]
- BB seed 20261217: failure_mechanism=rmsd_above_2A_with_contact_capable_modes; any_rmsd_le2=true; any_all_six_contacts=true; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=1; contact_capable_rmsd_range_angstrom=[3.9572, 3.9572]
- BB seed 20261218: failure_mechanism=rmsd_above_2A_with_contact_capable_modes; any_rmsd_le2=true; any_all_six_contacts=true; any_joint=false; rmsd_capable_modes=2; contact_capable_modes=1; contact_capable_rmsd_range_angstrom=[3.9802, 3.9802]

Acceptance rule unchanged: at least one retained mode per state/seed with same-frame symmetry-aware heavy-atom RMSD <= 2.0 A and all six required catalytic contacts <= 4.0 A. Failure mechanisms above are derived from every retained mode; contact-capable mode counts and RMSD ranges are reported separately from best-RMSD modes.

## Preparation repair disclosure

- Local altloc selector: generated_coordinates=`false`, sidechain_invention=`false`; selector construction uses deposited state-selected altloc coordinates only.
- PDB2PQR proxy preparation repairs (policy disclosure): rebuilt_missing_heavy_atoms_excluding_oxt=`55`, moved_retained_heavy_atoms_gt_0.001A=`6`, added_oxt=`1`; per-state ledgers record exact rebuilt/moved atom lists.

## Resource and external-usage accounting

- Fresh owner-authorized pre-smoke baseline: `2217.78` compute units at `0` active assignments (observed `2026-12-25T08:28:28Z`).
- Prior external readings are preserved as `EXTERNAL_UNATTRIBUTED_NOT_WAVE28` in policy, blocker provenance (`provenance/blocker_preflight/`) and usage receipts: 2233.85 (EXTERNAL_UNATTRIBUTED_NOT_WAVE28), 2217.96 (EXTERNAL_UNATTRIBUTED_NOT_WAVE28), 2217.78 (EXTERNAL_UNATTRIBUTED_NOT_WAVE28).
- Wave28 usage derived from normalized records and raw usage outputs: total=`0.09` compute units; stage deltas: smoke=0.0, native_chunk1=0.03, native_chunk2=0.04, native_chunk3=0.02, retrieval_idle=0.0, post_run_balance=0.0; final_balance=`2217.69`; final_active_assignments=`0`.
- Caps unchanged: total=`50`, operational_stop=`45`, reserve_floor=`20` relative to the fresh baseline.
- Transient infrastructure failure declaration: state=`BA`, stage=`native_chunk2`, attempt=`1`, scientific_output_retained=`False`, retry_performed=`True`, identical_payload_required=`True`; raw failed/retry receipts are retained in `usage_receipts.json`.
- Privacy redaction ledger: `provenance/redaction_ledger.json`; raw remote zip retention manifest: `provenance/remote_zips/manifest.json`; review corrections ledger: `provenance/review_corrections.json`.

## Claim boundaries (derived from policy/claims)

- native_gate_cleared=`false`, candidate_promotion_allowed=`false`, candidate_docking_performed=`false`, clinical/human/animal/affinity/selectivity/iris-efficacy/safety claims=`false`; Vina score is not measured affinity.
- Claims summary: {"affinity_or_selectivity_claim": false, "altloc_averaging": false, "altloc_union": false, "animal_ready": false, "candidate_2_pow_15_generation": false, "candidate_docking_performed": false, "candidate_promotion_allowed": false, "clinical_claim": false, "combinations_are_not_observed_global_conformers": true, "human_use_claim": false, "iris_efficacy_or_safety_claim": false, "local_altloc_selector_coordinate_generation": false, "local_altloc_selector_generated_coordinates": false, "local_altloc_selector_sidechain_invention": false, "native_gate_cleared": false, "occupancy_rewritten_by_preparation": true, "pdb2pqr_coordinate_rebuilding_performed": true, "pdb2pqr_meeko_repairs_recorded": true, "pdb2pqr_moved_retained_heavy_atoms_recorded": true, "pdb2pqr_rebuilt_missing_heavy_atoms_recorded": true, "ph7_single_protonation": true, "preparation_repairs_disclosed": true, "state_receptor_construction_performed": true, "state_receptor_construction_scope": "AB, BA, BB state receptors only; AA reused from Wave27; AA rebuild only validates byte-identical smoke", "vina_score_is_measured_affinity": false, "waters_excluded": true, "wave22_candidate_results_are_diagnostic": true}
- Combinations are not observed global conformers; waters excluded; pH 7.0 single protonation; occupancy rewritten by preparation; PDB2PQR/Meeko repairs recorded.
- Dossier verification errors: `[]`.
