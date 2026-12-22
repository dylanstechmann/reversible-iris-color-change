# Computational exploration of iris drug mechanisms

These are AI-run research calculations on hypothetical balances and existing public data. No drug was administered and no new tissue was obtained.

## Outputs

- [Additive Wave 22 BACE compound triage and Colab route (2026-12-22)](bace-compound-triage-run-2026-12-22/report.md): **100 source rows -> 93 unique valid structures**, **7 full-InChIKey duplicates**, **72 docking-eligible**, **21 excluded from docking** (19 unspecified stereochemistry, 2 multi-component salts; no silent desalting/activity inheritance). Predeclared caps: screening 12, four-seed diagnostic repeatability 4, assay-calibration-panel 4; seeds `20261222` and `20261215-20261218`. A separately named exploratory **proxy_redocking** lane (repaired/proxy 7D2V/7D5B chain-A receptors; PDB2PQR rebuilt 52/55 heavy atoms plus OXT; retained heavy-atom flips/movements 8/6 moved >0.001 A; 7D5B altloc A; waters excluded; gaps retained) ran **8 native proxy redocking + 24 screening + 32 four-seed diagnostic repeatability = 64 actual runs, 0 failed**; all 64 retained pose sets were reused in the final rebuild (`reused_existing_pose=true`, `energies_unavailable_on_reuse=true`, `vina_runs_executed=0`). The strict all-seed proxy criteria are **false**, so all candidate/panel outputs are **`diagnostic_after_failed_proxy_control`** (`decision_grade=false`, `candidate_promotion_allowed=false`, `proxy_control_passed=false`, `historical_native_execution_rule_satisfied=false`, `candidate_proxy_results_decision_grade=false`); all 19 Wave13 blockers and the native gate remain unresolved (`native_gate_cleared=false`). Contact metrics use prepared proxy receptor coordinates and symmetry-aware ligand automorphisms; scores are diagnostic Vina scoring-function values, not measured affinity. The `assay_calibration_panel` (compound6, NB-360, CNP520, verubecestat; `commercial_availability_verified=false`, `vendor_quote_and_identity_purity_review_required=true`, `animal_ready=false`) is never animal-ready. The generated receipted [laboratory_handoff.md](bace-compound-triage-run-2026-12-22/laboratory_handoff.md) carries the low-budget sequence, literature roles, interpretation cautions and citations. Historical Wave12 remains 80 planned / 0 actual; the additive receipt is outside unified `14/85/21`. Verify with `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_compound_triage.py --offline --receipt-sha256 065ad64d6c6979c5bece21afee1c0758b3d77140f30ee631a7dd8cddda828a76 --mutation-tests --json`; focused tests use `analysis.test_bace_compound_triage`; `.github/workflows/bace-compound-triage.yml` adds verification, focused tests, unified receipts and unified tests, while `wave-analysis-checks.yml` adds only the Wave22 branch trigger. The manual/opt-in Colab notebook and README are in `notebooks/`.
- [Additive Wave 20 BACE2 experimental-state geometry (2026-12-21)](bace2-experimental-state-geometry-run-2026-12-21/BACE2_EXPERIMENTAL_STATE_GEOMETRY.md): **30 local evidence records**, all `MEASURED_NOT_INDEPENDENTLY_VALIDATED`, and four existing candidates with **0 eligible**. Polymer accounting separately retains **60 peptide C-N covalent measurements and 60 close covalent exclusions**, with **0 nonbonded <=2.2 A overlaps**. Ten historical dossiers, including pair-readiness, are pinned to base-commit tree/count constants covering **373 files**. The **Wave20 experimental-state-geometry lane** documents the planning correction: old unsupported 218/230/159/187 native-contact, 238/268/192/222 water-contact and 20/48/0/16 heavy-contact values are replaced by raw/Wave13-agreeing PAIR controls **186/186/179/179**, **3186/3188/3188/3190**, and **0/0/0/0**. Unique-water controls remain separate at **349/0**. All four complete candidate records match Wave13 exactly. next_modeling_scope=not_authorized; all 19 blockers remain unresolved; four candidates remain ineligible with 0 eligible receptor states; 80 planned / 0 actual docking runs; 0 candidate promotions; three UNKNOWN gaps and 10/30 consumed with 20 remaining are unchanged. No Wave20 models, refinement, coordinate transfer/conversion, preparation or docking occurred. Verify with `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_experimental_state_geometry.py --offline --receipt-sha256 16b9a3fd2d19e329c80cbef95d4a33e49d7701fa7931efde930521682352cc26 --mutation-tests --json`; focused tests use `analysis.test_bace2_experimental_state_geometry`, including exact full-record comparison, deterministic regeneration and relocated-archive verification; see the current report and receipt for the executable mutation count. `.github/workflows/bace2-experimental-state-geometry.yml` splits independent verification, focused tests, unified receipts and unified tests into separate jobs.
- [Additive Wave 19 BACE2 offline raw-state audit (2026-12-19)](bace2-raw-state-audit-run-2026-12-19/BACE2_RAW_STATE_AUDIT.md): all 19 experimental entries are independently reparsed into **248 sidechain rows (8 × 31)** and **465 altloc rows (15 × 31)** from receptor chains only. Separate 7D5B chain-D helper control contains **180 waters and zero residue-matrix slots**. Nullable `auth_seq_num` remains distinct from `pdb_seq_num`; 3ZKS A ARG28 and 4BEL B SER265 explicitly use `SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED` with zero observed counts and full required/missing standard and sidechain heavy-atom lists. All **6,426** model-1 water oxygens (**4,260 scoped**) are independently pinned by per-chain counts and sorted full-identity digest. Target 7D5B retains 355 positive/342 full/13 partial waters and 12 displaced sensitivity waters, 117 heavy atoms per uniform A/B inventory, ILE134 8/1 contacts at 3.6606/3.7172 A and THR245 14/14 with A-CG2/B-OG1 minima 3.3141/3.4723 A. Complete donors yield only `DONOR_COVERAGE_ONLY_NO_CLEARANCE`; all 19 full blockers (12 scoped), four ineligible candidates, Wave18 UNKNOWN gaps and zero-action/model boundaries remain. The **Wave19 raw-state-audit lane** is additive outside unified `14/85/21`. Verify with `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_raw_state_audit.py --offline --receipt-sha256 a0913d137b466e37c332b576f36ac77612da57cada692058111b43c7aca55088 --mutation-tests --json`; focused tests use `analysis.test_bace2_raw_state_audit`, including **58 mutations**, parser/raw-byte regressions, deterministic regeneration and exact-archive relocation.

- [Additive Wave 18 7D5B missing-segment envelope (2026-12-18)](bace-missing-segment-envelope-run-2026-12-18/BACE_MISSING_SEGMENT_ENVELOPE.md): corrected raw-template geometry now includes GLU OE2–HE2 and excludes nonexistent TYR CZ–HZ, with every residue graph and named-H inventory independently matched to raw chemical-component records. GLU287 OE2 has C-side 1 A sensitivity margin −0.023833217087316 A and also fails N-side, so **all three gaps are UNKNOWN and all 19 blockers remain**. A329 has 9 attached H and A323–329 has 46. Every admitted N-anchor state × C-anchor state pair is evaluated by exact directional anchor-hypothesis membership, including unmatched labels. The initial positive-clearance evidence is preserved under `wave18-review-history-2026-12-18`. No coordinates are assigned and modeling/docking remains unauthorized with zero eligible states, runs or promotions. The **Wave18 missing-segment-envelope lane** is additive outside unified `14/85/21`.

- [Additive Wave 17 BACE2 new-donor census (2026-12-18)](bace2-donor-census-run-2026-12-18/BACE2_DONOR_CENSUS.md): exactly 11 new experimental entries/20 receptor chains, 60 chain-region and 440 target chain-residue records, with exact raw mmCIF/provenance, 60 previous A175–183 files plus 39 two-region files and both original manifests preserved; two superseded verifier copies, an explicit correction record and current manifest additively bring the current raw inventory to 105 files without changing scientific ledgers. Regional classifications are 17 no-coverage/3 fragment/0 complete, 12 complete/1 fragment/7 no-coverage, and 6 complete/11 fragment/3 no-coverage respectively; 11/12 NSET core-complete chains include complete flanks (6UJ0A lacks N285), and all six MGAGLNY core-complete chains include complete MMGAGLNYE flanks. The combined experimental census is 19 Q9Y5Z0 entities with prior evidence linked, not reanalyzed; AF-Q9Y5Z0-F1 v6 is `predicted_not_experimental`, metadata only and not a donor. No coordinates clear `INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE`, native geometry, transferability, water/state coherence or readiness. All 19 blockers remain; 10/30 consumed and 20 remaining; 0 eligible states, docking runs or promotions; next modeling `not_authorized`. The **Wave17 donor-census lane** is additive outside unified `14/85/21` and uses the pinned standalone verifier and `analysis.test_bace2_donor_census`.

- [Additive human iris BACE expression audit (2026-12-17)](bace-human-iris-expression-run-2026-12-17/HUMAN_IRIS_EXPRESSION_AUDIT.md): normal atlas nuclei (`57,422`; four individual donors plus two pooled mixtures) and native adult whole cells (`GSE297613`; `4,590` author-annotated cells from `6,534` filtered barcodes; three donors) preserve all 12-gene/off-target tables and donor ranges: atlas uveal melanocytes (`17,811`) BACE2 `65.11%`, BACE1 `9.16%`, PMEL `84.33%`; adult `M-Str` (`3,803`) BACE2 `38.52%`, BACE1 `13.91%`, PMEL `99.26%`. Compact aggregate/source artifacts live in `bace-human-iris-expression-raw-2026-12-17`; the derived receipt/report live in `bace-human-iris-expression-run-2026-12-17`. Nuclei vs whole-cell values are not biological fold changes; donor imbalance, depth, ambient RNA/doublets/pigment ingestion and annotation limits remain; clump/melanophage are not separately annotated; fetal/organoid/posterior states are not substitutes for adult anterior stroma; population-level zero detection (plus 42 atlas and 35 adult donor-level zero-detection rows) is non-detection only and not evidence of absent biology; no protein, enzyme function, or clinical efficacy claim is made, and no clinical safety claim is made. The additive receipt is outside unified `14/85/21` accounting, independently pins the Wave 15 expanded-donor receipt/tree as unchanged, and leaves Wave 15 expanded-donor files unchanged.
- [Additive ESMFold2 BACE structural hypotheses (2026-12-17)](bace-esmfold2-hypotheses-run-2026-12-17/BACE_ESMFOLD2_HYPOTHESES.md): bounded ESMFold2 66F evaluation across 6 planned slots — 4/6 successful validated models (BACE1 seed 20261221; BACE2 seeds 20261219/20261220/20261221), 2 BACE1 wall timeouts, no retries, no OOM, 24 global model slots remain, five coordinate CIFs (4 validated + 1 complete-but-unvalidated 7D2V seed 20261220 failure), 0 eligible receptor states, 0 docking runs, 0 candidate promotions, all 19 Wave13 blockers remain; primary ligand/native-contact metrics use optimal O11/O12 sulfone-oxygen mapping with same-name auxiliary only, both targets and same-ligand homologs predate the September 2021 cutoff and ligand-conformer leakage is leakage-prone, not blind validation, not independent generation: CCD Model (0.10–0.21 A), 5HU1 both-chain (0.08–0.21 A) and native vs input Computed; 66F itself has at least one CCTBX combined-restraint outlier in 4/4 models (bond outliers in 3/4 with max absolute deviations 0.1121–0.1398 A, ligand dihedral outliers (5, 0, 6, 6), planarity outliers (0, 1, 1, 1)) contributing to the severe-geometry docking block; confidence is not accuracy, and the additive receipt sits outside unified 14/85/21 accounting. Raw evidence lives in `bace-esmfold2-hypotheses-raw-2026-12-17`; derived receipt/report in `bace-esmfold2-hypotheses-run-2026-12-17`.

- [Bounded ESMFold2-to-PyRosetta 66F refinement (2026-12-17)](bace-esmfold2-refinement-run-2026-12-17/BACE_ESMFOLD2_REFINEMENT.md): four frozen ESMFold2 inputs and four restrained PyRosetta MinMover/Cartesian outputs (fixed seed 20261222; `ref2015_cart.wts`; explicit disulfides; backbone/ligand/unresolved-region coordinate restraints), 4/4 attempts successful, 0 technical failures, 0 `NOT_ATTEMPTED_TOTAL_BUDGET`, model cap 30 with consumed total 10 and remaining 20, all 19 Wave13 blockers retained, `docking_eligible=false`, `eligible_states=0`, `docking_executed=false`, `candidate_promotion_allowed=false`; paired CCTBX/MMTBX validation of all unrefined and refined states across 15 categories, mandatory RDKit 66F isomeric identity and complete `predicted_hypothesis`/`relaxed`/`H` atom-origin ledger; retained raw evidence in `bace-esmfold2-refinement-raw-2026-12-17`; geometry change is descriptive only, not experimental accuracy, and no selection was made by native RMSD, native contacts, confidence, or Rosetta score. Additive receipt sits outside unified `14/85/21` accounting; Wave15 additive lanes remain unchanged. Review corrections: separated BACE1 terminal-tail drift (label 1-17 and 409-416, per-range all-atom and backbone maxima) from loop drift with executed-restraint truth preserved (tails received only global backbone restraint); residual refined 66F CCTBX dihedral (5,0,6,6) and planarity (0,1,1,1) outliers reported as paired counts with geometry explicitly not clean; mp_geo split by bond/angle class (7D2V refined 1 bond + 6 angle lines); 200 validation-indexed artifacts committed; explicit terminal OXT records labeled `non_input_terminal_atom` and excluded from `refined.cif`; exact failed-preflight history (11 passed/3 failed, only tiny post-minimization); hardened verifier cross-checks duplicated receipt/slot/source/report values, live external confidence/trial/validation pins, strict JSONL, exact excluded-slot admission, workflow command lines and safe staged `--force` output.
- [Wave 15 expanded BACE donor evidence (2026-12-16)](bace-expanded-donor-run-2026-12-16/BACE_EXPANDED_DONOR.md): `EXPANDED_DONOR_MODELING_BLOCKED`, `0` generated models, `0` eligible states, `0` executable planned docking runs and `0` actual docking runs. Eight additional raw RCSB mmCIFs are URL/retrieval/hash pinned and independently reparsed with full-construct and per-chain label/author maps, exact atom coverage, occupancies/altlocs, B-factor summaries and observed flanks. Complete A/B157-168 coordinates in 7MYI/7MYR/1FKN and complete BACE2 segment copies are coordinate evidence only, not validated native-like templates. 5HU1 retains incomplete GLN163-equivalent sidechains; BACE2 A179-182 is unobserved across all inspected expanded donor chains; 4BFB chain-B A286-287 are high-B donor-quality limited (SER286 Bmax 86.34 A^2, GLU287 Bmax 79.40 A^2, five atoms >= 80 A^2) without changing coverage facts. No donor atoms were copied and no native-contact recovery is inferred. All sidechain/altloc/water/state requirements and the missing modeler + independent-validator activation gate remain blocking; all `19` Wave 13 blockers remain unresolved, Wave 13/14 artifacts and pins are unchanged, unified `14/85/21` accounting is unchanged, and no candidate is promoted. Historical `14/85/21` counts cover only the historical Wave 1-9 campaign; additive Wave13/14/15 dossiers (expanded-donor, human-iris, ESMFold2) are excluded and separately verified in the additive Wave15 lane. No docking, pose recovery, affinity/selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use claim is made.

- [Wave 14 BACE template/model feasibility (2026-12-16)](bace-template-feasibility-run-2026-12-16/BACE_TEMPLATE_FEASIBILITY.md): `TEMPLATE_FEASIBILITY_BLOCKED`, `0` generated models, `0` eligible states, `0` executable planned docking runs and `0` actual docking runs. Independent raw-mmCIF parsing covers all `11` structures, full-construct/entity residue mappings, exact fragment and per-altloc atom-completeness inventories, occupancy/B-factor/context flags, and atom-donation-only candidates. No complete 7D2V A157-168 donor or 7D5B A176-182/A323-329 donor exists; 7D5U S286-E287 is atom-complete but unvalidated with very high B factors. The unexecuted future contract allows at most `30` models (`6` 7D2V plus `6` per 7D5B AA/AB/BA/BB) with no docking expansion and requires serious modeling plus independent MolProbity/PHENIX-class geometry validation. No validated toolchain is provisioned. All `19` Wave 13 blockers remain unresolved, Wave 11-13 artifacts and unified `14/85/21` accounting are unchanged, and no candidate is promoted. No docking, pose recovery, affinity/selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use claim is made.

- [Wave 13 BACE receptor-state/completeness policy (2026-12-16)](bace-receptor-state-policy-run-2026-12-16/BACE_RECEPTOR_STATE_POLICY.md): `PREPARATION_BLOCKED`, four local deposited-altloc candidate models, `0` eligible states, `0` executable planned runs and `0` docking runs. Independent raw-mmCIF verification covers 7D2V `52` partial-residue heavy atoms/`15` residues/`37` wholly unobserved residues and 7D5B `55`/`18`/`17`, 7D5B LEU126 CD1/CD2, all `15` complete 0.5/0.5 altloc residues (`117` heavy-atom records per uniform state), separate ILE134/THR245 AA/AB/BA/BB contact/water audits, exact water occupancy/displacement IDs, `19` structural blockers and separate PDB2PQR `53 = 52 structural + ASN385 OXT` diagnostic accounting. No altloc averaging/A promotion/global-conformer inference or modeled-native substitution is admitted. Wave 12 remains `80` planned/`0` actual and unified `14/85/21` accounting is unchanged. No docking, pose recovery, affinity/selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use claim is made.

- [Wave 12 corrected verubecestat native-redocking blocker dossier (2026-12-15/16)](bace-verubecestat-redocking-run-2026-12-15/VERUBECESTAT_REDOCKING.md): `blocked_before_docking`, `80` planned / `0` actual runs, no scores/modes/RMSD. Twelve exact blockers cover four internal chain gaps, five loop/flap/native-contact missing-heavy-atom residues, two 0.5/0.5 A/B native-contact altloc residues and the diagnostic repair. A/B native-contact inventories are complete and separate; unique full-key waters preserve 7D2V 231/9, 7D5B 355/12 and Xaperone 112/180. Both PDBQTs have exact index/element/AutoDock-type/coordinate/topology and Meeko SDF-roundtrip validation but are diagnostic artifacts, not docking-ready receptors. The additive receipt remains outside unified `14/85/21` accounting; no candidate promotion or mechanism-pair docking occurred.

- [Wave 11 zero-docking BACE pair structural readiness (2026-12-15)](bace-pair-readiness-run-2026-12-15/BACE_PAIR_READINESS.md): `analysis/audit_bace_pair_structural_readiness.py` caches 11 public human mmCIF structures and CCD/metadata/templates, preserves 11 native deposited-frame reference SDF poses, independently verifies four exact BACE1/BACE2 ligand pairs and three singleton BACE1 controls, and packages a 14-ligand control panel plus all 31 Desk runs and 89 bounded artifacts. It is an additive receipt outside the unified `14/85/21` accounting. No docking, PDBQT conversion, conformer generation, affinity/selectivity scoring, candidate promotion, PMEL/pigment/iris/safety/oral-activity/dose/regimen or human-use claim occurred. The proposed next-wave contract uses Meeko `0.8.0`, four seeds, all-mode retention, equivalent boxes, catalytic-Asp and explicit-water variants, and native heavy-atom symmetry-aware RMSD `<=2.0 A` plus contact recovery on both targets; this criterion is not owner-approved and either-side failure stops interpretation.

- [Systemic-candidate Research Desk scout (2026-12-15)](../research/systemic-candidate-scout-2026-12-15/SYSTEMIC_CANDIDATE_REPORT.md): additive AI-run literature/database dossier indexing all `91` runs (`75` searches: `64` complete/`11` partial; `13` compound: `7` complete/`6` failed; `3` complete neighbors) and `1,258` returned search records (not unique papers). Includes `20` candidate rows, `38` key source records, all `38` neighbor rows/`35` connectivity keys, `231` bounded raw artifacts, and a receipt outside the unified `14`-run numerical wave count. No wet lab, biological validation, dosing, regimen, design adoption, facility contact/spend, or clinical/anterior-iris efficacy/safety claim. No structural neighbor inherits activity, exposure, safety, reversibility, or iris selectivity.
- [Wave 9 synthetic old-fraction identifiability sweep (2026-12-15)](washout-identifiability-sweep-run-2026-12-15/SWEEP_REPORT.md): `analysis/simulate_washout_identifiability.py` + `analysis/washout_identifiability.py` + frozen `analysis/washout_identifiability_assumptions.json` run `192` exact Cartesian cells / `768` arm fits across two truth cases, paired generic synthetic arms, one synthetic MNT-1 system and two replicates (`4` LOD/LOQ pairs, `4` old-fraction SDs, `3` other-readout multipliers, `2` carryover values). The idealized synthetic detection rule (not an empirical limit-of-blank or assay LOD) gives null below-LOD observations, `undefined_zero_total`, below-LOQ inflated SD, conservative below-LOD residual SD, per-cell observed cell-count-normalized total residuals, recorded timepoint-vs-fit clipping counts, common SeedSequence draws, bounded weighted fits and explicit failures; all fits are attempted even when no numeric old observation exists. Persistent truth: `365` evaluable-descriptive, `7` wide-CI, `12` falsely-precise-narrow-biased-non-covering (`12` cells), `0` non-evaluable; small fast truth: `269` evaluable-descriptive, `68` wide-CI, `2` falsely-precise, `45` covariance-failed, `0` fit-failed, with `72` all-below-LOD/no-numeric-old fits across `24` cells still fit and censoring `840` below-LOD / `264` below-LOQ / `816` above-LOQ old observations. Report gives per-truth status distributions, first grid crossings and explicit `not_reached_within_grid`. The `0.10` LOD/LOQ coordinate is only a proposed, owner-unapproved reference coordinate; no experimental LOD, gate passage, design adoption, wet-lab work, or ocular/clinical claim is made. Literature boundary: Chen 2021 (PMID 33549605, new-pathway intermediate tracing not old-polymer LOD), Affenzeller 2019 (PMID 31622353, isolated melanin chemical-marker UV LOD/LOQ not old-fraction LOD) and Hou 2025 (PMID 41159291, MNT-1 total-pigment washout without old/new separation); targeted search found no direct experimental old-pool/heavy-light melanin-fraction LOD in human melanocytes.
- [2020-vs-2026 MST melanin-binding cross-source benchmark (2026-12-11)](mst-cross-source-run-2026-12-11/REPORT.md): `analysis/compare_mst_sources_2026.py` re-extracts Vanhanen et al. 2026 Table 2 (10 rows) and Table 3 (9 rows) from a pinned CC BY 4.0 PDF (SHA-256 `982fa2e8…09d6e`, 3,933,635 bytes), fail-closed on the exact 9 probes / 5 shared / 3 2026-only partition, N/A methotrexate and excluded penicillin G run 3; five paired compounds give a geometric mean Kd ratio of `1.630` (bootstrap 95% CI `0.689–4.558`), Bland–Altman log2 bias `0.705` (95% limits `−2.885` to `4.294`), Spearman `0.700`, Kendall tau-b `0.600`, any-run 68% CI overlap `5/5` with all-run overlap `4/5` (penicillin G `1/2`), and source-class agreement `5/5` after a transparent extreme→high mapping — though that agreement is largely a literature/transcription check, because the 2026 `Previous classification` column repeats prior-literature labels (4/5 cite Hellinen 2020 via refs 1,2; `mst-cross-source-2026-assumptions.json:410`) rather than remeasuring classes; the additive 14-structure neighbour sensitivity changes only the `nadolol` nearest neighbour (to `carteolol`, `0.554`). No iris or withdrawal inference.
- [Wave 7 corrected chemistry-comparator reconciliation (2026-12-08)](chemistry-comparator-reconciliation-run-2026-12-08/SUMMARY.md): deterministic `analysis/reconcile_chemistry_comparators.py` reloads all `11` MST references from pinned `identities.csv` (fail closed unless exactly `11`), recomputes Morgan Tanimoto for `29` library + `22` follow-up structures, and restores canonical oxetane KT-939 (`21`/`27` heavy atoms, `12.50`/`14.74 Å` single-conformer spans). Only `12` metric values shift versus the archived runs (`dipivefrin_ref` nearest `0.238 nadolol`; `kt939_bis_pivalate` nearest `0.153 timolol`); archived artifacts remain byte-identical, with `comparison_deltas.csv`, input pins and output hashes in `receipt.json`.
- [Wave 6 structural-model, pulsed topical dosing, recycling (`q`) & optical pathway stress tests (2026-12-07)](structural-regimen-stress-run-2026-12-07/STRUCTURAL_STRESS_REPORT.md): `analysis/simulate_structural_regimen_stress.py` (`43` piecewise Radau ODE solves, `max_rel_err = 3.16e-14`, exact `C = 0` `q`-invariance `0.00e+00`) directly evaluating pulsed topical eyedrops (`dt = 1..6`, conserved total dose `6000`) vs continuous infusion, carried-drug recycling `q in [0, 1]` (`C = 100` self-unloading feedback collapse at `q = 0`: `Peak ΔE00 16.54 -> 4.63`, `End ΔE00 9.78 -> 1.45`), continuous `brentq` vs `dt = 5.0` recovery quantization, and decoupled eumelanin/pheomelanin + posterior IPE co-depletion optical stress on pinned `OpticsV1Model` (*hypothetical normalized units — NOT clinical dosing guidance or safety thresholds*).
- [Wave 5 coupled PK-optics LHS uncertainty & PRCC sensitivity (2026-12-06)](pk-optics-uncertainty-run-2026-12-06/UNCERTAINTY_REPORT.md): `analysis/simulate_pk_optics_uncertainty.py` (`seed = 20261206`, `128` LHS samples × `2` regimens = `256` Radau ODE integrations across `2` baselines = `512` rows, `max_rel_err = 5.91e-15`) sweeping 7 hypothetical priors over `simulate_coupled_pk_optics.py` and pinned `OpticsV1Model` (Sarna & Swartz 1988), with explicit `recovery_50pct_time` censoring accounting (`recovery_50pct_evaluable_count` / `recovery_50pct_censored_fraction`) and zero-variance `null` PRCC guards (*sensitivity over hypothetical prior ranges, NOT clinical probability*).
- [Coupled prodrug-PK -> pigment -> measured-melanin CIELAB/ΔE00 optics (2026-12-06)](coupled-pk-optics-run-2026-12-06/COUPLED_PK_OPTICS_REPORT.md): 9-state ODE (`max_rel_err = 3.03e-15`) wired directly into pinned `OpticsV1Model` (Sarna & Swartz 1988) across dark-brown and hazel baselines, contrasting synthesis-only (`ΔE00 = 4.85`), synthesis+disposal (`18.88`), 25% persistent ceiling (`11.97`), slow-unmasking dipivalate (`12.28`), and `C=100` melanin-depot post-stop optical drift (`peak t=285`, `ΔE00 = 9.78` unrecovered).
- [TPC2/OCA2 melanosomal-pH, melanophagy & anterior-stroma target audit (2026-12-06)](tpc2-melanophagy-anterior-run-2026-12-06/TPC2_MELANOPHAGY_REPORT.md): experimental cryo-EM pocket/gating audit (`6NQ0`/`6NQ1`/`6NQ2`/`8OUO` human TPC2; `5WJ5`/`6E7Z`/`7MGL`/`9EKS` human TRPML1; `0` PDBs for `OCA2`/`SLC45A2`/`GPRC5B`), RDKit modulator audit, and 23-gene `GSE199013` screen (`36/36` anchor match; `TPCN2` `9.4×` anterior vs posterior; `SOX10` `57.0%` Schwann overlap vs cleaner `PAX3`/`IRF4`/`CDH1`).
- [Human-CES1/ESD/PON2 resorcinyl-thiazole ocular prodrug screening library (2026-12-06)](ocular-prodrug-library-2026-12-06/PRODRUG_LIBRARY_REPORT.md): RDKit 2D/3D + `PAINS`/`BRENK` + MST coverage profiling across 29 structures (`13/24` unsynthesized `thiamidol`/oxetane-`kt939` designs pass G0b ophthalmic ester envelope; `0` PAINS alerts).
- [Self-contained interactive HTML Iris Research Explorer](../docs/iris-research-explorer.html) (built via `analysis/build_iris_explorer.py`; live on GitHub Pages at [`https://dylanstechmann.github.io/reversible-iris-color-change/`](https://dylanstechmann.github.io/reversible-iris-color-change/) via `.github/workflows/deploy-pages.yml` with inline SVG data-URI favicon eliminating `/favicon.ico` 404s): offline 5-tab playground with live client-side coupled PK→Sarna & Swartz optics simulator (stiffness-safe `C=100` sub-stepping), receipted SciPy archetype comparison overlay, Wave 5 LHS/PRCC uncertainty & sensitivity sub-panel, Wave 6 structural/regimen stress sub-panel (pulsed dosing, `q`-recycling, optical pathways), dark/light theme toggle, URL-hash state sharing, zero-backend CSV/JSON exports, GSE199013 explorer, prodrug workbench, HERC2 editing map, and structural readiness matrix.
- **Unified Wave 1–9 receipt verifier, R1 audit, R4 CRO pre-review & G0b criteria fixtures (2026-12-06..15):** `analysis/verify_wave_receipts.py --check-explorer` verifies all 14 `*-2026-12-*/receipt.json` manifests (85 outputs + 21 tracked input pins + strict duplicate-JSON-key / non-finite constant rejection + explorer determinism) alongside `analysis/verify_artifacts.py` (Wave 8 added MST cross-source pin checks); Wave 9 added the synthetic washout-identifiability receipt and its independent verifier; `analysis/g0b_gate_criteria.json` and `analysis/g0b-gate-fixtures/` validate 19 `PROPOSED` pre-G1 Gate G0b criteria directly through unmodified `analysis/evaluate_gates.py`; [WAVE1_4_ADVERSARIAL_AUDIT.md](../docs/WAVE1_4_ADVERSARIAL_AUDIT.md) records the Waves 1–4 audit; and [research/cro-prereview-2026-12-06/](../research/cro-prereview-2026-12-06/EXECUTIVE_SUMMARY_DOSSIER.md) packages owner-reviewable CRO pre-review drafts (`$0` committed spend, `0` quotes sent).
- [Hypothetical ocular prodrug-unmasking & melanin-depot washout ODE (2026-12-06)](prodrug-ocular-pk-run-2026-12-06/PRODRUG_PK_REPORT.md): additive 9-state Radau ODE (`max_rel_err = 3.64e-15`) extending `simulate_exposure.py` with tear clearance, corneal permeation, esterase unmasking (`k_hyd/k_aq`), and melanin capacity (`C`) phase boundaries (`6/63` reversible-window grid cells).
- [HERC2 rs12913832 base-editing & CRISPRi sequence audit (2026-12-06)](herc2-editing-audit-2026-12-06/HERC2_EDITING_REPORT.md): GRCh38 `chr15:28120472` (`...CATTAA[A/G]TGTC...`) PAM and bystander audit across `ABE8e`, `ABE8e-Y149V`, `BE4max`/`YE1-BE4max` reversal, and `dCas9-KRAB` CRISPRi (`0` canonical NGG base-editing PAMs; `9` canonical NGG CRISPRi guides ±60 bp).
- [GSE199013 ocular esterase, endothelin & genome-wide anterior-stroma selectivity scan (2026-12-06)](iris-anterior-selectivity-2026-12-06/ANTERIOR_SELECTIVITY_REPORT.md): 57,422 nuclei × 59,413 genes (`36/36` anchor match), quantifying ocular esterases (`CES1/2/3`, `AADAC` near-zero, `ESD`, `PON2`), stromal `EDN3`/`ECE1` -> `EDNRB` paracrine signaling, `HERC2`/`OCA2` posterior overlap, and 30 strict anterior-stroma markers avoiding `Vasc_Endo` (`PAX3`, `LZTS1`, `ABCC11`, `CDH1`, `IRF4`, `GPRC5B`).
- [MC1R/ASIP & AlphaFold TYR vs experimental TYRP1 structural modeling audit (2026-12-06)](structural-modeling-2026-12-06/STRUCTURAL_MODELING_REPORT.md): Kabsch Cα comparison of `7F4H`/`7F4I`/`9K3P` MC1R active-state microswitches, `1Y7J`/`1Y7K` human ASIP cysteine-knot loops, and `non_experimental_alphafold_hypothesis_only` `AF-P14679-F1` human TYR vs `5M8Q`/`9EY5`/`9EY7` TYRP1 (`0.95 Å` core RMSD, `6/6` Cu/Zn histidines, `5` divergent gatekeepers, prodrug 3D steric/chelation audit; zero docking scores fabricated).
- [Adult human iris 16-gene signaling snRNA-seq extension (2026-12-06)](iris-signaling-extension-run-2026-12-06/IRIS_SIGNALING_REPORT.md): predeclared 16-gene check on the 57,422-nucleus GSE199013 adult iris atlas reconciling anchor genes (`TYR`, `OCA2`, `MITF`, `MLANA`) exactly against the pinned 2026-10-17 run and quantifying `MC1R` (`0.02%` stromal melanocytes, background-level, GPCR dropout caveat applies), `KIT` (`1.69%`), `PTGFR` (`10.37%` fibroblasts vs `1.20%` melanocytes), and `EDNRB` (`85.29%` stromal melanocytes vs `7.44%` posterior `Iris_PPE`).
- [Computational chemistry & RCSB target-structure readiness follow-up (2026-12-06)](melanin-chemistry-followup-2026-12-06/CHEMISTRY_FOLLOWUP_REPORT.md): experimental mmCIF pocket-contact audit (`7F4H`/`7F4I`/`9K3P` MC1R, `5M8Q`/`9EY5`/`9EY7` TYRP1 Zn²⁺ homolog, `7RK7` TYR rejection, `0` OCA2 structures, `5XPR` EDNRB, `1T46` KIT), RDKit 3D ETKDGv3/MMFF94s conformer & prodrug-delta descriptors across 22 compounds, 11-drug MST melanin-binding structural coverage benchmark, and additive `in_silico_or_synthetic_only` virtual-cell fixture pack.
- [Hue-window exploration](hue-window-run-2026-10-26-calibrated/MODEL_REPORT.md): 10,872 hypothetical scatter-plus-absorber cases asking which CIELAB hue windows (blue, orange, purple) the assumed pigment spectra, stroma settings and back-return strengths can reach, using only stroma settings that read blue when pigment-free; standard colorimetry and one sourced eumelanin exponent applied to invented iris spectra, not measured iris color.
- [KT-939 and thiamidol comparison](kt939-thiamidol-comparison.md): same-study lysate and cell-pigment IC50 ratios, source-name-transcribed structure checks, calculated descriptors and the missing paired withdrawal comparison.
- [Withdrawal and recovery](withdrawal-and-recovery.md): source-qualified inhibitor withdrawal observations and an exact counterexample showing which pigment mechanisms can share the same curve.
- [Ampyrone numerical readout review](ampyrone-readout-review.md): selected public-workbook values, exact source cells and distinct human-cell, skin and mouse-cell endpoints; no iris or withdrawal inference.
- [Phenolic binding follow-up](phenolic-binding-followup.md): measured paracetamol two-site data and remaining resorcinol/pyrazolone gaps, kept separate from the existing MST panel.
- [Measured binding benchmark and chemical coverage](binding-benchmark-run-2026-10-17/BENCHMARK_REPORT.md): nineteen resolved structures, source-specific binding/release endpoints and 88 probe/reference comparisons; no fitted affinity predictor.
- [Exposure and pigment-feedback model](exposure-run-2026-10-17/MODEL_REPORT.md): separate free/bound pools, membrane escape, gross pigment turnover and production up/down; 32 hypothetical cases.
- [TYR assay audit](tyr-assay-audit-final-2026-10-17/ASSAY_REPORT.md): 870 activity records with explicit species, endpoint and repeated-source qualifications.
- [IP3R2 numerical extraction](ip3r2-data-run-2026-10-17/DATA_REPORT.md): human skin-cell image/protein metrics and a separate mouse-cell energy endpoint from public source workbooks.
- [Model report](feasibility-run-2026-10-17/MODEL_REPORT.md): 720 combinations of production, baseline loss, added loss and persistent pigment.
- [Human iris target-location report](iris-atlas-run-2026-10-17/IRIS_TARGET_REPORT.md): fixed-panel reanalysis of 57,422 existing human iris nuclei.
- [Compound properties](workbench-comparison-2026-10-17/compounds.csv): seven PubChem identities with RDKit descriptors.
- [Target snapshots](target-snapshots-2026-10-17): human TYR/OCA2 sequence and annotation snapshots.
- [KT-939 washout fit](kt939-washout-fit-run-2026-11-09/): published Hou et al. 2025 KT-939 washout series fitted to a washout half-time with bootstrap CI, accumulated-pigment endpoint, and minimum raw-data request for the authors listed.
- [Optics v1 run](optics-v1-run-2026-11-09/): layered forward model per the optics spec, CIELAB with uncertainty, self-consistency checks passing; calibration gate unevaluated pending accessible published iris spectra.
- [Optics v1 measured-melanin run](optics-v1-measured-melanin-run-2026-11-09/): the same layered forward model with the assumed power-law melanin spectra replaced by pinned measured Sarna & Swartz 1988 extinction coefficients (550-normalized shapes); 550 nm magnitudes remain order-of-magnitude assumptions; calibration gate still unevaluated.
- [Hue-window measured-melanin exploration](hue-window-measured-melanin-run-2026-11-09/MODEL_REPORT.md): the hue-window exploration re-run with the same measured melanin spectral shapes instead of the swept pheomelanin exponent; the qualitative finding is unchanged — orange and purple windows stay unreachable over a dark back and still require a strong reddish back return.
- [F5 washout-kinetics pipeline](washout-fit-pipeline-validation-2026-11-10/MODEL_REPORT.md): multi-readout washout fitter separating synthesis flux, old-pigment pool, and free-compound inhibition, validated on synthetic/hypothetical data only; ready to consume Phase-2 paired-washout data when a facility delivers it.
- [Paired generic synthetic G1 design simulation](washout-paired-design-simulation-run-2026-11-15/MODEL_REPORT.md): KT-939/thiamidol-labelled generic arms across four half-time-ratio scenarios and nested full/reduced/minimal designs; mandatory isotope, shared effects/common random numbers, descriptive per-scenario/per-design matched-fit counts and fractions, linearized-CI diagnostics, separately matched no-isotope controls, explicit MNT-1 accounting, and receipted hashes.
- [Phase-1 feasibility-gate evaluator](gate-evaluation-demo-2026-11-10/run/EVALUATION_REPORT.md): mechanical per-gate results on unchanged predeclared criteria, now with fail-closed schema/type/unit/provenance and run-metadata checks plus valid synthetic facility-style fixtures; the linked November 10 output is an archived schema-1.0 artifact, not measured facility evidence.
- [Workbench status](WORKBENCH_STATUS.md): actual runtime and check outcomes.

## Verify the systemic-candidate Research Desk dossier

The additive dossier is literature/database research, not a numerical wave or biological validation. Its verifier is standard-library-only and reads only committed dossier/source files; it does not contact providers or read the workbench run store.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_systemic_candidate_scout.py \
  --receipt-sha256 93aed8b7e19aa1e5b7c6b62c7082a53619b58e3afb666e7f48c5591f7860f0f2
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_systemic_candidate_scout -v
```

The checks cover strict JSON/path confinement, exact `91`-run/`1,258`-record accounting and failures, receipt/output/source hashes and fixed paths, controlled candidate promotion vocabulary and receipt-pinned roles/blockers, complete candidate/source/run-reference resolution, `38` receipt-pinned neighbor identity/classification tuples, per-source claim/limitation digests, raw original/stored bytes and hashes, `231` selected raw artifacts, exact additive `14/85/21` accounting, and literature-only report decisions. Sixteen focused tests include mutations for every one of these boundaries, parallel raw/inventory neighbor drift, coordinated artifact renames, contradictory unified counts and report claims (including intervening campaign/clinical wording), plus the PMC9674870 Table 2 attribution regression: corneal haze belongs to Blue2's latanoprost+2% inhibitor eye, not inhibitor-only Green rabbits; hyperemia/systemic signs remain attributed to the Green group as supported. The optional receipt pin is checked before all other verification.

## Verify the Wave 15 expanded BACE donor dossier

The standalone standard-library verifier does not import the generator. It independently reparses both target and all eight expanded raw mmCIFs, recomputes full-construct maps, 29 donor-chain/region records, per-altloc standard-heavy-atom completeness, occupancies, B factors and immediate flanks, and invokes the pinned Wave 14/13 verifiers. Exact retrieval URLs/revisions/failure-retention metadata, accession/ligand/helper/mutation contexts, raw hashes, historical trees, all `19` Wave 13 blockers, canonical report, strict schemas and zero model/state/docking/atom-transfer counts are checked. The production CLI requires an external receipt SHA-256; `.github/workflows/bace-expanded-donor.yml` carries the final literal release pin and separate Wave 14, Wave 13 and unified `14/85/21` lanes. In-process no-pin calls are only temporary mutation tests.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_expanded_donor.py \
  --receipt-sha256 5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5 --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_expanded_donor -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_wave_receipts.py --check-explorer --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_verify_wave_receipts -v
```

Focused adversarial tests cover clean no-site-packages regeneration, raw-coordinate and metadata tampering, accession/hash/context/coverage substitutions, missing atoms, zero occupancy, altloc union/promotion, observed-flank and B-factor drift, no-model/no-docking/no-atom-transfer guards, historical-pin preservation, truncated/missing outputs, contradictory claims, strict JSON, CI command shapes and deterministic safe output. Unified `14/85/21` remains the historical campaign count; Wave 15 is additive and externally pinned.

## Verify the human iris BACE expression audit

The standalone standard-library verifier does not import the generator. It hashes every preserved raw aggregate/source artifact against pinned external-manifest digests, reparses all aggregate CSV/JSON tables, recomputes exact metrics, donor ranges, population counts, 12-gene panel membership and zero-detection rows, checks the limitations and no-clinical-claims status, rederives the canonical report and provenance, and validates public indexes. The production CLI requires an external receipt SHA-256; `.github/workflows/bace-human-iris-expression.yml` carries the final literal release pin plus focused and unified `14/85/21` lanes. Raw H5AD/RDS/TAR downloads, extracted matrices and the per-cell annotation table remain external with pinned hashes; no large downloads or per-cell data are copied into git.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_human_iris_expression.py \
  --receipt-sha256 95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432 --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_human_iris_expression -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_wave_receipts.py --check-explorer --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_verify_wave_receipts -v
```

Focused negative/mutation tests cover clean no-site-packages regeneration, raw/manifest/output hash tampering, exact metric/donor-range/zero-row/limitation mutations, report/provenance drift, strict JSON duplicate keys and non-finite constants, and README/workflow pin drift. Unified `14/85/21` remains the historical campaign count; the human iris expression receipt is additive, leaves Wave 15 expanded-donor semantics unchanged, and is externally pinned.

## Verify the ESMFold2 BACE structural-hypotheses dossier

The standalone verifier does not import the generator. It hashes every preserved raw artifact, reparses all five coordinate CIFs (four validated successes plus the complete-but-unvalidated 7D2V seed 20261220 failure), recomputes receptor sequence/atom inventory, inherited-CCD ligand topology/chirality and RDKit InChIKey, optimal O11/O12 primary and same-name auxiliary ligand/contact metrics, cross-seed spreads, conformer-leakage comparisons, geometry denominators/worst outliers, directional ipTM, unobserved terminal ranges, preflight correction, failure retention, historical tree pins and claim boundaries. The production CLI requires an external receipt SHA-256; `.github/workflows/bace-esmfold2-hypotheses.yml` carries the final literal release pin plus focused and unified `14/85/21` lanes.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_esmfold2_hypotheses.py \
  --receipt-sha256 bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384 --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_esmfold2_hypotheses -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_wave_receipts.py --check-explorer --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_verify_wave_receipts -v
```

Focused mutation tests cover dropped/partial models, seed/status changes, ligand stereochemistry, primary/auxiliary metric tampering, confidence-as-accuracy and leakage claims, fifth-CIF retention, unobserved terminal ranges, directional ipTM, preflight memory correction, historical preservation and no-clobber deterministic regeneration. Unified `14/85/21` remains the historical campaign count; this additive receipt leaves Wave 13/14 and expanded-donor/human-iris packets unchanged.

## Verify the Wave 14 BACE template/model-feasibility dossier

The standalone standard-library verifier does not import the generator. It independently reparses all `11` raw mmCIF deposits, recomputes full-construct sequence/entity mappings, target-label/donor-label/donor-author maps, per-altloc standard-heavy-atom completeness, zero occupancy, B factors, ligand/water/flank context and exact scientific partitions. It invokes the pinned Wave 13 verifier for all AA/AB/BA/BB native-contact and water semantics, checks partial-water identity exclusions, unchanged redocking gates, all `19` Wave 13 blockers, historical tree hashes, exact zero model/state/docking counts, canonical report, strict schemas and source/output hashes. Host package presence and Python patch versions are not semantic. The production CLI requires an external receipt SHA-256; `.github/workflows/bace-template-feasibility.yml` carries the final literal release pin on this wave branch and `main`, plus separate pinned Wave 13 and unified `14/85/21` verification lanes. In-process no-pin calls are only for temporary mutation tests.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_template_feasibility.py \
  --receipt-sha256 1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5 --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_template_feasibility -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_receptor_state_policy -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_wave_receipts.py --check-explorer --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_verify_wave_receipts -v
```

Twenty-seven baseline focused tests plus review-regression tests cover no-tool/no-model blocking, exact coverage and donor counts, wrong mappings/hashes, missing atoms/zero occupancy, altloc averaging/promotion, high-B/context omissions, donor-to-native relabeling, model/manifest/receipt/claim-flag contradictions, stale success, coordinated Wave 13 state substitution, partial-water promotion, geometry/validator absence, gate drift, external receipt mismatch, deletion/truncation/duplication, strict JSON, public claims/CI command shapes, clean no-site-packages regeneration, safe output boundaries and Wave 11-13 historical preservation. Unified `14/85/21` remains a historical campaign count; Wave 14 is its own externally pinned verification lane.

## Verify the Wave 13 BACE receptor-state/completeness policy

The standalone standard-library verifier does not import the generator. It independently reparses both raw mmCIF deposits and Wave 11 deposited-frame SDF poses, rederives all partial-atom/gap/altloc identities and geometry labels, complete A/B and four-candidate native-contact inventories, state-specific water contacts/clashes and occupancy/displacement membership, the ordered 19-blocker list, 53=52+OXT diagnostic separation, exact zero-run semantics, strict schemas, report/policy hashes, receipt inventory and source hashes. The production CLI requires an external receipt SHA-256; `.github/workflows/bace-receptor-state-policy.yml` carries the final literal release pin. In-process no-pin calls are only for temporary mutation tests.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_receptor_state_policy.py \
  --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_receptor_state_policy -v
```

Twenty-seven focused methods include exact counts/IDs/contact chemistry, actual-terminus ASP390 classification, flap/10s-loop report consistency, nested-receipt inventory, public README/CI link and claim checks, clause-local efficacy/reversibility/PK claim regressions, unique anchored CI-command shape checks, exact command/Python provenance regressions, deterministic regeneration, deletion/substitution/truncation, A promotion, coordinate averaging, 0.6/0.4 occupancy flips, LEU126 omission, whole-residue/zero-occupancy handling, partial-water promotion, state-specific contact/water mutation, reference-pose/frame substitution, stale success, contradictory run counts, schema/duplicate/nonfinite JSON, blocker reordering and failed-rerun invalidation. Wave 11/12 artifacts and the unified `14/85/21` receipt accounting are unchanged.

## Verify the Wave 12 verubecestat native-redocking blocker dossier

The independent verifier recomputes native identities, separate A/B contacts, exact altloc states, declared-range completeness, internal gaps, unique waters, boxes, the ordered blocker list, PDBQT identity/index/type/topology, chemically correct SMILES-IDX and H-PARENT semantics, fresh temporary-directory mk_export on every verification, native heavy/polar-H coordinates, exact exported atom/bond/stereo and retained-artifact agreement, diagnostic PDB/PQR atom content, semantic zero-run evidence and the verifier-owned report hash. Every JSON document has exact top-level schema/keys and security-relevant nested keys. The production CLI requires `--receipt-sha256`; `.github/workflows/bace-verubecestat-redocking.yml` carries the final literal release pin. In-process no-pin calls are only for temporary mutation tests.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_verubecestat_redocking.py \
  --receipt-sha256 <release-receipt-sha256> --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_verubecestat_redocking -v
```

Eighteen focused methods include direct whole-residue deletion, zero/partial-zero occupancy, duplicate waters, A/B deletion/falsification/occupancy flips, coordinated blocker substitution/duplication/deletion/reordering, bare-ATOM and TORSDOF/ENDBRANCH deletion, index/type/reorder/duplicate corruption, stale diagnostic PDB/PQR, execution/report edits, every-document schema/key drift, duplicate/nonfinite JSON, unexpected files and failed-rerun receipt invalidation. Unified `14/85/21` accounting is unchanged.

## Verify the zero-docking BACE pair structural-readiness dossier

The verifier reads only committed files and independently checks raw coordinate and CCD identity, reference-pose coordinates and isomeric InChIKeys, all four exact pairs, source/run linkage, plans, provenance, strict schemas, path confinement, and receipt hashes. It performs no network access or docking.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_pair_structural_readiness.py \
  --receipt-sha256 030036b46a87025b8144088ac8054b55462a17f2d423f8ba39a1e4832f1428ab
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_pair_structural_readiness -v
```

The 17 focused tests include positive verification of all four exact pairs plus exact per-compound Desk-run/artifact identity binding, canonical raw-coordinate paths, verifier-owned file/directory-set digests, mechanism vocabulary and matrix/plan agreement, complete pair-side metadata, chain/UniProt swaps, ligand and CCD/stereo changes, missing/non-3D/frame-shifted coordinates, raw/reference hash drift, source-label and run-linkage removal, false candidate promotion, unexpected paths, duplicate JSON, and receipt-SHA mismatch. Reviewer regressions cover lanabecestat→verubecestat run substitution, coordinated raw-file rename, receipt-enumerated unexpected files/directories, `missing_control_label`, and pair-only chain mutation.

## Reproduce the hue-window exploration

Run from this repository with Python 3.11 or later; only the standard library is used:

    python analysis/simulate_hue_window.py --assumptions analysis/hue_window_assumptions.json --out analysis/new-hue-window-run
    python -m unittest discover -s analysis -p test_hue_window.py -v

The output folder must be new. The model is analytical: bounded stromal backscatter, power-law eumelanin and pheomelanin absorbance, and a constant or red-edge return from behind the stroma. Color is CIE 1976 L\*a\*b\* for the CIE 1931 2° observer under illuminant D65, read from [unmodified CIE tables](cie-tables/README.md) whose SHA-256 values are pinned in the assumptions; the script refuses a changed table. Hue windows are ±20° hue-angle ranges centred on declared reference spectra, with chroma and luminance floors applied separately. Stroma scattering is swept and then calibrated: only settings whose pigment-free stroma over a dark back reads as blue are used to interpret pigmented cases. The eumelanin wavelength exponent (3.48) comes from a published melanosome absorption law; every other iris input is an assumption, and [the assumptions file](hue_window_assumptions.json) records the provenance and limits of each. No measured iris spectrum is used, and scenario counts are not probabilities. The first changes that could alter the results are a measured pheomelanin visible spectrum and a measured back return.

## Reproduce the measured-melanin runs

Run from this repository with the project virtual environment (Python 3.12.16, NumPy 2.5.4 for the optics model; the hue-window model uses only the standard library):

    .venv/bin/python3 analysis/optics-v1-measured-melanin-run-2026-11-09/simulate_optics_v1.py --assumptions analysis/optics-v1-measured-melanin-run-2026-11-09/assumptions.json --out analysis/new-optics-measured-run
    cd analysis/optics-v1-measured-melanin-run-2026-11-09 && ../../.venv/bin/python3 -m unittest test_optics_v1 -v
    .venv/bin/python3 analysis/simulate_hue_window_measured.py --assumptions analysis/hue_window_assumptions_measured.json --out analysis/new-hue-window-measured-run
    python -m unittest discover -s analysis -p test_hue_window_measured.py -v

Output folders must be new. Both runs replace the previously assumed power-law melanin spectra with the measured Sarna & Swartz 1988 extinction coefficients in [melanin-spectra/](melanin-spectra/README.md), whose SHA-256 values are pinned in the assumptions; the scripts refuse a changed table. The shapes are linearly interpolated and normalized to 1.0 at 550 nm. The 550 nm magnitudes and every other iris input remain order-of-magnitude assumptions; these are hypothetical models, not measured iris color. The optics script, its assumptions and its tests live inside the run directory and read the CIE tables and melanin CSVs through relative paths, mirroring the original optics v1 run. A measured pheomelanin visible spectrum is no longer an outstanding input for these models; a measured back return still is.

## Reproduce the KT-939 comparison

From this repository in the existing development container, using the source XML already fetched by the withdrawal intake:

    python3 analysis/compare_kt939_thiamidol.py --xml ../regen-workbench/data/literature/iris-withdrawal-2026-10-17/kt939.xml --out analysis/new-kt939-comparison --plot
    python3 analysis/verify_artifacts.py
    python3 -m unittest discover -s analysis -p test_feasibility.py -v

The comparison requires RDKit; the optional figure uses matplotlib and Pillow. The actual run used Python 3.12.3 and RDKit 2023.09.3 in the existing development container. The output directory must be new. The script pins the prior XML hash, checks source identity and parses reported values, checks the two neutral molecular graphs against declared formulas and a shared core, and calculates each assay's IC50 ratio separately. No curves are refitted and no affinity or withdrawal rate is inferred. The database InChIKey is retained as source metadata, not recalculated by this runtime. Output hashes and software versions are recorded in the receipt, and the PNG figure was inspected visually.

If using another source cache, supply its KT-939 XML path. The [original withdrawal source records](withdrawal-evidence-run-2026-10-17/sources.json) identify the public XML URL and required hash. This run reused existing snapshots without a new fetch. Git newline conversion is disabled to preserve exact hashed bytes, including the original CRLF CSV rows. Previously committed artifacts and receipts are unchanged.

## Reproduce the withdrawal analysis

Use the existing research runtime for source intake and the optional scientific figure. With this repository mounted as /lab/projects/iris-color:

    python /lab/projects/iris-color/analysis/intake_withdrawal_sources.py --cache /lab/data/literature/iris-withdrawal-new
    python /lab/projects/iris-color/analysis/extract_withdrawal_evidence.py --cache /lab/data/literature/iris-withdrawal-new --clinical-inputs /lab/projects/iris-color/analysis/withdrawal_clinical_inputs.json --out /lab/projects/iris-color/analysis/new-withdrawal-evidence
    python /lab/projects/iris-color/analysis/demonstrate_recovery_identifiability.py --assumptions /lab/projects/iris-color/analysis/recovery_identifiability_assumptions.json --out /lab/projects/iris-color/analysis/new-recovery-identifiability --plot

Output directories must be new. Intake is bounded to three declared primary records. Available source XML and metadata use Regen's existing HTTP/provenance helpers; a failed publisher download is reported, not replaced by an asserted snapshot. KT-939 text values are parsed from the actual source paragraph. Clinical mean changes are declared manual transcriptions from publisher text inspected through the web tool. They produce descriptive mean contrasts, without significance tests or pharmacokinetic fits. Thiamidol 2018 endpoint qualification uses an explicitly identified rehosted accepted manuscript; no exact curve points are digitized.

The counterexample extends the existing linear pigment balance. Its three parameter sets are intentionally constructed to coincide during action. Old and newly made inventory are tracked separately, assuming no label recycling. Calculation residuals report overlap and accounting. All rates and times are hypothetical. Drug retention and delayed target recovery are excluded from this particular comparison; the earlier exposure model addresses those as separate hypotheses. The plotted example is not a fit to the withdrawal studies or to iris biology.

## Reproduce the ampyrone extraction

Inside the full Regen Workbench image, with this repository mounted as /lab/projects/iris-color:

    python /lab/projects/iris-color/analysis/fetch_ampyrone_sources.py --cache /lab/data/literature/iris-ampyrone-new
    python /lab/projects/iris-color/analysis/extract_ampyrone_data.py --input /lab/data/literature/iris-ampyrone-new/supporting-data.xlsx --out /lab/projects/iris-color/analysis/new-ampyrone-extract --plot

The source workbook is read without editing through Python's standard-library ZIP/XML reader. Its exact snapshot hash is pinned. The output folder must be new. The numerical cells were declared after inspecting source layout and figure mapping, before calculating summaries. Ratios divide matched condition means within each endpoint. Original values, source issues and endpoint-specific replication limits are exported. No sample labels are repaired, donor counts inferred, new significance tests performed, or new kinetic constants fitted. Figure 2 contains means/dispersion rather than replicate-level curves. Scientific plotting uses the existing matplotlib runtime. The original XML/workbook stay in ignored literature storage; source sizes and hashes are exported.

## Reproduce the binding benchmark

Inside the full Regen Workbench image, with this repository mounted as /lab/projects/iris-color:

    python /lab/projects/iris-color/analysis/build_binding_benchmark.py --inputs /lab/projects/iris-color/analysis/binding_benchmark_inputs.json --cache /lab/data/literature/iris-binding-benchmark-new --out /lab/projects/iris-color/analysis/new-binding-benchmark --plot

The runner uses existing Regen HTTP/provenance helpers, public source XML/PDF and PubChem properties, then RDKit 2026.03.6 for the recorded structures. Use a fresh output directory; a fresh cache is appropriate when changing identity queries. Raw XML/PDF stay in ignored literature data. Nineteen public property snapshots are exported with hashes. The eleven manually declared MST estimates/confidence values must match the fetched XML table; other source-specific values are retained as declared transcriptions.

Fingerprint settings are declared before calculation. Parent preparation uses FragmentParent and Uncharger, preserving returned stereochemistry without canonical tautomer enumeration. All returned graphs were unchanged by those operations in this run. Chiral sensitivity concerns the database representations, not verified experimental mixtures or assay-pH species. The outputs include the full 88-pair matrix, three nearest neighbors under each representation, reference-only nearest neighbors and seven separate descriptor-range checks. No predictor, calibrated applicability-domain cutoff or aggregate candidate score is fitted.

## Reproduce the exposure model

The full Regen Workbench image provides scipy 1.17.1, numpy 2.3.5 and matplotlib 3.11.2. With this repository mounted as /lab/projects/iris-color:

    python /lab/projects/iris-color/analysis/simulate_exposure.py --assumptions /lab/projects/iris-color/analysis/exposure_assumptions.json --out /lab/projects/iris-color/analysis/new-exposure-run --plot

The output folder must be new. The saved receipt contains all parameters, software versions, source hash and generated-file hashes. The solver uses an explicit Jacobian and records drug accounting, nonnegativity and capacity bounds. The static scientific SVG is portable; a PNG preview is written beside the output folder and is not part of the hashed run package. No candidate-specific parameters are fitted.

Two comparisons are kept separate: equal initial free concentration with differing preloaded inventories, and equal input histories with differing achieved exposure. Threshold statuses distinguish a crossing from a response already below threshold. Activation and suppression use different mappings from the placeholder target effect to pigment synthesis; a 10% target effect is not universally a 10% source change.

## Repeat the new source checks

Inside the full Regen Workbench image, with this repository mounted as /lab/projects/iris-color:

    python /lab/projects/iris-color/analysis/audit_tyr_assays.py --cache /lab/data/iris-tyr-assays-new --out /lab/projects/iris-color/analysis/new-tyr-audit
    python /lab/projects/iris-color/analysis/qualify_tyr_records.py --input /lab/projects/iris-color/analysis/new-tyr-audit

The first command performs bounded pagination through public target, activity, assay and document endpoints, records actual fetch provenance, and checks identifier/page completeness. Full activity/assay responses stay in workbench data; selected fields are exported. The second command flags a declared partial set of secondary sources and species conflicts. It retains every activity ID and does not pool measurements or rank compounds by potency.

The IP3R2 extraction reads two original public source workbooks obtained through Regen's HTTP/provenance functions:

    python analysis/extract_ip3r2_data.py --input PATH_TO_ORIGINAL_WORKBOOKS --out analysis/new-ip3r2-extract

See the run's source URLs and SHA-256 values in [summary.json](ip3r2-data-run-2026-10-17/summary.json). Output folders for the audit and workbook extraction must be new. The extraction uses Python's standard-library ZIP/XML reader and statistics module; it does not modify Excel files, infer donor independence, or perform significance tests.

## Reproduce the balance

Run from this repository with Python 3.11 or later:

    python analysis/simulate_feasibility.py --assumptions analysis/feasibility_assumptions.json --out analysis/new-feasibility-run --plot
    python -m unittest discover -s analysis -p test_feasibility.py -v

Only the optional figure needs matplotlib and numpy. The model is analytical and uses the standard library. Output directories must be new. Null threshold times mean unreachable in finite time under the stated continuing assumptions.

Native loss k0 is derived from the assumed baseline pigment half-life. Baseline synthesis equals k0 for a mobile pool initially normalized to one. A drug hypothesis changes synthesis to f*k0 and adds loss a:

    dm/dt = f*k0 - (k0+a)*m
    total pigment fraction = p + (1-p)*m

The added loss is kept separate from the baseline source. During hypothetical recovery, the added pathway stops and production becomes b*k0. The default b=1 returns toward the modeled starting balance; b=5 explores an additional recovery-control assumption. Keeping b>1 active could overshoot the original balance.

No parameter value is fitted to iris biology. Neither threshold times nor grid counts are clinical forecasts or probabilities. A pigment fraction is not an eye color.

## Repeat the workbench chemistry

With the existing Regen Research Desk running locally on port 8092:

    python analysis/run_workbench_comparison.py --out analysis/new-compound-comparison

The script creates or reuses its named iris campaign within appearance research, then submits seven free public-identity/descriptor jobs through the existing service. It does not edit workbench source or read credentials. It exports only this campaign and the corresponding public results. Original complete job folders stay in workbench data; the imported manifests still describe those originals. The local receipt identifies the selected exported files.

Reference structures came from exact returned PubChem CIDs, including stereochemistry. Calculated logP is RDKit's descriptor for the represented structure; it is not a measured pH-dependent distribution coefficient. TPSA uses square angstroms and molecular weight uses g/mol.

## Repeat the human iris check

Inside the full Regen Workbench image, with this repository mounted as /lab/projects/iris-color:

    python /lab/projects/iris-color/analysis/intake_iris_atlas.py --data /lab/data/iris-pigment-2026-10-17
    python /lab/projects/iris-color/analysis/check_iris_targets.py --input /lab/data/iris-pigment-2026-10-17/human-iris.h5ad --collection /lab/data/iris-pigment-2026-10-17/cellxgene-collection.json --out /lab/projects/iris-color/analysis/new-iris-target-run

The intake uses the existing Regen HTTP/provenance functions. It fetches the identified public CZI collection and Iris dataset, validates the advertised asset size, and records its SHA-256. The 704,151,872-byte matrix stays in ignored local workbench data. Its hash is dc50696b177eb47b5bc5160df69a3ab74aba60dc6a402ad6ebca0e5057c5ec4c.

The prespecified panel is TYR, OCA2, SLC45A2, TPCN2, OPTN, RCHY1, TBK1, MLANA, PMEL, MITF, PTK2 and ITCH. Gene symbols must resolve uniquely. The analysis uses raw counts above zero as a detection indicator, retains author cell labels, and reports the source donor labels without treating overlapping pooled groups as independent donors.

Checks cover finite nonnegative integer values in the selected panel, annotation totals, per-gene denominators, and co-detection bounds. The entire transcriptome was not count-audited. Counts were not depth-normalized; ambient RNA, nuclear capture and dropout may affect detection. No differential-expression test, protein activity, pigmentation response, age/color comparison or turnover estimate is produced.

The iris subset has four individually named donor labels and two overlapping pooled labels. Its six labels must not be presented as six independent donors. Public institutional donor codes are retained only in source-group aggregate summaries.


## Reproduce the F5 washout-kinetics pipeline

Run from this repository with the project virtual environment (NumPy and SciPy required):

    .venv/bin/python3 analysis/fit_washout.py --assumptions analysis/washout_assumptions.json --out analysis/new-washout-fit-run
    .venv/bin/python3 -m unittest discover -s analysis -p test_washout.py -v

The output directory must be new. The assumptions JSON (`analysis/washout_assumptions.json`) declares the synthetic ground-truth parameters, noise levels, and readout flags. The CLI generates synthetic data from those parameters, fits the model, and writes fitted parameters, confidence intervals, per-timepoint residuals, `receipt.json`, and `MODEL_REPORT.md`. Supply `--input PATH.tsv` to fit real data instead of generating synthetic data.

The pipeline is deliberately built to consume Phase-2 paired-washout data the moment a facility delivers it; today it is validated only on clearly labeled synthetic data. The identifiability calculation in `analysis/withdrawal-and-recovery.md` shows that total pigment alone cannot separate a fixed persistent pool, partial production suppression, and added loss — three mechanisms that share one total-inventory curve. The requested readouts in `research/core-facility-quote-request.md` section 3 (heavy/light melanin isotope-ratio, free-compound LC-MS/MS, total melanin, and cell-count normalization) are the minimal set this pipeline needs to break that symmetry. No real washout data are claimed as fitted.

Developed by AI assistant; owner-reviewed before interpretation.


## Reproduce the paired generic synthetic G1 design simulation

Run from this repository with the existing project virtual environment (Python 3.12.16, NumPy 2.5.4, SciPy 1.18.1); no additional dependency is used:

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -m unittest discover -s analysis -p 'test_washout*.py' -v
    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/simulate_washout_design.py --assumptions analysis/washout_design_assumptions.json --out analysis/new-paired-washout-design-run
    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -m unittest discover -s analysis -p 'test_*.py' -v
    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/verify_artifacts.py

The output path must be new; an existing path exits with an error without changing its contents. The receipted November 15 run used `analysis/washout-paired-design-simulation-run-2026-11-15` as the output path. `washout_design_assumptions.json` is the frozen generic/non-calibrated input. Its `ic50` values describe only assumed free-compound synthesis inhibition, not accumulated-pigment IC50. `washout_design.py` reuses the unchanged `simulate_washout`, `fit_washout`, `PARAM_NAMES`, `write_json`, and `build_receipt` primitives.

Full uses nine timepoints, three replicates, and three systems (two generic synthetic donors plus one MNT-1 reference cell-line system). Reduced uses five timepoints, two replicates, one synthetic donor, and MNT-1; minimal uses four timepoints with the same two systems and two replicates. Reduced/minimal records are exact nested subsets of the full observations. System/pair effects are shared across arms and random streams are common across ratios; no donor mixed-effects model is fitted. Every candidate design retains total melanin, free compound, and isotope `old_fraction` readouts. No-isotope fits are labelled diagnostic negative controls only.

**Independent-review correction:** the superseded development output incorrectly used record-level Wilson intervals and scenario-mixed no-isotope aggregates. Those outputs are not valid evidence. Within-system replicates are correlated, scenario copies use common random numbers, and scenario-mixed records have no single probability meaning. The corrected run removes the Wilson utility and every record-level inferential probability interval. Decisions, failures, and CI coverage now contain only descriptive matched-fit counts/fractions within one scenario/design. No primary or control result is pooled across scenarios; each no-isotope comparison is matched on scenario, design, system, replicate, and observations.

The actual run contains 68 primary paired records (136 separate arm fits) as operational run-size accounting, not pooled-scenario evidence, with no primary fit or covariance failures. Descriptive counts of both proposed conditions, reported separately for each scenario/design, were:

| True half-time ratio | Full | Reduced | Minimal |
| ---: | ---: | ---: | ---: |
| 1.00 | 9/9 | 4/4 | 4/4 |
| 1.25 | 9/9 | 4/4 | 4/4 |
| 1.50 | 4/9 | 2/4 | 2/4 |
| 2.00 | 0/9 | 0/4 | 0/4 |

At true ratio 2.00, descriptive both-arm recovery >=0.80 counts were 3/9 full, 1/4 reduced, and 1/4 minimal; mean fitted thiamidol-labelled recovery was 0.792, 0.784, and 0.775 respectively. Separately within each scenario, full-design KT-939-labelled no-isotope old/new median-CI width ratios were 264.85/297.63 with covariance failures 3/9; these common-random-number repetitions are not independent confirmations. Full thiamidol-labelled width ratios and covariance-failure counts were 15.54/16.96 and 1/9 at ratio 1.00, 22.31/24.46 and 7/9 at 1.25, 2.96/2.65 and 5/9 at 1.50, and 4.91/6.07 and 8/9 at 2.00. In every reduced/minimal scenario, no-isotope covariance failed for 4/4 fits per arm and old/new CI width ratios were not evaluable. These are correlated descriptive records, not independent Bernoulli samples, probabilities, or pooled-scenario evidence; they do not select a preferred design.

The ratio `<1.5` and both-arm day-14 recovery `>=0.80` conditions remain proposed, configurable, owner-unapproved metadata, not go/no-go criteria or formal equivalence. Isotope recoverability is an identifiability diagnostic, not an assay LOD measurement. MNT-1 is not a donor. Linearized/delta-method CIs showed imperfect descriptive coverage counts and sometimes large recovery widths in this synthetic run; they are not guaranteed uncertainty intervals. No variance estimator, mixed-effects population model, independence correction, or formal decision probability is supplied. No ocular, clinical, facility-contact, spending, adoption, or gate-passage conclusion follows.

Validation observed after the review correction: focused `test_washout*.py` passed 39/39; full top-level analysis `test_*.py` passed 99/99; measured-melanin optics passed 16/16 with `PYTHONDONTWRITEBYTECODE=1 ../../.venv/bin/python3 -m unittest test_optics_v1 -v` from `analysis/optics-v1-measured-melanin-run-2026-11-09`; no skips were reported. New regressions independently check noiseless forward truths, realized shared arm multipliers, configured true ratios, one-arm failure decisions, every runtime source and assumptions hash, and the saved November 15 receipt/artifacts read-only. The artifact verifier passed 120 selected artifacts with the project `.venv`. The earlier `/usr/bin/python3` 3.12.3 artifact-verifier attempt failed before script execution with `ModuleNotFoundError: No module named 'json'`; the existing `.venv` invocation succeeded. The corrected run was regenerated once after preserving `/tmp/iris-washout-paired-design-simulation-run-2026-11-15-pre-review-backup`; its two output hashes, four runtime-source hashes plus CLI receipt hash, and assumptions hash passed independent read-only verification. An output collision returned exit 2 with unchanged `results.json`. The November 10 archive and legacy washout files remained unchanged.

### Read-only nested comparison and scenario summary

Run the archived paired verifier from the repository root with the documented illustrative ratio cutoff:

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/verify_artifacts.py --paired-washout analysis/washout-paired-design-simulation-run-2026-11-15 --compare-nested --scenario-summary --ratio-cutoff 1.497

`--scenario-summary` requires `--compare-nested` and therefore a paired run. The CLI verifies the receipt, frozen assumptions, four runtime sources and two output artifacts first, then checks the `results.json` bytes again and parses those verified bytes once for both reports. Empty or duplicate scenario names, duplicate system/replicate pairs, and empty, non-string, or whitespace-padded system identities fail closed. `observed_pairs_by_design` counts distinct synthetic system/replicate pairs in each design; `pairs_in_any_design` is their union; `shared_evaluable_pairs` counts the three-design intersection evaluable in all three; and `unevaluable_within_shared_pairs` counts shared pairs unevaluable in at least one design.

Each scenario row's `by_system` mapping repeats `observed_pairs_by_design`, `pairs_in_any_design`, `matched_pairs`, `shared_evaluable_pairs`, and `unevaluable_within_shared_pairs` within one exact system identity. Each nested-comparison row likewise has `by_system` matched/baseline-only counts, evaluable paired-ratio counts, the same condition-transition fields, and strict-cutoff baseline/nested below and disagreement counts with pair windows. Both reports reuse the existing condition-state, three-design, and strict-cutoff implementations. System counts reconcile to their scenario or comparison totals. A system absent from reduced/minimal has zero matched and shared pairs, not an unevaluable fit; unevaluable shared pairs remain a separate count.

The report includes the receipt's exact-byte SHA-256. A reviewer with an
independently recorded digest can supply `--receipt-sha256 SHA256` to check
archive identity before reading the receipt's file inventory.

The fresh archived results are identical in all four scenarios:

| Scenario | Full observed | Reduced observed | Minimal observed | Pairs in any design | Shared evaluable | Shared unevaluable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `ratio_1_00` | 9 | 4 | 4 | 9 | 4 | 0 |
| `ratio_1_25` | 9 | 4 | 4 | 9 | 4 | 0 |
| `ratio_1_50` | 9 | 4 | 4 | 9 | 4 | 0 |
| `ratio_2_00` | 9 | 4 | 4 | 9 | 4 | 0 |

The same per-system coverage applies to each archived scenario:

| System | Full observed | Reduced observed | Minimal observed | Any design | Three-design matched | Shared evaluable | Shared unevaluable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `MNT-1` | 3 | 2 | 2 | 3 | 2 | 2 | 0 |
| `synthetic_donor_1` | 3 | 2 | 2 | 3 | 2 | 2 | 0 |
| `synthetic_donor_2` | 3 | 0 | 0 | 3 | 0 | 0 | 0 |

These are descriptive counts within each scenario and system, not pooled fractions or inferential statistics. Nested designs reuse observations, within-system replicates are correlated, and scenarios reuse common random numbers; none of these records are independent observations or independent confirmations. No Wilson interval, significance test, preferred-design claim, or pooled-scenario summary is produced. Every candidate design still requires the isotope old/new `old_fraction` readout alongside total melanin and free compound.

Fresh validation on 2026-11-28 passed **132/132** top-level analysis tests in 30.627 seconds with no skips. The paired verifier confirmed two outputs, four sources and the assumptions, with archived `results.json` SHA-256 `15b93eb9598093d710c57f0074604968c39dd5fecc1f778e75523a8d2ad3a11d`. For the full-to-minimal `ratio_1_50` comparison, the strict-ratio counts at cutoffs 1.49/1.497/1.50/1.51 were respectively baseline/nested below 1/1, 2/1, 2/2, and 2/2, with 0/1/0/0 disagreements. At 1.497, the sole disagreement is MNT-1 replicate 0 (baseline 1.495056284293369, minimal 1.4995133118240602); its stratum has baseline/nested below 1/0, synthetic_donor_1 has 1/1 with zero disagreements, and absent synthetic_donor_2 has 0/0 with zero disagreements. The general verifier separately confirmed **120 selected artifacts** and their analysis-script receipt hashes. These are software and archive-identity checks, not scientific validation.

### Synthetic old-fraction censoring and identifiability sweep (2026-12-15)

Additive Wave 9 asks how idealized old-fraction LOD/LOQ censoring, old-fraction noise, other-readout noise scaling and residual-label carryover change old/new-pool and day-14 synthesis-recovery identifiability within the unchanged generic synthetic washout model. It reuses legacy `washout_model.simulate_washout` without modifying any legacy washout file, archived run, gate criterion, verdict or settlement artifact.

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/simulate_washout_identifiability.py \
      --assumptions analysis/washout_identifiability_assumptions.json --out analysis/new-washout-identifiability-run
    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/verify_washout_identifiability.py \
      --run analysis/washout-identifiability-sweep-run-2026-12-15 \
      --assumptions analysis/washout_identifiability_assumptions.json
    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -m unittest discover -s analysis -p 'test_*washout*.py' -v

The frozen grid is exactly `192` cells / `768` arm fits: `2` truth cases (`persistent_low_turnover_old_pool`, `small_fast_turnover_old_pool`) x `4` LOD/LOQ pairs (`0/0`, `0.02/0.05`, `0.10/0.20`, `0.25/0.40`) x `4` old-fraction SDs (`0`, `0.005`, `0.01`, `0.02`) x `3` other-readout multipliers (`1`, `2`, `4`) x `2` carryover values (`0`, `0.03`), with generic paired `KT-939_synthetic`/`thiamidol_synthetic` arms, one synthetic MNT-1 system, two replicates and timepoints `[0,3,7,14,21]`. Carryover-heavy truth is `(old + carryover*new)/(old + new)`. Total `<= 1e-12` gives a null `undefined_zero_total` old observation; true signal below LOD gives a null `below_lod` observation (never numeric zero in the fit); `LOD <= signal < LOQ` gives a noisy numeric value with inflated SD and recorded clipping. The detection rule is idealized synthetic, not an empirical limit-of-blank or matrix-specific assay model. The fitter uses bounded `least_squares` with weighted total/compound and numeric old residuals, the recorded observed `cell_count` multiplying observed total to match per-cell normalization, below-LOD one-sided residuals using `max(2*old_fraction_sd, 0.5*loq, sigma_floor)` (an idealized synthetic constraint, not an exact censored-normal likelihood), omitted zero-total old residuals, and explicit fit/covariance failures. Every fit is attempted even when all old observations are below LOD; no-numeric-old/all-below-LOD are explicit flags/counts, not early non-evaluability. Falsely precise requires narrow width + declared bias threshold + non-covering generated truth; clipping aggregates separate clipped timepoints/observations from fits-with-any-clipping. Grid axes reuse common SeedSequence draws with system effects `[master,10,truth_index,system_index]` (shared across replicates, differing by truth) and pair/shared-noise/arm-noise streams including replicate indices.

Observed synthetic results (descriptive; cells are not probability samples and truth cases are never pooled): in `persistent_low_turnover_old_pool`, `365/384` fits were evaluable-descriptive, `7` wide-CI, `12` falsely-precise-narrow-biased-non-covering (`12` cells), `0` non-evaluable, with `120` below-LOD / `96` below-LOQ / `1704` above-LOQ old observations and `96` clipped compound timepoints across `96` fits (`0` clipped old-fraction timepoints); in `small_fast_turnover_old_pool`, `269/384` were evaluable-descriptive, `68` wide-CI, `2` falsely-precise, `45` covariance-failed, `0` fit-failed, `72` no-numeric-old fits (all below LOD, `24` cells) still fit, with `840` below-LOD / `264` below-LOQ / `816` above-LOQ observations, `78` clipped old-fraction timepoints across `63` fits and `96` clipped compound timepoints across `96` fits. First grid crossings are reported separately per truth case with explicit `not_reached_within_grid`; in the small fast truth no-numeric/all-below-LOD first appear at LOD/LOQ `0.25/0.40` and covariance failures at `0.10/0.20`, while no all-fits crossing occurred in either truth. The `0.10` coordinate is a reference coordinate only for the proposed, owner-unapproved old-pool-fraction LOD criterion (`gate_criterion_0_10_status: proposed_not_owner_approved`, `gate_criterion_0_10_used_as_approved: false`, `gate_passage: false`); `design_adoption`, `wet_lab_work`, `experimental_detection_limit_claimed`, `assay_lod_established` and `ocular_or_clinical_claims` are all false. `verify_washout_identifiability.py` checks strict JSON, exact source/output/grid/reference sets, hashes and byte counts, receipt/results/assumptions metadata agreement, independently recomputed truth-case derivations (cell outcomes, false/wide IDs, first crossings, LOD slice, proposed-coordinate status), `inference_scope`, runtime receipt versions, independently reconstructed SeedSequence effects/true parameters and derived truths, observation/true-signal/preclip/clipping/CI/metric consistency, censoring conservation, null below-LOD encoding, null non-evaluable width ratios, unexpected run-directory entries, absence of pooled metrics and claim-boundary flags; hashes do not establish scientific validity. CI `wave-analysis-checks.yml` executes both new test modules and this verifier pinned to the final receipt SHA-256 against the run and assumptions; a report-language regression test rejects the former stale all-censored/not-evaluable sentence. The report cites the literature boundary: Chen 2021 (PMID 33549605, new-pathway intermediate tracing not old-polymer LOD), Affenzeller 2019 (PMID 31622353, isolated melanin chemical-marker UV LOD/LOQ not old-fraction LOD), Hou 2025 (PMID 41159291, MNT-1 total-pigment washout without old/new separation), and the targeted search finding no direct experimental old-pool/heavy-light melanin-fraction LOD in human melanocytes.

### Reporting-invariant regression checks

`verify_artifacts.py` exposes `verify_reporting_invariants(results)`, and the `--compare-nested` CLI path runs it on the already-verified `results.json` bytes before computing comparisons. It fails closed if any of these invariants break:

- no pooled, matched-aggregate, or Wilson reporting key appears anywhere in the serialized results: every lowercased key equal to `pooled`, starting `pooled_`, containing `_pooled`, starting `matched_aggregate`, or starting `wilson` is rejected, together with the exact names `scenario_aggregate` and `cross_scenario_summary`; a scan of the archived artifacts and paired results found legitimate linearized/delta-method CI-diagnostic keys (`confidence_intervals`, `parameter_ci`, `derived_metric_ci`, `ci_method`), so `p_value`, `significance`, and `probability` are not blanket-rejected and the families stay restricted to pooled/matched/Wilson;
- scenarios keep their three designs separate: a scenario has only `name`, `half_time_ratio`, and `designs`, each design summary's `n_pairs` equals its own record count, and its semantics declare descriptive reporting within one scenario/design with no scenario pooling;
- every declared design and every fitted arm retains all three readouts: total melanin (`total`), isotope `old_fraction`, and free compound (`compound`);
- `isotope_readout` has exactly the keys `required`, `fit_field`, and `interpretation`, with `required` true, `fit_field` `old_fraction`, and the archived identifiability interpretation; each design declaration has exactly its five keys (`timepoints_days`, `replicates`, `systems`, `system_accounting`, `readout_flags`), so an extra or nested `isotope_readout`, `required`, or `enabled` block fails closed; no-isotope fits stay labelled `diagnostic_only_isotope_remains_mandatory`;
- every record's decision status is `evaluable` or `not_evaluable` (unknown statuses fail closed), and scenario, design, and ratio labels match their enclosing block.

`analysis/test_reporting_invariants.py` applies the verifier to the archived November 15 run read-only, pins its `results.json` SHA-256, hashes the run files before and after, and mutation-tests each rule above by injecting forbidden fields, bare/prefix/suffix pooled, matched-aggregate, and Wilson key variants at top level and nested depths, pooled summaries, missing readouts, contradictory isotope blocks, and unknown statuses. These are reporting and archive-identity checks, not scientific validation. Counts remain descriptive per scenario and design; the isotope readout remains mandatory in every candidate design.

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -m unittest discover -s analysis -p 'test_reporting_invariants.py' -v

### Scenario-coverage audit

`analysis/audit_scenario_coverage.py` cross-verifies the declared scenario set in `washout_design_assumptions.json` against the scenario names reported in a paired-design `results.json`—a declared-versus-reported coverage check no earlier script performed—and emits descriptive per-scenario counts only:

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/audit_scenario_coverage.py --assumptions analysis/washout_design_assumptions.json --results analysis/washout-paired-design-simulation-run-2026-11-15/results.json
    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -m unittest discover -s analysis -p 'test_scenario_coverage.py' -v

Declared and reported scenario ID sets must match exactly (a missing or extra scenario fails closed), declared and reported half-time ratios must agree, duplicate scenario IDs and duplicate (system, replicate) pairs within one scenario/design fail closed, and any pooled or Wilson reporting key anywhere in either document fails closed, reusing the forbidden-key patterns of `audit_strata_reporting.py`. Every fitted arm must retain the mandatory isotope `old_fraction` readout alongside `total` and `compound`. Output uses schema `iris-scenario-coverage-audit/1` with flags `descriptive_per_scenario_only: true`, `pooled_statistics_allowed: false`, and `confirmatory_claim_allowed: false`, plus SHA-256 pins of both input files; `--fixture` audits a synthetic fixture that embeds both documents, and `--out` refuses to overwrite an existing path. Counts stay within one scenario and design; correlated records and reused scenarios are not independent observations, so no pooled-scenario statistic and no Wilson interval is produced. Fresh validation on 2026-11-29 passed 17/17 new scenario-coverage tests, the full top-level analysis suite passed 174/174 (157 prior + 17 new) with the project `.venv`, and the general verifier still confirmed 120 selected artifacts with the archived `results.json` SHA-256 `15b93eb9598093d710c57f0074604968c39dd5fecc1f778e75523a8d2ad3a11d` unchanged.

### Strata status carriage in the desk receipt

`analysis/audit_strata_reporting.py` carries per-status entries alongside its per-scenario counts, and `analysis/export_desk_receipt.py` republishes them as `descriptive_per_scenario_counts.strata_reporting_audit.status_carriage`: each scenario keeps `evaluable`, `unevaluable` and `missing` as separate counts and entry lists, with flags `statuses_distinct`, `missing_never_coerced_to_zero`, `unevaluable_keeps_exclusion_reason` and `unevaluable_keeps_old_fraction`. An unevaluable entry keeps its `exclusion_reason` and the mandatory `old_fraction` readout flag; a missing entry keeps its `missing_reason` and never claims a readout or a coerced zero. The pinned wave4 scenario-coverage output still reproduces byte-identically (`iris-scenario-coverage-audit/1`, SHA-256 `42ef513796ed3b9f753e83956d57fdd435655ae8de29065313ba99e9f75b84ca` for the archived default inputs), and the regen-workbench `tools/cross_project_receipts.py` adapter still accepts the receipt because every required field is unchanged and no pooled or Wilson key is introduced.

    PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -m unittest discover -s analysis -p 'test_strata_status_carriage.py' -v

## Replay the paired synthetic washout archive

Use Python 3.12 with NumPy 2.5.4 and SciPy 1.18.1, as in the [GitHub Actions workflow](../.github/workflows/paired-washout.yml). Run from the repository root:

    python -B -m unittest discover -s analysis -p test_replay_paired_washout.py -v

The check verifies the archived receipt, generates a fresh run in a temporary directory and verifies its receipt. It checks the status, three proposed conditions and fitted half-time ratio for each of the 68 archived primary synthetic fits. Conditions must agree exactly and ratios may differ by up to 0.00001 to allow numerical drift across SciPy builds. This checks whether the synthetic result reproduces in software.

## Targets and structures

The existing CLI fetched:

    regen uniprot P14679
    regen uniprot Q04671
    regen pdb 7RK7
    regen afdb P14679

7RK7 is an immune complex containing a nine-residue TYR peptide. AF-P14679-F1 is a predicted scaffold. Neither was used to generate docking or affinity scores. Complete coordinates and original fetch receipts remain in local workbench data; the target assessment records IDs and file hashes.

## Reproduce the Phase-1 feasibility-gate evaluator

Run from this repository with Python 3.11 or later; only the standard library is used:

    PYTHONDONTWRITEBYTECODE=1 python3 analysis/evaluate_gates.py --report analysis/gate-evaluator-fixtures/valid-synthetic --criteria analysis/gate_criteria.json --out analysis/new-gate-evaluation-run
    PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s analysis -p 'test_evaluate_gates.py' -v

The output directory must be new. Schema 1.1 rejects malformed JSON, duplicate keys, unknown fields/files, missing compound or readout declarations, wrong/missing units, ambiguous booleans, non-finite numbers, inconsistent provenance, and mismatched gate/run metadata before creating output. A completely missing gate or an explicit null readout is "not evaluable", never silently passed. The evaluator writes `gate_evaluation.json`, `EVALUATION_REPORT.md`, and `receipt.json` with input/output SHA-256 values and the validated shared `data_kind`, `facility_id`, and `run_id`; it does not hardcode synthetic output or accept a measured label without the measured provenance declarations. Provenance references are checked for schema consistency, not authenticated as real facility evidence. See `analysis/README_gates_input_format.md` for the strict contract and `analysis/gate-evaluator-fixtures/valid-synthetic/` for complete fixtures. The archived November 10 schema-1.0 demo is preserved unchanged and is not accepted as new input. Thresholds remain predeclared and unchanged, including PROPOSED status awaiting owner confirmation. Tests exercise synthetic fixtures and hypothetical metadata paths only; no measured facility data, design adoption, feasibility verdict, or biological/clinical validation is claimed.

## Verify the Wave 16 bounded ESMFold2-to-PyRosetta refinement dossier

The standalone verifier does not import the generator. It hashes every preserved raw artifact and reparses all four input predictions, four refined coordinate outputs and full-atom traces; recomputes atom origins/displacements (with `observed_deposited` never used for prediction atoms), paired deposited-frame ligand/dyad/contact/pocket descriptors, explicit-disulfide/constraint/minimizer/launch settings and resource limits, cap arithmetic, all 15 paired CCTBX validation categories, 66F CCTBX/geostd geometry and chirality, mandatory RDKit isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`, all 19 retained Wave13 blockers, unchanged redocking gates/seeds, claim flags, strict JSON, historical tree pins and workflow wiring. `.github/workflows/bace-esmfold2-refinement.yml` carries the literal receipt SHA-256 plus focused mutation tests and unified `14/85/21` verification.

Focused adversarial tests cover failed-slot admission, retries, cap arithmetic, missing/extra/duplicate models, atom-origin and hydrogen/OXT drift, ligand identity/chirality/outlier hiding, validator/version/pin drift, all 15 validation categories, docking gates, 19 blockers, claim flags, historical preservation, strict JSON, no-clobber/output safety, RDKit availability and CLI literal-hash requirements. Unified `14/85/21` remains the historical campaign count; the Wave15 additive lanes are unchanged and the Wave16 refinement lane is additive and separately verified.

## Verify the Wave 17 BACE2 donor census

The standalone standard-library verifier does not import the generator. It invokes the corrected independent raw-mmCIF verifiers while retaining both superseded versions and original manifests byte-exact, confines the primary verifier's output to a disposable results copy, reverifies all 60 previous A175–183 files plus 39 two-region files, both original manifests and four additive correction/supersession files (105 current raw files), recomputes 60 chain-region records and 440 residue records, and validates source/revision/sequence/hash, occupancy, altloc, flank, entity, blocker, cap and no-action boundaries. Whole-residue B minima/maxima and per-state minima/maxima/positive-occupancy means are recomputed from raw atoms; canonical 440-residue and 60-chain CSV extrema are independently freshly derived rather than trusted from preserved fields. Offline mode forbids network access; online mode re-fetches all 11 exact RCSB URLs without redirects and compares bounded bytes and hashes. Exact committed archives are tested at a relocated root with explicit repository/dossier/raw paths. CI installs NumPy and RDKit and asserts RDKit/InChI imports before focused tests because unified/explorer lanes import them. The **Wave17 donor-census lane** remains outside unified `14/85/21`.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_donor_census.py \
  --offline --receipt-sha256 7b1bc4d384cdf96b5b98ba007cb1e68e02966e841e24dd5114432777943882dc --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_donor_census.py \
  --online --receipt-sha256 7b1bc4d384cdf96b5b98ba007cb1e68e02966e841e24dd5114432777943882dc --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace2_donor_census -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_wave_receipts.py --check-explorer --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_verify_wave_receipts -v
```

Thirteen mutation checks cover swapped residues, missing atoms, zero occupancy, altloc union, wrong mapping, source-hash and actual source-byte changes, omitted chains, stale/contradictory receipts, report tampering, raw-artifact deletion and B-extrema-only tampering with internally rehashed manifests/source integrity. The focused suite also checks deterministic no-site-packages regeneration, exact committed-archive relocated CLI verification with source/relocated byte identity, all raw-atom extrema, exact 11/20/60/440/19 scope, original 101-file preservation plus four additive correction files, 10/30 consumed and 20 remaining, zero eligible states/docking/promotions, unchanged gates and the `not_authorized` next-modeling boundary.

## Verify the Wave 18 missing-segment envelope

The standalone standard-library verifier never imports the generator. It independently reparses 7D5B mmCIF and native 66F, validates every heavy-atom graph and named-H inventory against raw chemical-component atom/bond records, recomputes both-direction shortest paths, exact clamped-AABB distances, all 208 atom/anchor margins, the full Cartesian N×C altloc-pair classifications and the 19-record derivative blocker set. All gaps remain UNKNOWN and no gap is cleared. Local committed sources need no network; both online-labelled and offline modes forbid network access. CI installs NumPy/RDKit for unified/explorer lanes and asserts RDKit/InChI imports before focused tests. The **Wave18 missing-segment-envelope lane** remains outside unified `14/85/21`.

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_missing_segment_envelope.py \
  --offline --receipt-sha256 1616791f83feb373285ea9afa74f284062f193766e9794dce5f49994f74f350e --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_missing_segment_envelope -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_wave_receipts.py --check-explorer --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_verify_wave_receipts -v
```

Thirty-one mathematical/adversarial checks cover straight/branched graphs, both directions, internal/terminal and off-by-one peptide edges, raw acidic/polar H inventories, sidechain/H coverage, actual derive_analysis synthetic-anchor all-four-pair clearance, unmatched altlocs, AA/BB-clear with AB-overlap, last-pair-overwrite detection, unchanged blank-pair membership, zero-occupancy/partial/nonfinite anchors, face/edge/corner/tangent geometry, NaN/disconnected/nonstandard inputs, radius/box/center/tolerance changes, swapped anchors, omitted atoms, control clearance and unrelated-blocker edits. Seven semantic mutations execute full offline dossier verification with consistently updated pins; byte-hash rejection is separate and a verifier-source mutation disables the primary analysis comparison to prove the semantic regression fails. Focused tests additionally require deterministic regeneration, exact committed-archive relocated CLI verification, historical 19-blocker preservation and zero model/docking actions.

## Verify and reproduce the Wave22 compound triage dossier

The registry, ranking and proxy-docking dossier are additive and outside unified `14/85/21`; historical Wave12 remains 80 planned / 0 actual. The proxy control failed the historical all-seed criteria, so candidate screening, four-seed diagnostic repeatability and the `assay_calibration_panel` are **`diagnostic_after_failed_proxy_control`** (`decision_grade=false`, `candidate_promotion_allowed=false`, `proxy_control_passed=false`, `historical_native_execution_rule_satisfied=false`, `candidate_proxy_results_decision_grade=false`). Vina scoring-function values are not measured affinity; the native gate is not cleared and all 19 Wave13 blockers remain. Panel entries are biochemical-assay calibration/control purchase hypotheses only (`commercial_availability_verified=false`, `vendor_quote_and_identity_purity_review_required=true`, `animal_ready=false`), never animal-ready. No purchase was made.

Evidence/report navigation: [report](bace-compound-triage-run-2026-12-22/report.md) · [laboratory handoff](bace-compound-triage-run-2026-12-22/laboratory_handoff.md) · [predeclared policy](bace-compound-triage-policy.json) · [candidate library](bace-compound-triage-run-2026-12-22/candidate_library.csv) · [ranked triage](bace-compound-triage-run-2026-12-22/triage_ranked.csv) · [assay calibration panel](bace-compound-triage-run-2026-12-22/procurement_candidates.csv) · [proxy docking results](bace-compound-triage-run-2026-12-22/proxy_docking_results.json) · [external model manifest](bace-compound-triage-run-2026-12-22/external_resources.json) · [receipt](bace-compound-triage-run-2026-12-22/receipt.json) · [Colab notebook](../notebooks/bace-compound-triage-colab.ipynb).

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_compound_triage.py --execute
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_compound_triage.py \
  --offline --receipt-sha256 065ad64d6c6979c5bece21afee1c0758b3d77140f30ee631a7dd8cddda828a76 --mutation-tests --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_compound_triage -v
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_wave_receipts.py --check-explorer --json
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_verify_wave_receipts -v
```

The standalone verifier recomputes the registry/properties/ranking, receptor repairs incl. retained heavy-atom movement, every native-pose symmetry-aware RMSD/required-contact/native-contact metric against prepared proxy geometry, all screening/four-seed diagnostic mode scores and the PAINS-filtered calibration panel; `--mutation-tests` checks duplicate counts, salts/stereo/protonation, deterministic ordering, diagnostic/claim tampering, reuse/energy flags, run-count inflation, native/proxy confusion, moved proxy atoms, provenance Python-patch stability, lab handoff citations, receipt/output hashes, notebook pins/local-tree guard and historical preservation. Deterministic regeneration across simulated Python patch and relocated git-archive verification are included.
## Verify and reproduce the Wave20 experimental-state-geometry dossier

next_modeling_scope=not_authorized; all 19 blockers remain unresolved; four candidates remain ineligible with 0 eligible receptor states; 80 planned / 0 actual docking runs; 0 candidate promotions. Three Wave18 outcomes remain UNKNOWN, model accounting remains 10/30 consumed with 20 remaining, and no Wave20 modeling, refinement, coordinate transfer/conversion, preparation, docking or promotion occurred.

Evidence/report navigation: [canonical report](bace2-experimental-state-geometry-run-2026-12-21/BACE2_EXPERIMENTAL_STATE_GEOMETRY.md) · [trusted source policy](bace2_experimental_state_geometry_policy.json) · [local state geometry](bace2-experimental-state-geometry-run-2026-12-21/local_state_geometry.json) · [candidate states](bace2-experimental-state-geometry-run-2026-12-21/candidate_state_assessment.json) · [water assessment](bace2-experimental-state-geometry-run-2026-12-21/water_state_assessment.json) · [independent verification](bace2-experimental-state-geometry-run-2026-12-21/verification/independent_verification.json) · [mutation evidence](bace2-experimental-state-geometry-run-2026-12-21/verification/mutation_results.json) · [receipt](bace2-experimental-state-geometry-run-2026-12-21/receipt.json).

### External reproduction without public pin updates

Run execute and finalize in this order with the same custom `--out`. Custom finalization creates only the external dossier receipt; it does not rewrite the canonical receipt, workflow or public pins:

```bash
python3 -B -S analysis/run_bace2_experimental_state_geometry.py --execute --out /tmp/bace2-wave20-external
python3 -B -S analysis/run_bace2_experimental_state_geometry.py --finalize --out /tmp/bace2-wave20-external
```

### Canonical release and pin rewrites

Run default execute followed by default finalize only when intentionally producing a canonical release. Default finalization writes the canonical receipt and rewrites the workflow, this analysis index, the unified verifier pin and the unified test pin:

```bash
python3 -B -S analysis/run_bace2_experimental_state_geometry.py --execute
python3 -B -S analysis/run_bace2_experimental_state_geometry.py --finalize
```

### Read-only verification with the existing receipt pin

Verification does not regenerate artifacts or rewrite receipt/public pins. Substitute the existing release receipt SHA-256 shown in the pinned Wave20 summary above:

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_experimental_state_geometry.py \
  --offline --receipt-sha256 <existing-release-receipt-sha256> --mutation-tests --json
```

The unified Wave20 launcher forwards resolved `--repo-root` and `--dossier` paths explicitly for relocated verification. Use `--skip-additive` to skip all additive Wave15-20 lanes; `--skip-additive-wave15` remains a documented compatibility alias with the same behavior. Historical unified accounting remains 14 runs / 85 outputs / 21 tracked input pins, with Wave20 excluded from those legacy counters.
