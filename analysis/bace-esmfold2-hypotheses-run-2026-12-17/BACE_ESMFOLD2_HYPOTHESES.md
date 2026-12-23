# ESMFold2 BACE1/BACE2 structural-hypothesis integration

**Status:** `ESMFOLD2_PARTIAL_HYPOTHESES_NO_ELIGIBLE_STATES`
**Generated ESMFold2 structural hypotheses:** 4/6 planned slots; **successful validated models:** 4
**Eligible receptor states:** 0; **docking eligible:** false; **docking runs:** 0; **candidate promotions:** 0
**Coordinate CIFs:** 5 total (4 contract-successful validated + 1 complete-but-unvalidated technical failure)
**Packet date:** 2026-12-17

## Frozen result

- 6 planned slots, 4 contract-successful validated coordinate outputs and 2 BACE1 wall timeouts (`wall_timeout`), with no retries and no OOM. Global model cap is 30; 6 slots were reserved/consumed and 24 global model slots remain.
- Successes: BACE1 7D2V seed `20261221` (only one successful BACE1 seed); BACE2 7D5B seeds `20261219`, `20261220`, `20261221`. Failures: 7D2V seeds `20261219` (wall 1846.6 s) and `20261220` (wall 1804.0 s).
- `models_eligible: 4` in the external report is merely the four successful validated models, not docking eligibility: set `successful_validated_models=4`, `docking_eligible=false`, `eligible_states=0`, `docking_ready_model_count=0`; no model is docking-ready and BACE1 has only one successful seed.
- Five coordinate CIFs exist, not four: four contract-successful/validated prediction mmCIFs plus the 7D2V seed `20261220` failure CIF, which is complete, finite and full 416-residue/3267-atom protein inventory plus 28-atom 66F, but unvalidated because its confidence NPZ is truncated and output serialization timed out; it remains an ineligible technical failure.
- Fixed reduced settings: CPU BF16, 1 loop, 20 diffusion steps, 1 sample, `lm_dropout=0.0`, official `EsmFold2Model` + `EsmFold2HFAdapter` + `ESMFold2InputBuilder`, CCD `66F`, no MSA beyond the default single query sequence.
- Per-run limits: 1800 s wall; RssAnon <= 26 GiB and VmRSS <= 34 GiB polled every 0.25 s; RLIMIT_AS 64 GiB; total budget 10800 s. Successful-run walls span 1197.9–1648.5 s; peak RssAnon spans 15.92–16.38 GiB; peak VmRSS spans 26.76–27.14 GiB; zero OOM.
- Source `Biohub/esm` tag `v3.5.1` commit `0e49787c701f63416d39b0007a2ee4269e740620`; weights `biohub/ESMFold2.1` revision `af73f4eb996c88c0ffdfab1e20a7e7488fc53ec2`; CCD `biohub/ESMFold2` revision `8f063b19d1884c0d6ab5906426b0a4134892bafb` `ccd.pkl` SHA-256 `9ff44b1927c6b9198e38ffe0928706827a09a350c15530beeeabebfa88038fc5`.
- External provisioning receipt SHA-256 `b63bce8d704eead6cb7b96325e92eb111202c1d81b7073400db31d64e90da9ac`; external run receipt SHA-256 `b6884fe83d0613bd677e8f64961e2a57165b4dc48e4468054f697ba813837120`.
- Preflight memory correction: preflight load-only RssAnon is 12,228,868 kB = 11.66 GiB (not 12.2 GiB; correcting the contract note).

## Inputs, alignment frames and unobserved ranges

- 7D2V (BACE1) uses the exact deposited entity-1 chain-A sequence (416 aa, observed 379, auth offset -23), retaining receptor + one 66F and omitting IOD/GOL/waters; 7D5B (BACE2) uses the exact deposited entity-1 chain-A sequence (386 aa, observed 369, auth offset +12), retaining receptor + one 66F and omitting xaperone entity-2 chain B, CL/EDO/NA and waters.
- Unobserved terminal ranges (enumerated separately): 7D2V: N-terminal 1–17 (auth -22..-6; GSHMLPRETDEEPEEPG, 17 aa); C-terminal 409–416 (auth 386..393; IPQTDEST, 8 aa); 7D5B: C-terminal 386–386 (auth 398..398; A, 1 aa). Unobserved internal ranges: 7D2V: 180–191 (auth 157..168; AGFPLNQSEVLA, 12 aa); 7D5B: 164–170 (auth 176..182; PVAGSGT, 7 aa); 274–275 (auth 286..287; SE, 2 aa); 311–317 (auth 323..329; MGAGLNY, 7 aa).
- Ligand 66F has 28 heavy atoms, 30 heavy bonds, preserved topology and chirality, and isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N` in all 4/4 validated models.
- 66F itself has at least one CCTBX combined-restraint outlier in 4/4 models: bond outliers in 3/4 models with max absolute bond deviations 0.1121–0.1398 A, ligand dihedral outliers (5, 0, 6, 6) and planarity outliers (0, 1, 1, 1); this contributes to the docking geometry block.
- **Alignment frame:** receptor chain-A C-alpha Kabsch superposition of predicted label_seq 1..N onto deposited observed chain-A C-alpha atoms (highest occupancy, blank-before-alphabetical altloc), with the transform applied to the entire predicted complex before ligand, dyad and native-contact measurements. Primary ligand native/cross-seed RMSD, max deviations and native-contact recovery use optimal O11/O12 sulfone-oxygen mapping because O11/O12 are symmetry-equivalent on S5; same-name RMSD/contact counts are auxiliary only. Ligand-conformer leakage uses ligand-only Kabsch superposition with optimal O11/O12 mapping. Cross-seed comparisons use a pairwise receptor C-alpha Kabsch superposition before ligand and loop RMSD.
- **Training leakage:** both targets and same-ligand 66F BACE homologs including 5HU1 predate the September 2021 ESMFold2.1 training cutoff (7D2V/7D5B initially released 2021-03-31); they are leakage-prone and not blind validation. Predicted 66F ligand-only conformer matches CCD Model 0.10–0.21 A, 5HU1 both-chain conformer 0.08–0.21 A and own-target native 0.18–0.21 A, but the input Computed (ETKDGv3) conformer 2.02–2.05 A; this is leakage-exposed evidence, not independent generation.

## Independent validation

- Receptor sequence exact 4/4; protein heavy-atom inventory exact 4/4; ligand 66F topology/elements/chirality match 4/4; RDKit isomeric InChIKey match 4/4. Chemistry flags prove expected atom-name pairs under the inherited CCD/SDF graph only, not independently perceived connectivity or bond orders; 66F is the neutral CCD protomer and no protonation or tautomer claim is made.
- Primary ligand 66F native RMSD (optimal O11/O12): 0.261–0.541 A; same-name auxiliary RMSD: 0.261–0.838 A. Corrections: BACE1 seed20261221 0.838 -> 0.541 A; BACE2 seed20261219 0.740 -> 0.328 A.
- CCTBX Clashscore2 range 4.41–4.92 (26–29 clashes); Rama favored 97.66–98.31% (0–3 outliers); rotamers favored 96.63–99.06% (0–3 outliers); CaBLAM 6–8 outliers.
- Combined restraints under the >4 sigma score criterion: bonds 139–176 of 3076–3383 (4.5–5.7%), angles 51–81 outliers. Worst bond outlier: BACE2 seed20261221 LEU315 C-O 0.590 A vs 1.233 A target (40.97 sigma). Actual chiral denominators: 431 BACE1 and 404 BACE2 chiral centers (0 outliers); Rama-Z whole range -0.12 to 0.30 (all |Rama-Z| < 2 good); Omegalyze 392/365 general and 23/20 proline peptide bonds with 1 cis-general + 3 cis-proline and 0 twisted per model. Severe geometry remains a docking blocker.
- Global receptor CA RMSD to deposited 7D2V/7D5B after explicit Kabsch alignment: 0.74–1.25 A; ligand primary max deviation 0.543–0.823 A (auxiliary 0.543–2.665 A).
- Catalytic dyad CG-CG and minimum carboxylate O-O distances are within 0.052 A of deposited geometry (max absolute difference 0.0511 A); required catalytic contacts recovered 24/24 (6/6 per model, 4.0 A cutoff); Wave13 native 4.5 A contact recovery primary 0.855–0.913 (same-name auxiliary 0.844–0.907); BACE2 cross-seed CA RMSD 0.29–0.47 A, primary ligand RMSD 0.13–0.18 A and max deviation 0.23–0.28 A (same-name auxiliary RMSD 0.13–0.69 A).
- Missing-loop predictions are descriptive only because no deposited loop coordinates exist; their spans and cross-seed RMSDs are reported in `model_validation.json`.

## Confidence and claim boundaries

- Confidence is not accuracy: directional pair-chain ipTM ranges: pair_chains_iptm[0,1] 0.904–0.913; pair_chains_iptm[1,0] 0.992–0.993 (chain 0=receptor, chain 1=ligand; scalar ipTM is the max off-diagonal entry [1,0]). Confidence values (pLDDT, pTM, ipTM, PAE) are model-derived scores only and are not accuracy. Static predictions are not affinity, dynamics, protonation, selectivity or experimental pose confirmation.
- These are 4 generated structural hypotheses and 4 successful validated models, but ZERO eligible receptor states, ZERO docking runs and ZERO candidate promotions. All 19 Wave13 blockers and unresolved donor/modeling limitations remain unless specifically measured otherwise; native redocking gates are not relaxed.
- No affinity, dynamics, protonation, tautomer, selectivity, docking, pose recovery, iris efficacy, safety, reversibility, pharmacokinetics, clinical-readiness, dose/regimen or human/animal-use claim is made.

## Reproduce and verify

- Raw evidence: `analysis/bace-esmfold2-hypotheses-raw-2026-12-17`; derived receipt/provenance/report: `analysis/bace-esmfold2-hypotheses-run-2026-12-17`.
- Regenerate offline to a new or empty `--out-dir` (default no-clobber; `--force` must be explicit): `python -B analysis/run_bace_esmfold2_hypotheses.py --out-dir <new-root>`.
- Verify: `python -B analysis/verify_bace_esmfold2_hypotheses.py --receipt-sha256 <literal receipt SHA-256> --json`; focused tests: `python -B -m unittest analysis.test_bace_esmfold2_hypotheses -v`.
- Large confidence arrays remain external with individual SHA-256 pins in `source_provenance.json`; the raw packet preserves all five coordinate CIFs (four successful validated + 7D2V seed 20261220 complete-but-unvalidated failure), failed-slot logs and partial artifact hashes.
