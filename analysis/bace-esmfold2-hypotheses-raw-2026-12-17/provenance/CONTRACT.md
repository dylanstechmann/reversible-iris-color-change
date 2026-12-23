# Immutable bounded ESMFold2 BACE feasibility contract

Created UTC: 2026-12-17T01:58:00Z  
Run root: `/tmp/bace-esmfold2-bace-run-2026-12-17`  
Schema: `bace-esmfold2-bounded-feasibility-contract/1`

## Scope and cap

- Offline ESMFold2.1 structural-hypothesis feasibility only; no `/workspace` repository edits, no docking, no candidate promotion.
- **Maximum 6 BACE hypotheses**: exact deposited BACE1 (7D2V) and BACE2 (7D5B) receptor sequences + 66F, seeds **20261219, 20261220, 20261221** each; 6 slots within Wave 14 global cap 30 (24 remaining).
- Fixed slot order: 7D2V seed 20261219, 20261220, 20261221; 7D5B seed 20261219, 20261220, 20261221. One attempt per slot, no retries, no cherry-picking; all outputs/confidence/logs retained.
- Technical failures/timeouts/OOM are counted separately and never replaced; zero successful outputs => `COMPUTE_BLOCKED` and no models eligible.

## Exact inputs and omissions

- 7D2V (BACE1): 416 aa exact deposited entity-1 sequence `8af9958b120b5542513e299a402f2bce0560ae47e29f68ec8b8a91dbc0bee077`; raw mmCIF `2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c`; observed residues 379; auth offset -23.
- 7D5B (BACE2): 386 aa exact deposited entity-1 sequence `2a01be4427f54320a69b172ef64d60ad1e5c2e107d68dadd8308bccb9d272138`; raw mmCIF `0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f`; observed residues 369; auth offset 12.
- 7D2V omissions: IOD3, GOL12, 231 waters omitted; receptor A + one 66F retained.
- 7D5B omissions: xaperone entity 2 chain B (112 aa), CL1, EDO12, NA2, 535 waters omitted; receptor A + one 66F retained.
- 66F stereochemistry verified identical across provision `ccd.pkl` conformers and repo ideal/deposited references: isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`; ESMFold2 `get_ccd_conformer` uses the `Computed` (ETKDGv3) conformer (priority Computed > Ideal).
- Training cutoff Sept 2021; both 7D2V/7D5B initially released 2021-03-31; leakage-prone, never blind validation.

## Fixed reduced inference settings

- Loader: `transformers EsmFold2Model.from_pretrained(model_dir, device_map={"": "cpu"}, dtype=torch.bfloat16, low_cpu_mem_usage=True, local_files_only=True).eval() wrapped by official esm EsmFold2HFAdapter(hf_model).eval()`
- Builder: `ESMFold2InputBuilder(ccd_cache=/tmp/bace-esmfold2-provision-2026-12-17/artifacts/ESMFold2-ccd)`
- Fold: `builder.fold(model, spi, num_loops=1, num_sampling_steps=20, num_diffusion_samples=1, seed=<slot_seed>, lm_dropout=0.0, complex_id=<slot_id>)`
- Device `cpu`, dtype `torch.bfloat16`, threads {'OMP_NUM_THREADS': 16, 'MKL_NUM_THREADS': 16}, offline env `{'HF_HUB_OFFLINE': '1', 'TRANSFORMERS_OFFLINE': '1', 'PYTHONDONTWRITEBYTECODE': '1', 'HF_HOME': '/tmp/bace-esmfold2-bace-run-2026-12-17/cache/hf-home'}`.
- Reduced: num_loops=1, num_sampling_steps=20, num_diffusion_samples=1, lm_dropout=0.0; no noise/step/sigma overrides. Reduced relative to model defaults (num_loops=20, num_sampling_steps=200, 32 diffusion samples) and model-card example (3 loops, 50 steps); fixed before BACE runs; preflight tiny non-BACE tests found 1/10 steps gave broken local geometry while 20/50 steps gave 3.7-3.8 A CA-CA distances; preflights are not BACE target hypotheses.

## Hard per-run limits

- Hardware: Linux x86_64, 16 logical CPUs, 31 GiB RAM, 8 GiB swap, no NVIDIA GPU.
- Wall: 1800 s per run, SIGTERM then SIGKILL after 30 s; total evaluation wall budget 10800 s.
- Memory: RssAnon <= 26 GiB and VmRSS <= 34 GiB, polled every 0.25 s, SIGTERM/SIGKILL; RLIMIT_AS 64 GiB.
- Unrun due total budget marked `NOT_ATTEMPTED_TOTAL_BUDGET`; no extrapolation.

## Independent validation

- Every successful output parsed with CCTBX/iotbx in `/tmp/bace-provisioning-smoke-20261216T2140Z/cctbx-env`; finite coordinates, exact receptor sequence/atom inventory, ligand topology/elements/bonds/chirality.
- CCTBX/MMTBX geometry: mp_geo bonds/angles, Ramalyze, Rotalyze, Cbetadev, Chiral validation, Omegalyze, CaBLAM, Rama-Z; Clashscore2 with Reduce2/Probe2 and `ignore_missing_restraints=False`.
- Gross fold + same-frame deposited comparison: Kabsch alignment of predicted chain-A C-alpha to all common observed deposited chain-A C-alpha (deterministic altloc choice), transform entire complex; global CA RMSD, catalytic dyad (7D2V Asp32/Asp228; 7D5B Asp48/Asp241), Wave12/13 native-contact atom pairs, ligand 66F same-name heavy-atom RMSD/centroid, pocket contacts/clashes, missing-loop conformations and cross-seed spread.
- Confidence reported descriptively as model-derived scores, never as accuracy; no docking/affinity/promotion.

## Files and hashes

- `inputs/66F_ideal.sdf` SHA-256 `4614289193213b63d06d31ccc99dfb17162622f5c3b27ea00b2e7208801fcd89`
- `inputs/66F_stereo_check.json` SHA-256 `94f6ca4f74a3701011b9f4b008c6522ac7ae2dfefb315728b3934be8606393ba`
- `inputs/7D2V.cif` SHA-256 `2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c`
- `inputs/7D2V_66F_reference.json` SHA-256 `94bb2707673801b032aaed94fb67c883447cec22537771a822584f30ec0a0f55`
- `inputs/7D2V_66F_reference.sdf` SHA-256 `ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946`
- `inputs/7D5B.cif` SHA-256 `0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f`
- `inputs/7D5B_66F_reference.json` SHA-256 `044c13e7b9824f8deb0217b3b2d683e4bf60b5e502a6d0bf7c04f2ca3d3f49bd`
- `inputs/7D5B_66F_reference.sdf` SHA-256 `43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037`
- `inputs/targets.json` SHA-256 `3591b1f1e8651c7e6c0a46f5cc2f869eedfdd7ecfe05526bc14b6cafdec88090`
- `contract.json` SHA-256 recorded in `contract.sha256`.
