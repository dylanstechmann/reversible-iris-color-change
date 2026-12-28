# Google Colab Compute Suggestions -- `reversible-iris-color-change`

> **Status (2026-12-28):** Wave 29 has merged. The [Wave 30 offline readiness preflight](analysis/bace-wave30-md-preflight-run-2026-12-28/report.md) completed the first check for the proposed BACE molecular-dynamics run. It found unresolved internal gaps in both deposits and no reviewed molecular-dynamics system specification. The GPU run is blocked; no Colab job ran. The options below remain proposals, not execution instructions.
>
> **Framing & Safety Boundary:** Personal hobby and learning computational research project (AI-assisted synthesis, modeling, and code review; `$0` committed wet-lab spend, `0` quotes sent, `human_intervention_authorized: false`). All docking, MD, structure-prediction, and PK-optics outputs are strictly computational diagnostics (`in_silico_only`) -- never validated eye-drug candidates, animal-dosing readiness, or clinical/cosmetic authorization. Keep crystal structures (RCSB PDB) strictly segregated from predicted structures (`AlphaFold DB` / `Boltz-2` / `OpenFold3`, hypothesis-only).
>
> **Historical planning snapshot (2026-12-26):** The optional menu estimated 145–280 CU in total. Neither the balance nor the estimates have been refreshed; they do not establish availability or a budget.

---

## 1. Shared Colab Compute Pool Context (Snapshot `2026-12-26`)

- **Available balance:** `2,214.42` compute units (`colab --auth adc`, T4 High-RAM ~`2.17 CU/hr`, rolling 90-day expiration per credit batch).
- **Hard runtime constraints:** **Single active GPU runtime at a time** across `<workspace_root>`; single-GPU runtimes up to **80 GB VRAM (`A100` / `H100`)**, plus `L4` / `T4` / `G4`; ephemeral VM disk/session lifecycle.
- **Interface:** `colab --auth adc` (tunnel API, `COLAB_CLI_PUBLIC_API=0`) or local MCP `<workspace_root>/.agent-tools/mcp/colab_mcp.py`.

---

## 2. Current Baseline & What Already Uses Colab Here

This repository ALREADY has rigorous, receipt-verified Colab staging pipelines:
- `notebooks/bace-compound-triage-colab.ipynb` (Wave 22 manual CPU AutoDock Vina reproducibility/export notebook, pinned to the dedicated Wave 22 pipeline commit `f3e14818ec4d094df52849bfb0e43835ed5db334`).
- `analysis/wave27_colab_stage.py`, `analysis/wave28_colab_stage.py`, and `analysis/bace-wave28-four-state-control-run-2026-12-25/` (self-contained gzip+base64 payload stages dispatched via `colab --auth adc exec -s <name> --timeout 0 -f <script.py>` onto **Colab CPU** kernels with full preflight `colab --auth adc sessions`/`usage`/`status` provenance logs and strict SHA-256 receipts).
- Wave 29 (`analysis/run_bace_wave29_native_recognition_audit.py`) audits native recognition and preparation attribution across the Wave 27/28 four-state (`AA`, `AB`, `BA`, `BB`) BACE2 altloc controls.
- Waves 1-9 cover the 9-state Radau prodrug ocular-PK ODE + Sarna & Swartz (1988) melanin optics (`OpticsV1Model` / CIEDE2000), LHS/PRCC uncertainty sweeps (`analysis/simulate_pk_optics_uncertainty.py`), structural/regimen stress (`analysis/simulate_structural_regimen_stress.py`), `GSE199013` iris snRNA-seq reanalyses, and the zero-dependency offline explorer (`docs/iris-research-explorer.html`).

**Key gap:** Prior Colab docking used CPU AutoDock Vina on static crystal/altloc states. GPU acceleration could help with larger simulations and model runs, but it does not resolve structural preparation risks, clear a failed native control, or replace a local CPU check.

---

## 3. Tailored High-Impact Colab Additions (Post-Wave 29 GPU Track)

### 3.1 Explicit-Solvent `OpenMM` CUDA Molecular Dynamics of BACE2 vs. BACE1 Flap & Catalytic-Dyad Protonation Ensembles

The [local native-control handoff](analysis/bace-md-owner-handoff.md) covers archive verification, an interpreter-specific metadata check and the decisions needed before the CPU smoke test. It does not authorize or provision a Colab run.

- **Why consider it:** Waves 28–29 documented failed native controls without isolating the causal effect of protonation. The Wave 30 preflight identified different numbering for the two targets: BACE1 author Asp32/Asp228 maps to UniProt Asp93/Asp289, while BACE2 author Asp48/Asp241 maps to UniProt Asp110/Asp303. A future native-control-only simulation could compare declared protonation hypotheses after a reviewed system specification and local CPU smoke test. GPU runs and trajectory length are not approved by this note.
- **Runtime & budget:** `A100` or `L4` (`40-80 CU`).
- **Outputs & verification gate:** Compact cluster `.pdb`/`.cif` ensembles, backbone/flap RMSD & catalytic-water occupancy tables, and strict SHA-256 provenance receipts (following Wave 28's `analysis/bace-wave28-four-state-control-run-2026-12-25/provenance/blocker_preflight/` discipline). Keep multi-GB `.dcd`/`.xtc` raw trajectories out of git.
- **Wave 31 draft specification status (2026-12-28):** The offline [Wave 31 draft MD system specification and PROPKA protonation audit](analysis/bace-wave31-md-system-spec-run-2026-12-28/report.md) (`spec_manifest.json` SHA-256 `14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a`) now documents exact construct/label/author/UniProt maps, disulfide bonds, partial-heavy inventories (`52`/`55`), internal gaps, Chain D Xaperone contacts, `EDO403` pocket proximity (`3.2877 A`), `12` `PROPKA 3.5.1` diagnostic states, and the `(5R)` `66F(0)`/`66F(+1)` protonation matrix. All draft flags stay `false` (`owner_reviewed=false`, `gpu_launch_allowed=false`, `native_gate_cleared=false`); owner policy sign-off and local CPU MD runtime provisioning (`openmm`/`pdbfixer`/ligand force field) are still required before any GPU launch.

### 3.2 GPU Ensemble Docking & Deep-Learning Pose Rescoring (`GNINA` CNN / `Uni-Dock` / `DiffDock-L`) Across BACE2/BACE1, TYR & MC1R
- **Why Colab unlocks it:** Using the MD conformational clusters from Section 3.1 (plus deposited RCSB PDB crystal controls for Track A TYR/TYRP1 and Track B MC1R/TPC2), run GPU-accelerated **GNINA** (CNN affinity + CNN pose score) and **Uni-Dock** across matched native crystal ligands, literature active controls, inactive controls, and matched decoys (strictly preserving Gate G0b / Wave 22 negative-control discipline!). Quantify whether ensemble + CNN rescoring resolves the failed single-state Vina proxy redocking control before touching any new candidate screening.
- **Runtime & budget:** `L4` or `A100` (`30-60 CU`).
- **Outputs & verification gate:** Control-first redocking RMSD (`<= 2.0 A` pass rate), enrichment (`AUROC`/`EF1%`), and BACE2-vs-BACE1 selectivity margin tables verified by an additive `verify_wave*_receipts` script.

### 3.3 `Boltz-2` / `OpenFold3` GPU Co-Folding for Track A Human Tyrosinase (`TYR`, Di-Copper Active Site) & Track B `MC1R` Antagonist Tetrapeptides (`LTT1-44`)
- **Why Colab unlocks it:** Track A currently has to segregate `AlphaFold DB` (`AF-P14679-F1`) as hypothesis-only because experimental human TYR crystal structures with intact di-copper catalytic sites + resorcinyl-thiazole prodrugs/metabolites are limited, and Track B (`LTT1-44` MC1R antagonist tetrapeptides) requires GPCR-peptide complex modeling. On `A100 80 GB`, run open-weight `Boltz-2` / `OpenFold3` multi-seed co-folding (strictly segregated into a new additive `hypothesis_predicted/` lane separate from RCSB PDB crystals) to generate testable binding-mode hypotheses and compare against `7F4I` / `9K3P` / `8OUO` cryo-EM structures.
- **Runtime & budget:** `A100 80 GB` (`35-65 CU`).
- **Outputs & verification gate:** Segregated `hypothesis_only: true` structural comparison dossier with ipTM/PAE distributions and RMSD against experimental GPCR/TRPML1/TYRP1 homologs.

### 3.4 Free-Energy Perturbation / MM-GBSA / Alchemical Relative Binding Free Energy (`OpenMM` + `Perses`/`OpenFE`) for Top Prodrug & BACE2 Assay-Control Pairs
- **Why Colab unlocks it:** Before spending a single wet-lab dollar on an assay calibration panel, compute explicit-solvent **MM-GBSA/MM-PBSA** (or short alchemical RBFE cycles for congeneric pairs from the 29-structure ocular prodrug library & BACE2 calibration panel) on Colab `A100` to rank ester-cleavage/parent binding trade-offs and test whether computational ranking agrees with published literature `IC50` controls.
- **Runtime & budget:** `A100` (`30-50 CU`).
- **Outputs & verification gate:** Literature-control Spearman/Kendall correlation & cycle-closure error audit (honestly reporting failure if correlation is poor).

### 3.5 GPU-Vectorized Global Sensitivity, Sobol Indices & Bayesian Posterior Identifiability (`JAX`/`NumPyro`) for Coupled Ocular-PK + Melanin Optics
- **Why Colab unlocks it:** Waves 5, 6, and 9 (`analysis/simulate_pk_optics_uncertainty.py`, `analysis/simulate_structural_regimen_stress.py`, washout identifiability sweep) currently run finite CPU LHS/Radau grids. Porting the 9-state ocular-PK + `OpticsV1Model` CIEDE2000 equations into a verification-matched `JAX` (`diffrax` stiff solver) + `NumPyro` NUTS / SBI harness on Colab `L4`/`A100` enables `100,000+` trajectory Sobol variance decompositions, optimal experimental sampling-time design (minimizing Wave 9 censoring/identifiability collapse), and bidirectional lightening/re-darkening regimen Pareto frontiers.
- **Runtime & budget:** `L4` or `T4 High-RAM` (`10-25 CU`).
- **Outputs & verification gate:** Cross-check `JAX` ODE parity against existing SciPy Radau (`max_rel_err < 1e-10`) before publishing compact summary JSONs into `docs/iris-research-explorer.html` (`python3 -B analysis/verify_wave_receipts.py --check-explorer`).

---

## 4. What NOT to Spend Colab CUs On Here

- **Do NOT touch existing committed Wave 1-29 pipeline paths or canonical receipts when experimenting:** Keep new Colab GPU work in clearly numbered additive Wave directories (`analysis/wave30+...`) so `python3 -B analysis/verify_wave_receipts.py --check-explorer` and Wave 22/27/28/29 verifiers stay green.
- **Do NOT run local-only verification/audit scripts (`analysis/run_bace_wave29_native_recognition_audit.py`, `analysis/verify_wave_receipts.py`, `analysis/evaluate_gates.py`) on a GPU VM:** Keep those instant and offline locally.
- **Do NOT promote uncalibrated predicted affinities or `AlphaFold`/`Boltz-2` poses into wet-lab/animal readiness claims:** Gate G0b and the 19 Wave 13 structural blockers remain empirical gates.

---

## 5. Quick-Start Colab Execution Protocol (`colab --auth adc`)

Historical notes for a future, separately cleared run only. Wave 30 did not assess current runtime availability or execute any of these commands.

1. Reuse the proven Wave 28 preflight pattern (`COLAB_CLI_PUBLIC_API=0` tunnel API): capture `colab --auth adc usage`, `colab --auth adc sessions`, and `colab --auth adc version` before provisioning; verify no other repo holds the single GPU slot.
2. Provision a managed session (`colab --auth adc new -s iris-gpu --gpu L4` for GNINA/Uni-Dock/JAX, or `--gpu A100 --high-mem` for OpenMM MD / Boltz-2 / OpenFold3; note `--high-mem` is ignored for `L4`), stage pinned requirements + input SHA-256 manifest via `colab --auth adc upload -s iris-gpu -- <local> <remote>`, and run self-contained stages with `colab --auth adc exec -s iris-gpu --timeout 0 -f <script.py>` (passing `--timeout 0` avoids the CLI's default 30 s silent-output timeout; never embed credentials).
3. Download compact outputs + SHA-256 receipts immediately (`colab --auth adc download -s iris-gpu -- <remote> <local>`).
4. Stop only the session you started and verify that it is absent from the session list. Leave other projects' sessions untouched, then run local strict JSON / receipt verification (`python3 -B analysis/verify_wave_receipts.py --check-explorer`).
