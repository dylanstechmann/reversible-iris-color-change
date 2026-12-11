# Waves 1–4 Adversarial Code, Scientific-Rigor & PR #3 Audit (`reversible-iris-color-change`)

> **Project & Review Framing:** `reversible-iris-color-change` (renamed 2026-12-06 from `iris-color-without-contacts`) is a **personal hobby and learning computational research project**. This audit was generated with **AI assistance** via direct read-only inspection of source code, receipts, unit tests, pinned historical artifacts, and open PR #3, and is **pending owner review**. All findings describe software behavior, numerical properties, and theoretical in-silico hypotheses only — **not** wet-lab proof, enzymatic validation, or clinical evidence.
>
> **Read-Only Audit Guarantee:** Zero modifications were made to any Wave 1–4 script, receipt, pinned historical artifact (`2026-10-17..26`, `2026-11-09`, `settlement-001..007`), `analysis/verify_artifacts.py`, `analysis/evaluate_gates.py`, `analysis/gate_criteria.json`, `.github/workflows/paired-washout.yml`, or open PR #3 (`codex/nov-27-portfolio-update`).

**Audit Date:** 2026-12-06  
**Audited Branch / Baseline:** `agy/settlement-007` (`bdf3d48`) and `origin/main` (`dc19424`)  
**Baseline Verifier Checks Executed (Read-Only):**
- `analysis/verify_artifacts.py`: `{"selected_artifacts_verified": 120, "analysis_scripts_match_receipts": true}` (`exit 0`)
- `analysis/verify_wave_receipts.py --check-explorer`: `9` runs, `57` outputs, `5` tracked input pins verified; `docs/iris-research-explorer.html` deterministic (`124,197` bytes, `sha256=1b2482d196b269e359e7ffede982b591d7c23bd2a51e2b612c3f0c6f70b1de99`, `exit 0`; Wave 1–4 snapshot — the current rebuild is `281,890` bytes at `532796a322bcd68dc3e41d44b179e5a0b94f850d9170832bbbae59d299f67394`)

---

## Executive Summary of Findings

| Severity | Target & Exact Location | Finding Summary | Action Posture |
| --- | --- | --- | --- |
| **High (Numerical Bug)** | `analysis/build_iris_explorer.py:1006, 1032–1036` (`simulateCoupledJS`) | Browser live PK-optics solver uses **sub-stepped explicit forward Euler** (not RK4) with quasi-steady `TEAR`/`PROD`; at `C = 100` (`cationic_squeeze` preset, line 836), binding stiffness $\lambda \approx k_{\text{on}} C / v_l \approx 693.15$ gives $h\lambda \approx 2.200 > 2.0$ (unstable). State clamping masks blow-up and causes **`+2.51` `ΔE00` peak overshoot** (`19.05` at `t=248` vs SciPy Radau `16.54` at `t=285`). | Fix in Wave 5 M4 (`build_iris_explorer.py`); Wave 1–4 scripts untouched |
| **Medium (Data-Loader Fallback Bug)** | `analysis/design_ocular_prodrug_library.py:155–184` (`load_mst_fingerprints`) | Looks for nonexistent `binding-benchmark-run-2026-10-17/structures.csv` (actual file is `identities.csv`), ignores parsed `binding_benchmark_inputs.json`, and silently falls back to **8/11** MST references (omitting `levofloxacin`, `nadolol`, `timolol`). Shifts `dipivefrin_ref` (`0.203 propranolol` vs true `0.238 nadolol`) and `kt939_bis_pivalate` (`0.141 penicillin G` vs true `0.153 timolol`); 24 designs remain `<= 0.188`. | **Resolved in Wave 7:** corrected, receipted recomputation in [`chemistry-comparator-reconciliation-run-2026-12-08`](../analysis/chemistry-comparator-reconciliation-run-2026-12-08/SUMMARY.md); archived Wave 3 artifacts untouched |
| **Medium (SMILES Structure Drift)** | `analysis/analyze_mc1r_tyr_structural_models.py:72, 74` (`TRACK_A_STERIC_PANEL`) | Encodes `kt939` (`20` heavy atoms, `C14H16N2O3S`) and `kt939_diacetate` (`26` heavy atoms) as an **isovaleryl amide**, omitting the oxetane oxygen of pinned `kt939` (`CC1(C(=O)Nc2nc(-c3ccc(O)cc3O)cs2)COC1`, `21` heavy atoms, `C14H14N2O4S`) used in `kt939-comparison-run-2026-10-22/structures.csv:3`, `design_ocular_prodrug_library.py:46`, and `run_melanin_chemistry_followup.py:85,88`. Shifts `kt939_diacetate` 3D span (`15.68 Å` vs `14.74 Å`, `+3.21 Å` vs `+2.27 Å` over `thiamidol`). | **Resolved in Wave 7:** canonical oxetane recomputation in [`chemistry-comparator-reconciliation-run-2026-12-08`](../analysis/chemistry-comparator-reconciliation-run-2026-12-08/SUMMARY.md); archived comparator rows untouched |
| **Medium (Pinned Polarity Trap)** | `analysis/gate_criteria.json:85–91` (`c1_no_visible_precipitate`) | Criterion `c1_no_visible_precipitate` carries `"description": "No visible precipitate"`, `"comparator": "=="`, `"target": false` (matching `valid-synthetic/gate_3_ampyrone_solubility_report.json:13–16`). Creates a negative-polarity trap if an external CRO interprets the key name literally as `true` = no precipitate. | **Report-only** (pinned file untouched); document adapter mapping in CRO package |
| **Medium (PR #3 Conflicting & Superseded)** | Open PR #3 (`codex/nov-27-portfolio-update`) vs `origin/main` (`dc19424`) | `mergeable: CONFLICTING` on `README.md:18–21`; all three functional changes (`_unique_archive_fields`, strict `_paired_decisions`, `_three_design_agreement`, plus `README.md` text) have already landed and been extended on `origin/main`. | Leave PR #3 untouched; recommend owner close PR #3 as superseded |
| **Low / Modeling Caveats** | `simulate_coupled_pk_optics.py:188,304–305,338`; `audit_scenario_coverage.py:94–97,272–296`; `run_melanin_chemistry_followup.py:444,674`; `scan_iris_anterior_selectivity.py:108`; `audit_tpc2_melanophagy_and_anterior_targets.py:58,336` | Hardcoded `q = 1.0` in coupled PK-optics; `dt = 5.0` grid quantization of recovery times; proportional `M_eu`/`M_ph` scaling with fixed `M_ipe`; `audit_scenario_coverage` missing `math.isfinite` on in-memory calls and lenient `readout_flags: None` on non-evaluable arms; `rgyr_3d_A` with-Hs vs heavy-atom `rg_3d_A`; `5M8Q` 4-chain contact sum (`42` vs `10–11`); `adata.X` vs `adata.raw.X` for `mean_expr`. | Documented below with exact line evidence |

---

## 1. Wave 1–4 Scripts & Receipts Integrity

### 1.1 Wave 1 Paired-Washout, Strata, Coverage & Desk Receipt Scripts

#### `analysis/audit_strata_reporting.py`
- **Status-carriage & fail-closed invariants (lines 28–30, 143–166, 318–357):** Enforces `ALLOWED_STATUSES = {"evaluable", "unevaluable", "missing"}` and keeps all three distinct in `counts`, `status_entries`, and `by_system` (lines 264–384). `missing` strata require `paired_exposure_complete == false`, `withdrawal_complete == false`, `exclusion_reason is None`, and all readouts `false` (lines 162–166, 332–345) — never coerced to zero.
- **Mandatory `old_fraction` isotope readout (lines 151–161, 232–238):** Fails closed if `fixture.isotope_readout_present is not True` or `isotope_readout_field != "old_fraction"`, and requires `readouts["old_fraction"] is True` even on `unevaluable` records (lines 157–161) alongside a nonempty trimmed `exclusion_reason` (line 320).
- **Rejection of pooled/Wilson reporting & malformed JSON (lines 31–122, 209–224, 457–466):** CLI `--pool-scenarios` and `--wilson-intervals` fail closed (`allow_pooled`/`allow_wilson` raise `StrataAuditError`, lines 209–213), recursive `_find_forbidden_keys` rejects any pooled/Wilson key in input or output (lines 219–224, 412–413), and `load_strict_json` rejects duplicate JSON keys and `NaN`/`Infinity` constants (lines 95–122).
- **Fixture coupling note:** `_validate_concentration_ladder` (lines 169–192) and lines 312–316 hardcode `TPC2-A1-P` / `TPC2-A1-P_synthetic`, `[1.05, 105.0]` µM bounds, and `10.5 +/- 1.9` µM EC50 anchors, tying the validator to that synthetic fixture schema.

#### `analysis/audit_scenario_coverage.py`
- **Scenario-set & pair reconciliation (lines 145–251, 334–385):** Reconciles declared scenario names and `half_time_ratio` in `washout_design_assumptions.json` against reported `results.json`, rejects duplicate scenario IDs and duplicate `(system, replicate)` pairs, and rejects pooled/Wilson keys (`_find_forbidden_keys`, lines 68–83, 326–332).
- **Subtle Defect #1 — Missing `math.isfinite` check for in-memory callers (lines 94–97, 309–333):** `load_strict_json` (imported from `audit_strata_reporting.py:95`) blocks `NaN`/`Infinity` when reading from disk, but `_require_finite_number` (lines 94–97) checks only `if type(value) not in (int, float):` and **never calls `math.isfinite(value)`**, nor does `audit_scenario_coverage()` call `_reject_nonfinite()`. An in-memory caller passing `float("nan")` or `float("inf")` for `half_time_ratio` bypasses validation (or fails later during `json.dumps(..., allow_nan=False)`).
- **Subtle Defect #2 — Asymmetry on `readout_flags` for non-evaluable arms (lines 272–296):** When `arm.get("readout_flags")` is `None`, line 274 only raises if `bucket == "evaluable"`. Thus an `"unevaluable"` (`not_evaluable*`) arm omitting `readout_flags` passes silently, and line 296 hardcodes `"old_fraction_present_in_every_readout": True` even if `readouts_checked == 0` (unlike `audit_strata_reporting.py:158`, which enforces `old_fraction is True` on every `unevaluable` entry).

#### `analysis/export_desk_receipt.py`
- **Read-only pinning & TOCTOU guard (lines 57–59, 123–153):** Verifies `research/evidence-gap-matrix.md` against `PINNED_EVIDENCE_GAP_MATRIX_SHA256 = "c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e"`, runs `verify_paired_washout()`, re-hashes `results.json` bytes against `verified_paired["results_sha256"]` (lines 140–142), parses via `load_unique_json`, runs `verify_reporting_invariants()` + `scenario_summary()` + `audit_strata_file()`, and carries distinct per-status strata lists via `_strata_status_carriage()` (lines 66–98).
- **v1 vs v2 schema support (lines 47–51, 116–122, 189–194, 252–254):** Defaults to `schema_version=1` (`iris-color-without-contacts/desk-receipt/1`) for backward compatibility with pinned `regen-workbench` checks, while `--schema-version 2` emits `reversible-iris-color-change/desk-receipt/2` with `legacy_project_id` and `legacy_schema` and strict non-clinical guardrails (`human_intervention_authorized: false`, `owner_wet_lab_gates_pending: true`, `scientific_review: "not_established_by_this_tool"`, lines 167–176).

---

### 1.2 SMILES & Chemical Structure Consistency

- **Confirmed SMILES Defect (`analysis/analyze_mc1r_tyr_structural_models.py:72, 74`):**
  - Line 72 encodes `kt939` as `"CC(C)CC(=O)Nc1nc(-c2ccc(O)cc2O)cs1"` (**isovaleryl amide**, `C14H16N2O3S`, `20` heavy atoms).
  - Line 74 encodes `kt939_diacetate` as `"CC(C)CC(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1"` (isovaleryl amide diacetate, `26` heavy atoms).
  - By contrast, the pinned canonical `kt939` structure in `analysis/kt939-comparison-run-2026-10-22/structures.csv:3`, `analysis/design_ocular_prodrug_library.py:46`, and `analysis/run_melanin_chemistry_followup.py:85, 88` is the **3-methyloxetane-3-carboxamide** `"CC1(C(=O)Nc2nc(-c3ccc(O)cc3O)cs2)COC1"` (`C14H14N2O4S`, `21` heavy atoms; diacetate `27` heavy atoms).
- **Exact Quantitative Impact (Verified Read-Only with RDKit `ETKDGv3` + `MMFF94s`, `seed=20261206`):**
  - Impact is **strictly confined** to the two `kt939` comparator rows in `analysis/structural-modeling-2026-12-06/prodrug_steric_comparison.csv:4, 6` and `STRUCTURAL_MODELING_REPORT.md:841`:
    - `kt939` (isovaleryl in `structural-modeling-2026-12-06`): `20` heavy atoms, 3D max span `12.32 Å` (`-0.15 Å` vs `thiamidol`), heavy-atom `Rg = 3.93 Å` — vs true oxetane `kt939`: `21` heavy atoms, span `12.50 Å` (`+0.03 Å` vs `thiamidol`), `Rg = 3.97 Å`.
    - `kt939_diacetate` (isovaleryl in `structural-modeling-2026-12-06`): `26` heavy atoms, 3D max span `15.68 Å` (`+3.21 Å` vs `thiamidol`), `Rg = 4.62 Å` — vs true oxetane `kt939_diacetate`: `27` heavy atoms, span `14.74 Å` (`+2.27 Å` vs `thiamidol`), `Rg = 4.60 Å`.
  - Qualitative conclusion (`0` free phenolic OH groups and steric expansion upon bis-acetylation relative to the `5M8Q` cleft) is unchanged; `ocular-prodrug-library-2026-12-06` and `melanin-chemistry-followup-2026-12-06` both use the correct oxetane SMILES.
  - **Resolved (Wave 7, 2026-12-08):** [`analysis/chemistry-comparator-reconciliation-run-2026-12-08/`](../analysis/chemistry-comparator-reconciliation-run-2026-12-08/SUMMARY.md) deterministically recomputes the full 7-compound panel with the pinned canonical oxetane SMILES from `kt939-comparison-run-2026-10-22/structures.csv:3` (asserted equal before embedding), recording `21`/`27` heavy atoms and `12.50`/`14.74 Å` spans with per-metric archived deltas. The original `structural-modeling-2026-12-06` artifacts remain byte-identical.

---

### 1.3 9-State Prodrug Ocular-PK & Coupled PK-Optics ODE

Audited files: `analysis/simulate_prodrug_ocular_pk.py`, `analysis/prodrug_ocular_pk_assumptions.json`, `analysis/simulate_coupled_pk_optics.py`, `analysis/coupled_pk_optics_assumptions.json`.

- **Exact Mass Conservation (`simulate_prodrug_ocular_pk.py:127–137, 223–234`; `simulate_coupled_pk_optics.py:212–222, 290–294`):**
  - Summing the 8 drug-mass derivatives (`TEAR + PROD + FC + FL + BM + BP + EXIT - ENTER`) cancels all internal transfer (`k_perm * y[TEAR]`, `k_hyd * y[PROD]`, `conductance * (cyt - lum)`), binding (`jm`, `jp`), recycling (`q * carried` + `(1 - q) * carried - carried`), and dosing (`dose_rate - dose_rate`) identically to `0`.
  - Numerical residuals under `Radau` (`rtol=1e-9, atol=1e-11`) are `3.64e-15` (prodrug PK) and `3.03e-15` (coupled PK-optics), well below the fail-closed `1e-7` guard.
- **Clamping vs Jacobian Continuity near `FL = 0`:**
  - In `simulate_prodrug_ocular_pk.py:115, 149`, `make_rhs` computes `effect = lum / (1.0 + lum) if lum >= 0.0 else 0.0` while using unclamped `lum` in `jm`/`jp`/`transfer`, whereas `make_jacobian` clamps `lum = max(0.0, float(y[FL]) / vl)` (`d_eff_d_fl = 1 / vl` at `FL <= 0`).
  - In `simulate_coupled_pk_optics.py:201, 227`, both `rhs` and `jac` clamp `lum = max(0.0, float(y[FL]) / vl)`. At `FL = 0` (`t = 0`), `jac` supplies the right-hand derivative `deff = 1 / vl`, which has a derivative discontinuity if an intermediate trial step goes slightly negative (`FL < 0`). Because `y0[FL] = 0` with `dFL/dt >= 0` at `t = 0+`, `Radau` remains stable across all tested cases.
- **Carried-Drug Recycling Assumption (`q = 1.0`) (`simulate_prodrug_ocular_pk.py:80, 131`; `simulate_coupled_pk_optics.py:188, 216`):**
  - `simulate_coupled_pk_optics.py:188` **hardcodes `"q": 1.0`** (ignoring `scen.get("returned_fraction_q")` even though `simulate_prodrug_ocular_pk.py:80` parameterizes it). Thus 100% of melanin-bound drug `BM` carried with turning-over pigment (`loss * y[BM]`) is returned to free melanosomal drug `FL` rather than cleared (`q < 1`). Under `added_disposal` (hypothetical melanophagy/exocytosis), `q = 1.0` forces bound drug to remain trapped in the melanosome instead of co-clearing with degraded melanin granules — a conservative worst-case for washout delay, not a calibrated physical law.
- **Coupled Optics Assumptions & Grid Quantization (`simulate_coupled_pk_optics.py:304–305, 338, 374–384, 565`):**
  - **Proportional stromal scaling & fixed IPE (`line 338`):** Calls `optics_model.compute(base["M_eu0"] * pf, base["M_ph0"] * pf, M_ipe=base["M_ipe"])` where `pf = persistent + M(t)` and `M_ipe` is fixed at `3.0`. This cannot model selective eumelanin-vs-pheomelanin ratio shifts (e.g., MC1R/ASIP switching) or any posterior IPE pigment perturbation.
  - **Discrete grid quantization of recovery times (`lines 304–305, 371–384`):** Unlike `simulate_prodrug_ocular_pk.py` (which uses continuous `solve_ivp` root-finding events), `simulate_coupled_pk_optics.py` evaluates `peak_delta_E00`, `time_of_peak_delta_E00`, and `post_wd_time_to_50pct_color_recovery` only on `t_load_grid` (`dt = 2.0`) and `t_wd_grid` (`dt = 5.0`), quantizing `coupled-pk-optics-run-2026-12-06/scenario_optics_summary.csv` recovery times to exact `5.0`-unit multiples (`75.0`, `90.0`, `115.0`, etc.).
  - **Missing parameter validation (`lines 156–161`):** `build_ode_params` omits `0 < f_perm < 1` and `hydrolysis_to_aqueous_ratio > 0` checks present in `simulate_prodrug_ocular_pk.py:59, 69`.
- **CIEDE2000 Parity (`simulate_coupled_pk_optics.py:54–125`):** Verified against Sharma, Wu, Dalal (2005) Table 1 pair 1 (`2.0425`) in `test_coupled_pk_optics.py:23–28`.

---

### 1.4 GSE199013 Reanalyses

Audited files: `analysis/check_iris_signaling_extension.py`, `analysis/scan_iris_anterior_selectivity.py`, `analysis/audit_tpc2_melanophagy_and_anterior_targets.py`.

- **Anchor Reproducibility (`36/36` exact):** All three scripts independently verify `36/36` `(author_cell_type, gene)` raw detection counts (`TYR`, `OCA2`, `MITF`, `MLANA` × `9` cell types) against pinned `analysis/iris-atlas-run-2026-10-17/target_detection.csv`. `check_iris_signaling_extension.py:52–80` additionally checks `n_nuclei` and `selected_raw_count_sum`.
- **Biological & Statistical Caveats Explicitly Enforced / Documented:**
  - **Indicator semantics:** Detection is raw count `> 0` in postmortem 10x 3' single-nucleus RNA-seq, not protein abundance, receptor density, or functional signaling.
  - **GPCR / channel dropout:** `MC1R` is detected in only `0.02%` (`4/17,811`) of `Uveal_Melanocyte` nuclei (matching background, `iris-signaling-extension-run-2026-12-06/summary.json:201–206`), and `TPCN2` in `8.73%` vs `0.93%` `Iris_PPE` (`9.4×` anterior enrichment); low nuclear UMI detection cannot prove protein absence.
  - **Overlapping donor labels:** `GSE199013` contains `6` `donor_id` labels (`4` individual + `2` pooled labels, `summary.json:25–32`), which must never be treated as `6` independent biological donors.
  - **Non-melanocyte & tissue caveats:** `EDNRB` (`85.29%` anterior melanocyte vs `7.44%` `Iris_PPE`) is detected in `45.61%` of `Vasc_Endo` (vascular endothelial safety caveat); `SOX10` has `57.03%` `Schwann` overlap; `PAX3` has `14.1%` `Schwann` overlap; `CD48` has `12.9%` `Lymphocyte` overlap; and **corneal tissue is absent** from `GSE199013` (so corneal prodrug esterase activity cannot be inferred from this dataset).
- **Subtle Cross-Script Discrepancies Found:**
  - `check_iris_signaling_extension.py:161–168` explicitly reads `adata.raw.X` (integer UMIs), filters `is_primary_data == True`, and requires unique gene-symbol resolution (`len(matches) == 1`, line 147).
  - By contrast, `scan_iris_anterior_selectivity.py:108, 464–483` and `audit_tpc2_melanophagy_and_anterior_targets.py:324–339` read **`adata.X`** (log-normalized matrix rather than `adata.raw.X`) and resolve duplicate `feature_name` entries by first-seen index (`if g not in gene_to_col`). Because `adata.X > 0` preserves nonzero support and `n_nonprimary_excluded == 0` in this cached `h5ad` (`summary.json:13`), all `36/36` detection counts match identically, though `mean_expr` columns in `esterase_endothelin_herc2_panel.csv` / `gse199013_23gene_panel.csv` reflect normalized `adata.X` rather than raw UMI counts.
  - Naming drift in `audit_tpc2_melanophagy_and_anterior_targets.py:58`: the constant `PANEL_21` actually contains **23** genes (matching the `23gene` CSV/report filenames, lines 625–626, vs `21-gene` in docstring line 1).

---

### 1.5 `HERC2 rs12913832` Editing Audit

Audited file: `analysis/audit_herc2_rs12913832_editing.py`.

- **Strand Indexing & Target Position Math (Verified):**
  - `+`-strand ABE (`audit_abe_candidates`, lines 123–181): `spacer = seq[s : s + 20]`, `pam = seq[s + 20 : s + 23]`, `target_pos = (t_idx - s) + 1`, asserting `spacer[target_pos - 1] == "A"`.
  - `-`-strand CBE reversal (`audit_cbe_reversal_candidates`, lines 184–242): operates on `sequence_plus_strand_alt_G` (`G` at `t_idx`), takes `spacer = revcomp(seq[s : s + 20])`, `pam = revcomp(seq[s - 3 : s])`, `target_pos = (s + 20) - t_idx` (mapping `+`-strand `s+19 -> 1` and `s -> 20`), asserting `spacer[target_pos - 1] == "C"`.
- **`classify_pam` Hierarchy & Editor Windows (lines 40–43, 54–65):**
  - Correctly stratifies 3-nt PAMs: `p[1:] == "GG"` $\to$ `SpCas9-NGG`; `p[1] == "G"` $\to$ `SpG-NGN`; `p[1] == "A"` $\to$ `SpRY-NRN` (since `G` at pos 2 is already captured); else $\to$ `SpRY-NYN`.
  - Editor windows (`ABE8e` 4–8, `ABE8e-Y149V` 5–7, `BE4max` 4–8, `YE1-BE4max` 5–7) and CRISPRi SNP overlap guards (`s <= t_idx < s + 23` on `+` line 262; `(s - 3) <= t_idx < (s + 20)` on `-` line 291, covering both spacer and PAM) are exact.
- **Scientific Scope Limits:** Sequence-window audit only; performs **no** genome-wide off-target scoring (Cas-OFFinder/CRISPRitz), no Cas9-independent DNA/RNA deamination or indel modeling, no chromatin accessibility check, and cannot confer anterior-over-posterior selectivity (`HERC2`/`OCA2` is co-expressed in posterior `Iris_PPE` at `87.36%` `OCA2`).

---

### 1.6 Prodrug Library, Structural Modeling & Explorer

#### `analysis/design_ocular_prodrug_library.py`
- **SMARTS & Envelope Logic (lines 33–36, 224–246):** `BASIC_AMINE_SMARTS` properly excludes amides, thioamides, sulfonamides, imines, aromatic `n`, anilines, and guanidines; `PHENOL_OH_SMARTS` (`[c][OX2H1]`) accurately distinguishes free resorcinol OH groups (`2` on parents, `1` on mono-esters, `0` on bis-esters). Note `dipivefrin_ref` carries `1` secondary amine (`basic_amines = 1`), and approved benchmarks are excluded from `passes_g0b_screening_envelope` by class (line 239).
- **Confirmed Data-Loader Fallback Bug (`load_mst_fingerprints`, lines 155–184):**
  - Line 156 parses `analysis/binding_benchmark_inputs.json` into `data` and **never uses it**.
  - Line 160 checks `mst_json.parent / "binding-benchmark-run-2026-10-17" / "structures.csv"`, which **does not exist** (the actual file is `identities.csv`).
  - Consequently, `load_mst_fingerprints` always executes the hardcoded 8-compound `fallback` (lines 170–183), **omitting 3 of the 11 MST references** (`levofloxacin`, `nadolol`, `timolol`) despite the docstring (line 7) and `PRODRUG_LIBRARY_REPORT.md:9` referencing the 11-drug MST panel.
  - **Verified Impact (`prodrug_library.csv`):** Shifts `2` rows — `dipivefrin_ref` (`0.203 propranolol` reported vs **`0.238 nadolol`** against all 11) and `kt939_bis_pivalate` (`0.141 penicillin G` reported vs **`0.153 timolol`** against all 11). All `24` unsynthesized designs still remain `<= 0.188` (`affinity_predicted: false`), so the headline domain-exclusion finding holds.
  - **Resolved (Wave 7, 2026-12-08):** [`analysis/reconcile_chemistry_comparators.py`](../analysis/reconcile_chemistry_comparators.py) reloads all `11` references from `binding-benchmark-run-2026-10-17/identities.csv`, cross-checks the ids against `binding_benchmark_inputs.json`, and fails closed unless exactly `11` distinct parseable references load. The receipted run [`chemistry-comparator-reconciliation-run-2026-12-08`](../analysis/chemistry-comparator-reconciliation-run-2026-12-08/SUMMARY.md) recomputes all `29` library and `22` follow-up structures against the full panel (`dipivefrin_ref 0.238 nadolol`, `kt939_bis_pivalate 0.153 timolol`), leaving the archived `prodrug_library.csv` byte-identical.

#### `analysis/run_melanin_chemistry_followup.py`
- **AlphaFold Segregation & MST Coverage:** Correctly loads all `11` MST references from `binding-benchmark-run-2026-10-17/identities.csv` (lines 379–388, finding max Morgan Tanimoto `0.1186–0.2308` across all probes, `affinity_predicted: false`), models free-N-terminus `nonapeptide_1_free_nterm` (`1206.53 Da`, line 107), and produces zero fabricated docking scores.
- **Minor Methodological Caveats Found:**
  - `rgyr_3d_A` (line 444) is computed on `mh` **with explicit hydrogens** (`Chem.AddHs`), whereas `design_ocular_prodrug_library.py:214` and `analyze_mc1r_tyr_structural_models.py:585` compute `RadiusOfGyration` on heavy atoms (`mol_nh = Chem.RemoveHs(...)`), making `rgyr_3d_A` values slightly larger (`3.87 Å` vs `3.78 Å` for `thiamidol`).
  - `audit_pockets` (lines 290–374) sums `5M8Q` contacts across **all four chains (`A, B, C, D`)** in the asymmetric unit (`42` contacts reported in `CHEMISTRY_FOLLOWUP_REPORT.md:674` vs `10`/`11` single-chain contacts in `9EY5`/`9EY7`), and misses ligand comp IDs `"OTY"` (`9EY5`/`9EY7`) and `"K86"` (`5XPR`) in `POCKET_AUDIT_SPECS` (lines 51–54), relying on the largest-HETATM fallback (lines 314–324) which resolved them cleanly here but is brittle if buffer/lipid HETATMs exceed ligand atom count.

#### `analysis/build_iris_explorer.py` & `docs/iris-research-explorer.html`
- **CRITICAL Numerical Defect — Explicit Forward Euler Stiffness Instability in `simulateCoupledJS()` (lines 994–1040):**
  - `simulateCoupledJS()` approximates `TEAR` and `PROD` via quasi-steady input (`unmask = khyd / (khyd + 1)`, line 1002; instantaneous drop to `0` at `t >= t_load`) and integrates the remaining 5 states with **sub-stepped explicit forward Euler** (lines 1024–1037) — **not** RK4.
  - Line 1006 sets `substeps = Math.max(5, Math.ceil(dt * (15 + 3.0 * C)))` with `dt = 0.2`. At `C = 100` (exercised directly by the `cationic_squeeze` preset on line 836), `substeps = 63` (`h = 0.0031746`). Because the melanosomal binding relaxation rate is $\lambda \approx k_{\text{on}} C / v_l = (\ln 2) \cdot 100 / 0.1 \approx 693.15$, **$h\lambda \approx 2.200 > 2.0$**, violating the explicit Euler stability bound!
  - State clamps (`Math.max(0, ...)` and `Math.min(C * M, ...)` at lines 1032–1036) suppress NaN/Infinity blow-up, masking the oscillation while introducing large integration error: for `cationic_depot_C100_plus_disposal` (`dark_brown`), JS-Euler predicts **`peak ΔE00 = 19.05` at `t = 248.0`** (`end = 7.57`) versus SciPy `Radau` **`16.54` at `t = 285.0`** (`end = 9.78`) — a **`+2.51 ΔE00` and `-37` time-unit divergence**. Increasing substeps by `10×` (`h\lambda = 0.220`) recovers `16.54 @ 284.0`, `end = 9.78`, confirming stiffness instability as the sole cause. (At `C <= 10`, $h\lambda \le 0.693$ and JS matches Radau within `0.01 ΔE00`.)
- **Minor UI/Schema Consistency Notes:**
  - `build_iris_explorer.py:198` stores `rg_3d_A` under `"span"` for channel modulators (vs `span_3d_A` for prodrugs at line 177), though `"span"` is not rendered in Tab 3's table.
  - `rec50` in JS (lines 1071–1073) uses `peak.de00 < 0.3` and searches from `peak.t` on a `2.0`-unit grid, whereas `simulate_coupled_pk_optics.py:373–384` uses `peak_de00 > 0.2` and searches from `peak_after_stop_idx` on a `5.0`-unit grid.
- **Security & Accessibility Checks (Passed):** `loadStateFromHash()` (lines 858–882) validates all enums against `Set` whitelists and clamps parsed floats with `Number.isFinite`; `gseSearch` is sliced to 64 chars and never injected into `innerHTML`; `updatePrompt()` uses `.textContent` (line 1325); JSON embedding escapes `</` as `<\/` with `ensure_ascii=True` (line 1507).

---

### 1.7 Wave Receipt Verifier & G0b Gate Fixtures

- **`analysis/verify_wave_receipts.py`:**
  - Pure Python stdlib (`hashlib`, `json`, `re`, `importlib.util`, `tempfile`, `pathlib`), verifying `script_sha256`, output `bytes` & `sha256` with path-traversal confinement (`_resolve_within`, lines 56–65), and `5` tracked in-repo input pins (`assumptions_file`+`assumptions_sha256` and `TRACKED_INPUT_PINS` lines 32–41), plus deterministic HTML rebuild (`--check-explorer`, lines 224–260).
  - **External cache validation boundary (lines 184–210):** `input_sha256`, `input_h5ad_sha256`, and `input_structures_cached_external` are **format-validated only** (64-hex SHA-256 + positive `bytes`), because multi-hundred-MB `GSE199013` and RCSB/AlphaFold caches reside outside the repository.
  - **Minor verifier gaps:** (1) `verify_single_receipt` (line 77) uses `json.loads(...)` without a duplicate-key `object_pairs_hook` (unlike `verify_artifacts.py:51`); (2) `design_ocular_prodrug_library.py:458–465`, `scan_iris_anterior_selectivity.py:562–570`, and `audit_tpc2_melanophagy_and_anterior_targets.py:660–668` do not record in-repo CSV input pins (`identities.csv`, `target_detection.csv`) in their `receipt.json` files (note `check_iris_signaling_extension` records `prior_reference_sha256` inside `summary.json`, not `receipt.json`).
- **`analysis/g0b_gate_criteria.json` & `analysis/g0b-gate-fixtures/`:**
  - All `19` criteria across `4` gates carry `"status": "PROPOSED"` and `"data_kind": "predeclared_criteria"`.
  - Inspected all `12` JSON files across `pass_all_synthetic`, `fail_slow_unmask_synthetic`, and `fail_species_guard_synthetic`: every fixture carries `"data_kind": "synthetic"` and `"source_kind": "synthetic_fixture"`, and `test_g0b_gate_criteria.py` confirms unmodified `evaluate_gates.py` executes all `19` checks and fails closed on missing fields.

---

## 2. Pinned Files Audit (Report-Only — Zero Edits)

All four pinned control files remain byte-identical (`git diff` empty). Findings below are **report-only**:

1. **`analysis/gate_criteria.json` lines 85–91 (`gate_3_ampyrone_solubility.criteria.c1_no_visible_precipitate`) — Negative-Polarity Trap:**
   ```json
   "c1_no_visible_precipitate": {
     "description": "No visible precipitate",
     "comparator": "==",
     "target": false,
     "unit": "boolean",
     "provenance": "RFQ §5 Gate 3",
     "status": "CONFIRMED"
   }
   ```
   - Verified against `analysis/gate-evaluator-fixtures/valid-synthetic/gate_3_ampyrone_solubility_report.json:13–16` (`"value": false` evaluates to `"pass"`).
   - **Risk:** The field identifier `c1_no_visible_precipitate` and description `"No visible precipitate"` read as positive assertions (`true` = pass), whereas `"target": false` actually encodes *"visible precipitate present? == false"*. Do **not** edit the pinned `gate_criteria.json`; instead, CRO protocol bundles and JSON submission adapters MUST explicitly document that `c1_no_visible_precipitate` expects `false` when no precipitate is observed.
2. **`analysis/evaluate_gates.py`:**
   - Strong fail-closed guards throughout: rejects duplicate JSON keys and `NaN`/`Infinity` (`_load_json`, lines 76–100), enforces exact required/optional keys (`_exact_fields`, lines 42–51), forbids boolean-to-int or string-to-number coercion (`evaluate_value`, lines 193–237; `_validate_observations`, lines 253–270), requires consistent `facility_id`/`run_id`/`data_kind` across all present gate files (lines 587–590), and treats missing gate files as `not_evaluable` rather than passing silently (lines 336–346).
3. **`analysis/verify_artifacts.py`:**
   - Enforces `_unique_archive_fields` on receipts and `results.json` (lines 40–51, 64, 647), prevents output path traversal (`is_relative_to`, line 82), validates `isfinite(ratio)` and `ratio >= 1` (line 117), rejects pooled/Wilson keys (lines 271–293), and verifies `120/120` pinned historical artifacts + generating scripts (`check()`, lines 514–605).
   - Minor structural assumption: `_three_design_agreement` (line 174) calls `set.intersection(*(set(pairs) for pairs in decisions.values()))`, which would raise `TypeError` if `decisions` were empty (safe under current callers where `decisions` always has 3 design keys).
4. **`.github/workflows/paired-washout.yml`:**
   - Read-only `permissions: contents: read`, commit-SHA-pinned `actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1 # v7.0.1` with `persist-credentials: false`, `python:3.12-bookworm`, binary wheel pins `numpy==2.5.4 scipy==1.18.1`, runs `test_*washout*.py`. Clean and intact.

---

## 3. Open PR #3 (`codex/nov-27-portfolio-update`) Audit (Read-Only — Untouched)

- **PR Metadata:** `#3` — *"Audit coverage and agreement in synthetic washout replays"*, `codex/nov-27-portfolio-update` (`3d7b633f`) $\to$ `main` (branched from `4482ca24` on 2026-11-27), `state: OPEN`, `mergeable: CONFLICTING`, `mergeStateStatus: DIRTY`.
- **Conflict & Supersession Status vs `origin/main` (`dc19424`):**
  - PR #3 touches `README.md`, `analysis/verify_artifacts.py`, and `analysis/test_verify_paired_washout.py`.
  - **`README.md` (CONFLICTING):** PR #3 inserts the `three_design_ratio_agreement` paragraph at lines 18–21 of the 2026-11-27 `README.md`. During Waves 1–4 merges (PRs #5–#9), that section moved down to lines 31–73 of `origin/main:README.md`, and lines 45–56 **already include** the `three_design_ratio_agreement` documentation (plus `excluded_from_ratio_agreement`).
  - **`analysis/verify_artifacts.py` & `analysis/test_verify_paired_washout.py` (SUPERSEDED):** Comparing PR #3's diff against `origin/main` (`dc19424`) shows that `origin/main` **already contains and extends** every change in PR #3:
    - `_unique_archive_fields` (`verify_artifacts.py:40–46`, `load_unique_json` line 49, used at lines 64 and 647) is already on `origin/main`.
    - `_paired_decisions` on `origin/main` (lines 99–120) already enforces strict `system` trimming, `isfinite(ratio)` & `ratio >= 1`, and goes further than PR #3 by also supporting trimmed nonempty string replicates (lines 106–107) and validating `decision["status"] in ("evaluable", "not_evaluable")` (lines 113–114).
    - `_three_design_agreement` on `origin/main` (lines 173–205) already implements PR #3's exact `common = set.intersection(...)`, `coverage_by_design`, and strict `<` counts, and extends it with `excluded_from_ratio_agreement` (lines 186–194, 204).
- **Logic Review of PR #3 Helpers (for completeness):**
  - `_unique_archive_fields`: sound `object_pairs_hook` check against duplicate JSON keys at any nesting depth.
  - `_paired_decisions`: in PR #3's older diff, `type(replicate) is not int or replicate < 0` rejects string replicates (intentionally relaxed later on `origin/main`), and does not validate `decision["status"] in ("evaluable", "not_evaluable")` (also hardened later on `origin/main`).
  - `_three_design_agreement`: `set.intersection(*(set(pairs) for pairs in decisions.values()))` would raise `TypeError` on an empty `decisions` dict (though callers always pass 3 design keys); strict `<` classification (`max(values) < cutoff`, `min(values) >= cutoff`, remainder `designs_disagree`) is exact.
- **Merge-Readiness Verdict:** **Do NOT merge (`CONFLICTING` and functionally superseded).** Rebase/merge is unnecessary and could regress newer `origin/main` enhancements (`excluded_from_ratio_agreement`, `scenario_summary`, `by_system`, string replicates). Recommended owner action: **close PR #3 as superseded by `origin/main` (`dc19424`)** (left open and untouched by this audit).

---

## 4. Scientific Claim Boundaries (Waves 1–4)

| Domain | Mathematically / Software-Verified (Within Repo Scope) | Experimentally Unestablished / Frontier |
| --- | --- | --- |
| **Paired Washout & Reporting Governance** | `120/120` pinned historical artifacts & `9/9` Wave 1–3 receipts (`57` outputs, `5` tracked pins) match SHA-256 digests; `audit_strata_reporting.py`, `audit_scenario_coverage.py`, `export_desk_receipt.py`, and `verify_artifacts.py` preserve `evaluable`/`unevaluable`/`missing` distinctions, mandatory `old_fraction` flags, and zero pooled/Wilson outputs. | No wet-lab paired KT-939 / thiamidol / TPC2-A1-P exposure-and-withdrawal dataset exists; no biological washout half-times, assay LODs, or preferred experimental design is established. |
| **Gate G0b & G1–G3 Criteria** | `evaluate_gates.py` mechanically evaluates `10` G1–G3 criteria and `19` `PROPOSED` G0b criteria across synthetic fixtures, failing closed on missing fields/units/metadata. | All G0b thresholds are `PROPOSED` and synthetic (`data_kind: "synthetic"`); `$0` committed spend, `0` quotes sent; human cornea/iris-ciliary S9 unmasking (`CES1`/`CES2`/`ESD`/`PON2`) and melanin `f_u` remain unmeasured. |
| **Prodrug Ocular-PK & Coupled Optics** | 9-state Radau ODE conserves drug mass (`max_rel_err <= 3.64e-15`), `ciede2000` reproduces Sharma et al. (2005) (`2.0425`), and `OpticsV1Model` deterministically maps normalized stromal melanin through pinned Sarna & Swartz (1988) extinction tables. | Times are normalized to cytosolic $t_{1/2}$; corneal `f_perm`, esterase `k_hyd/k_aq`, `q = 1.0` recycling, selective eumelanin/pheomelanin shifts, IPE stability, and 550 nm optical magnitude (`research/iris-spectra-access-gap.md`) are uncalibrated; clinical iris color change or safety is unestablished. (Browser `simulateCoupledJS` has Euler stiffness error at `C=100`.) |
| **GSE199013 Adult Human Iris snRNA-seq** | Exact `36/36` anchor match against pinned `2026-10-17` counts over `57,422` primary nuclei (`MC1R` `0.02%`, `EDNRB` `85.29%` vs `7.44%` PPE & `45.61%` `Vasc_Endo`, `TPCN2` `8.73%` vs `0.93%` PPE). | Postmortem nuclear UMI `> 0` detection only; GPCR/channel dropout caveats apply; `6` source donor labels overlap (not 6 independent donors); cornea is absent; protein density, enzyme kinetics, and vascular/endothelial safety are unestablished. |
| **Prodrug Library & Structural Readiness** | Deterministic RDKit 2D/3D descriptors for `29` prodrug-library & `23` chemistry-followup compounds; experimental mmCIF contact audits for `MC1R` (`7F4H`/`7F4I`/`9K3P`), `ASIP` (`1Y7J`/`1Y7K`), `TYRP1` (`5M8Q`/`9EY5`/`9EY7`), `TPC2` (`6NQ0`–`6NQ2`/`8OUO`), `TRPML1` (`5WJ5`/`6E7Z`/`7MGL`/`9EKS`), `EDNRB` (`5XPR`), `KIT` (`1T46`). | Zero experimental catalytic PDBs for human `TYR` (`AF-P14679-F1` is `non_experimental_alphafold_hypothesis_only`), `OCA2`, `SLC45A2`, or `GPRC5B`; zero docking scores; all Track A compounds sit outside the MST domain (`max Morgan Tanimoto <= 0.231`, `affinity_predicted: false`); `design_ocular_prodrug_library.py` used 8/11 MST refs; `analyze_mc1r_tyr_structural_models.py` used isovaleryl `kt939`. |
| **`HERC2 rs12913832` Editing Audit** | Exact GRCh38 `chr15:28120472` PAM/window enumeration (`0` canonical `SpCas9-NGG` base-editing PAMs; upstream `AAA` bystanders in `SpG-NGN`; `9` `SpCas9-NGG` CRISPRi guides within `±60 bp`). | Sequence-window audit only; no genome-wide off-target validation, no RNA deamination/indel data, no chromatin/delivery evidence, and no anterior-vs-posterior compartment restriction. |

---

## 5. External Credits & Software Attribution

- **Public Datasets & Reference Structures:** GSE199013 / CZI CellxGene adult human iris snRNA-seq (`9a281de7-cee5-4e80-8584-1929f46f152f`, Sanes et al.); RCSB PDB (`7F4H`, `7F4I`, `9K3P`, `1Y7J`, `1Y7K`, `5M8Q`, `9EY5`, `9EY7`, `6NQ0`, `6NQ1`, `6NQ2`, `8OUO`, `5WJ5`, `6E7Z`, `7MGL`, `9EKS`, `1T46`, `5XPR`); AlphaFold DB v6 (`AF-P14679-F1`, `AF-P42127-F1`); Ensembl GRCh38 REST API; PubChem.
- **Published Literature & Colorimetry Standards:** Sarna & Swartz (1988) melanin extinction coefficients; CIE 1931 2° observer & D65 illuminant; Sharma, Wu, & Dalal (2005) CIEDE2000; Hou et al. (2025) KT-939; Ericson et al. (2023) MC1R tetrapeptides; Patel et al. (2010) ASIP C-terminal loop; Sturm et al. (2008) & Visser et al. (2012) `HERC2` `rs12913832`; Hammid et al. (2022) & Li et al. (2025) ocular esterase species differences; Gerndt et al. (2020) `TPC2-A1-P`.
- **Open-Source Software:** Python 3.12, NumPy, SciPy, RDKit, AnnData, Pandas, Matplotlib.
