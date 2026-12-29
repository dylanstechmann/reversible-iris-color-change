# Offline Ocular-PK Sobol Sensitivity and Local Identifiability Dossier (2026-12-29)

Personal hobby and learning computational research project; AI-assisted analysis for Work Package E of the post-Wave 31 development plan. External software credited: NumPy, SciPy (ODEPACK LSODA, Radau, QMC Sobol). Built strictly additively on the frozen 9-state ocular prodrug-PK ODE (`analysis/simulate_coupled_pk_optics.py`) and pinned Sarna & Swartz (1988) layered `OpticsV1Model` (`analysis/optics-v1-measured-melanin-run-2026-11-09`).

## Interpretation boundaries (what this result cannot support)

- Sensitivity and local identifiability over hypothetical normalized prior ranges and idealized synthetic observation noise, NOT clinical probability, NOT dosing guidance, and NOT calibrated human eye-color prediction.
- All time units are normalized to one cytosolic unbound-drug elimination half-life; the 550 nm melanin specific-absorbance magnitude remains uncalibrated (`G3/M4` stays unevaluated per the optics source audit).
- All gate flags remain false (`native_gate_cleared=false`, `candidate_promotion_allowed=false`, `gpu_launch_allowed=false`, `g1_cleared=false`, `g2_cleared=false`, `g3_cleared=false`, `clinical_claim=false`). No historical archive or receipt was modified.

## 1. Fast-vs-Reference Solver Verification (LSODA vs Frozen Radau)

- Checked `8` deterministic cases (`6` coupled scenarios + `2` prior-box corner stress cases) against the untouched `Radau` solver (`rtol=1e-9, atol=1e-11, max_step=2.0`) before accepting the `LSODA` (`rtol=1e-09, atol=1e-11`) sweep.
- Worst absolute differences across all cases: state `4.918e-08` (limit `1.0e-06`), pigment fraction `3.972e-09` (limit `1.0e-07`), CIEDE2000 `6.594e-08` (limit `1.0e-06`).
- Across all `1408` Sobol ODE solves, maximum relative mass residual was `2.774e-14` (`< 1e-8`) and minimum state was `-9.987e-10` (`>= -1e-8`).

## 2. Censoring and Prior-Range Quantiles (Independent A+B Pool, N=128 per Model Scenario)

| Baseline | Model Scenario | Peak ΔE00 p50 [p5, p95] | End ΔE00 p50 [p5, p95] | Evaluable / N | Censored Frac | Evaluable 50% Recovery p50 [p5, p95] |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `dark_brown` | `diacetate_plus_disposal` | 9.56 [3.47, 16.47] | 1.96 [0.31, 5.09] | 114/128 | 0.109 | 182.50 [95.00, 375.00] |
| `hazel_light_brown` | `diacetate_plus_disposal` | 7.70 [2.56, 12.58] | 1.37 [0.21, 3.99] | 115/128 | 0.102 | 180.00 [90.00, 360.00] |
| `dark_brown` | `cationic_depot_plus_disposal` | 12.09 [4.15, 18.34] | 4.85 [1.37, 8.85] | 75/128 | 0.414 | 255.00 [128.50, 386.50] |
| `hazel_light_brown` | `cationic_depot_plus_disposal` | 9.58 [3.14, 13.77] | 3.77 [0.94, 7.15] | 74/128 | 0.422 | 250.00 [133.25, 395.00] |

Censored `recovery_50pct_time` entries remain `null` (never coerced to `0` or `400.0`).

## 3. Assay-Group Variance Reduction (Grouped Sobol S_G and ST_G, Dark Brown Baseline)

Convergence check (`N/2=32` vs `N=64`, threshold `<= 0.08`): `105/190` active Sobol indices met the predeclared half-vs-full tolerance (`85` flagged as non-converged across `recovery_50pct_censored`: 22, `peak_delta_E00`: 19, `min_pigment_fraction`: 16, `time_of_peak_delta_E00`: 16, `end_delta_E00`: 12). Treat `N=64` QMC indices as directional variance rankings paired with their bootstrap 95% CIs in `sobol_indices.csv` rather than tightly converged constants; finite-sample Saltelli/Jansen estimates can slightly dip below `0` near zero main effect or exceed `1` on rare binary censoring indicators.

| Model Scenario | Output Metric | Assay Group | S_G (Variance Removed if Pinned) | ST_G (Total Effect) | Interaction (ST - S1) | Converged (32 vs 64) |
| --- | --- | --- | ---: | ---: | ---: | --- |
| `diacetate_plus_disposal` | `peak_delta_E00` | `corneal_esterase_assay` | 0.458 | 0.499 | 0.041 | no |
| `diacetate_plus_disposal` | `peak_delta_E00` | `melanin_binding_assay` | 0.032 | 0.038 | 0.006 | yes |
| `diacetate_plus_disposal` | `peak_delta_E00` | `pigment_turnover_disposal_assay` | 0.492 | 0.562 | 0.070 | no |
| `diacetate_plus_disposal` | `end_delta_E00` | `corneal_esterase_assay` | 0.015 | 0.071 | 0.056 | yes |
| `diacetate_plus_disposal` | `end_delta_E00` | `melanin_binding_assay` | 0.460 | 0.436 | -0.024 | yes |
| `diacetate_plus_disposal` | `end_delta_E00` | `pigment_turnover_disposal_assay` | 0.487 | 0.550 | 0.063 | yes |
| `diacetate_plus_disposal` | `time_of_peak_delta_E00` | `corneal_esterase_assay` | 0.377 | 0.355 | -0.022 | no |
| `diacetate_plus_disposal` | `time_of_peak_delta_E00` | `melanin_binding_assay` | 0.440 | 0.612 | 0.172 | no |
| `diacetate_plus_disposal` | `time_of_peak_delta_E00` | `pigment_turnover_disposal_assay` | 0.093 | 0.185 | 0.092 | yes |
| `diacetate_plus_disposal` | `min_pigment_fraction` | `corneal_esterase_assay` | 0.519 | 0.546 | 0.027 | no |
| `diacetate_plus_disposal` | `min_pigment_fraction` | `melanin_binding_assay` | 0.039 | 0.056 | 0.017 | yes |
| `diacetate_plus_disposal` | `min_pigment_fraction` | `pigment_turnover_disposal_assay` | 0.398 | 0.469 | 0.071 | no |
| `diacetate_plus_disposal` | `recovery_50pct_censored` | `corneal_esterase_assay` | 0.194 | 0.796 | 0.602 | no |
| `diacetate_plus_disposal` | `recovery_50pct_censored` | `melanin_binding_assay` | 0.495 | 1.194 | 0.699 | no |
| `diacetate_plus_disposal` | `recovery_50pct_censored` | `pigment_turnover_disposal_assay` | 0.177 | 0.557 | 0.380 | yes |
| `cationic_depot_plus_disposal` | `peak_delta_E00` | `corneal_esterase_assay` | 0.249 | 0.303 | 0.053 | no |
| `cationic_depot_plus_disposal` | `peak_delta_E00` | `melanin_binding_assay` | 0.009 | 0.175 | 0.166 | no |
| `cationic_depot_plus_disposal` | `peak_delta_E00` | `pigment_turnover_disposal_assay` | 0.519 | 0.546 | 0.027 | no |
| `cationic_depot_plus_disposal` | `end_delta_E00` | `corneal_esterase_assay` | -0.092 | 0.146 | 0.237 | yes |
| `cationic_depot_plus_disposal` | `end_delta_E00` | `melanin_binding_assay` | 0.428 | 0.597 | 0.169 | no |
| `cationic_depot_plus_disposal` | `end_delta_E00` | `pigment_turnover_disposal_assay` | 0.263 | 0.388 | 0.125 | no |
| `cationic_depot_plus_disposal` | `time_of_peak_delta_E00` | `corneal_esterase_assay` | 0.165 | 0.386 | 0.221 | no |
| `cationic_depot_plus_disposal` | `time_of_peak_delta_E00` | `melanin_binding_assay` | 0.566 | 0.697 | 0.131 | yes |
| `cationic_depot_plus_disposal` | `time_of_peak_delta_E00` | `pigment_turnover_disposal_assay` | 0.139 | 0.144 | 0.005 | yes |
| `cationic_depot_plus_disposal` | `min_pigment_fraction` | `corneal_esterase_assay` | 0.307 | 0.376 | 0.069 | no |
| `cationic_depot_plus_disposal` | `min_pigment_fraction` | `melanin_binding_assay` | -0.004 | 0.227 | 0.230 | yes |
| `cationic_depot_plus_disposal` | `min_pigment_fraction` | `pigment_turnover_disposal_assay` | 0.418 | 0.453 | 0.035 | no |
| `cationic_depot_plus_disposal` | `recovery_50pct_censored` | `corneal_esterase_assay` | 0.090 | 0.224 | 0.133 | no |
| `cationic_depot_plus_disposal` | `recovery_50pct_censored` | `melanin_binding_assay` | 0.368 | 0.607 | 0.239 | yes |
| `cationic_depot_plus_disposal` | `recovery_50pct_censored` | `pigment_turnover_disposal_assay` | 0.309 | 0.703 | 0.394 | yes |

## 4. Local Fisher-Information Identifiability Across Observation Designs (Dark Brown Baseline)

Evaluated with central log-parameter sensitivities (`rel_step=0.01`) under idealized synthetic observation noise. A negative or non-identifiable result indicates that the observation protocol cannot separate confounded parameters locally.

| Reference Point | Observation Design | Rank / d | Cond. Number | Brun Collinearity | Identifiable Params | Worst Collinear Pair (|cos|) | Status |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- |
| `diacetate_nominal` | `optics_only` | 7/7 | 1070.31 | 293.15 | 1/7 | `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` (0.9998) | `weakly_identifiable_collinear` |
| `diacetate_nominal` | `optics_plus_pigment_fraction` | 7/7 | 1038.06 | 299.32 | 2/7 | `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` (0.9998) | `weakly_identifiable_collinear` |
| `diacetate_nominal` | `optics_plus_aqueous_pk` | 7/7 | 43.33 | 12.00 | 4/7 | `hypothetical_added_disposal_half_time <-> persistent_fraction` (0.9531) | `weakly_identifiable_collinear` |
| `diacetate_nominal` | `optics_plus_tissue_depot_pk` | 7/7 | 64.23 | 28.14 | 4/7 | `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` (0.9984) | `weakly_identifiable_collinear` |
| `diacetate_nominal` | `optics_plus_aqueous_and_tissue_pk` | 7/7 | 23.81 | 5.78 | 7/7 | `hypothetical_added_disposal_half_time <-> persistent_fraction` (0.9570) | `locally_identifiable` |
| `diacetate_nominal` | `full_pk_plus_pigment_and_optics` | 7/7 | 23.54 | 5.92 | 7/7 | `melanin_capacity <-> base_binding_Kd` (0.9475) | `locally_identifiable` |
| `diacetate_censored_high_persistence` | `optics_only` | 7/7 | 3548.91 | 725.41 | 0/7 | `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` (1.0000) | `weakly_identifiable_collinear` |
| `diacetate_censored_high_persistence` | `optics_plus_pigment_fraction` | 7/7 | 3361.42 | 725.76 | 0/7 | `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` (1.0000) | `weakly_identifiable_collinear` |
| `diacetate_censored_high_persistence` | `optics_plus_aqueous_pk` | 7/7 | 17.64 | 8.78 | 7/7 | `hypothetical_added_disposal_half_time <-> persistent_fraction` (0.9243) | `locally_identifiable` |
| `diacetate_censored_high_persistence` | `optics_plus_tissue_depot_pk` | 7/7 | 131.32 | 25.73 | 5/7 | `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` (0.9984) | `weakly_identifiable_collinear` |
| `diacetate_censored_high_persistence` | `optics_plus_aqueous_and_tissue_pk` | 7/7 | 16.74 | 7.14 | 7/7 | `hypothetical_added_disposal_half_time <-> persistent_fraction` (0.9459) | `locally_identifiable` |
| `diacetate_censored_high_persistence` | `full_pk_plus_pigment_and_optics` | 7/7 | 13.37 | 6.50 | 7/7 | `hypothetical_added_disposal_half_time <-> persistent_fraction` (0.9324) | `locally_identifiable` |
| `cationic_depot_nominal` | `optics_only` | 6/6 | 92.35 | 50.17 | 2/6 | `corneal_uptake_fraction <-> base_binding_Kd` (0.9680) | `weakly_identifiable_collinear` |
| `cationic_depot_nominal` | `optics_plus_pigment_fraction` | 6/6 | 89.39 | 48.82 | 4/6 | `corneal_uptake_fraction <-> base_binding_Kd` (0.9625) | `weakly_identifiable_collinear` |
| `cationic_depot_nominal` | `optics_plus_aqueous_pk` | 6/6 | 13.46 | 5.33 | 6/6 | `base_binding_Kd <-> hypothetical_added_disposal_half_time` (0.8770) | `locally_identifiable` |
| `cationic_depot_nominal` | `optics_plus_tissue_depot_pk` | 6/6 | 13.20 | 5.92 | 6/6 | `melanin_capacity <-> base_binding_Kd` (0.9304) | `locally_identifiable` |
| `cationic_depot_nominal` | `optics_plus_aqueous_and_tissue_pk` | 6/6 | 12.15 | 5.08 | 6/6 | `melanin_capacity <-> base_binding_Kd` (0.9111) | `locally_identifiable` |
| `cationic_depot_nominal` | `full_pk_plus_pigment_and_optics` | 6/6 | 11.71 | 4.83 | 6/6 | `melanin_capacity <-> base_binding_Kd` (0.9121) | `locally_identifiable` |

## 5. Experimental-Design Prioritization Takeaways (G1 / G2)

- **Non-invasive colorimetry alone (`optics_only`) is severely collinear** across all three reference points (`1/7`, `0/7`, and `2/6` locally identifiable parameters): optical trajectories alone fail to separate corneal uptake vs esterase unmasking (`corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio`, `|cos| >= 0.9998`) on the prodrug model scenarios and conflate entry with melanin affinity (`corneal_uptake_fraction <-> base_binding_Kd`, `|cos| = 0.9680`) on the cationic depot scenario.
- **Direct stromal pigment measurement alone (`optics_plus_pigment_fraction`) does not break PK collinearity** (`2/7`, `0/7`, and `4/6` identifiable; prodrug condition numbers stay `> 1000`), confirming that the bottleneck is upstream PK/melanin-depot coupling rather than optical nonlinearity alone.
- **Adding aqueous unbound/prodrug PK (`PROD`, `FC`) plus total iris tissue drug (`FC + FL + BM + BP`)** produces the largest drop in condition number (`1070 -> 23.8`, `3549 -> 16.7`, `92.4 -> 12.2`) and achieves full local identifiability (`7/7`, `7/7`, `6/6`) under the idealized synthetic noise model by separating anterior-segment drug entry/unmasking from melanosomal depot retention. On the prodrug scenarios, tissue drug alone (`optics_plus_tissue_depot_pk`) still leaves `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` confounded (`|cos| = 0.9984`).
- **In the global variance decomposition (directional rankings at N=64 QMC)**, pinning `pigment_turnover_disposal_assay` removes the largest variance share in `peak_delta_E00` and `end_delta_E00` on `diacetate_plus_disposal` (alongside `corneal_esterase_assay` for `peak_delta_E00` and `melanin_binding_assay` for `end_delta_E00`), while pinning `melanin_binding_assay` removes the largest variance share in `end_delta_E00`, `time_of_peak_delta_E00`, and `recovery_50pct_censored` on `cationic_depot_plus_disposal`.

## Offline verification

Verify this dossier offline without third-party packages using `python3 -B -S analysis/verify_ocular_pk_identifiability.py --manifest-sha256 <pin>` (see `README.md` for the literal pin). The verifier rechecks all frozen upstream hashes, output digests, schema invariants, gate flags, censoring semantics, and independently recomputes Sobol `S1`/`ST`, half-vs-full convergence deltas, censoring fractions, and quantiles directly from `sobol_samples.csv`.
