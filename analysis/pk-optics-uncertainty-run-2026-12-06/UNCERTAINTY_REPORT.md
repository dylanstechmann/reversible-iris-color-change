# Wave 5 Coupled Prodrug-PK -> Measured-Melanin Optics Uncertainty & PRCC Sensitivity Report (2026-12-06)

*Personal hobby and learning computational research project; AI-assisted Latin Hypercube Sampling (LHS) and Partial Rank Correlation Coefficient (PRCC) sweep built on top of `analysis/simulate_coupled_pk_optics.py` and the untouched pinned Sarna & Swartz (1988) `OpticsV1Model` (`optics-v1-measured-melanin-run-2026-11-09`). External software credited: NumPy, SciPy, Matplotlib. **Sensitivity over hypothetical prior ranges, NOT clinical probability.***

## Numerical Accounting & Fail-Closed Invariants

- **LHS design:** Seed `20261206` (`np.random.default_rng(20261206)`), `128` samples per regimen × `2` regimens = `256` PK ODE integrations evaluated across `2` optical baselines = **`512`** rows in `lhs_samples.csv`.
- **Mass conservation & non-negativity:** Maximum relative drug-mass residual across all `256` loading + withdrawal ODE solves = `5.91e-15` (`< 1e-8` bound); minimum ODE state = `-1.65e-15` (`>= -1e-8` bound).
- **Explicit censoring semantics (`recovery_50pct_time`):** When `peak_delta_E00 <= 0.2` or 50% post-withdrawal color recovery is not reached within `withdrawal_horizon` (`400.0` normalized units), `recovery_50pct_censored` is `true` and `recovery_50pct_time` is `null` (JSON) / `""` (CSV) rather than coerced to `0` or `400.0`. Quantiles are computed strictly over finite evaluable recovery times (reporting `null` / `""` when `recovery_50pct_evaluable_count == 0`).
- **Zero-variance guard in Spearman / PRCC:** Fixed or zero-variance priors (specifically `hydrolysis_to_aqueous_ratio` on `cationic_depot_plus_disposal`) yield `null` (JSON) / `""` (CSV) with an explicit `undefined_zero_variance` status instead of `NaN`.

## 1. Per-Regimen Sensitivity Quantiles (Hypothetical Prior Ranges, NOT Clinical Probability)

| Baseline | Regimen | Peak ΔE00 p50 [p5, p95] | End ΔE00 p50 [p5, p95] | Time of Peak p50 [p5, p95] | 50% Recovery p50 [p5, p95] | Evaluable / N | Censored Frac | Clear Shift (≥5) Frac |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `dark_brown` | `diacetate_plus_disposal` | **9.71** [4.28, 16.00] | **2.02** [0.25, 4.78] | **90.00** [65.00, 214.50] | **180.00** [85.00, 347.25] | 112/128 | 0.125 | 0.938 |
| `dark_brown` | `cationic_depot_plus_disposal` | **12.09** [4.28, 18.66] | **4.60** [1.62, 9.01] | **145.00** [70.00, 450.00] | **265.00** [124.00, 386.00] | 77/128 | 0.398 | 0.930 |
| `hazel_light_brown` | `diacetate_plus_disposal` | **7.81** [3.26, 12.27] | **1.41** [0.17, 3.70] | **90.00** [65.00, 214.50] | **185.00** [85.00, 365.00] | 116/128 | 0.094 | 0.836 |
| `hazel_light_brown` | `cationic_depot_plus_disposal` | **9.58** [3.26, 13.97] | **3.54** [1.12, 7.27] | **145.00** [70.00, 450.00] | **260.00** [133.50, 380.00] | 75/128 | 0.414 | 0.883 |

## 2. Top PRCC Sensitivity Drivers (`peak_delta_E00` & `end_delta_E00`)

| Baseline | Regimen | Output | Top 3 Parameters by |PRCC| (PRCC, Spearman rho) |
| --- | --- | --- | --- |
| `dark_brown` | `diacetate_plus_disposal` | `peak_delta_E00` | `hypothetical_added_disposal_half_time` (-0.846, rho=-0.548), `hydrolysis_to_aqueous_ratio` (+0.830, rho=+0.464), `persistent_fraction` (-0.802, rho=-0.464) |
| `dark_brown` | `diacetate_plus_disposal` | `end_delta_E00` | `hypothetical_native_pigment_half_time` (+0.908, rho=+0.743), `melanin_capacity` (+0.814, rho=+0.497), `base_binding_Kd` (-0.753, rho=-0.381) |
| `dark_brown` | `cationic_depot_plus_disposal` | `peak_delta_E00` | `persistent_fraction` (-0.813, rho=-0.628), `corneal_uptake_fraction` (+0.706, rho=+0.515), `hypothetical_added_disposal_half_time` (-0.678, rho=-0.528) |
| `dark_brown` | `cationic_depot_plus_disposal` | `end_delta_E00` | `melanin_capacity` (+0.744, rho=+0.602), `hypothetical_native_pigment_half_time` (+0.692, rho=+0.484), `base_binding_Kd` (-0.306, rho=-0.216) |
| `hazel_light_brown` | `diacetate_plus_disposal` | `peak_delta_E00` | `hypothetical_added_disposal_half_time` (-0.846, rho=-0.548), `hydrolysis_to_aqueous_ratio` (+0.830, rho=+0.464), `persistent_fraction` (-0.802, rho=-0.464) |
| `hazel_light_brown` | `diacetate_plus_disposal` | `end_delta_E00` | `hypothetical_native_pigment_half_time` (+0.908, rho=+0.743), `melanin_capacity` (+0.814, rho=+0.497), `base_binding_Kd` (-0.753, rho=-0.381) |
| `hazel_light_brown` | `cationic_depot_plus_disposal` | `peak_delta_E00` | `persistent_fraction` (-0.813, rho=-0.628), `corneal_uptake_fraction` (+0.706, rho=+0.515), `hypothetical_added_disposal_half_time` (-0.678, rho=-0.528) |
| `hazel_light_brown` | `cationic_depot_plus_disposal` | `end_delta_E00` | `melanin_capacity` (+0.744, rho=+0.602), `hypothetical_native_pigment_half_time` (+0.692, rho=+0.484), `base_binding_Kd` (-0.306, rho=-0.216) |

![Wave 5 PK-Optics LHS Uncertainty and PRCC Sensitivity Overview](pk_optics_uncertainty_overview.svg)

## Interpretation Boundaries

- Sensitivity over hypothetical prior ranges, NOT clinical probability. All times are normalized to one cytosolic unbound-drug elimination half-life and the 550 nm melanin absorbance magnitude remains an uncalibrated order-of-magnitude assumption.
- Results quantify global rank sensitivity across the 7 declared uniform/log-uniform priors; they do not calibrate any parameter to human iris spectra or establish clinical effect probabilities.
