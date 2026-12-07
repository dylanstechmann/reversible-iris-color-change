# Wave 6 Structural-Model, Pulsed Topical Dosing, Recycling (`q`) & Optical Pathway Stress Report (2026-12-07)

*Personal hobby and learning computational research project; AI-assisted structural stress analysis built on top of `analysis/simulate_coupled_pk_optics.py` and the untouched pinned Sarna & Swartz (1988) `OpticsV1Model` (`optics-v1-measured-melanin-run-2026-11-09`). External software credited: NumPy, SciPy, Matplotlib. **Hypothetical uncalibrated normalized units — NOT clinical dosing guidance, eye-color prediction, or safety validation.***

## Numerical Accounting & Fail-Closed Invariants

- **Piecewise Radau ODE integrations executed:** `43` (exact piecewise-constant loading pulses + withdrawal horizon).
- **Drug-mass conservation & non-negativity:** Maximum relative mass residual across all solves = `3.16e-14` (`< 1e-8` guard); minimum ODE state = `-4.94e-324` (`>= -1e-8` guard).
- **Exact `C = 0` recycling invariance:** Maximum `|ΔE00|` drift across `q in [0.0, 1.0]` when `melanin_capacity = 0` = `0.00e+00` (`< 1e-10` physics sanity guard).
- **Continuous vs. `dt = 5.0` recovery quantization:** All 50% optical recovery times are solved continuously via `scipy.optimize.brentq` on the dense `Radau` interpolant (`sol.sol(t)`) alongside the Wave 3 `dt = 5.0` discrete withdrawal grid so quantization error (`discrete - continuous`) is reported explicitly without coercing censored windows.

## 1. Pulsed Topical Eyedrop Dosing vs. Continuous Infusion (`dark_brown`, Conserved Total Dose = 6000)

| Regimen | Schedule | Drops | Peak ΔE00 | vs Continuous | Ratio | End ΔE00 | Mean Effect | Last-Cycle Trough | Continuous 50% Rec | `dt=5` Quant Δ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `diacetate_plus_disposal` | `continuous` | 0 | **18.88** | +0.00 | 1.000 | 0.97 | 0.836 | 0.857 | 74.50 | +0.50 |
| `diacetate_plus_disposal` | `pulsed_dt_1` | 60 | **18.87** | -0.01 | 1.000 | 0.97 | 0.842 | 0.855 | 74.02 | +0.98 |
| `diacetate_plus_disposal` | `pulsed_dt_2` | 30 | **18.83** | -0.04 | 0.998 | 0.96 | 0.846 | 0.842 | 73.53 | +1.47 |
| `diacetate_plus_disposal` | `pulsed_dt_4` | 15 | **18.64** | -0.23 | 0.988 | 0.95 | 0.845 | 0.783 | 72.65 | +2.35 |
| `diacetate_plus_disposal` | `pulsed_dt_6` | 10 | **18.22** | -0.65 | 0.965 | 0.93 | 0.828 | 0.667 | 72.08 | +2.92 |
| `direct_parent_no_depot_plus_disposal` | `continuous` | 0 | **19.24** | +0.00 | 1.000 | 0.98 | 0.860 | 0.878 | 74.06 | +0.94 |
| `direct_parent_no_depot_plus_disposal` | `pulsed_dt_1` | 60 | **19.23** | -0.01 | 0.999 | 0.98 | 0.865 | 0.875 | 73.59 | +1.41 |
| `direct_parent_no_depot_plus_disposal` | `pulsed_dt_2` | 30 | **19.19** | -0.05 | 0.997 | 0.97 | 0.869 | 0.863 | 73.10 | +1.90 |
| `direct_parent_no_depot_plus_disposal` | `pulsed_dt_4` | 15 | **19.00** | -0.24 | 0.987 | 0.96 | 0.868 | 0.807 | 72.22 | +2.78 |
| `direct_parent_no_depot_plus_disposal` | `pulsed_dt_6` | 10 | **18.60** | -0.64 | 0.967 | 0.94 | 0.851 | 0.696 | 71.61 | +3.39 |
| `dipivalate_slow_unmask_plus_disposal` | `continuous` | 0 | **12.28** | +0.00 | 1.000 | 0.74 | 0.487 | 0.512 | 87.13 | +2.87 |
| `dipivalate_slow_unmask_plus_disposal` | `pulsed_dt_1` | 60 | **12.28** | -0.00 | 1.000 | 0.74 | 0.491 | 0.511 | 86.64 | +3.36 |
| `dipivalate_slow_unmask_plus_disposal` | `pulsed_dt_2` | 30 | **12.28** | -0.01 | 0.999 | 0.73 | 0.495 | 0.500 | 86.10 | +3.90 |
| `dipivalate_slow_unmask_plus_disposal` | `pulsed_dt_4` | 15 | **12.19** | -0.09 | 0.992 | 0.72 | 0.498 | 0.433 | 85.16 | +4.84 |
| `dipivalate_slow_unmask_plus_disposal` | `pulsed_dt_6` | 10 | **11.88** | -0.40 | 0.967 | 0.70 | 0.490 | 0.313 | 84.81 | +5.19 |
| `cationic_depot_C10_plus_disposal` | `continuous` | 0 | **17.10** | +0.00 | 1.000 | 1.34 | 0.637 | 0.842 | 112.65 | +2.35 |
| `cationic_depot_C10_plus_disposal` | `pulsed_dt_1` | 60 | **17.10** | -0.00 | 1.000 | 1.34 | 0.644 | 0.840 | 112.18 | +2.82 |
| `cationic_depot_C10_plus_disposal` | `pulsed_dt_2` | 30 | **17.09** | -0.01 | 1.000 | 1.33 | 0.651 | 0.831 | 111.70 | +3.30 |
| `cationic_depot_C10_plus_disposal` | `pulsed_dt_4` | 15 | **17.06** | -0.04 | 0.998 | 1.33 | 0.663 | 0.799 | 110.86 | +4.14 |
| `cationic_depot_C10_plus_disposal` | `pulsed_dt_6` | 10 | **17.00** | -0.10 | 0.994 | 1.32 | 0.674 | 0.754 | 110.25 | +4.75 |

## 2. Carried-Drug Recycling Fraction `q` Sweep (`dark_brown`)

| Regimen | Capacity `C` | `q` | Peak ΔE00 | End ΔE00 | `ΔEnd` vs `q=1` | Time of Peak | Continuous 50% Rec | `dt=5` Quant Δ | Co-Cleared Dose Frac |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `diacetate_plus_disposal_c0_control` | 0 | 0.00 | 18.88 | **0.97** | +0.00 | 64.86 | 74.50 | +0.50 | 0.0000 |
| `diacetate_plus_disposal_c0_control` | 0 | 0.25 | 18.88 | **0.97** | +0.00 | 64.86 | 74.50 | +0.50 | 0.0000 |
| `diacetate_plus_disposal_c0_control` | 0 | 0.50 | 18.88 | **0.97** | +0.00 | 64.86 | 74.50 | +0.50 | 0.0000 |
| `diacetate_plus_disposal_c0_control` | 0 | 0.75 | 18.88 | **0.97** | +0.00 | 64.86 | 74.50 | +0.50 | 0.0000 |
| `diacetate_plus_disposal_c0_control` | 0 | 1.00 | 18.88 | **0.97** | +0.00 | 64.86 | 74.50 | +0.50 | 0.0000 |
| `cationic_depot_C10_plus_disposal` | 10 | 0.00 | 15.79 | **1.14** | -0.20 | 73.78 | 111.34 | +3.66 | 0.0010 |
| `cationic_depot_C10_plus_disposal` | 10 | 0.25 | 16.17 | **1.17** | -0.17 | 73.73 | 111.23 | +3.77 | 0.0008 |
| `cationic_depot_C10_plus_disposal` | 10 | 0.50 | 16.51 | **1.22** | -0.12 | 73.74 | 111.40 | +3.60 | 0.0005 |
| `cationic_depot_C10_plus_disposal` | 10 | 0.75 | 16.82 | **1.27** | -0.07 | 73.79 | 111.87 | +3.13 | 0.0003 |
| `cationic_depot_C10_plus_disposal` | 10 | 1.00 | 17.10 | **1.34** | +0.00 | 73.90 | 112.65 | +2.35 | 0.0000 |
| `prodrug_moderate_depot_C20_plus_disposal` | 20 | 0.00 | 15.73 | **1.39** | -0.69 | 81.99 | 130.12 | +4.88 | 0.0020 |
| `prodrug_moderate_depot_C20_plus_disposal` | 20 | 0.25 | 16.35 | **1.49** | -0.59 | 82.01 | 130.25 | +4.75 | 0.0016 |
| `prodrug_moderate_depot_C20_plus_disposal` | 20 | 0.50 | 16.87 | **1.62** | -0.45 | 82.18 | 131.19 | +3.81 | 0.0011 |
| `prodrug_moderate_depot_C20_plus_disposal` | 20 | 0.75 | 17.33 | **1.80** | -0.27 | 82.53 | 133.02 | +1.98 | 0.0006 |
| `prodrug_moderate_depot_C20_plus_disposal` | 20 | 1.00 | 17.73 | **2.07** | +0.00 | 83.06 | 135.86 | +4.14 | 0.0000 |
| `cationic_depot_C100_plus_disposal` | 100 | 0.00 | 4.63 | **1.45** | -8.34 | 147.80 | 305.47 | +4.53 | 0.0025 |
| `cationic_depot_C100_plus_disposal` | 100 | 0.25 | 5.30 | **2.06** | -7.72 | 161.98 | 342.79 | +2.21 | 0.0023 |
| `cationic_depot_C100_plus_disposal` | 100 | 0.50 | 6.36 | **3.12** | -6.66 | 182.89 | 394.91 | +0.09 | 0.0021 |
| `cationic_depot_C100_plus_disposal` | 100 | 0.75 | 8.48 | **5.12** | -4.67 | 218.46 | censored | n/a | 0.0016 |
| `cationic_depot_C100_plus_disposal` | 100 | 1.00 | 16.54 | **9.78** | +0.00 | 283.50 | censored | n/a | 0.0000 |

## 3. Decoupled Eumelanin/Pheomelanin & Posterior IPE Co-Depletion Stress (`dark_brown`, `diacetate_plus_disposal`)

| Optical Pathway | Peak ΔE00 | vs Proportional | Peak `L*` | Peak `a*` | Peak `b*` | `Δb*` vs Prop | Peak sRGB | Min `M_ipe` (μg/cm²) | 550 nm IPE Transm. Proxy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| `proportional_fixed_ipe` | **18.88** | +0.00 | 38.48 | +6.16 | +11.70 | +0.00 | `#6b5748` | 3.000 | 0.22313 |
| `eumelanin_selective_pheo_spared` | **17.83** | -1.04 | 37.50 | +6.34 | +13.61 | +1.91 | `#6a5443` | 3.000 | 0.22313 |
| `mc1r_switch_pheo_enriched_15pct` | **15.29** | -3.59 | 34.70 | +7.11 | +18.61 | +6.91 | `#664d34` | 3.000 | 0.22313 |
| `ipe_leakage_25pct` | **20.32** | +1.44 | 40.72 | +7.37 | +14.78 | +3.08 | `#745b48` | 2.346 | 0.30939 |
| `ipe_leakage_50pct` | **23.36** | +4.48 | 44.35 | +7.92 | +18.80 | +7.10 | `#80634a` | 1.693 | 0.42899 |
| `ipe_leakage_75pct` | **28.87** | +10.00 | 50.07 | +7.10 | +22.39 | +10.70 | `#8f7251` | 1.039 | 0.59483 |

![Wave 6 Structural-Model and Regimen Stress Overview](structural_regimen_stress_overview.svg)

## Interpretation Boundaries

- All times are normalized to one cytosolic unbound-drug elimination half-life and the 550 nm melanin absorbance magnitude remains an order-of-magnitude assumption. Pulsed instillation profiles, carried-drug recycling fractions (q), selective pheomelanin sparing/switching, and IPE co-depletion scenarios are theoretical stress tests — not clinical dosing schedules or safety thresholds.
- Single-pass `550 nm` IPE transmittance proxy (`exp(-eps_eu(550) * M_ipe_min)`) is a purely optical model readout illustrating why posterior `Iris_PPE` sparing matters; it does not establish clinical photophobia or retinal irradiance safety thresholds.
