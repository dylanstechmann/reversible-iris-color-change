# Coupled Prodrug-PK -> Pigment -> Measured-Melanin CIELAB/ΔE00 Optics Report (2026-12-06)

*Generated 2026-12-06. Personal hobby and learning project; AI-run computation coupling the 9-state prodrug ocular-PK ODE into the untouched pinned Sarna & Swartz (1988) layered optics model (`optics-v1-measured-melanin-run-2026-11-09`). All times are normalized to one cytosolic unbound-drug elimination half-life and the 550 nm melanin absorbance magnitude remains an order-of-magnitude calibration (`hypothetical_uncalibrated_human_eye_color`).*

## Numerical accounting & provenance

- **Mass conservation:** Across all 6 coupled PK/disposal ODE scenarios (loading = `60.0` units, withdrawal = `400.0` units), maximum relative drug mass residual = `3.03e-15` (`< 1e-7` bound).
- **Pinned optics reused directly:** `OpticsV1Model` loaded read-only with SHA-256-verified CIE 1931 2° observer, CIE D65 illuminant, and measured Sarna & Swartz (1988) eumelanin/pheomelanin extinction tables.

## 1. Coupled perceptual color-shift (CIEDE2000 ΔE00) & optical recovery table

| Baseline | Scenario | Min pigment | Peak ΔE00 | Time of peak | Peak L* | Peak b* | Clear shift (≥5)? | 50% recovery time | ΔE00 at end | Swatch Base -> Peak -> End |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- |
| `dark_brown` | `diacetate_synthesis_only` | 0.699 | **4.85** | 65.0 | 20.4 | +22.1 | `False` | 115.0 | 0.34 | `#371d03` -> `#452c10` -> `#381e04` |
| `dark_brown` | `diacetate_plus_disposal` | 0.128 | **18.88** | 65.0 | 38.5 | +11.7 | `True` | 75.0 | 0.97 | `#371d03` -> `#6b5748` -> `#3a2005` |
| `dark_brown` | `diacetate_plus_disposal_persistent25` | 0.346 | **11.97** | 65.0 | 30.4 | +17.4 | `True` | 90.0 | 0.73 | `#371d03` -> `#5b432d` -> `#391f04` |
| `dark_brown` | `dipivalate_slow_unmask_plus_disposal` | 0.335 | **12.28** | 65.0 | 30.8 | +17.2 | `True` | 90.0 | 0.74 | `#371d03` -> `#5b442e` -> `#391f04` |
| `dark_brown` | `cationic_depot_C10_plus_disposal` | 0.177 | **17.09** | 75.0 | 36.5 | +13.2 | `True` | 115.0 | 1.34 | `#371d03` -> `#675241` -> `#3b2105` |
| `dark_brown` | `cationic_depot_C100_plus_disposal` | 0.193 | **16.54** | 285.0 | 35.9 | +13.7 | `True` | n/a | 9.78 | `#371d03` -> `#66503f` -> `#553c24` |
| `hazel_light_brown` | `diacetate_synthesis_only` | 0.699 | **3.76** | 65.0 | 30.6 | +18.2 | `False` | 105.0 | 0.23 | `#52391e` -> `#5c432c` -> `#53391f` |
| `hazel_light_brown` | `diacetate_plus_disposal` | 0.128 | **14.10** | 65.0 | 41.3 | +9.6 | `True` | 85.0 | 0.66 | `#52391e` -> `#715e52` -> `#543a20` |
| `hazel_light_brown` | `diacetate_plus_disposal_persistent25` | 0.346 | **9.49** | 65.0 | 36.9 | +13.5 | `True` | 95.0 | 0.49 | `#52391e` -> `#685341` -> `#533a20` |
| `hazel_light_brown` | `dipivalate_slow_unmask_plus_disposal` | 0.335 | **9.71** | 65.0 | 37.1 | +13.3 | `True` | 90.0 | 0.50 | `#52391e` -> `#695342` -> `#533a20` |
| `hazel_light_brown` | `cationic_depot_C10_plus_disposal` | 0.177 | **12.98** | 75.0 | 40.3 | +10.6 | `True` | 125.0 | 0.92 | `#52391e` -> `#6f5b4e` -> `#553b21` |
| `hazel_light_brown` | `cationic_depot_C100_plus_disposal` | 0.193 | **12.62** | 285.0 | 39.9 | +10.9 | `True` | n/a | 7.87 | `#52391e` -> `#6e5a4d` -> `#654e3b` |

## 2. Key coupled PK-to-optics insights (Dark-brown baseline)

- **Why synthesis inhibition alone is optically slow:** Even with fast-unmasking `diacetate` (`Peak E = 0.857`), inhibiting synthesis alone (`diacetate_synthesis_only`, slow native turnover `h0 = 100`) reduces pigment only to `0.699` over the 60-unit loading window, producing a modest optical shift of **ΔE00 = `4.85`** (`L*` `13.9 -> 20.4`).
- **Combining synthesis inhibition + hypothetical added disposal (`diacetate_plus_disposal`):** Adding a reversible clearance complement (`h_added = 20`, e.g., melanophagy/TRPML1 concept) drops stromal pigment to `0.128`, lifting the perceptual shift to **ΔE00 = `18.88`** (moving `b*` from `+19.6` toward blue-gray `+11.7`) and returning halfway to baseline in `75.0` units after stopping (`ΔE00 = 0.97` by withdrawal end).
- **Persistent stromal pigment ceiling (`persistent25`):** Locking 25% of stromal melanin as non-turning-over cuts peak ΔE00 from `18.88` down to **`11.97`**, illustrating how persistent stromal pools cap achievable lightening even over a dark IPE.
- **Slow-unmasking dipivalate optical penalty:** Slow ester hydrolysis (`k_hyd/k_aq = 0.1`) lowers peak ΔE00 from `18.88` to **`12.28`** under the exact same disposal rate.
- **Cationic melanin-depot optical drift & double-squeeze:** At moderate melanin capacity (`C = 10`), bound drug keeps driving lightening *after* dosing stops (peak ΔE00 = `17.09` occurs at `t = 75.0`, well past stop at `t = 60`!) and stretches 50% optical recovery to `115.0` units (`ΔE00 = 1.34` remaining at window end). At high melanin capacity (`C = 100`), finite-dosing sequestration blunts free drug and suppresses peak ΔE00 all the way down to **`16.54`** while dragging peak timing out to `t = 285.0`!

![Coupled PK to measured-melanin optics overview](coupled_pk_optics_overview.svg)

## Interpretation boundaries

- Real human iris reflectance spectra are still missing from the repo's calibration gate (`research/iris-spectra-access-gap.md`), so sRGB swatches and ΔE00 magnitudes are relative model sensitivities, not human clinical forecasts.
- Stromal eumelanin and pheomelanin are scaled proportionally by `M(t)`; selective pheomelanin/eumelanin ratio shifts (e.g., MC1R/ASIP switch) are a distinct optical axis.
