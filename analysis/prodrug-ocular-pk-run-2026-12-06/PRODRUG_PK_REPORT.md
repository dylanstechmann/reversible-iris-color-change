# Hypothetical Ocular Prodrug-Unmasking & Melanin-Depot Washout Model (2026-12-06)

*Generated 2026-12-06. Personal hobby and learning project; AI-run normalized ODE calculation extending `analysis/simulate_exposure.py` without modifying any pinned `2026-10-17` script or receipt. No compound-specific ocular permeability, esterase rate, dose, or eye-color timeline is fitted or claimed.*

## Model scope and mass conservation

- **9-state stiff Radau ODE:** `TEAR -> PROD (if prodrug) -> FC (cytosol) <-> FL (melanosome) <-> BM/BP (mobile/persistent melanin-bound)` with explicit `EXIT` and `ENTER` mass accounting.
- **Numerical accounting:** Across all 6 archetypes and 63 phase-sweep runs, maximum relative mass-balance residual was `3.64e-15` (strict bound `< 1e-7`), with zero non-negativity or binding-capacity violations.
- **Net prodrug bioavailability identity:** For an ester prodrug that raises corneal fractional uptake from $f_{\text{perm,parent}}$ to $f_{\text{perm,prodrug}}$, steady active delivery scales by $(f_{\text{perm,prodrug}} / f_{\text{perm,parent}}) \times [k_{\text{hyd}} / (k_{\text{hyd}} + k_{\text{aq}})]$.

## 1. Mechanistic archetype comparison (matched instilled dose rate = 100, loading = 40 units)

| Archetype | Prodrug? | Corneal uptake | k_hyd / k_aq | Unmask eff. | Net cyt. bioavail. | Melanin C | Peak E | E at stop | Time E<0.5 | Time E<0.1 | Reversible window? |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `parent_low_perm` | `False` | 0.01 | n/a | 1.000 | 0.0100 | 0 | 0.591 | 0.591 | 1.71 | 6.58 | `False` |
| `diacetate_fast_unmask` | `True` | 0.05 | 5 | 0.833 | 0.0417 | 0 | 0.857 | 0.857 | 5.12 | 9.57 | `True` |
| `diacetate_moderate_unmask` | `True` | 0.05 | 1 | 0.500 | 0.0250 | 0 | 0.783 | 0.783 | 4.30 | 8.82 | `True` |
| `dipivalate_slow_unmask` | `True` | 0.08 | 0.1 | 0.091 | 0.0073 | 0 | 0.512 | 0.512 | 0.97 | 6.71 | `False` |
| `cationic_depot_mod_bind` | `False` | 0.03 | n/a | 1.000 | 0.0300 | 10 | 0.787 | 0.786 | 31.07 | 178.93 | `False` |
| `cationic_depot_high_bind` | `False` | 0.03 | n/a | 1.000 | 0.0300 | 100 | 0.110 | 0.110 | 0.00 | 224.21 | `False` |

## 2. Key mechanistic takeaways

- **Diacetate fast-unmasking advantage:** Raising corneal uptake 5x (`0.01 -> 0.05`) with rapid ocular esterase hydrolysis (`k_hyd/k_aq = 5`, unmasking efficiency `83.3%`) increases peak target engagement from `0.591` (`parent_low_perm`) to `0.857` (`diacetate_fast_unmask`) while keeping washout rapid (`E < 0.5` in `5.12` units, `E < 0.1` in `9.57` units).
- **Dipivalate slow-unmasking trap:** Even with 8x higher corneal uptake (`0.08`), slow hydrolysis (`k_hyd/k_aq = 0.1`, unmasking efficiency `9.1%`) loses `90.9%` of intact prodrug to aqueous clearance, dropping net cytosolic bioavailability (`0.0073`) and peak engagement (`0.512`) **below the unmasked parent** (`0.591`).
- **Cationic melanin-depot double-squeeze trade-off:** At `C = 10` (`cationic_depot_mod_bind`), peak free target engagement reaches `0.787`, but washout to `E < 0.1` lengthens to `178.93` units (18.7x slower than non-binding diacetate at `9.57` units). At `C = 100` (`cationic_depot_high_bind`), `72.4%` of tissue drug is sequestered on melanin during the finite loading window, simultaneously **blunting** peak free target engagement down to `0.110` while still stretching washout to `E < 0.1` to `224.2066` units (time to `E < 0.5`: `0.0` units, already below `0.5` at withdrawal).
- **2D reversible efficacy window (`E_max >= 0.7`, `t(E<0.5) <= 15.0`, `t(E<0.1) <= 35.0`):** Satisfied in **6/63** grid cells — exclusively at high esterase unmasking (`k_hyd/k_aq >= 1–2`) combined with **low** melanin-binding capacity (`C <= 2–5`). High melanin binding and slow prodrug unmasking act as orthogonal failure modes.

![Prodrug ocular-PK unmasking vs melanin-depot reversibility overview](prodrug_ocular_pk_overview.svg)

## Interpretation boundaries

- All rate ratios are assumed normalized parameters; real corneal permeation, human iris carboxylesterase expression (`CES1`/`CES2`/`BCHE`/`AADAC`/`ESD` audited separately in `iris-anterior-selectivity-2026-12-06`), and compound-specific melanin binding must be measured experimentally.
- The model uses continuous averaged drop input and single-site binding without corneal-epithelium depot saturation, anterior-vs-posterior anatomical layering, or phototoxicity dynamics.
