# Synthetic old-fraction censoring and identifiability sweep

**Status:** AI-run synthetic software sweep; not an experimental LOD study, not a gate result, not a selected wet-lab design, and not biological or clinical validation.
**Date:** 2026-12-15
**Data kind:** `synthetic` (generic non-calibrated synthetic arms `KT-939_synthetic` and `thiamidol_synthetic`; one synthetic MNT-1 reference cell-line system).

## Purpose and claim boundary

This additive wave quantifies, within the existing generic synthetic washout model, how idealized old-fraction LOD/LOQ censoring, old-fraction observation noise, other-readout noise scaling, and residual-label carryover affect old/new-pool and day-14 synthesis-recovery identifiability. It isolates the project's persistent-old-pigment versus suppressed-synthesis ambiguity using synthetic observables only.

Claim-boundary flags carried in results and receipt:

- `data_kind`: `synthetic`
- `experimental_detection_limit_claimed`: `false`
- `assay_lod_established`: `false`
- `gate_criterion_0_10_status`: `proposed_not_owner_approved`
- `gate_criterion_0_10_used_as_approved`: `false`
- `gate_passage`: `false`
- `design_adoption`: `false`
- `wet_lab_work`: `false`
- `ocular_or_clinical_claims`: `false`

The 0.10 LOD/LOQ coordinate is included only as a reference coordinate for the proposed, owner-unapproved old-pool-fraction LOD criterion. It is not treated as an approved threshold and produces no gate-passage claim.

## Grid, observation semantics, and fitter

The exact Cartesian grid has **192 cells** across 2 truth cases and **768 arm fits** (2 paired arms x 2 replicates per cell; 2 truth cases, 4 LOD/LOQ pairs, 4 old-fraction SDs, 3 other-readout multipliers, 2 carryover values).

- Timepoints (days): 0, 3, 7, 14, 21.
- Truth cases: `persistent_low_turnover_old_pool` (large slow-turnover old pool) and `small_fast_turnover_old_pool` (small fast-turnover old pool).
- Arms: generic paired `KT-939_synthetic` and `thiamidol_synthetic` labels, not compound-calibrated models.
- LOD/LOQ pairs: `lod_0_00_loq_0_00` (lod=0, loq=0), `lod_0_02_loq_0_05` (lod=0.02, loq=0.05), `lod_0_10_loq_0_20` (lod=0.1, loq=0.2, proposed reference coordinate), `lod_0_25_loq_0_40` (lod=0.25, loq=0.4).
- Old-fraction SD: 0, 0.005, 0.01, 0.02.
- Other-readout multiplier: 1, 2, 4 (scales total, compound, and cell-count noise independently by the same multiplier).
- Carryover: 0, 0.03.
- Observation semantics: carryover-heavy fraction `(old + carryover*new)/(old + new)`; `total <= 1e-12` gives null old observation with status `undefined_zero_total` (never zero); true signal below LOD gives null with status `below_lod` (never zero in the fit); `LOD <= signal < LOQ` gives a noisy numeric value with inflated SD and status `below_loq`; above LOQ gives a noisy numeric value with base SD; clipping is recorded.
- Detection rule is an **idealized synthetic rule**, not an empirical limit-of-blank or matrix-specific assay model.
- Fitter: bounded least squares with weighted total/compound residuals (using recorded observed cell_count), weighted numeric old-fraction residuals, below-LOD one-sided residuals `max(0, predicted_heavy_fraction - LOD)/SD` with conservative censoring SD `max(2*old_fraction_sd, 0.5*loq, sigma_floor)`, omitted zero-total old residuals, and explicit fit/covariance failures. All fits are attempted using one-sided constraints; no-numeric-old status is recorded, while evaluability depends on fit success, covariance conditioning, width/bias/non-coverage diagnostics, not merely absence of numeric old observations.
- SeedSequence hierarchy: SeedSequence streams: system effects = [master, 10, truth_index, system_index] (shared across replicates within a truth/system and differing by truth_index); pair effects = [master, 20, truth_index, system_index, replicate_index]; shared noise = [master, 30, truth_index, system_index, replicate_index]; arm noise = [master, 40 + arm_index, truth_index, system_index, replicate_index] with arm_index 0 for KT-939_synthetic and 1 for thiamidol_synthetic. Grid axes are absent from every hierarchy so axes reuse common standard-normal draws and only rescale, censor, or transform them; truth_index follows truth_case_order (persistent=0, small_fast=1), system_index=0, and replicate_index is 0..replicates-1.
- Grid axes reuse common standard-normal SeedSequence draws; axes only rescale, censor, or transform those draws. Cells are correlated descriptive cases, not probability samples; no metrics are pooled across truth cases.
- Total residuals use the recorded observed cell_count to match the per-cell-normalized total observation; cell-count errors-in-variables uncertainty is not propagated. Below-LOD one-sided residuals use the declared conservative synthetic censoring SD and are not an exact censored-normal likelihood.

## Status distributions by truth case

Descriptive fit-status counts within each truth case; cells are not independent probability samples and the two truth cases are never pooled.

### `persistent_low_turnover_old_pool`

- Cells: 96; arm fits: 384; old-fraction observations: 1920.
- Fit status counts: `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=7; `falsely_precise_narrow_but_biased`=12; `evaluable_descriptively`=365.
- Fit failures: 0; covariance failures: 0; no-numeric-old-observation fits: 0 (all-below-LOD fits: 0).
- Cell outcome counts: `{"cells_with_all_fits_evaluable_descriptively": 77, "cells_with_any_all_below_lod_fit": 0, "cells_with_any_false_precision_fit": 12, "cells_with_any_no_numeric_old_fit": 0, "cells_with_any_non_evaluable_fit": 0, "cells_with_any_wide_ci_fit": 7}`.
- Censoring and clipping counts (timepoint counts and fits-with-any-clipping are distinct fields): `{"above_loq": 1704, "below_lod": 120, "below_loq": 96, "clipped_cell_count_timepoints": 0, "clipped_compound_timepoints": 96, "clipped_old_fraction_timepoints": 0, "clipped_total_timepoints": 0, "fits_with_any_clipped_cell_count": 0, "fits_with_any_clipped_compound": 96, "fits_with_any_clipped_old_fraction": 0, "fits_with_any_clipped_total": 0, "numeric_old_observations": 1800, "status_conserved": true, "total_old_observations": 1920, "undefined_zero_total": 0}`.

### `small_fast_turnover_old_pool`

- Cells: 96; arm fits: 384; old-fraction observations: 1920.
- Fit status counts: `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=45; `practically_non_identifiable_wide_ci`=68; `falsely_precise_narrow_but_biased`=2; `evaluable_descriptively`=269.
- Fit failures: 0; covariance failures: 45; no-numeric-old-observation fits: 72 (all-below-LOD fits: 72).
- Cell outcome counts: `{"cells_with_all_fits_evaluable_descriptively": 62, "cells_with_any_all_below_lod_fit": 24, "cells_with_any_false_precision_fit": 2, "cells_with_any_no_numeric_old_fit": 24, "cells_with_any_non_evaluable_fit": 25, "cells_with_any_wide_ci_fit": 32}`.
- Censoring and clipping counts (timepoint counts and fits-with-any-clipping are distinct fields): `{"above_loq": 816, "below_lod": 840, "below_loq": 264, "clipped_cell_count_timepoints": 0, "clipped_compound_timepoints": 96, "clipped_old_fraction_timepoints": 78, "clipped_total_timepoints": 0, "fits_with_any_clipped_cell_count": 0, "fits_with_any_clipped_compound": 96, "fits_with_any_clipped_old_fraction": 63, "fits_with_any_clipped_total": 0, "numeric_old_observations": 1080, "status_conserved": true, "total_old_observations": 1920, "undefined_zero_total": 0}`.

## First grid crossings by truth case

Each row reports the first declared grid level (and first cell) where any fit satisfies the condition, plus the first level where every fit at that level satisfies it. `not_reached_within_grid` is explicit when no cell/level in the grid crosses the condition. No-numeric-old and all-below-LOD are explicit censoring flags; fits are still attempted and classified by fit/covariance/width/bias/non-coverage diagnostics. These are synthetic diagnostic crossings, not gate criteria.

| Truth case | Axis | Condition | First level any fit | First cell | First level all fits |
| --- | --- | --- | --- | --- | --- |
| `persistent_low_turnover_old_pool` | `lod_loq_id` | `no_numeric_old_observations` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `lod_loq_id` | `all_old_observations_below_lod` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `lod_loq_id` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `lod_loq_id` | `covariance_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `lod_loq_id` | `wide_ci` | `lod_0_00_loq_0_00` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.00` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `lod_loq_id` | `false_precision` | `lod_0_00_loq_0_00` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.005__mult_4__carry_0.00` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `old_fraction_sd` | `no_numeric_old_observations` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `old_fraction_sd` | `all_old_observations_below_lod` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `old_fraction_sd` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `old_fraction_sd` | `covariance_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `old_fraction_sd` | `wide_ci` | `0.02` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.00` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `old_fraction_sd` | `false_precision` | `0.005` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.005__mult_4__carry_0.00` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `other_readout_multiplier` | `no_numeric_old_observations` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `other_readout_multiplier` | `all_old_observations_below_lod` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `other_readout_multiplier` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `other_readout_multiplier` | `covariance_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `other_readout_multiplier` | `wide_ci` | `4` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.00` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `other_readout_multiplier` | `false_precision` | `4` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.005__mult_4__carry_0.00` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `carryover` | `no_numeric_old_observations` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `carryover` | `all_old_observations_below_lod` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `carryover` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `carryover` | `covariance_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `carryover` | `wide_ci` | `0` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.00` | `not_reached_within_grid` |
| `persistent_low_turnover_old_pool` | `carryover` | `false_precision` | `0` | `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.005__mult_4__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `lod_loq_id` | `no_numeric_old_observations` | `lod_0_25_loq_0_40` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `lod_loq_id` | `all_old_observations_below_lod` | `lod_0_25_loq_0_40` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `lod_loq_id` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `lod_loq_id` | `covariance_failed` | `lod_0_10_loq_0_20` | `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_4__carry_0.03` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `lod_loq_id` | `wide_ci` | `lod_0_00_loq_0_00` | `small_fast_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_2__carry_0.03` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `lod_loq_id` | `false_precision` | `lod_0_10_loq_0_20` | `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `old_fraction_sd` | `no_numeric_old_observations` | `0` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `old_fraction_sd` | `all_old_observations_below_lod` | `0` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `old_fraction_sd` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `old_fraction_sd` | `covariance_failed` | `0` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `old_fraction_sd` | `wide_ci` | `0` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `old_fraction_sd` | `false_precision` | `0.02` | `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `other_readout_multiplier` | `no_numeric_old_observations` | `1` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `other_readout_multiplier` | `all_old_observations_below_lod` | `1` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `other_readout_multiplier` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `other_readout_multiplier` | `covariance_failed` | `1` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `other_readout_multiplier` | `wide_ci` | `1` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `other_readout_multiplier` | `false_precision` | `1` | `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `carryover` | `no_numeric_old_observations` | `0` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `carryover` | `all_old_observations_below_lod` | `0` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `carryover` | `fit_failed` | `not_reached_within_grid` | `not_reached_within_grid` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `carryover` | `covariance_failed` | `0` | `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `carryover` | `wide_ci` | `0` | `small_fast_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.00` | `not_reached_within_grid` |
| `small_fast_turnover_old_pool` | `carryover` | `false_precision` | `0` | `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_1__carry_0.00` | `not_reached_within_grid` |

## False-precision, wide-CI, and reference-relative findings

Diagnostic cutoffs are declared synthetic, unapproved diagnostics in the assumptions; classifications come from normalized CI widths/biases for `m_old0`, `m_new0`, and day-14 synthesis recovery. `falsely_precise_narrow_but_biased` requires narrow widths, bias above the declared threshold, AND generated truth outside the reported CI (non-covering). A cell is listed when any of its fits has that status. Non-evaluable widths/ratios are null, never zero. Clipping fields distinguish clipped timepoint/observation counts from fits-with-any-clipping.

### `persistent_low_turnover_old_pool`

- Falsely precise narrow, biased and non-covering cells (12): `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.005__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.005__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.010__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.010__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_02_loq_0_05__sd_0.005__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_02_loq_0_05__sd_0.005__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_02_loq_0_05__sd_0.010__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_02_loq_0_05__sd_0.010__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_10_loq_0_20__sd_0.005__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_10_loq_0_20__sd_0.005__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_10_loq_0_20__sd_0.010__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_10_loq_0_20__sd_0.010__mult_4__carry_0.03`.
- Practically non-identifiable wide-CI cells (7): `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_02_loq_0_05__sd_0.020__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_02_loq_0_05__sd_0.020__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_4__carry_0.00`, `persistent_low_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_4__carry_0.03`, `persistent_low_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.03`.
- No-numeric-old-observation cells (0): `not_reached_within_grid`.
- All-below-LOD cells (0): `not_reached_within_grid`.
- Fit-failed cells (0): `not_reached_within_grid`.
- Covariance-failed cells (0): `not_reached_within_grid`.
- Reference cell: `persistent_low_turnover_old_pool__lod_0_00_loq_0_00__sd_0.000__mult_1__carry_0.00` (LOD=0, LOQ=0, old-fraction SD=0, multiplier=1, carryover=0). Per-cell reference-relative width ratios are reported only when both widths are evaluable and positive; otherwise null.
- Proposed, unapproved 0.10 reference coordinate (lod=0.10, loq=0.20): `{"criterion_status": "proposed_not_owner_approved", "fit_status_counts": {"evaluable_descriptively": 90, "falsely_precise_narrow_but_biased": 4, "not_evaluable_covariance": 0, "not_evaluable_fit_failed": 0, "practically_non_identifiable_wide_ci": 2}, "gate_passage": false, "lod": 0.1, "loq": 0.2, "n_cells": 24, "n_fits": 96, "note": "Reference coordinate summary only; not a gate result, not owner-approved, and not used as a pass criterion.", "used_as_approved_criterion": false}`.

### `small_fast_turnover_old_pool`

- Falsely precise narrow, biased and non-covering cells (2): `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_1__carry_0.03`.
- Practically non-identifiable wide-CI cells (32): `small_fast_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_00_loq_0_00__sd_0.020__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_02_loq_0_05__sd_0.020__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_02_loq_0_05__sd_0.020__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_02_loq_0_05__sd_0.020__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.03`.
- No-numeric-old-observation cells (24): `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.03`.
- All-below-LOD cells (24): `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.03`.
- Fit-failed cells (0): `not_reached_within_grid`.
- Covariance-failed cells (25): `small_fast_turnover_old_pool__lod_0_10_loq_0_20__sd_0.020__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.000__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.005__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.010__mult_4__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_1__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_2__carry_0.03`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.00`, `small_fast_turnover_old_pool__lod_0_25_loq_0_40__sd_0.020__mult_4__carry_0.03`.
- Reference cell: `small_fast_turnover_old_pool__lod_0_00_loq_0_00__sd_0.000__mult_1__carry_0.00` (LOD=0, LOQ=0, old-fraction SD=0, multiplier=1, carryover=0). Per-cell reference-relative width ratios are reported only when both widths are evaluable and positive; otherwise null.
- Proposed, unapproved 0.10 reference coordinate (lod=0.10, loq=0.20): `{"criterion_status": "proposed_not_owner_approved", "fit_status_counts": {"evaluable_descriptively": 91, "falsely_precise_narrow_but_biased": 2, "not_evaluable_covariance": 1, "not_evaluable_fit_failed": 0, "practically_non_identifiable_wide_ci": 2}, "gate_passage": false, "lod": 0.1, "loq": 0.2, "n_cells": 24, "n_fits": 96, "note": "Reference coordinate summary only; not a gate result, not owner-approved, and not used as a pass criterion.", "used_as_approved_criterion": false}`.

## Reference LOD slice at reference other axes

This small slice holds old-fraction SD=0, multiplier=1, carryover=0 and sweeps the declared LOD/LOQ coordinate. It is descriptive within one truth case only.

| Truth case | LOD/LOQ pair | LOD | LOQ | Fits | Evaluable old-pool widths | Status counts |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| `persistent_low_turnover_old_pool` | `lod_0_00_loq_0_00` | 0 | 0 | 4 | 4 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=0; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=4 |
| `persistent_low_turnover_old_pool` | `lod_0_02_loq_0_05` | 0.02 | 0.05 | 4 | 4 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=0; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=4 |
| `persistent_low_turnover_old_pool` | `lod_0_10_loq_0_20` | 0.1 | 0.2 | 4 | 4 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=0; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=4 |
| `persistent_low_turnover_old_pool` | `lod_0_25_loq_0_40` | 0.25 | 0.4 | 4 | 4 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=0; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=4 |
| `small_fast_turnover_old_pool` | `lod_0_00_loq_0_00` | 0 | 0 | 4 | 4 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=0; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=4 |
| `small_fast_turnover_old_pool` | `lod_0_02_loq_0_05` | 0.02 | 0.05 | 4 | 4 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=0; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=4 |
| `small_fast_turnover_old_pool` | `lod_0_10_loq_0_20` | 0.1 | 0.2 | 4 | 4 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=0; `practically_non_identifiable_wide_ci`=0; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=4 |
| `small_fast_turnover_old_pool` | `lod_0_25_loq_0_40` | 0.25 | 0.4 | 4 | 3 | `not_evaluable_fit_failed`=0; `not_evaluable_covariance`=1; `practically_non_identifiable_wide_ci`=3; `falsely_precise_narrow_but_biased`=0; `evaluable_descriptively`=0 |

## Literature boundary

Targeted literature search found no direct experimental old-pool or heavy/light melanin-fraction LOD measurement in human melanocytes.

Accurate boundary characterizations (no measured values are invented here):

- **Chen et al. 2021** (PMID `33549605`, DOI `10.1016/j.jid.2021.01.007`): new-pathway intermediate tracing, not an old-polymer LOD measurement.
- **Affenzeller et al. 2019** (PMID `31622353`, DOI `10.1371/journal.pone.0223552`): isolated melanin chemical-marker UV LOD/LOQ, not an old-fraction LOD in cells.
- **Hou et al. 2025** (PMID `41159291`, DOI `10.1111/jocd.70510`): MNT-1 total-pigment washout, without old/new pigment separation.

These references bound the literature search; none is a direct experimental old-pool/heavy-light melanin-fraction LOD in human melanocytes. This sweep therefore remains synthetic and idealized.

## Limitations

- All truths, system effects, pair effects, noise, detection limits, and carryover values are generic synthetic assumptions; neither arm is a compound-calibrated model.
- The idealized LOD/LOQ rule is not an empirical limit-of-blank or matrix-specific assay model; no experimental detection limit is claimed.
- MNT-1 is one synthetic reference cell-line system, not a donor and not donor-population evidence.
- Cells and replicates reuse common random numbers and are correlated; cells are not probability samples and no metrics are pooled across truth cases.
- Diagnostic wide/narrow/bias cutoffs and the 0.10 coordinate are synthetic and unapproved; the 0.10 criterion is proposed, not owner-approved, and gate_passage is false.
- CI widths use linearized/Jacobian covariance and a delta-method interval for day-14 synthesis recovery; coverage is descriptive only.
- Carryover is a known observation transform in this synthetic model, not an inferred assay parameter.
- No biological, ocular, clinical, wet-lab, facility-contact, spending, or design-adoption conclusion follows from this sweep.
- Fit residuals use the recorded observed cell_count as a known covariate to match per-cell total normalization; cell-count errors-in-variables uncertainty is not propagated.
- Below-LOD residuals use a declared conservative synthetic censoring SD and one-sided constraint rather than an exact censored-normal likelihood.

## Receipt and verification

`receipt.json` pins the frozen assumptions, CLI and new/legacy source SHA-256 values, software versions, deterministic SeedSequence hierarchy, grid size, claim-boundary flags, and output hashes. Hashes establish file identity only; they do not establish scientific validity.

Reproduce into a fresh directory and verify independently:

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/simulate_washout_identifiability.py \
  --assumptions analysis/washout_identifiability_assumptions.json \
  --out analysis/new-washout-identifiability-run
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/verify_washout_identifiability.py \
  --run analysis/washout-identifiability-sweep-run-2026-12-15 \
  --assumptions analysis/washout_identifiability_assumptions.json
```
