#!/usr/bin/env python3
"""Run the deterministic synthetic old-fraction identifiability sweep.

Usage:
    .venv/bin/python3 analysis/simulate_washout_identifiability.py \
        --assumptions analysis/washout_identifiability_assumptions.json \
        --out analysis/washout-identifiability-sweep-run-2026-12-15

The output directory must not already exist.  This is an idealized synthetic
analysis: no experimental LOD, biological validation, wet-lab work, gate pass,
owner-approved 0.10 criterion, or design adoption is claimed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

from washout_identifiability import (
    ARM_NAMES,
    FIT_STATUSES,
    METRIC_NAMES,
    TRUTH_IDS,
    execute_sweep,
    json_safe,
    load_strict_json,
    validate_identifiability_assumptions,
)
from washout_model import build_receipt, write_json

REPO_ROOT = Path(__file__).resolve().parent.parent
ANALYSIS_DIR = Path(__file__).resolve().parent
SOURCE_NAMES = (
    "simulate_washout_identifiability.py",
    "washout_identifiability.py",
    "verify_washout_identifiability.py",
    "washout_model.py",
)
CLAIM_BOUNDARY_KEYS = (
    "data_kind",
    "experimental_detection_limit_claimed",
    "assay_lod_established",
    "gate_criterion_0_10_status",
    "gate_criterion_0_10_used_as_approved",
    "gate_passage",
    "design_adoption",
    "wet_lab_work",
    "ocular_or_clinical_claims",
    "biological_or_clinical_validation",
)


def _format_axis_value(axis: str, value) -> str:
    if value == "not_reached_within_grid":
        return value
    if axis == "lod_loq_id":
        return str(value)
    if isinstance(value, float):
        return f"{value:g}"
    return str(value)


def _status_distribution(status_counts: dict) -> str:
    parts = [f"`{status}`={status_counts.get(status, 0)}" for status in FIT_STATUSES]
    return "; ".join(parts)


def build_report(results: dict) -> str:
    """Render a useful deterministic report with claim and literature boundaries."""
    grid = results["grid"]
    boundary = results["claim_boundary"]
    lines = [
        "# Synthetic old-fraction censoring and identifiability sweep",
        "",
        "**Status:** AI-run synthetic software sweep; not an experimental LOD study, not a gate result, not a selected wet-lab design, and not biological or clinical validation.",
        f"**Date:** {results['date']}",
        f"**Data kind:** `{boundary['data_kind']}` (generic non-calibrated synthetic arms `KT-939_synthetic` and `thiamidol_synthetic`; one synthetic MNT-1 reference cell-line system).",
        "",
        "## Purpose and claim boundary",
        "",
        "This additive wave quantifies, within the existing generic synthetic washout model, how idealized old-fraction LOD/LOQ censoring, old-fraction observation noise, other-readout noise scaling, and residual-label carryover affect old/new-pool and day-14 synthesis-recovery identifiability. It isolates the project's persistent-old-pigment versus suppressed-synthesis ambiguity using synthetic observables only.",
        "",
        "Claim-boundary flags carried in results and receipt:",
        "",
        f"- `data_kind`: `{boundary['data_kind']}`",
        f"- `experimental_detection_limit_claimed`: `{str(boundary['experimental_detection_limit_claimed']).lower()}`",
        f"- `assay_lod_established`: `{str(boundary['assay_lod_established']).lower()}`",
        f"- `gate_criterion_0_10_status`: `{boundary['gate_criterion_0_10_status']}`",
        f"- `gate_criterion_0_10_used_as_approved`: `{str(boundary['gate_criterion_0_10_used_as_approved']).lower()}`",
        f"- `gate_passage`: `{str(boundary['gate_passage']).lower()}`",
        f"- `design_adoption`: `{str(boundary['design_adoption']).lower()}`",
        f"- `wet_lab_work`: `{str(boundary['wet_lab_work']).lower()}`",
        f"- `ocular_or_clinical_claims`: `{str(boundary['ocular_or_clinical_claims']).lower()}`",
        "",
        "The 0.10 LOD/LOQ coordinate is included only as a reference coordinate for the proposed, owner-unapproved old-pool-fraction LOD criterion. It is not treated as an approved threshold and produces no gate-passage claim.",
        "",
        "## Grid, observation semantics, and fitter",
        "",
        f"The exact Cartesian grid has **{grid['n_cells']} cells** across {grid['n_truth_cases']} truth cases and **{grid['n_arm_fits']} arm fits** ({grid['n_arms']} paired arms x {grid['n_replicates']} replicates per cell; {grid['n_truth_cases']} truth cases, {grid['n_lod_loq_pairs']} LOD/LOQ pairs, {grid['n_old_fraction_sd']} old-fraction SDs, {grid['n_other_readout_multipliers']} other-readout multipliers, {grid['n_carryover']} carryover values).",
        "",
        f"- Timepoints (days): {', '.join(str(t) for t in results['timepoints_days'])}.",
        "- Truth cases: `persistent_low_turnover_old_pool` (large slow-turnover old pool) and `small_fast_turnover_old_pool` (small fast-turnover old pool).",
        "- Arms: generic paired `KT-939_synthetic` and `thiamidol_synthetic` labels, not compound-calibrated models.",
        "- LOD/LOQ pairs: " + ", ".join(
            f"`{pair['id']}` (lod={pair['lod']:g}, loq={pair['loq']:g}"
            + (", proposed reference coordinate" if pair["proposed_gate_0_10_reference_coordinate"] else "")
            + ")"
            for pair in results["grid_axes"]["lod_loq_pairs"]
        ) + ".",
        "- Old-fraction SD: " + ", ".join(f"{value:g}" for value in results["grid_axes"]["old_fraction_sd"]) + ".",
        "- Other-readout multiplier: " + ", ".join(f"{value:g}" for value in results["grid_axes"]["other_readout_multiplier"]) + " (scales total, compound, and cell-count noise independently by the same multiplier).",
        "- Carryover: " + ", ".join(f"{value:g}" for value in results["grid_axes"]["carryover"]) + ".",
        "- Observation semantics: carryover-heavy fraction `(old + carryover*new)/(old + new)`; `total <= 1e-12` gives null old observation with status `undefined_zero_total` (never zero); true signal below LOD gives null with status `below_lod` (never zero in the fit); `LOD <= signal < LOQ` gives a noisy numeric value with inflated SD and status `below_loq`; above LOQ gives a noisy numeric value with base SD; clipping is recorded.",
        "- Detection rule is an **idealized synthetic rule**, not an empirical limit-of-blank or matrix-specific assay model.",
        "- Fitter: bounded least squares with weighted total/compound residuals (using recorded observed cell_count), weighted numeric old-fraction residuals, below-LOD one-sided residuals `max(0, predicted_heavy_fraction - LOD)/SD` with conservative censoring SD `max(2*old_fraction_sd, 0.5*loq, sigma_floor)`, omitted zero-total old residuals, and explicit fit/covariance failures. All fits are attempted using one-sided constraints; no-numeric-old status is recorded, while evaluability depends on fit success, covariance conditioning, width/bias/non-coverage diagnostics, not merely absence of numeric old observations.",
        f"- SeedSequence hierarchy: {results['seeds']['hierarchy']}",
        "- Grid axes reuse common standard-normal SeedSequence draws; axes only rescale, censor, or transform those draws. Cells are correlated descriptive cases, not probability samples; no metrics are pooled across truth cases.",
        "- Total residuals use the recorded observed cell_count to match the per-cell-normalized total observation; cell-count errors-in-variables uncertainty is not propagated. Below-LOD one-sided residuals use the declared conservative synthetic censoring SD and are not an exact censored-normal likelihood.",
        "",
        "## Status distributions by truth case",
        "",
        "Descriptive fit-status counts within each truth case; cells are not independent probability samples and the two truth cases are never pooled.",
        "",
    ]
    for truth_id in TRUTH_IDS:
        summary = results["truth_case_summaries"][truth_id]
        lines.extend([
            f"### `{truth_id}`",
            "",
            f"- Cells: {summary['n_cells']}; arm fits: {summary['n_arm_fits']}; old-fraction observations: {summary['n_old_observations']}.",
            f"- Fit status counts: {_status_distribution(summary['arm_fit_status_counts'])}.",
            f"- Fit failures: {summary['fit_failures']}; covariance failures: {summary['covariance_failures']}; no-numeric-old-observation fits: {summary['no_numeric_old_fits']} (all-below-LOD fits: {summary['all_below_lod_fits']}).",
            f"- Cell outcome counts: `{json.dumps(summary['cell_outcome_counts'], sort_keys=True)}`.",
            f"- Censoring and clipping counts (timepoint counts and fits-with-any-clipping are distinct fields): `{json.dumps(summary['censoring_counts'], sort_keys=True)}`.",
            "",
        ])

    lines.extend([
        "## First grid crossings by truth case",
        "",
        "Each row reports the first declared grid level (and first cell) where any fit satisfies the condition, plus the first level where every fit at that level satisfies it. `not_reached_within_grid` is explicit when no cell/level in the grid crosses the condition. No-numeric-old and all-below-LOD are explicit censoring flags; fits are still attempted and classified by fit/covariance/width/bias/non-coverage diagnostics. These are synthetic diagnostic crossings, not gate criteria.",
        "",
        "| Truth case | Axis | Condition | First level any fit | First cell | First level all fits |",
        "| --- | --- | --- | --- | --- | --- |",
    ])
    for truth_id in TRUTH_IDS:
        crossings = results["truth_case_summaries"][truth_id]["first_grid_crossings"]
        for axis_key, conditions in crossings.items():
            for condition_name, row in conditions.items():
                lines.append(
                    f"| `{truth_id}` | `{axis_key}` | `{condition_name}` | "
                    f"`{_format_axis_value(axis_key, row['first_level_with_any_fit'])}` | "
                    f"`{row['first_level_with_any_fit_cell_id'] if row['first_level_with_any_fit_cell_id'] else 'not_reached_within_grid'}` | "
                    f"`{_format_axis_value(axis_key, row['first_level_with_all_fits'])}` |"
                )

    lines.extend([
        "",
        "## False-precision, wide-CI, and reference-relative findings",
        "",
        "Diagnostic cutoffs are declared synthetic, unapproved diagnostics in the assumptions; classifications come from normalized CI widths/biases for `m_old0`, `m_new0`, and day-14 synthesis recovery. `falsely_precise_narrow_but_biased` requires narrow widths, bias above the declared threshold, AND generated truth outside the reported CI (non-covering). A cell is listed when any of its fits has that status. Non-evaluable widths/ratios are null, never zero. Clipping fields distinguish clipped timepoint/observation counts from fits-with-any-clipping.",
        "",
    ])
    for truth_id in TRUTH_IDS:
        summary = results["truth_case_summaries"][truth_id]
        lines.extend([
            f"### `{truth_id}`",
            "",
            f"- Falsely precise narrow, biased and non-covering cells ({len(summary['false_precision_cell_ids'])}): "
            + (", ".join(f"`{item}`" for item in summary["false_precision_cell_ids"]) if summary["false_precision_cell_ids"] else "`not_reached_within_grid`") + ".",
            f"- Practically non-identifiable wide-CI cells ({len(summary['wide_ci_cell_ids'])}): "
            + (", ".join(f"`{item}`" for item in summary["wide_ci_cell_ids"]) if summary["wide_ci_cell_ids"] else "`not_reached_within_grid`") + ".",
            f"- No-numeric-old-observation cells ({len(summary['no_numeric_old_cell_ids'])}): "
            + (", ".join(f"`{item}`" for item in summary["no_numeric_old_cell_ids"]) if summary["no_numeric_old_cell_ids"] else "`not_reached_within_grid`") + ".",
            f"- All-below-LOD cells ({len(summary['all_below_lod_cell_ids'])}): "
            + (", ".join(f"`{item}`" for item in summary["all_below_lod_cell_ids"]) if summary["all_below_lod_cell_ids"] else "`not_reached_within_grid`") + ".",
            f"- Fit-failed cells ({len(summary['fit_failed_cell_ids'])}): "
            + (", ".join(f"`{item}`" for item in summary["fit_failed_cell_ids"]) if summary["fit_failed_cell_ids"] else "`not_reached_within_grid`") + ".",
            f"- Covariance-failed cells ({len(summary['covariance_failed_cell_ids'])}): "
            + (", ".join(f"`{item}`" for item in summary["covariance_failed_cell_ids"]) if summary["covariance_failed_cell_ids"] else "`not_reached_within_grid`") + ".",
            f"- Reference cell: `{summary['reference_cell_id']}` (LOD=0, LOQ=0, old-fraction SD=0, multiplier=1, carryover=0). Per-cell reference-relative width ratios are reported only when both widths are evaluable and positive; otherwise null.",
            f"- Proposed, unapproved 0.10 reference coordinate (lod=0.10, loq=0.20): `{json.dumps(summary['proposed_gate_reference_coordinate_status'], sort_keys=True)}`.",
            "",
        ])

    lines.extend([
        "## Reference LOD slice at reference other axes",
        "",
        "This small slice holds old-fraction SD=0, multiplier=1, carryover=0 and sweeps the declared LOD/LOQ coordinate. It is descriptive within one truth case only.",
        "",
        "| Truth case | LOD/LOQ pair | LOD | LOQ | Fits | Evaluable old-pool widths | Status counts |",
        "| --- | --- | ---: | ---: | ---: | ---: | --- |",
    ])
    for truth_id in TRUTH_IDS:
        for row in results["truth_case_summaries"][truth_id]["lod_slice_at_reference_other_axes"]:
            lines.append(
                f"| `{truth_id}` | `{row['lod_loq_id']}` | {row['lod']:g} | {row['loq']:g} | "
                f"{row['n_fits']} | {row['n_evaluable_intervals_m_old0']} | "
                f"{_status_distribution(row['fit_status_counts'])} |"
            )

    lines.extend([
        "",
        "## Literature boundary",
        "",
        results["literature_boundary"]["targeted_search_statement"],
        "",
        "Accurate boundary characterizations (no measured values are invented here):",
        "",
    ])
    for reference in results["literature_boundary"]["references"]:
        lines.append(
            f"- **{reference['citation']}** (PMID `{reference['pmid']}`, DOI `{reference['doi']}`): {reference['characterization']}."
        )
    lines.extend([
        "",
        "These references bound the literature search; none is a direct experimental old-pool/heavy-light melanin-fraction LOD in human melanocytes. This sweep therefore remains synthetic and idealized.",
        "",
        "## Limitations",
        "",
    ])
    lines.extend(f"- {item}" for item in results["limitations"])
    lines.extend([
        "",
        "## Receipt and verification",
        "",
        "`receipt.json` pins the frozen assumptions, CLI and new/legacy source SHA-256 values, software versions, deterministic SeedSequence hierarchy, grid size, claim-boundary flags, and output hashes. Hashes establish file identity only; they do not establish scientific validity.",
        "",
        "Reproduce into a fresh directory and verify independently:",
        "",
        "```bash",
        "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/simulate_washout_identifiability.py \\",
        "  --assumptions analysis/washout_identifiability_assumptions.json \\",
        "  --out analysis/new-washout-identifiability-run",
        "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/verify_washout_identifiability.py \\",
        "  --run analysis/washout-identifiability-sweep-run-2026-12-15 \\",
        "  --assumptions analysis/washout_identifiability_assumptions.json",
        "```",
        "",
    ])
    return "\n".join(lines)


def _display_repo_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return str(resolved)


def run(assumptions_path: Path, out: Path) -> None:
    """Execute and publish a fresh receipted output directory without overwrite."""
    if out.exists():
        raise FileExistsError(f"output path already exists; refusing overwrite: {out}")
    config = load_strict_json(assumptions_path)
    validate_identifiability_assumptions(config)
    raw_results = execute_sweep(config)
    results, nonfinite_statuses = json_safe(raw_results)
    results["nonfinite_status"] = {
        "status": "nulls_present" if nonfinite_statuses else "all_values_finite_or_explicitly_not_evaluable",
        "values": nonfinite_statuses,
    }
    report = build_report(results)
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "results.json", results)
    (out / "SWEEP_REPORT.md").write_text(report, encoding="utf-8")
    analysis_scripts = {
        name: hashlib.sha256((ANALYSIS_DIR / name).read_bytes()).hexdigest()
        for name in SOURCE_NAMES
    }
    boundary = results["claim_boundary"]
    extra = {
        "schema_version": "washout-identifiability-sweep-receipt/1",
        "schema": "reversible-iris-color-change/washout-identifiability-sweep-receipt/1",
        "script": "analysis/simulate_washout_identifiability.py",
        "assumptions_file": _display_repo_path(assumptions_path),
        "analysis_scripts": analysis_scripts,
        "date": config["date"],
        "grid": results["grid"],
        "seeds": config["seeds"],
        "truth_case_order": list(TRUTH_IDS),
        "reference_cell_ids": results["reference_cell_ids"],
        "proposed_reference_coordinate": config["proposed_reference_coordinate"],
        "observation_semantics": config["observation_semantics"],
        "fit_settings": config["fit_settings"],
        "diagnostic_cutoffs": config["diagnostic_cutoffs"],
        "literature_boundary": config["literature_boundary"],
        "limitations": config["limitations"],
        "nonfinite_status": results["nonfinite_status"],
        "claim_boundary": boundary,
        **{key: boundary[key] for key in CLAIM_BOUNDARY_KEYS},
    }
    receipt = build_receipt(out, assumptions_path, Path(__file__), extra=extra)
    write_json(out / "receipt.json", receipt)
    print(json.dumps({
        "output": str(out),
        "cells": results["grid"]["n_cells"],
        "arm_fits": results["grid"]["n_arm_fits"],
        "nonfinite_nulls": len(nonfinite_statuses),
        "claim_boundary": {
            "data_kind": boundary["data_kind"],
            "experimental_detection_limit_claimed": boundary["experimental_detection_limit_claimed"],
            "assay_lod_established": boundary["assay_lod_established"],
            "gate_criterion_0_10_status": boundary["gate_criterion_0_10_status"],
            "gate_passage": boundary["gate_passage"],
            "design_adoption": boundary["design_adoption"],
            "wet_lab_work": boundary["wet_lab_work"],
        },
    }, sort_keys=True))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assumptions", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True,
                        help="New output directory; existing paths are never overwritten")
    args = parser.parse_args(argv)
    try:
        run(args.assumptions, args.out)
    except (FileExistsError, ValueError, KeyError, OSError, json.JSONDecodeError) as error:
        parser.exit(2, f"error: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
