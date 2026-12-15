#!/usr/bin/env python3
"""Independent read-only verifier for a synthetic washout-identifiability sweep.

Uses the Python standard library plus NumPy for independent SeedSequence
effect/truth reconstruction.  It checks strict JSON (rejecting
duplicate keys and non-finite constants), exact receipt/source/output sets,
SHA-256 and byte counts, the exact Cartesian grid and reference cells,
censoring/clipping count conservation, below-LOD null encoding, non-evaluable
width ratios, observation/summary/CI/metric consistency, absence of cross-truth
pooled metrics, receipt/results/assumptions metadata agreement, and all
claim-boundary flags.  It optionally checks an independently recorded receipt
SHA-256.

File hashes establish byte identity only; they do not establish scientific
validity.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import platform
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
ANALYSIS_DIR = Path(__file__).resolve().parent
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")

EXPECTED_RECEIPT_SCHEMA = "washout-identifiability-sweep-receipt/1"
EXPECTED_RESULTS_SCHEMA = "washout-identifiability-sweep/1"
EXPECTED_OUTPUTS = {"results.json", "SWEEP_REPORT.md"}
EXPECTED_SOURCES = {
    "simulate_washout_identifiability.py",
    "washout_identifiability.py",
    "verify_washout_identifiability.py",
    "washout_model.py",
}
EXPECTED_DATE = "2026-12-15"
EXPECTED_TRUTH_IDS = (
    "persistent_low_turnover_old_pool",
    "small_fast_turnover_old_pool",
)
EXPECTED_ARMS = ("KT-939_synthetic", "thiamidol_synthetic")
EXPECTED_REPLICATES = 2
EXPECTED_TIMES = [0.0, 3.0, 7.0, 14.0, 21.0]
EXPECTED_LOD_PAIRS = (
    ("lod_0_00_loq_0_00", 0.0, 0.0, False),
    ("lod_0_02_loq_0_05", 0.02, 0.05, False),
    ("lod_0_10_loq_0_20", 0.10, 0.20, True),
    ("lod_0_25_loq_0_40", 0.25, 0.40, False),
)
EXPECTED_OLD_FRACTION_SD = (0.0, 0.005, 0.01, 0.02)
EXPECTED_MULTIPLIERS = (1.0, 2.0, 4.0)
EXPECTED_CARRYOVER = (0.0, 0.03)
EXPECTED_GRID = {
    "n_truth_cases": 2,
    "n_lod_loq_pairs": 4,
    "n_old_fraction_sd": 4,
    "n_other_readout_multipliers": 3,
    "n_carryover": 2,
    "n_cells": 192,
    "n_arms": 2,
    "n_replicates": 2,
    "fits_per_cell": 4,
    "n_arm_fits": 768,
    "exact_cartesian": True,
}
EXPECTED_BOUNDARY = {
    "data_kind": "synthetic",
    "experimental_detection_limit_claimed": False,
    "assay_lod_established": False,
    "gate_criterion_0_10_status": "proposed_not_owner_approved",
    "gate_criterion_0_10_used_as_approved": False,
    "gate_passage": False,
    "design_adoption": False,
    "wet_lab_work": False,
    "ocular_or_clinical_claims": False,
    "biological_or_clinical_validation": False,
}
BOUNDARY_KEYS = set(EXPECTED_BOUNDARY)
FIT_STATUSES = {
    "not_evaluable_fit_failed",
    "not_evaluable_covariance",
    "practically_non_identifiable_wide_ci",
    "falsely_precise_narrow_but_biased",
    "evaluable_descriptively",
}
NON_EVALUABLE_STATUSES = {
    "not_evaluable_fit_failed",
    "not_evaluable_covariance",
}
OBSERVATION_STATUSES = {"below_lod", "below_loq", "above_loq", "undefined_zero_total"}
NUMERIC_OBSERVATION_STATUSES = {"below_loq", "above_loq"}
METRIC_NAMES = ("m_old0", "m_new0", "synthesis_recovery_day_14")
PARAM_NAMES = ("c0", "k_c", "m_old0", "m_new0", "k_old", "k_new", "s_max", "ic50")
EXPECTED_RESULTS_KEYS = {
    "schema_version", "date", "calibration_status", "claim_boundary", "description",
    "arms", "system", "replicates", "timepoints_days", "truth_case_order",
    "truth_cases", "grid_axes", "reference_cell", "proposed_reference_coordinate",
    "reference_cell_ids", "seeds", "noise_levels", "observation_semantics",
    "fit_settings", "diagnostic_cutoffs", "literature_boundary", "limitations",
    "grid", "cross_truth_pooling_performed", "inference_scope", "cells",
    "truth_case_summaries", "nonfinite_status",
} | BOUNDARY_KEYS
EXPECTED_RECEIPT_KEYS = {
    "schema_version", "schema", "script", "script_sha256", "assumptions_file",
    "assumptions_sha256", "analysis_scripts", "date", "grid", "seeds",
    "truth_case_order", "reference_cell_ids", "proposed_reference_coordinate",
    "observation_semantics", "fit_settings", "diagnostic_cutoffs",
    "literature_boundary", "limitations", "nonfinite_status", "claim_boundary",
    "python", "numpy", "scipy", "outputs",
} | BOUNDARY_KEYS
EXPECTED_CELL_KEYS = {
    "cell_id", "truth_case", "lod_loq_id", "lod", "loq",
    "proposed_gate_0_10_reference_coordinate", "old_fraction_sd",
    "other_readout_multiplier", "carryover", "fits", "summary",
}
EXPECTED_FIT_KEYS = {
    "cell_id", "truth_case", "arm", "system", "replicate", "lod_loq_id", "lod",
    "loq", "old_fraction_sd", "other_readout_multiplier", "carryover", "effects",
    "observations", "observation_summary", "no_numeric_old_observations",
    "all_old_observations_below_lod", "clipping_summary", "true_parameters",
    "true_metrics", "fit_attempted", "fit_summary", "covariance_status",
    "covariance_failure_reason", "parameters", "parameter_ci95", "metrics",
    "failure", "status",
}
EXPECTED_OBSERVATION_KEYS = {
    "time", "total", "compound", "cell_count", "cell_count_preclip",
    "total_preclip", "compound_preclip", "old_fraction", "old_fraction_preclip",
    "old_fraction_status", "old_fraction_sigma", "old_fraction_true_signal",
    "old_fraction_clipped", "clipping", "lod", "loq", "old_fraction_sd",
    "below_loq_inflated_sd", "other_readout_multiplier", "carryover",
}
EXPECTED_OBS_CLIPPING_KEYS = {
    "total_flags", "compound_flags", "cell_count_flags", "old_fraction_flags",
    "total_timepoints", "compound_timepoints", "cell_count_timepoints",
    "old_fraction_timepoints", "any_total", "any_compound", "any_cell_count",
    "any_old_fraction",
}
EXPECTED_CLIPPING_SUMMARY_KEYS = {
    "total_timepoints", "compound_timepoints", "cell_count_timepoints",
    "old_fraction_timepoints", "any_total", "any_compound", "any_cell_count",
    "any_old_fraction",
}
EXPECTED_OBSERVATION_SUMMARY_KEYS = {
    "total_old_observations", "below_lod", "below_loq", "above_loq",
    "undefined_zero_total", "numeric_old_observations",
    "clipped_old_fraction_timepoints", "clipped_total_timepoints",
    "clipped_compound_timepoints", "clipped_cell_count_timepoints",
    "status_conserved",
}
EXPECTED_CENSOR_COUNT_KEYS = {
    "total_old_observations", "below_lod", "below_loq", "above_loq",
    "undefined_zero_total", "numeric_old_observations",
    "clipped_old_fraction_timepoints", "clipped_total_timepoints",
    "clipped_compound_timepoints", "clipped_cell_count_timepoints",
    "fits_with_any_clipped_old_fraction", "fits_with_any_clipped_total",
    "fits_with_any_clipped_compound", "fits_with_any_clipped_cell_count",
    "status_conserved",
}
EXPECTED_METRIC_KEYS = {
    "metric", "estimate", "truth", "ci95_lower", "ci95_upper", "ci95_width",
    "bias", "absolute_bias", "covered_truth", "normalized_ci95_width",
    "normalized_absolute_bias", "status",
}
EXPECTED_CELL_SUMMARY_KEYS = {
    "fit_status_counts", "n_fits", "n_fit_failed", "n_covariance_failed",
    "n_no_numeric_old_fits", "n_all_below_lod_fits", "censoring_counts",
    "per_arm", "reference_relative_width_ratios",
}
EXPECTED_ARM_SUMMARY_KEYS = {
    "n_fits", "status_counts", "n_no_numeric_old_fits", "n_all_below_lod_fits",
    "censoring_counts", "metrics",
}
EXPECTED_METRIC_SUMMARY_KEYS = {
    "metric", "n_fits", "n_evaluable_intervals", "median_ci95_width",
    "median_bias", "median_absolute_bias", "coverage",
    "reference_relative_width_ratio", "status",
}
EXPECTED_COVERAGE_KEYS = {
    "count", "total", "not_evaluable", "fraction", "status", "interpretation",
}
EXPECTED_GRID_AXES = {
    "lod_loq_pairs": [
        {"id": pair_id, "lod": lod, "loq": loq,
         "proposed_gate_0_10_reference_coordinate": flag}
        for pair_id, lod, loq, flag in EXPECTED_LOD_PAIRS
    ],
    "old_fraction_sd": list(EXPECTED_OLD_FRACTION_SD),
    "other_readout_multiplier": list(EXPECTED_MULTIPLIERS),
    "carryover": list(EXPECTED_CARRYOVER),
}
EXPECTED_REFERENCE_CELL = {
    "lod": 0.0, "loq": 0.0, "old_fraction_sd": 0.0,
    "other_readout_multiplier": 1.0, "carryover": 0.0,
}
EXPECTED_INFERENCE_SCOPE = (
    "descriptive_within_truth_case_and_cell_only; cells_are_not_probability_samples"
)
EXPECTED_STATUS_LIST = tuple(sorted(FIT_STATUSES))
EXPECTED_GRID_LOD_AXIS = [pair_id for pair_id, _, _, _ in EXPECTED_LOD_PAIRS]
EXPECTED_GRID_SD_AXIS = [float(value) for value in EXPECTED_OLD_FRACTION_SD]
EXPECTED_GRID_MULT_AXIS = [float(value) for value in EXPECTED_MULTIPLIERS]
EXPECTED_GRID_CARRY_AXIS = [float(value) for value in EXPECTED_CARRYOVER]


def _unique_json_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = value
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant not permitted: {token!r}")


def _load_strict_json(path: Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_unique_json_pairs,
        parse_constant=_reject_nonfinite_constant,
    )


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _resolve_within(base: Path, rel: str) -> Path:
    if not isinstance(rel, str) or not rel or rel.startswith("/"):
        raise ValueError(f"path must be a nonempty relative path: {rel!r}")
    base_resolved = base.resolve()
    candidate = (base_resolved / rel).resolve()
    try:
        candidate.relative_to(base_resolved)
    except ValueError as error:
        raise ValueError(f"path escapes allowed directory: {rel!r}") from error
    return candidate


def _require_keys(obj: Any, expected: set[str], label: str) -> None:
    if not isinstance(obj, dict):
        raise ValueError(f"{label} must be an object")
    if set(obj) != expected:
        raise ValueError(
            f"{label} keys mismatch: missing={sorted(expected - set(obj))}, "
            f"extra={sorted(set(obj) - expected)}"
        )


def _finite_number(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be a finite number")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    return number


def _close(left: float, right: float, label: str, tolerance: float = 1e-9) -> None:
    if not math.isclose(float(left), float(right), rel_tol=tolerance, abs_tol=tolerance):
        raise ValueError(f"{label} mismatch: {left!r} vs {right!r}")


def _expected_cell_id(truth_id: str, pair_id: str, old_sd: float, multiplier: float, carryover: float) -> str:
    return (
        f"{truth_id}__{pair_id}__sd_{old_sd:.3f}__"
        f"mult_{multiplier:g}__carry_{carryover:.2f}"
    )


def _expected_cells() -> list[dict]:
    cells = []
    for truth_id in EXPECTED_TRUTH_IDS:
        for pair_id, lod, loq, reference_flag in EXPECTED_LOD_PAIRS:
            for old_sd in EXPECTED_OLD_FRACTION_SD:
                for multiplier in EXPECTED_MULTIPLIERS:
                    for carryover in EXPECTED_CARRYOVER:
                        cells.append({
                            "cell_id": _expected_cell_id(truth_id, pair_id, old_sd, multiplier, carryover),
                            "truth_case": truth_id,
                            "lod_loq_id": pair_id,
                            "lod": lod,
                            "loq": loq,
                            "proposed_gate_0_10_reference_coordinate": reference_flag,
                            "old_fraction_sd": old_sd,
                            "other_readout_multiplier": multiplier,
                            "carryover": carryover,
                        })
    return cells


def _scan_for_pooled_keys(value: Any, path: str = "results") -> None:
    if isinstance(value, dict):
        for key, child in value.items():
            if "pooled" in key.lower():
                raise ValueError(f"forbidden pooled metric key at {path}.{key}")
            _scan_for_pooled_keys(child, f"{path}.{key}")
    elif isinstance(value, list):
        for index, child in enumerate(value):
            _scan_for_pooled_keys(child, f"{path}[{index}]")


def _verify_censor_counts(counts: Any, label: str) -> None:
    _require_keys(counts, EXPECTED_CENSOR_COUNT_KEYS, label)
    for key in EXPECTED_CENSOR_COUNT_KEYS - {"status_conserved"}:
        if type(counts[key]) is not int or counts[key] < 0:
            raise ValueError(f"{label}: {key} must be a nonnegative integer")
    if counts["below_lod"] + counts["below_loq"] + counts["above_loq"] + counts["undefined_zero_total"] != counts["total_old_observations"]:
        raise ValueError(f"{label}: censoring status counts do not conserve total")
    if counts["numeric_old_observations"] != counts["below_loq"] + counts["above_loq"]:
        raise ValueError(f"{label}: numeric old observation count mismatch")
    if counts["status_conserved"] is not True:
        raise ValueError(f"{label}: status_conserved must be true")


def _classify_metrics(metrics: dict, config: dict) -> str:
    cutoffs = config["diagnostic_cutoffs"]
    widths = [metrics[name]["normalized_ci95_width"] for name in METRIC_NAMES]
    biases = [metrics[name]["normalized_absolute_bias"] for name in METRIC_NAMES]
    if any(value is None or not math.isfinite(float(value)) for value in widths + biases):
        return "not_evaluable_covariance"
    if any(value > float(cutoffs["wide_relative_ci_width_threshold"]) for value in widths):
        return "practically_non_identifiable_wide_ci"
    if (all(value <= float(cutoffs["narrow_relative_ci_width_threshold"]) for value in widths)
            and any(
                value > float(cutoffs["bias_relative_threshold"])
                and metrics[name]["covered_truth"] is False
                for name, value in zip(METRIC_NAMES, biases)
            )):
        return "falsely_precise_narrow_but_biased"
    return "evaluable_descriptively"


def _verify_runtime_versions(receipt: dict) -> None:
    expected = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": importlib.metadata.version("scipy"),
    }
    if receipt["numpy"] != importlib.metadata.version("numpy"):
        raise ValueError("receipt numpy version mismatch")
    for key, version in expected.items():
        if receipt.get(key) != version:
            raise ValueError(f"receipt {key} version mismatch: {receipt.get(key)!r} != {version!r}")


def _median(values: list[float]):
    if not values:
        return None
    return float(np.median(np.asarray(values, dtype=float)))


def _expected_effects(config: dict, truth_id: str, replicate: int) -> tuple[dict, dict]:
    truth_index = EXPECTED_TRUTH_IDS.index(truth_id)
    system_index = int(config["system"]["system_index"])
    master = int(config["seeds"]["master"])
    noise = config["noise_levels"]
    system_rng = np.random.default_rng(np.random.SeedSequence(
        [master, 10, truth_index, system_index]
    ))
    pair_rng = np.random.default_rng(np.random.SeedSequence(
        [master, 20, truth_index, system_index, replicate]
    ))
    system = {
        name: float(np.exp(system_rng.normal(0.0, sd)))
        for name, sd in sorted(noise["system_log_sd"].items())
    }
    pair = {
        name: float(np.exp(pair_rng.normal(0.0, sd)))
        for name, sd in sorted(noise["pair_log_sd"].items())
    }
    return system, pair


def _verify_fit_truth(fit: dict, results: dict, config: dict) -> None:
    truth_id = fit["truth_case"]
    arm = fit["arm"]
    replicate = fit["replicate"]
    system_expected, pair_expected = _expected_effects(config, truth_id, replicate)
    effects = fit["effects"]
    _require_keys(effects, {"system", "pair"}, "fit effects")
    expected_system_keys = set(config["noise_levels"]["system_log_sd"])
    expected_pair_keys = set(config["noise_levels"]["pair_log_sd"])
    _require_keys(effects["system"], expected_system_keys, "fit effects.system")
    _require_keys(effects["pair"], expected_pair_keys, "fit effects.pair")
    for label, actual_effects, expected_effects in (
        ("system", effects["system"], system_expected),
        ("pair", effects["pair"], pair_expected),
    ):
        for name, expected_value in expected_effects.items():
            actual_value = _finite_number(actual_effects[name], f"effects.{label}.{name}")
            if actual_value <= 0.0:
                raise ValueError(f"effects.{label}.{name} must be positive")
            _close(actual_value, expected_value, f"effects.{label}.{name} vs independent SeedSequence")
    nominal = results["truth_cases"][truth_id]["synthetic_ground_truths"][arm]
    expected_parameters = {
        name: float(nominal[name]) for name in PARAM_NAMES
    }
    for name in set(system_expected) | set(pair_expected):
        if name in expected_parameters:
            expected_parameters[name] *= system_expected.get(name, 1.0) * pair_expected.get(name, 1.0)
    true_parameters = fit["true_parameters"]
    _require_keys(true_parameters, set(PARAM_NAMES), "fit true_parameters")
    for name in PARAM_NAMES:
        actual = _finite_number(true_parameters[name], f"true_parameters.{name}")
        if actual < 0.0:
            raise ValueError(f"true_parameters.{name} must be nonnegative")
        _close(actual, expected_parameters[name], f"true_parameters.{name} vs effects derivation")
    true_metrics = fit["true_metrics"]
    _require_keys(true_metrics, {"synthesis_recovery_day_14"}, "fit true_metrics")
    day14 = 1.0 / (
        1.0 + (expected_parameters["c0"] * math.exp(-expected_parameters["k_c"] * 14.0))
        / expected_parameters["ic50"]
    )
    _close(
        _finite_number(true_metrics["synthesis_recovery_day_14"], "true day14 recovery"),
        day14, "true_metrics.synthesis_recovery_day_14 vs true_parameters",
    )


def _verify_observation(observation: dict, fit: dict, cell: dict, config: dict) -> None:
    _require_keys(observation, EXPECTED_OBSERVATION_KEYS, f"observation in {cell['cell_id']}")
    for key in ("time", "total", "compound", "cell_count", "cell_count_preclip",
                "total_preclip", "compound_preclip", "old_fraction",
                "old_fraction_preclip", "old_fraction_status", "old_fraction_sigma",
                "old_fraction_true_signal", "old_fraction_clipped"):
        if not isinstance(observation[key], list) or len(observation[key]) != 5:
            raise ValueError(f"observation array length mismatch for {key} in {cell['cell_id']}")
    if observation["time"] != EXPECTED_TIMES:
        raise ValueError("observation time grid drift")
    lod = _finite_number(observation["lod"], "observation lod")
    loq = _finite_number(observation["loq"], "observation loq")
    old_sd = _finite_number(observation["old_fraction_sd"], "observation old_fraction_sd")
    multiplier = _finite_number(observation["other_readout_multiplier"], "observation multiplier")
    carryover = _finite_number(observation["carryover"], "observation carryover")
    if lod != cell["lod"] or loq != cell["loq"] or old_sd != cell["old_fraction_sd"]:
        raise ValueError("observation LOD/LOQ/SD axes differ from cell")
    if multiplier != cell["other_readout_multiplier"] or carryover != cell["carryover"]:
        raise ValueError("observation multiplier/carryover axes differ from cell")
    inflated = max(old_sd, 0.5 * loq)
    _close(observation["below_loq_inflated_sd"], inflated, "below_loq_inflated_sd")
    clipping = observation["clipping"]
    _require_keys(clipping, EXPECTED_OBS_CLIPPING_KEYS, f"observation clipping in {cell['cell_id']}")
    for key in ("total_flags", "compound_flags", "cell_count_flags", "old_fraction_flags"):
        flags = clipping[key]
        if not isinstance(flags, list) or len(flags) != 5 or any(type(flag) is not bool for flag in flags):
            raise ValueError(f"clipping flags malformed for {key}")
    for prefix, flags_key in (
        ("total", "total_flags"), ("compound", "compound_flags"),
        ("cell_count", "cell_count_flags"), ("old_fraction", "old_fraction_flags"),
    ):
        expected_count = sum(1 for flag in clipping[flags_key] if flag)
        if clipping[f"{prefix}_timepoints"] != expected_count:
            raise ValueError(f"clipping timepoint count mismatch for {prefix}")
        if clipping[f"any_{prefix}"] is not (expected_count > 0):
            raise ValueError(f"clipping any flag mismatch for {prefix}")
    if observation["old_fraction_clipped"] != clipping["old_fraction_flags"]:
        raise ValueError("old_fraction_clipped must match clipping old_fraction_flags")
    for index in range(5):
        raw_cell = _finite_number(observation["cell_count_preclip"][index], "cell_count_preclip")
        raw_total = _finite_number(observation["total_preclip"][index], "total_preclip")
        raw_compound = _finite_number(observation["compound_preclip"][index], "compound_preclip")
        if clipping["cell_count_flags"][index] is not (raw_cell < 0.01):
            raise ValueError("cell_count clipping flag inconsistent with preclip value")
        if clipping["total_flags"][index] is not (raw_total < 0.0):
            raise ValueError("total clipping flag inconsistent with preclip value")
        if clipping["compound_flags"][index] is not (raw_compound < 0.0):
            raise ValueError("compound clipping flag inconsistent with preclip value")
        expected_cell = max(raw_cell, 0.01)
        expected_total = max(raw_total, 0.0) / expected_cell
        expected_compound = max(raw_compound, 0.0)
        _close(observation["cell_count"][index], expected_cell, "observed cell_count")
        _close(observation["total"][index], expected_total, "observed total")
        _close(observation["compound"][index], expected_compound, "observed compound")
        status = observation["old_fraction_status"][index]
        if status not in OBSERVATION_STATUSES:
            raise ValueError(f"unknown observation status {status!r}")
        value = observation["old_fraction"][index]
        preclip = observation["old_fraction_preclip"][index]
        sigma = observation["old_fraction_sigma"][index]
        true_signal = observation["old_fraction_true_signal"][index]
        clipped = observation["old_fraction_clipped"][index]
        if status == "undefined_zero_total":
            if value is not None or preclip is not None or sigma is not None or true_signal is not None or clipped is not False:
                raise ValueError("undefined_zero_total observation must have null values and no clipping")
            continue
        if true_signal is None:
            raise ValueError("defined old observation missing true signal")
        true_signal = _finite_number(true_signal, "old_fraction_true_signal")
        if not 0.0 <= true_signal <= 1.0:
            raise ValueError("old_fraction_true_signal outside [0, 1]")
        if status == "below_lod":
            if value is not None or preclip is not None or sigma is not None or clipped is not False:
                raise ValueError("below-LOD observation must be null with null sigma and no clipping")
            if not true_signal < lod:
                raise ValueError("below_lod status inconsistent with LOD")
        elif status == "below_loq":
            if not (lod <= true_signal < loq):
                raise ValueError("below_loq status inconsistent with signal/LOD/LOQ")
            _close(sigma, inflated, "below_loq sigma")
            if preclip is None:
                raise ValueError("below_loq observation missing preclip value")
            raw_old = _finite_number(preclip, "old_fraction_preclip")
            expected_clip = raw_old < 0.0 or raw_old > 1.0
            if clipped is not expected_clip:
                raise ValueError("below_loq old clipping flag inconsistent with preclip")
            expected_value = min(max(raw_old, 0.0), 1.0)
            _close(value, expected_value, "below_loq observed value")
        else:
            if not true_signal >= loq:
                raise ValueError("above_loq status inconsistent with signal/LOQ")
            _close(sigma, old_sd, "above_loq sigma")
            if preclip is None:
                raise ValueError("above_loq observation missing preclip value")
            raw_old = _finite_number(preclip, "old_fraction_preclip")
            expected_clip = raw_old < 0.0 or raw_old > 1.0
            if clipped is not expected_clip:
                raise ValueError("above_loq old clipping flag inconsistent with preclip")
            expected_value = min(max(raw_old, 0.0), 1.0)
            _close(value, expected_value, "above_loq observed value")
    summary = fit["observation_summary"]
    _require_keys(summary, EXPECTED_OBSERVATION_SUMMARY_KEYS, f"observation_summary in {cell['cell_id']}")
    statuses = observation["old_fraction_status"]
    recomputed = {name: sum(1 for item in statuses if item == name) for name in OBSERVATION_STATUSES}
    for name in OBSERVATION_STATUSES:
        if summary[name] != recomputed[name]:
            raise ValueError(f"observation_summary mismatch for {name}")
    if summary["total_old_observations"] != 5:
        raise ValueError("observation_summary total must be 5")
    if summary["numeric_old_observations"] != recomputed["below_loq"] + recomputed["above_loq"]:
        raise ValueError("observation_summary numeric count mismatch")
    if summary["numeric_old_observations"] != sum(1 for item in statuses if item in NUMERIC_OBSERVATION_STATUSES):
        raise ValueError("numeric old observation count mismatch")
    if summary["clipped_old_fraction_timepoints"] != clipping["old_fraction_timepoints"]:
        raise ValueError("observation old clipping timepoint count mismatch")
    if summary["clipped_total_timepoints"] != clipping["total_timepoints"]:
        raise ValueError("observation total clipping timepoint count mismatch")
    if summary["clipped_compound_timepoints"] != clipping["compound_timepoints"]:
        raise ValueError("observation compound clipping timepoint count mismatch")
    if summary["clipped_cell_count_timepoints"] != clipping["cell_count_timepoints"]:
        raise ValueError("observation cell clipping timepoint count mismatch")
    if summary["status_conserved"] is not True:
        raise ValueError("observation status_conserved must be true")
    if fit["no_numeric_old_observations"] is not (summary["numeric_old_observations"] == 0):
        raise ValueError("no_numeric_old_observations flag mismatch")
    if fit["all_old_observations_below_lod"] is not (bool(statuses) and all(item == "below_lod" for item in statuses)):
        raise ValueError("all_old_observations_below_lod flag mismatch")
    expected_clipping_summary = {
        "total_timepoints": clipping["total_timepoints"],
        "compound_timepoints": clipping["compound_timepoints"],
        "cell_count_timepoints": clipping["cell_count_timepoints"],
        "old_fraction_timepoints": clipping["old_fraction_timepoints"],
        "any_total": clipping["any_total"],
        "any_compound": clipping["any_compound"],
        "any_cell_count": clipping["any_cell_count"],
        "any_old_fraction": clipping["any_old_fraction"],
    }
    _require_keys(fit["clipping_summary"], EXPECTED_CLIPPING_SUMMARY_KEYS, "clipping_summary")
    if fit["clipping_summary"] != expected_clipping_summary:
        raise ValueError("fit clipping_summary inconsistent with observation clipping")


def _verify_metric_entry(name: str, entry: Any, fit_status: str, config: dict,
                         parameter_ci95: Any, fit: dict) -> None:
    _require_keys(entry, EXPECTED_METRIC_KEYS, f"metric {name}")
    if entry["metric"] != name:
        raise ValueError("metric name mismatch")
    expected_truth = (
        fit["true_parameters"][name] if name in ("m_old0", "m_new0")
        else fit["true_metrics"]["synthesis_recovery_day_14"]
    )
    if fit_status in NON_EVALUABLE_STATUSES:
        for key in ("estimate", "ci95_lower", "ci95_upper", "ci95_width",
                    "bias", "absolute_bias", "covered_truth",
                    "normalized_ci95_width", "normalized_absolute_bias"):
            if entry[key] is not None:
                raise ValueError(f"non-evaluable fit has non-null metric field {key}")
        if entry["truth"] is None:
            raise ValueError("non-evaluable metric truth must remain the declared synthetic truth")
        _close(_finite_number(entry["truth"], "metric truth"), expected_truth, "metric truth vs fit truth")
        if entry["status"] != "not_evaluable":
            raise ValueError("non-evaluable metric status mismatch")
        return
    estimate = _finite_number(entry["estimate"], "metric estimate")
    truth = _finite_number(entry["truth"], "metric truth")
    _close(truth, expected_truth, "metric truth vs fit truth")
    lower = _finite_number(entry["ci95_lower"], "metric ci lower")
    upper = _finite_number(entry["ci95_upper"], "metric ci upper")
    width = _finite_number(entry["ci95_width"], "metric ci width")
    bias = _finite_number(entry["bias"], "metric bias")
    absolute_bias = _finite_number(entry["absolute_bias"], "metric absolute bias")
    if lower > upper:
        raise ValueError("metric CI lower exceeds upper")
    _close(width, upper - lower, "metric ci width vs upper-lower")
    if width <= 0.0:
        raise ValueError("evaluable metric width must be positive")
    _close(bias, estimate - truth, "metric bias vs estimate-truth")
    _close(absolute_bias, abs(bias), "metric absolute bias")
    expected_covered = lower <= truth <= upper
    if entry["covered_truth"] is not expected_covered:
        raise ValueError("metric covered_truth inconsistent with interval and truth")
    floor = float(config["diagnostic_cutoffs"]["normalization_floor"])
    denominator = max(abs(truth), floor)
    _close(entry["normalized_ci95_width"], width / denominator, "normalized width")
    _close(entry["normalized_absolute_bias"], absolute_bias / denominator, "normalized absolute bias")
    if entry["status"] != "evaluable_linearized":
        raise ValueError("evaluable metric status mismatch")
    if name in ("m_old0", "m_new0"):
        if not isinstance(parameter_ci95, dict) or name not in parameter_ci95:
            raise ValueError("missing parameter CI for metric")
        _close(lower, parameter_ci95[name]["lower"], "metric lower vs parameter CI")
        _close(upper, parameter_ci95[name]["upper"], "metric upper vs parameter CI")


def _first_crossing_verify(cells: list[dict], axis_key: str, levels: list, condition) -> dict:
    def level_matches(cell: dict, level) -> bool:
        if axis_key == "lod_loq_id":
            return cell["lod_loq_id"] == level
        return math.isclose(cell[axis_key], float(level), abs_tol=1e-12)

    first_any = "not_reached_within_grid"
    first_all = "not_reached_within_grid"
    first_any_cell = None
    first_all_level = None
    for level in levels:
        matching_cells = [cell for cell in cells if level_matches(cell, level)]
        level_fits = [fit for cell in matching_cells for fit in cell["fits"]]
        any_hit = any(condition(fit) for fit in level_fits)
        all_hit = bool(level_fits) and all(condition(fit) for fit in level_fits)
        if any_hit and first_any == "not_reached_within_grid":
            first_any = level
            hit_cell = next(
                cell for cell in matching_cells if any(condition(fit) for fit in cell["fits"])
            )
            first_any_cell = hit_cell["cell_id"]
        if all_hit and first_all == "not_reached_within_grid":
            first_all = level
            first_all_level = level
    return {
        "axis": axis_key,
        "first_level_with_any_fit": first_any,
        "first_level_with_any_fit_cell_id": first_any_cell,
        "first_level_with_all_fits": first_all,
        "first_level_with_all_fits_value": first_all_level,
    }


def _reference_lod_slice_verify(cells: list[dict], truth_id: str, config: dict) -> list[dict]:
    reference = config["reference_cell"]
    rows = []
    for pair in config["grid_axes"]["lod_loq_pairs"]:
        matching = [
            cell for cell in cells if cell["truth_case"] == truth_id
            and cell["lod_loq_id"] == pair["id"]
            and math.isclose(cell["old_fraction_sd"], reference["old_fraction_sd"], abs_tol=1e-12)
            and math.isclose(cell["other_readout_multiplier"], reference["other_readout_multiplier"], abs_tol=1e-12)
            and math.isclose(cell["carryover"], reference["carryover"], abs_tol=1e-12)
        ]
        fits = [fit for cell in matching for fit in cell["fits"]]
        rows.append({
            "lod_loq_id": pair["id"],
            "lod": float(pair["lod"]),
            "loq": float(pair["loq"]),
            "cell_id": matching[0]["cell_id"] if len(matching) == 1 else None,
            "n_fits": len(fits),
            "fit_status_counts": {
                status: int(sum(1 for fit in fits if fit["status"] == status))
                for status in FIT_STATUSES
            },
            "n_evaluable_intervals_m_old0": int(sum(
                1 for fit in fits if fit["metrics"]["m_old0"]["ci95_width"] is not None
            )),
            "median_ci95_width_m_old0": _median([
                float(fit["metrics"]["m_old0"]["ci95_width"]) for fit in fits
                if fit["metrics"]["m_old0"]["ci95_width"] is not None
            ]),
            "median_ci95_width_synthesis_recovery_day_14": _median([
                float(fit["metrics"]["synthesis_recovery_day_14"]["ci95_width"]) for fit in fits
                if fit["metrics"]["synthesis_recovery_day_14"]["ci95_width"] is not None
            ]),
        })
    return rows


def _expected_truth_derived(truth_id: str, cells: list[dict], config: dict,
                            reference_cell_id: str) -> dict:
    truth_cells = [cell for cell in cells if cell["truth_case"] == truth_id]
    fits = [fit for cell in truth_cells for fit in cell["fits"]]
    status_counts = {
        status: int(sum(1 for fit in fits if fit["status"] == status))
        for status in FIT_STATUSES
    }
    axes = config["grid_axes"]
    levels = {
        "lod_loq_id": [pair["id"] for pair in axes["lod_loq_pairs"]],
        "old_fraction_sd": [float(value) for value in axes["old_fraction_sd"]],
        "other_readout_multiplier": [float(value) for value in axes["other_readout_multiplier"]],
        "carryover": [float(value) for value in axes["carryover"]],
    }
    conditions = {
        "no_numeric_old_observations": lambda fit: bool(fit["no_numeric_old_observations"]),
        "all_old_observations_below_lod": lambda fit: bool(fit["all_old_observations_below_lod"]),
        "fit_failed": lambda fit: fit["status"] == "not_evaluable_fit_failed",
        "covariance_failed": lambda fit: fit["status"] == "not_evaluable_covariance",
        "wide_ci": lambda fit: fit["status"] == "practically_non_identifiable_wide_ci",
        "false_precision": lambda fit: fit["status"] == "falsely_precise_narrow_but_biased",
    }
    crossings = {}
    for axis_key, axis_levels in levels.items():
        crossings[axis_key] = {}
        for condition_name, condition in conditions.items():
            crossings[axis_key][condition_name] = _first_crossing_verify(
                truth_cells, axis_key, axis_levels, condition
            )
    false_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "falsely_precise_narrow_but_biased" for fit in cell["fits"])
    })
    wide_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "practically_non_identifiable_wide_ci" for fit in cell["fits"])
    })
    no_numeric_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["no_numeric_old_observations"] for fit in cell["fits"])
    })
    all_below_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["all_old_observations_below_lod"] for fit in cell["fits"])
    })
    fit_failed_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "not_evaluable_fit_failed" for fit in cell["fits"])
    })
    cov_failed_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "not_evaluable_covariance" for fit in cell["fits"])
    })
    proposed_cells = [
        cell for cell in truth_cells
        if math.isclose(cell["lod"], 0.10, abs_tol=1e-12)
        and math.isclose(cell["loq"], 0.20, abs_tol=1e-12)
    ]
    proposed_fits = [fit for cell in proposed_cells for fit in cell["fits"]]
    proposed_status = {
        status: int(sum(1 for fit in proposed_fits if fit["status"] == status))
        for status in FIT_STATUSES
    }
    censor_keys = EXPECTED_CENSOR_COUNT_KEYS - {"status_conserved"}
    censoring = {key: 0 for key in censor_keys}
    for fit in fits:
        for key in (
            "total_old_observations", "below_lod", "below_loq", "above_loq",
            "undefined_zero_total", "numeric_old_observations",
            "clipped_old_fraction_timepoints", "clipped_total_timepoints",
            "clipped_compound_timepoints", "clipped_cell_count_timepoints",
        ):
            censoring[key] += fit["observation_summary"][key]
        censoring["fits_with_any_clipped_old_fraction"] += int(fit["clipping_summary"]["any_old_fraction"])
        censoring["fits_with_any_clipped_total"] += int(fit["clipping_summary"]["any_total"])
        censoring["fits_with_any_clipped_compound"] += int(fit["clipping_summary"]["any_compound"])
        censoring["fits_with_any_clipped_cell_count"] += int(fit["clipping_summary"]["any_cell_count"])
    censoring["status_conserved"] = True
    return {
        "truth_case": truth_id,
        "n_cells": len(truth_cells),
        "n_arm_fits": len(fits),
        "n_old_observations": int(sum(
            fit["observation_summary"]["total_old_observations"] for fit in fits
        )),
        "arm_fit_status_counts": status_counts,
        "cell_outcome_counts": {
            "cells_with_any_non_evaluable_fit": sum(
                1 for cell in truth_cells
                if any(fit["status"].startswith("not_evaluable") for fit in cell["fits"])
            ),
            "cells_with_any_wide_ci_fit": len(wide_ids),
            "cells_with_any_false_precision_fit": len(false_ids),
            "cells_with_all_fits_evaluable_descriptively": sum(
                1 for cell in truth_cells
                if all(fit["status"] == "evaluable_descriptively" for fit in cell["fits"])
            ),
            "cells_with_any_no_numeric_old_fit": len(no_numeric_ids),
            "cells_with_any_all_below_lod_fit": len(all_below_ids),
        },
        "censoring_counts": censoring,
        "fit_failures": int(status_counts["not_evaluable_fit_failed"]),
        "covariance_failures": int(status_counts["not_evaluable_covariance"]),
        "no_numeric_old_fits": int(sum(1 for fit in fits if fit["no_numeric_old_observations"])),
        "all_below_lod_fits": int(sum(1 for fit in fits if fit["all_old_observations_below_lod"])),
        "false_precision_cell_ids": false_ids,
        "wide_ci_cell_ids": wide_ids,
        "no_numeric_old_cell_ids": no_numeric_ids,
        "all_below_lod_cell_ids": all_below_ids,
        "fit_failed_cell_ids": fit_failed_ids,
        "covariance_failed_cell_ids": cov_failed_ids,
        "first_grid_crossings": crossings,
        "reference_cell_id": reference_cell_id,
        "lod_slice_at_reference_other_axes": _reference_lod_slice_verify(cells, truth_id, config),
        "proposed_gate_reference_coordinate_status": {
            "criterion_status": config["proposed_reference_coordinate"]["status"],
            "used_as_approved_criterion": False,
            "gate_passage": False,
            "lod": 0.10,
            "loq": 0.20,
            "n_cells": len(proposed_cells),
            "n_fits": len(proposed_fits),
            "fit_status_counts": proposed_status,
            "note": "Reference coordinate summary only; not a gate result, not owner-approved, and not used as a pass criterion.",
        },
    }


def verify_run(run_dir: Path, assumptions_path: Path, *,
               expected_receipt_sha256: str | None = None,
               repo_root: Path = REPO_ROOT, analysis_dir: Path = ANALYSIS_DIR) -> dict:
    """Verify one sweep run and raise ValueError on any failed invariant."""
    run_dir = Path(run_dir)
    assumptions_path = Path(assumptions_path)
    if expected_receipt_sha256 is not None:
        if not isinstance(expected_receipt_sha256, str) or not HEX64_RE.match(expected_receipt_sha256):
            raise ValueError("expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
    receipt_path = run_dir / "receipt.json"
    if not receipt_path.is_file():
        raise ValueError(f"missing receipt: {receipt_path}")
    receipt_bytes = receipt_path.read_bytes()
    receipt_sha = hashlib.sha256(receipt_bytes).hexdigest()
    if expected_receipt_sha256 is not None and receipt_sha != expected_receipt_sha256:
        raise ValueError("receipt differs from the expected SHA-256")
    receipt = _load_strict_json(receipt_path)
    _require_keys(receipt, EXPECTED_RECEIPT_KEYS, "receipt")
    if receipt["schema_version"] != EXPECTED_RECEIPT_SCHEMA or receipt["schema"] != f"reversible-iris-color-change/{EXPECTED_RECEIPT_SCHEMA}":
        raise ValueError("receipt schema drift")
    if receipt["script"] != "analysis/simulate_washout_identifiability.py":
        raise ValueError("receipt script path mismatch")
    _verify_runtime_versions(receipt)
    sources = receipt["analysis_scripts"]
    if not isinstance(sources, dict) or set(sources) != EXPECTED_SOURCES:
        raise ValueError("receipt analysis_scripts must name the exact source set")
    for name, expected_hash in sorted(sources.items()):
        if not isinstance(expected_hash, str) or not HEX64_RE.match(expected_hash):
            raise ValueError(f"receipt source hash malformed for {name}")
        source_path = analysis_dir / name
        if not source_path.is_file():
            raise ValueError(f"missing source file: {name}")
        if _sha256_file(source_path) != expected_hash:
            raise ValueError(f"source hash mismatch: {name}")
    if receipt["script_sha256"] != sources["simulate_washout_identifiability.py"]:
        raise ValueError("receipt script_sha256 disagrees with analysis_scripts CLI hash")
    script_path = _resolve_within(repo_root, receipt["script"])
    if not script_path.is_file() or _sha256_file(script_path) != receipt["script_sha256"]:
        raise ValueError("receipt script file hash mismatch")
    if not assumptions_path.is_file():
        raise ValueError(f"missing assumptions file: {assumptions_path}")
    if _sha256_file(assumptions_path) != receipt["assumptions_sha256"]:
        raise ValueError("assumptions file differs from receipt assumptions_sha256")
    assumptions_receipt_path = _resolve_within(repo_root, receipt["assumptions_file"])
    if not assumptions_receipt_path.is_file():
        raise ValueError("receipt assumptions_file is missing")
    if _sha256_file(assumptions_receipt_path) != receipt["assumptions_sha256"]:
        raise ValueError("receipt assumptions_file differs from receipt assumptions_sha256")
    config = _load_strict_json(assumptions_path)
    if not isinstance(config, dict):
        raise ValueError("assumptions root must be an object")
    _verify_assumptions_config(config)

    outputs = receipt["outputs"]
    if not isinstance(outputs, dict):
        raise ValueError("receipt outputs must be an object")
    for output_name in outputs:
        _resolve_within(run_dir, output_name)
    if set(outputs) != EXPECTED_OUTPUTS:
        raise ValueError("receipt must name exactly results.json and SWEEP_REPORT.md")
    actual_entries = {path.name for path in run_dir.iterdir()}
    if actual_entries != EXPECTED_OUTPUTS | {"receipt.json"}:
        raise ValueError(f"run directory entry set mismatch: {sorted(actual_entries)}")
    for name, spec in sorted(outputs.items()):
        _require_keys(spec, {"bytes", "sha256"}, f"output metadata {name}")
        if type(spec["bytes"]) is not int or spec["bytes"] < 0:
            raise ValueError(f"invalid byte count for {name}")
        if not isinstance(spec["sha256"], str) or not HEX64_RE.match(spec["sha256"]):
            raise ValueError(f"invalid SHA-256 for {name}")
        output_path = _resolve_within(run_dir, name)
        if not output_path.is_file():
            raise ValueError(f"missing output file: {name}")
        if output_path.stat().st_size != spec["bytes"]:
            raise ValueError(f"byte size mismatch for {name}")
        if _sha256_file(output_path) != spec["sha256"]:
            raise ValueError(f"output differs from the receipt: {name}")

    results = _load_strict_json(run_dir / "results.json")
    _require_keys(results, EXPECTED_RESULTS_KEYS, "results")
    if results["schema_version"] != EXPECTED_RESULTS_SCHEMA:
        raise ValueError("results schema drift")
    _scan_for_pooled_keys(results)
    if results["grid"] != EXPECTED_GRID or receipt["grid"] != EXPECTED_GRID:
        raise ValueError("results/receipt grid declaration differs from the exact expected grid")
    if results["cross_truth_pooling_performed"] is not False:
        raise ValueError("cross_truth_pooling_performed must be false")
    if results["inference_scope"] != EXPECTED_INFERENCE_SCOPE:
        raise ValueError("results inference_scope must match the declared non-pooled descriptive scope")
    if results["truth_case_order"] != list(EXPECTED_TRUTH_IDS) or receipt["truth_case_order"] != list(EXPECTED_TRUTH_IDS):
        raise ValueError("truth case order drift")
    if results["arms"] != list(EXPECTED_ARMS):
        raise ValueError("arm set drift")
    if results["replicates"] != EXPECTED_REPLICATES or results["timepoints_days"] != EXPECTED_TIMES:
        raise ValueError("replicate/timepoint grid drift")
    if results["reference_cell"] != EXPECTED_REFERENCE_CELL:
        raise ValueError("reference cell declaration drift")
    if results["date"] != EXPECTED_DATE or receipt["date"] != EXPECTED_DATE or config.get("date") != EXPECTED_DATE:
        raise ValueError("date metadata drift")
    if results["grid_axes"] != EXPECTED_GRID_AXES:
        raise ValueError("grid_axes drift")
    if config.get("grid_axes") != EXPECTED_GRID_AXES:
        raise ValueError("assumptions grid_axes drift")
    if results["proposed_reference_coordinate"].get("status") != "proposed_not_owner_approved" or results["proposed_reference_coordinate"].get("used_as_approved_criterion") is not False:
        raise ValueError("proposed 0.10 reference coordinate must remain unapproved and unused")
    if receipt["proposed_reference_coordinate"] != results["proposed_reference_coordinate"] or config["proposed_reference_coordinate"] != results["proposed_reference_coordinate"]:
        raise ValueError("proposed_reference_coordinate receipt/results/assumptions mismatch")
    if results["proposed_reference_coordinate"].get("gate_passage") not in (False, None):
        raise ValueError("proposed reference coordinate claims gate passage")
    for label, value in (("results", results), ("receipt", receipt), ("assumptions", config)):
        boundary = value.get("claim_boundary")
        if boundary != EXPECTED_BOUNDARY:
            raise ValueError(f"{label} claim_boundary drift")
    for key, expected in EXPECTED_BOUNDARY.items():
        if results.get(key) != expected:
            raise ValueError(f"results top-level claim boundary drift: {key}")
        if receipt.get(key) != expected:
            raise ValueError(f"receipt top-level claim boundary drift: {key}")

    # Cross-check receipt/results metadata and config-derived results fields.
    comparisons = {
        "description": config["description"],
        "data_kind": config["data_kind"],
        "calibration_status": config["calibration_status"],
        "arms": config["arms"],
        "system": config["system"],
        "replicates": config["replicates"],
        "timepoints_days": config["timepoints_days"],
        "truth_case_order": config["truth_case_order"],
        "truth_cases": config["truth_cases"],
        "grid_axes": config["grid_axes"],
        "reference_cell": config["reference_cell"],
        "proposed_reference_coordinate": config["proposed_reference_coordinate"],
        "seeds": config["seeds"],
        "noise_levels": config["noise_levels"],
        "observation_semantics": config["observation_semantics"],
        "fit_settings": config["fit_settings"],
        "diagnostic_cutoffs": config["diagnostic_cutoffs"],
        "literature_boundary": config["literature_boundary"],
        "limitations": config["limitations"],
    }
    for key, expected in comparisons.items():
        if results.get(key) != expected:
            raise ValueError(f"results metadata differs from assumptions: {key}")
    receipt_comparisons = {
        "proposed_reference_coordinate": config["proposed_reference_coordinate"],
        "truth_case_order": config["truth_case_order"],
        "reference_cell_ids": results["reference_cell_ids"],
        "seeds": config["seeds"],
        "observation_semantics": config["observation_semantics"],
        "fit_settings": config["fit_settings"],
        "diagnostic_cutoffs": config["diagnostic_cutoffs"],
        "literature_boundary": config["literature_boundary"],
        "limitations": config["limitations"],
        "nonfinite_status": results["nonfinite_status"],
    }
    for key, expected in receipt_comparisons.items():
        if receipt.get(key) != expected:
            raise ValueError(f"receipt metadata differs from results/assumptions: {key}")
    if results["nonfinite_status"].get("status") not in (
        "nulls_present", "all_values_finite_or_explicitly_not_evaluable"
    ):
        raise ValueError("invalid nonfinite_status")
    if not isinstance(results["nonfinite_status"].get("values"), list):
        raise ValueError("nonfinite_status values must be a list")
    if results["nonfinite_status"]["status"] == "all_values_finite_or_explicitly_not_evaluable" and results["nonfinite_status"]["values"]:
        raise ValueError("nonfinite_status values nonempty despite all-finite status")

    expected_cells = _expected_cells()
    cells = results["cells"]
    if not isinstance(cells, list) or len(cells) != len(expected_cells):
        raise ValueError(f"expected {len(expected_cells)} cells")
    expected_by_id = {cell["cell_id"]: cell for cell in expected_cells}
    observed_ids = []
    truth_fit_counts = {truth_id: 0 for truth_id in EXPECTED_TRUTH_IDS}
    truth_status_counts = {truth_id: {status: 0 for status in FIT_STATUSES} for truth_id in EXPECTED_TRUTH_IDS}
    censor_keys = EXPECTED_CENSOR_COUNT_KEYS - {"status_conserved"}
    truth_censor = {truth_id: {key: 0 for key in censor_keys} for truth_id in EXPECTED_TRUTH_IDS}
    for cell in cells:
        _require_keys(cell, EXPECTED_CELL_KEYS, "cell")
        expected = expected_by_id.get(cell["cell_id"])
        if expected is None:
            raise ValueError(f"unexpected cell id: {cell['cell_id']}")
        observed_ids.append(cell["cell_id"])
        for key in (
            "truth_case", "lod_loq_id", "lod", "loq",
            "proposed_gate_0_10_reference_coordinate", "old_fraction_sd",
            "other_readout_multiplier", "carryover",
        ):
            if cell[key] != expected[key]:
                raise ValueError(f"cell axis mismatch for {cell['cell_id']}: {key}")
        fits = cell["fits"]
        if not isinstance(fits, list) or len(fits) != 4:
            raise ValueError(f"cell {cell['cell_id']} must have 4 arm fits")
        arm_reps = set()
        cell_status_counts = {status: 0 for status in FIT_STATUSES}
        cell_censor = {key: 0 for key in censor_keys}
        per_arm_fits = {arm: [] for arm in EXPECTED_ARMS}
        for fit in fits:
            _require_keys(fit, EXPECTED_FIT_KEYS, f"fit in {cell['cell_id']}")
            for key in (
                "cell_id", "truth_case", "lod_loq_id", "lod", "loq",
                "old_fraction_sd", "other_readout_multiplier", "carryover",
            ):
                if fit[key] != cell[key]:
                    raise ValueError(f"fit axis mismatch in cell {cell['cell_id']}: {key}")
            arm = fit["arm"]
            if arm not in EXPECTED_ARMS:
                raise ValueError(f"unknown arm {arm!r}")
            replicate = fit["replicate"]
            if type(replicate) is not int or replicate < 0 or replicate >= EXPECTED_REPLICATES:
                raise ValueError(f"invalid replicate {replicate!r}")
            key = (arm, replicate)
            if key in arm_reps:
                raise ValueError(f"duplicate arm/replicate fit in cell {cell['cell_id']}: {key}")
            arm_reps.add(key)
            status = fit["status"]
            if status not in FIT_STATUSES:
                raise ValueError(f"unknown fit status {status!r}")
            cell_status_counts[status] += 1
            truth_status_counts[cell["truth_case"]][status] += 1
            truth_fit_counts[cell["truth_case"]] += 1
            _verify_fit_truth(fit, results, config)
            _verify_observation(fit["observations"], fit, cell, config)
            if fit["no_numeric_old_observations"] is not (
                fit["observation_summary"]["numeric_old_observations"] == 0
            ):
                raise ValueError("fit no_numeric flag inconsistent with summary")
            if fit["all_old_observations_below_lod"] is not all(
                item == "below_lod" for item in fit["observations"]["old_fraction_status"]
            ):
                raise ValueError("fit all-below-LOD flag inconsistent with observation statuses")
            if fit["fit_attempted"] is not True:
                raise ValueError("every fit must be attempted, even when old observations are all censored")

            if fit["status"] in NON_EVALUABLE_STATUSES:
                if fit["status"] == "not_evaluable_fit_failed":
                    if fit["covariance_status"] != "not_evaluable":
                        raise ValueError("fit_failed covariance_status mismatch")
                    if fit["parameters"] is not None or fit["parameter_ci95"] is not None:
                        raise ValueError("fit_failed must not report parameters")
                else:
                    if fit["covariance_status"] != "not_evaluable":
                        raise ValueError("covariance failure status mismatch")
                    if fit["covariance_failure_reason"] is None:
                        raise ValueError("covariance failure missing reason")
                    if not isinstance(fit["parameters"], dict) or set(fit["parameters"]) != set(PARAM_NAMES):
                        raise ValueError("covariance failure parameters schema mismatch")
                    for name in PARAM_NAMES:
                        _finite_number(fit["parameters"][name], f"parameter {name}")
                    if fit["parameter_ci95"] is not None:
                        raise ValueError("covariance failure must have null parameter_ci95")
                if fit["failure"] is None:
                    raise ValueError("non-evaluable fit missing failure record")
            else:
                if fit["failure"] is not None:
                    raise ValueError("evaluable fit must not carry failure")
                if fit["covariance_status"] != "evaluable_linearized":
                    raise ValueError("evaluable fit covariance_status mismatch")
                if not isinstance(fit["parameters"], dict) or set(fit["parameters"]) != set(PARAM_NAMES):
                    raise ValueError("evaluable fit parameters schema mismatch")
                for name in PARAM_NAMES:
                    _finite_number(fit["parameters"][name], f"parameter {name}")
                if not isinstance(fit["parameter_ci95"], dict) or set(fit["parameter_ci95"]) != set(PARAM_NAMES):
                    raise ValueError("parameter_ci95 schema mismatch")
                for name in PARAM_NAMES:
                    ci = fit["parameter_ci95"][name]
                    _require_keys(ci, {"lower", "upper"}, "parameter CI")
                    lower = _finite_number(ci["lower"], "parameter CI lower")
                    upper = _finite_number(ci["upper"], "parameter CI upper")
                    if lower > upper:
                        raise ValueError("parameter CI lower exceeds upper")
                if not isinstance(fit["fit_summary"], dict) or fit["fit_summary"].get("success") is not True:
                    raise ValueError("evaluable fit requires successful fit_summary")
                if isinstance(fit["fit_summary"].get("cost"), (int, float)) and fit["fit_summary"]["cost"] <= 0:
                    raise ValueError("evaluable fit cost must be positive")
            metrics = fit["metrics"]
            _require_keys(metrics, set(METRIC_NAMES), f"fit metrics in {cell['cell_id']}")
            for metric_name in METRIC_NAMES:
                _verify_metric_entry(
                    metric_name, metrics[metric_name], status, config,
                    fit["parameter_ci95"], fit,
                )
            if status not in NON_EVALUABLE_STATUSES:
                classified = _classify_metrics(metrics, config)
                if status != classified:
                    raise ValueError(f"fit status inconsistent with metric diagnostics: {status} != {classified}")
            summary_counts = fit["observation_summary"]
            _verify_censor_counts({
                **{key: summary_counts[key] for key in summary_counts},
                "fits_with_any_clipped_old_fraction": int(fit["clipping_summary"]["any_old_fraction"]),
                "fits_with_any_clipped_total": int(fit["clipping_summary"]["any_total"]),
                "fits_with_any_clipped_compound": int(fit["clipping_summary"]["any_compound"]),
                "fits_with_any_clipped_cell_count": int(fit["clipping_summary"]["any_cell_count"]),
            }, f"fit observation_summary {cell['cell_id']}")
            cell_censor["fits_with_any_clipped_old_fraction"] += int(fit["clipping_summary"]["any_old_fraction"])
            cell_censor["fits_with_any_clipped_total"] += int(fit["clipping_summary"]["any_total"])
            cell_censor["fits_with_any_clipped_compound"] += int(fit["clipping_summary"]["any_compound"])
            cell_censor["fits_with_any_clipped_cell_count"] += int(fit["clipping_summary"]["any_cell_count"])
            for name in (
                "total_old_observations", "below_lod", "below_loq", "above_loq",
                "undefined_zero_total", "numeric_old_observations",
                "clipped_old_fraction_timepoints", "clipped_total_timepoints",
                "clipped_compound_timepoints", "clipped_cell_count_timepoints",
            ):
                cell_censor[name] += summary_counts[name]
                truth_censor[cell["truth_case"]][name] += summary_counts[name]
            for name in (
                "fits_with_any_clipped_old_fraction", "fits_with_any_clipped_total",
                "fits_with_any_clipped_compound", "fits_with_any_clipped_cell_count",
            ):
                truth_censor[cell["truth_case"]][name] += cell_censor[name] if False else (
                    int(fit["clipping_summary"]["any_old_fraction"]) if name == "fits_with_any_clipped_old_fraction"
                    else int(fit["clipping_summary"]["any_total"]) if name == "fits_with_any_clipped_total"
                    else int(fit["clipping_summary"]["any_compound"]) if name == "fits_with_any_clipped_compound"
                    else int(fit["clipping_summary"]["any_cell_count"])
                )
            per_arm_fits[arm].append(fit)
        if arm_reps != {(arm, rep) for arm in EXPECTED_ARMS for rep in range(EXPECTED_REPLICATES)}:
            raise ValueError(f"cell {cell['cell_id']} must contain both arms and two replicates")
        summary = cell["summary"]
        _require_keys(summary, EXPECTED_CELL_SUMMARY_KEYS, f"cell summary {cell['cell_id']}")
        _verify_censor_counts(summary["censoring_counts"], f"cell summary {cell['cell_id']}")
        for name, count in cell_censor.items():
            if summary["censoring_counts"][name] != count:
                raise ValueError(f"cell censoring count mismatch for {name}")
        if summary["n_fits"] != 4 or summary["fit_status_counts"] != cell_status_counts:
            raise ValueError(f"cell status count mismatch in {cell['cell_id']}")
        if summary["n_fit_failed"] != cell_status_counts["not_evaluable_fit_failed"]:
            raise ValueError("cell fit failure count mismatch")
        if summary["n_covariance_failed"] != cell_status_counts["not_evaluable_covariance"]:
            raise ValueError("cell covariance failure count mismatch")
        if summary["n_no_numeric_old_fits"] != sum(1 for fit in fits if fit["no_numeric_old_observations"]):
            raise ValueError("cell no-numeric-old count mismatch")
        if summary["n_all_below_lod_fits"] != sum(1 for fit in fits if fit["all_old_observations_below_lod"]):
            raise ValueError("cell all-below-LOD count mismatch")
        ratios = summary["reference_relative_width_ratios"]
        if not isinstance(ratios, dict) or set(ratios) != set(EXPECTED_ARMS):
            raise ValueError("reference_relative_width_ratios schema mismatch")
        for arm in EXPECTED_ARMS:
            if not isinstance(ratios[arm], dict) or set(ratios[arm]) != set(METRIC_NAMES):
                raise ValueError("reference_relative_width_ratios arm schema mismatch")
            arm_summary = summary["per_arm"].get(arm)
            _require_keys(arm_summary, EXPECTED_ARM_SUMMARY_KEYS, f"per-arm summary in {cell['cell_id']}")
            if arm_summary["n_fits"] != 2:
                raise ValueError("per-arm fit count must be 2")
            arm_status = {
                status: sum(1 for fit in per_arm_fits[arm] if fit["status"] == status)
                for status in FIT_STATUSES
            }
            if arm_summary["status_counts"] != arm_status:
                raise ValueError("per-arm status count mismatch")
            if arm_summary["n_no_numeric_old_fits"] != sum(
                1 for fit in per_arm_fits[arm] if fit["no_numeric_old_observations"]
            ):
                raise ValueError("per-arm no-numeric-old count mismatch")
            if arm_summary["n_all_below_lod_fits"] != sum(
                1 for fit in per_arm_fits[arm] if fit["all_old_observations_below_lod"]
            ):
                raise ValueError("per-arm all-below-LOD count mismatch")
            _verify_censor_counts(arm_summary["censoring_counts"], f"arm summary {cell['cell_id']}")
            arm_censor = {key: 0 for key in censor_keys}
            for fit in per_arm_fits[arm]:
                for key in (
                    "total_old_observations", "below_lod", "below_loq", "above_loq",
                    "undefined_zero_total", "numeric_old_observations",
                    "clipped_old_fraction_timepoints", "clipped_total_timepoints",
                    "clipped_compound_timepoints", "clipped_cell_count_timepoints",
                ):
                    arm_censor[key] += fit["observation_summary"][key]
                arm_censor["fits_with_any_clipped_old_fraction"] += int(fit["clipping_summary"]["any_old_fraction"])
                arm_censor["fits_with_any_clipped_total"] += int(fit["clipping_summary"]["any_total"])
                arm_censor["fits_with_any_clipped_compound"] += int(fit["clipping_summary"]["any_compound"])
                arm_censor["fits_with_any_clipped_cell_count"] += int(fit["clipping_summary"]["any_cell_count"])
            for name, count in arm_censor.items():
                if arm_summary["censoring_counts"][name] != count:
                    raise ValueError("per-arm censoring count mismatch")
            for metric_name in METRIC_NAMES:
                metric_summary = arm_summary["metrics"].get(metric_name)
                _require_keys(metric_summary, EXPECTED_METRIC_SUMMARY_KEYS, "per-arm metric summary")
                if metric_summary["metric"] != metric_name:
                    raise ValueError("per-arm metric name mismatch")
                if metric_summary["n_fits"] != 2:
                    raise ValueError("per-arm metric n_fits mismatch")
                _require_keys(metric_summary["coverage"], EXPECTED_COVERAGE_KEYS, "coverage")
                interval_entries = [
                    fit["metrics"][metric_name] for fit in per_arm_fits[arm]
                    if fit["metrics"][metric_name]["ci95_width"] is not None
                ]
                if metric_summary["n_evaluable_intervals"] != len(interval_entries):
                    raise ValueError("metric summary interval count mismatch")
                if interval_entries:
                    widths = [entry["ci95_width"] for entry in interval_entries]
                    biases = [entry["bias"] for entry in interval_entries]
                    abs_biases = [entry["absolute_bias"] for entry in interval_entries]
                    covered = sum(1 for entry in interval_entries if entry["covered_truth"] is True)
                    _close(metric_summary["median_ci95_width"], sorted(widths)[len(widths)//2] if len(widths)%2 else (sorted(widths)[len(widths)//2-1]+sorted(widths)[len(widths)//2])/2, "median width")
                    _close(metric_summary["median_bias"], sorted(biases)[len(biases)//2] if len(biases)%2 else (sorted(biases)[len(biases)//2-1]+sorted(biases)[len(biases)//2])/2, "median bias")
                    _close(metric_summary["median_absolute_bias"], sorted(abs_biases)[len(abs_biases)//2] if len(abs_biases)%2 else (sorted(abs_biases)[len(abs_biases)//2-1]+sorted(abs_biases)[len(abs_biases)//2])/2, "median abs bias")
                    if metric_summary["coverage"]["count"] != covered or metric_summary["coverage"]["total"] != len(interval_entries):
                        raise ValueError("coverage summary mismatch")
                else:
                    for key in ("median_ci95_width", "median_bias", "median_absolute_bias"):
                        if metric_summary[key] is not None:
                            raise ValueError("empty metric summary must have null medians")
                    if metric_summary["coverage"]["total"] != 0:
                        raise ValueError("empty coverage total must be zero")
                ratio = metric_summary["reference_relative_width_ratio"]
                if metric_summary["status"] != "evaluable_descriptively":
                    if ratio is not None:
                        raise ValueError("non-evaluable metric summary has a width ratio")
                if metric_summary["median_ci95_width"] is None and ratio is not None:
                    raise ValueError("null width has non-null reference-relative ratio")
                if ratio is not None:
                    if isinstance(ratio, bool) or not isinstance(ratio, (int, float)) or not math.isfinite(float(ratio)) or float(ratio) <= 0.0:
                        raise ValueError("reference-relative width ratio must be finite and positive when present")
                if ratios[arm][metric_name] != ratio:
                    raise ValueError("cell reference ratio map disagrees with arm metric summary")

    if observed_ids != [cell["cell_id"] for cell in expected_cells]:
        raise ValueError("cell list does not match the exact Cartesian grid order/set")
    if len(set(observed_ids)) != len(observed_ids):
        raise ValueError("duplicate grid cells")

    reference_ids = results["reference_cell_ids"]
    if not isinstance(reference_ids, dict) or set(reference_ids) != set(EXPECTED_TRUTH_IDS):
        raise ValueError("reference_cell_ids must name both truth cases")
    expected_reference_by_truth = {
        truth_id: _expected_cell_id(truth_id, "lod_0_00_loq_0_00", 0.0, 1.0, 0.0)
        for truth_id in EXPECTED_TRUTH_IDS
    }
    if reference_ids != expected_reference_by_truth:
        raise ValueError("reference cell ids do not match the exact reference cells")
    if receipt["reference_cell_ids"] != expected_reference_by_truth:
        raise ValueError("receipt reference cell ids mismatch")
    cells_by_id = {cell["cell_id"]: cell for cell in cells}
    for truth_id in EXPECTED_TRUTH_IDS:
        reference_cell = cells_by_id[expected_reference_by_truth[truth_id]]
        for arm in EXPECTED_ARMS:
            for metric_name in METRIC_NAMES:
                reference_width = reference_cell["summary"]["per_arm"][arm]["metrics"][metric_name]["median_ci95_width"]
                for cell in cells:
                    if cell["truth_case"] != truth_id:
                        continue
                    metric_summary = cell["summary"]["per_arm"][arm]["metrics"][metric_name]
                    ratio = metric_summary["reference_relative_width_ratio"]
                    width = metric_summary["median_ci95_width"]
                    if ratio is None:
                        continue
                    if width is None or reference_width is None or reference_width <= 0.0:
                        raise ValueError("reference-relative ratio present without positive widths")
                    _close(ratio, width / reference_width, "reference-relative width ratio")

    truth_summaries = results["truth_case_summaries"]
    if not isinstance(truth_summaries, dict) or set(truth_summaries) != set(EXPECTED_TRUTH_IDS):
        raise ValueError("truth_case_summaries must contain both truth cases exactly")
    expected_truth_summary_keys = {
        "truth_case", "n_cells", "n_arm_fits", "n_old_observations",
        "arm_fit_status_counts", "cell_outcome_counts", "censoring_counts",
        "fit_failures", "covariance_failures", "no_numeric_old_fits",
        "all_below_lod_fits", "false_precision_cell_ids", "wide_ci_cell_ids",
        "no_numeric_old_cell_ids", "all_below_lod_cell_ids",
        "fit_failed_cell_ids", "covariance_failed_cell_ids",
        "first_grid_crossings", "reference_cell_id",
        "lod_slice_at_reference_other_axes", "proposed_gate_reference_coordinate_status",
    }
    for truth_id in EXPECTED_TRUTH_IDS:
        summary = truth_summaries[truth_id]
        _require_keys(summary, expected_truth_summary_keys, f"truth summary {truth_id}")
        expected_derived = _expected_truth_derived(
            truth_id, cells, config, expected_reference_by_truth[truth_id],
        )
        for field, expected_value in expected_derived.items():
            if field == "lod_slice_at_reference_other_axes":
                actual_rows = summary.get(field)
                if not isinstance(actual_rows, list) or len(actual_rows) != len(expected_value):
                    raise ValueError("truth-case LOD slice row count mismatch")
                for actual_row, expected_row in zip(actual_rows, expected_value):
                    _require_keys(actual_row, set(expected_row), "truth-case LOD slice row")
                    for row_key, row_value in expected_row.items():
                        if row_key in ("median_ci95_width_m_old0", "median_ci95_width_synthesis_recovery_day_14"):
                            if row_value is None:
                                if actual_row[row_key] is not None:
                                    raise ValueError("truth-case LOD slice median should be null")
                            else:
                                _close(
                                    _finite_number(actual_row[row_key], f"LOD slice {row_key}"),
                                    row_value, f"truth-case LOD slice {row_key}",
                                )
                        elif actual_row[row_key] != row_value:
                            raise ValueError(f"truth-case LOD slice mismatch for {row_key}")
            elif summary.get(field) != expected_value:
                raise ValueError(f"truth-case derived field mismatch: {field}")
        if summary["proposed_gate_reference_coordinate_status"].get("criterion_status") != "proposed_not_owner_approved":
            raise ValueError("truth-case proposed reference criterion status drift")
        if summary["proposed_gate_reference_coordinate_status"].get("used_as_approved_criterion") is not False:
            raise ValueError("proposed 0.10 coordinate used as approved")
        if summary["proposed_gate_reference_coordinate_status"].get("gate_passage") is not False:
            raise ValueError("proposed 0.10 coordinate claims gate passage")

    report_text = (run_dir / "SWEEP_REPORT.md").read_text(encoding="utf-8").lower()
    for phrase in (
        "not an experimental lod study",
        "not_reached_within_grid",
        "proposed_not_owner_approved",
        "hashes establish file identity only",
        "no direct experimental old-pool",
        "falsely precise narrow, biased and non-covering",
        "clipped_old_fraction_timepoints",
    ):
        if phrase not in report_text:
            raise ValueError(f"report missing required boundary phrase: {phrase}")

    return {
        "run_directory": str(run_dir),
        "receipt_schema": EXPECTED_RECEIPT_SCHEMA,
        "results_schema": EXPECTED_RESULTS_SCHEMA,
        "receipt_sha256": receipt_sha,
        "outputs_verified": len(outputs),
        "sources_verified": len(sources),
        "assumptions_verified": True,
        "metadata_cross_checks": True,
        "grid_cells_verified": len(cells),
        "arm_fits_verified": sum(len(cell["fits"]) for cell in cells),
        "reference_cells_verified": 2,
        "claim_boundary_verified": True,
        "scientific_validity": "not established by file hashes",
        "ok": True,
    }


def _verify_assumptions_config(config: dict) -> None:
    required = {
        "schema_version", "date", "description", "data_kind", "calibration_status",
        "arms", "system", "replicates", "timepoints_days", "truth_case_order",
        "truth_cases", "grid_axes", "reference_cell", "proposed_reference_coordinate",
        "noise_levels", "observation_semantics", "seeds", "fit_bounds",
        "initial_guess", "fit_settings", "diagnostic_cutoffs", "claim_boundary",
        "literature_boundary", "limitations",
    }
    if set(config) != required:
        raise ValueError("assumptions keys mismatch")
    if config["schema_version"] != "washout-identifiability-assumptions/1":
        raise ValueError("assumptions schema drift")
    if config["date"] != EXPECTED_DATE:
        raise ValueError("assumptions date drift")
    if config["data_kind"] != "synthetic" or config["calibration_status"] != "generic_non_calibrated":
        raise ValueError("assumptions data/calibration drift")
    if config["arms"] != list(EXPECTED_ARMS):
        raise ValueError("assumptions arms drift")
    if config["replicates"] != EXPECTED_REPLICATES or config["timepoints_days"] != EXPECTED_TIMES:
        raise ValueError("assumptions grid dimensions drift")
    if config["truth_case_order"] != list(EXPECTED_TRUTH_IDS):
        raise ValueError("assumptions truth case order drift")
    if config["grid_axes"] != EXPECTED_GRID_AXES:
        raise ValueError("assumptions grid_axes drift")
    if config["reference_cell"] != EXPECTED_REFERENCE_CELL:
        raise ValueError("assumptions reference cell drift")
    if config["claim_boundary"] != EXPECTED_BOUNDARY:
        raise ValueError("assumptions claim boundary drift")
    if config["proposed_reference_coordinate"].get("status") != "proposed_not_owner_approved":
        raise ValueError("assumptions proposed coordinate status drift")
    seeds = config["seeds"]
    if seeds.get("master") != 20261215 or not isinstance(seeds.get("hierarchy"), str):
        raise ValueError("assumptions seeds drift")
    hierarchy = seeds["hierarchy"]
    for phrase in (
        "system effects = [master, 10, truth_index, system_index]",
        "pair effects = [master, 20, truth_index, system_index, replicate_index]",
        "shared noise = [master, 30, truth_index, system_index, replicate_index]",
        "arm noise = [master, 40 + arm_index, truth_index, system_index, replicate_index]",
        "Grid axes are absent",
    ):
        if phrase not in hierarchy:
            raise ValueError("assumptions seed hierarchy does not match implementation")
    fit = config["fit_settings"]
    if fit.get("below_lod_censoring_sd_rule") != "max(2 * old_fraction_sd, 0.5 * loq, sigma_floor)":
        raise ValueError("assumptions below-LOD censoring SD rule drift")
    cutoffs = config["diagnostic_cutoffs"]
    if (cutoffs.get("wide_relative_ci_width_threshold") != 0.5
            or cutoffs.get("narrow_relative_ci_width_threshold") != 0.25
            or cutoffs.get("bias_relative_threshold") != 0.06
            or cutoffs.get("normalization_floor") != 0.1):
        raise ValueError("assumptions diagnostic cutoff drift")
    if "covered_truth false" not in cutoffs.get("definition", "").lower():
        raise ValueError("assumptions false-precision definition drift")
    literature = config["literature_boundary"]
    if "no direct experimental old-pool" not in literature.get("targeted_search_statement", ""):
        raise ValueError("assumptions literature boundary drift")
    if not isinstance(config["limitations"], list) or not config["limitations"]:
        raise ValueError("assumptions limitations missing")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True, help="Receipted sweep run directory")
    parser.add_argument("--assumptions", type=Path, default=ANALYSIS_DIR / "washout_identifiability_assumptions.json")
    parser.add_argument("--receipt-sha256", metavar="SHA256", default=None,
                        help="Optional independently recorded receipt SHA-256")
    args = parser.parse_args(argv)
    try:
        report = verify_run(
            args.run, args.assumptions, expected_receipt_sha256=args.receipt_sha256,
        )
    except (OSError, ValueError, json.JSONDecodeError) as error:
        parser.exit(2, f"error: {error}\n")
    print(json.dumps(report, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
