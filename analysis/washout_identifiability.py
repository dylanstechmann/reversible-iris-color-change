"""Pure synthetic old-fraction censoring/noise identifiability sweep.

This additive module reuses the unchanged legacy forward simulator
``washout_model.simulate_washout``.  It generates common-random-number paired
arm observations, applies idealized LOD/LOQ censoring and residual-label
carryover transforms, fits bounded weighted least-squares models with explicit
failures, and produces descriptive per-cell and per-truth-case summaries.
No legacy washout file, archived run, gate criterion, or verdict is modified.
"""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy import optimize

from washout_model import PARAM_NAMES, simulate_washout

ARM_NAMES = ("KT-939_synthetic", "thiamidol_synthetic")
TRUTH_IDS = ("persistent_low_turnover_old_pool", "small_fast_turnover_old_pool")
OBSERVATION_STATUSES = ("below_lod", "below_loq", "above_loq", "undefined_zero_total")
NUMERIC_OBSERVATION_STATUSES = ("below_loq", "above_loq")
FIT_STATUSES = (
    "not_evaluable_fit_failed",
    "not_evaluable_covariance",
    "practically_non_identifiable_wide_ci",
    "falsely_precise_narrow_but_biased",
    "evaluable_descriptively",
)
METRIC_NAMES = ("m_old0", "m_new0", "synthesis_recovery_day_14")
STREAM_SYSTEM = 10
STREAM_PAIR = 20
STREAM_SHARED_NOISE = 30
ARM_NOISE_STREAM = {ARM_NAMES[0]: 40, ARM_NAMES[1]: 41}
NOISE_KEYS = ("total", "old_fraction", "compound", "cell_count")

REQUIRED_TOP_KEYS = {
    "schema_version", "date", "description", "data_kind", "calibration_status",
    "arms", "system", "replicates", "timepoints_days", "truth_case_order",
    "truth_cases", "grid_axes", "reference_cell", "proposed_reference_coordinate",
    "noise_levels", "observation_semantics", "seeds", "fit_bounds",
    "initial_guess", "fit_settings", "diagnostic_cutoffs", "claim_boundary",
    "literature_boundary", "limitations",
}


def _unique_json_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = value
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant not permitted: {token!r}")


def load_strict_json(path: Path) -> Any:
    """Parse JSON rejecting duplicate keys and NaN/Infinity constants."""
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_unique_json_pairs,
        parse_constant=_reject_nonfinite_constant,
    )


def _finite_number(value: Any, label: str, *, minimum: float | None = None,
                   maximum: float | None = None, positive: bool = False) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{label} must be a finite number")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    if positive and number <= 0:
        raise ValueError(f"{label} must be > 0")
    if minimum is not None and number < minimum:
        raise ValueError(f"{label} must be >= {minimum}")
    if maximum is not None and number > maximum:
        raise ValueError(f"{label} must be <= {maximum}")
    return number


def _positive_int(value: Any, label: str, *, allow_zero: bool = False) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{label} must be an integer")
    if value < 0 or (value == 0 and not allow_zero):
        raise ValueError(f"{label} must be {'>= 0' if allow_zero else '> 0'}")
    return value


def _assert_finite_tree(value: Any, path: str = "config") -> None:
    if isinstance(value, dict):
        for key, item in value.items():
            _assert_finite_tree(item, f"{path}.{key}")
    elif isinstance(value, (list, tuple)):
        for index, item in enumerate(value):
            _assert_finite_tree(item, f"{path}[{index}]")
    elif isinstance(value, float) and not math.isfinite(value):
        raise ValueError(f"{path} must be finite")


def validate_identifiability_assumptions(config: dict) -> None:
    """Fail-closed validation of the frozen synthetic sweep schema."""
    if not isinstance(config, dict):
        raise ValueError("config must be an object")
    if set(config) != REQUIRED_TOP_KEYS:
        missing = sorted(REQUIRED_TOP_KEYS - set(config))
        extra = sorted(set(config) - REQUIRED_TOP_KEYS)
        raise ValueError(f"config keys mismatch; missing={missing}, extra={extra}")
    _assert_finite_tree(config)
    if config.get("schema_version") != "washout-identifiability-assumptions/1":
        raise ValueError("unexpected assumptions schema_version")
    if not isinstance(config.get("date"), str) or not config["date"]:
        raise ValueError("date must be a nonempty string")
    if config.get("data_kind") != "synthetic":
        raise ValueError("data_kind must be synthetic")
    if config.get("calibration_status") != "generic_non_calibrated":
        raise ValueError("calibration_status must be generic_non_calibrated")
    if config.get("arms") != list(ARM_NAMES):
        raise ValueError("arms must be the two generic synthetic labels")
    system = config.get("system")
    if not isinstance(system, dict) or set(system) != {"name", "system_kind", "system_index"}:
        raise ValueError("system schema mismatch")
    if system["name"] != "MNT-1" or system["system_kind"] != "reference_cell_line_not_a_donor":
        raise ValueError("system must be the single synthetic MNT-1 reference system")
    _positive_int(system["system_index"], "system_index", allow_zero=True)
    if _positive_int(config.get("replicates"), "replicates") < 1:
        raise ValueError("replicates must be positive")
    times = config.get("timepoints_days")
    if not isinstance(times, list) or len(times) < 3:
        raise ValueError("timepoints_days must be a list with at least three points")
    checked_times = [_finite_number(t, "timepoint", minimum=0.0) for t in times]
    if checked_times != [0.0, 3.0, 7.0, 14.0, 21.0]:
        raise ValueError("timepoints_days must be the declared [0, 3, 7, 14, 21] grid")
    if config.get("truth_case_order") != list(TRUTH_IDS):
        raise ValueError("truth_case_order must name both declared truth cases in order")
    truths = config.get("truth_cases")
    if not isinstance(truths, dict) or set(truths) != set(TRUTH_IDS):
        raise ValueError("truth_cases must contain exactly the two declared truth cases")
    for truth_id in TRUTH_IDS:
        entry = truths[truth_id]
        if not isinstance(entry, dict) or set(entry) != {"label", "synthetic_ground_truths"}:
            raise ValueError(f"truth case {truth_id} schema mismatch")
        if not isinstance(entry["label"], str) or not entry["label"]:
            raise ValueError(f"truth case {truth_id} needs a label")
        arm_truths = entry["synthetic_ground_truths"]
        if not isinstance(arm_truths, dict) or set(arm_truths) != set(ARM_NAMES):
            raise ValueError(f"truth case {truth_id} must contain both arms")
        for arm in ARM_NAMES:
            params = arm_truths[arm]
            if not isinstance(params, dict) or set(params) != set(PARAM_NAMES):
                raise ValueError(f"truth {truth_id}/{arm} must contain exactly PARAM_NAMES")
            for name in PARAM_NAMES:
                _finite_number(params[name], f"truth {truth_id}/{arm}/{name}", minimum=0.0)
            for name in ("k_c", "s_max", "ic50"):
                if params[name] <= 0:
                    raise ValueError(f"truth {truth_id}/{arm}/{name} must be > 0")

    axes = config.get("grid_axes")
    if not isinstance(axes, dict) or set(axes) != {
        "lod_loq_pairs", "old_fraction_sd", "other_readout_multiplier", "carryover"
    }:
        raise ValueError("grid_axes schema mismatch")
    pairs = axes["lod_loq_pairs"]
    if not isinstance(pairs, list) or not pairs:
        raise ValueError("lod_loq_pairs must be nonempty")
    pair_ids = []
    has_010 = False
    for index, pair in enumerate(pairs):
        if not isinstance(pair, dict) or set(pair) != {
            "id", "lod", "loq", "proposed_gate_0_10_reference_coordinate"
        }:
            raise ValueError(f"lod_loq pair {index} schema mismatch")
        if not isinstance(pair["id"], str) or not pair["id"]:
            raise ValueError(f"lod_loq pair {index} needs a nonempty id")
        lod = _finite_number(pair["lod"], f"lod_loq pair {index} lod", minimum=0.0)
        loq = _finite_number(pair["loq"], f"lod_loq pair {index} loq", minimum=0.0)
        if lod > loq:
            raise ValueError(f"lod_loq pair {index} must have lod <= loq")
        if not isinstance(pair["proposed_gate_0_10_reference_coordinate"], bool):
            raise ValueError(f"lod_loq pair {index} reference-coordinate flag must be boolean")
        if pair["proposed_gate_0_10_reference_coordinate"]:
            if has_010 or not math.isclose(lod, 0.10, rel_tol=0.0, abs_tol=1e-12) or not math.isclose(loq, 0.20, rel_tol=0.0, abs_tol=1e-12):
                raise ValueError("exactly one 0.10/0.20 pair may be marked as the proposed reference coordinate")
            has_010 = True
        pair_ids.append(pair["id"])
    if len(set(pair_ids)) != len(pair_ids):
        raise ValueError("lod_loq pair ids must be unique")
    if not has_010:
        raise ValueError("grid_axes must include the .10/.20 proposed reference coordinate")
    for key, minimum, positive in (
        ("old_fraction_sd", 0.0, False),
        ("other_readout_multiplier", 0.0, True),
        ("carryover", 0.0, False),
    ):
        values = axes[key]
        if not isinstance(values, list) or not values:
            raise ValueError(f"{key} must be a nonempty list")
        checked = [_finite_number(v, key, minimum=minimum, positive=positive) for v in values]
        if len(set(checked)) != len(checked):
            raise ValueError(f"{key} values must be unique")
    if any(not (0.0 <= value <= 1.0) for value in axes["carryover"]):
        raise ValueError("carryover values must lie in [0, 1]")

    reference_cell = config.get("reference_cell")
    if not isinstance(reference_cell, dict) or set(reference_cell) != {
        "lod", "loq", "old_fraction_sd", "other_readout_multiplier", "carryover"
    }:
        raise ValueError("reference_cell schema mismatch")
    _finite_number(reference_cell["lod"], "reference lod", minimum=0.0)
    _finite_number(reference_cell["loq"], "reference loq", minimum=0.0)
    _finite_number(reference_cell["old_fraction_sd"], "reference old_fraction_sd", minimum=0.0)
    _finite_number(reference_cell["other_readout_multiplier"], "reference multiplier", positive=True)
    _finite_number(reference_cell["carryover"], "reference carryover", minimum=0.0)
    if not any(
        math.isclose(pair["lod"], reference_cell["lod"], abs_tol=1e-12)
        and math.isclose(pair["loq"], reference_cell["loq"], abs_tol=1e-12)
        for pair in pairs
    ):
        raise ValueError("reference_cell lod/loq must exist in the grid")
    if not any(math.isclose(v, reference_cell["old_fraction_sd"], abs_tol=1e-12) for v in axes["old_fraction_sd"]):
        raise ValueError("reference_cell old_fraction_sd must exist in the grid")
    if not any(math.isclose(v, reference_cell["other_readout_multiplier"], abs_tol=1e-12) for v in axes["other_readout_multiplier"]):
        raise ValueError("reference_cell multiplier must exist in the grid")
    if not any(math.isclose(v, reference_cell["carryover"], abs_tol=1e-12) for v in axes["carryover"]):
        raise ValueError("reference_cell carryover must exist in the grid")

    proposed = config.get("proposed_reference_coordinate")
    if not isinstance(proposed, dict) or set(proposed) != {
        "lod", "loq", "criterion", "status", "used_as_approved_criterion", "purpose"
    }:
        raise ValueError("proposed_reference_coordinate schema mismatch")
    if proposed["status"] != "proposed_not_owner_approved" or proposed["used_as_approved_criterion"] is not False:
        raise ValueError("proposed 0.10 coordinate must stay proposed, unapproved, and unused as approved")
    if not (math.isclose(proposed["lod"], 0.10, abs_tol=1e-12) and math.isclose(proposed["loq"], 0.20, abs_tol=1e-12)):
        raise ValueError("proposed reference coordinate must be the .10/.20 pair")

    noise = config.get("noise_levels")
    if not isinstance(noise, dict) or set(noise) != {
        "total_sd", "compound_sd", "cell_count_sd", "pair_correlation",
        "system_log_sd", "pair_log_sd"
    }:
        raise ValueError("noise_levels schema mismatch")
    for key in ("total_sd", "compound_sd", "cell_count_sd"):
        _finite_number(noise[key], f"noise {key}", minimum=0.0)
    _finite_number(noise["pair_correlation"], "pair_correlation", minimum=0.0, maximum=1.0)
    for effect in ("system_log_sd", "pair_log_sd"):
        values = noise[effect]
        if not isinstance(values, dict) or not values or any(key not in PARAM_NAMES for key in values):
            raise ValueError(f"{effect} has invalid parameters")
        for key, value in values.items():
            _finite_number(value, f"{effect}.{key}", minimum=0.0)

    obs = config.get("observation_semantics")
    if not isinstance(obs, dict) or set(obs) != {
        "heavy_fraction_definition", "zero_total_threshold", "zero_total_rule",
        "below_lod_rule", "below_loq_rule", "above_loq_rule",
        "below_loq_inflated_sd_rule", "clipping_rule",
        "other_readout_multiplier_rule", "idealized_detection_statement"
    }:
        raise ValueError("observation_semantics schema mismatch")
    if obs["heavy_fraction_definition"] != "(old + carryover * new) / (old + new)":
        raise ValueError("unexpected heavy-fraction definition")
    _finite_number(obs["zero_total_threshold"], "zero_total_threshold", positive=True)
    if "not an empirical limit-of-blank" not in obs["idealized_detection_statement"]:
        raise ValueError("idealized detection rule must disclaim empirical limit-of-blank interpretation")

    seeds = config.get("seeds")
    if not isinstance(seeds, dict) or set(seeds) != {"master", "hierarchy"}:
        raise ValueError("seeds schema mismatch")
    _positive_int(seeds["master"], "master seed", allow_zero=True)
    if not isinstance(seeds["hierarchy"], str) or "SeedSequence" not in seeds["hierarchy"]:
        raise ValueError("deterministic SeedSequence hierarchy must be documented")

    bounds = config.get("fit_bounds")
    guess = config.get("initial_guess")
    if not isinstance(bounds, dict) or not isinstance(guess, dict) or set(bounds) != set(PARAM_NAMES) or set(guess) != set(PARAM_NAMES):
        raise ValueError("fit bounds and initial guess must cover PARAM_NAMES")
    for name in PARAM_NAMES:
        pair = bounds[name]
        if not isinstance(pair, list) or len(pair) != 2:
            raise ValueError(f"fit bounds {name} must be a pair")
        low = _finite_number(pair[0], f"fit bounds {name} lower")
        high = _finite_number(pair[1], f"fit bounds {name} upper")
        if high <= low:
            raise ValueError(f"fit bounds {name} must be increasing")
        value = _finite_number(guess[name], f"initial guess {name}")
        if not low <= value <= high:
            raise ValueError(f"initial guess {name} must be inside bounds")

    fit = config.get("fit_settings")
    if not isinstance(fit, dict) or set(fit) != {
        "method", "max_nfev", "jac", "covariance_condition_limit", "z_95",
        "sigma_floor", "residual_weighting", "covariance_scale",
        "below_lod_one_sided_residual", "below_lod_censoring_sd_rule",
        "zero_total_old_residual"
    }:
        raise ValueError("fit_settings schema mismatch")
    if fit["method"] not in ("trf", "dogbox", "lm") or fit["jac"] not in ("2-point", "3-point", "cs"):
        raise ValueError("unsupported fit method or jacobian")
    if _positive_int(fit["max_nfev"], "max_nfev") < 1:
        raise ValueError("max_nfev must be positive")
    _finite_number(fit["covariance_condition_limit"], "condition limit", positive=True)
    _finite_number(fit["z_95"], "z_95", positive=True)
    _finite_number(fit["sigma_floor"], "sigma_floor", positive=True)
    if fit["below_lod_censoring_sd_rule"] != "max(2 * old_fraction_sd, 0.5 * loq, sigma_floor)":
        raise ValueError("below-LOD censoring SD rule must be the declared conservative rule")
    if "not an exact censored-normal likelihood" not in fit["below_lod_one_sided_residual"]:
        raise ValueError("below-LOD residual must disclaim exact censored-normal likelihood")
    if "max(2 * old_fraction_sd, 0.5 * loq, sigma_floor)" not in fit["below_lod_one_sided_residual"]:
        raise ValueError("below-LOD residual description must include the conservative censoring SD rule")

    cutoffs = config.get("diagnostic_cutoffs")
    if not isinstance(cutoffs, dict) or set(cutoffs) != {
        "status", "normalization_floor", "wide_relative_ci_width_threshold",
        "narrow_relative_ci_width_threshold", "bias_relative_threshold",
        "applies_to", "definition", "note"
    }:
        raise ValueError("diagnostic_cutoffs schema mismatch")
    if "synthetic" not in cutoffs["status"] or "unapproved" not in cutoffs["status"] or "not_gate" not in cutoffs["status"]:
        raise ValueError("diagnostic cutoffs must be declared synthetic, unapproved, and not gate criteria")
    _finite_number(cutoffs["normalization_floor"], "normalization_floor", positive=True)
    _finite_number(cutoffs["wide_relative_ci_width_threshold"], "wide threshold", positive=True)
    _finite_number(cutoffs["narrow_relative_ci_width_threshold"], "narrow threshold", positive=True)
    _finite_number(cutoffs["bias_relative_threshold"], "bias threshold", positive=True)
    if cutoffs["narrow_relative_ci_width_threshold"] > cutoffs["wide_relative_ci_width_threshold"]:
        raise ValueError("narrow threshold cannot exceed wide threshold")
    if cutoffs["applies_to"] != list(METRIC_NAMES):
        raise ValueError("diagnostic cutoffs must apply to the three declared metrics")
    if "covered_truth false" not in cutoffs["definition"].lower() or "non-covering" not in cutoffs["note"].lower():
        raise ValueError("false-precision cutoff must require non-covering generated truth")

    boundary = config.get("claim_boundary")
    expected_boundary = {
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
    if boundary != expected_boundary:
        raise ValueError("claim_boundary must match the frozen false/proposed claim boundary")

    literature = config.get("literature_boundary")
    if not isinstance(literature, dict) or set(literature) != {"targeted_search_statement", "references"}:
        raise ValueError("literature_boundary schema mismatch")
    if "no direct experimental old-pool" not in literature["targeted_search_statement"]:
        raise ValueError("literature search statement must state no direct experimental old-pool LOD")
    refs = literature["references"]
    if not isinstance(refs, list) or len(refs) != 3:
        raise ValueError("literature_boundary must contain the three boundary references")
    expected_refs = {("33549605", "10.1016/j.jid.2021.01.007"), ("31622353", "10.1371/journal.pone.0223552"), ("41159291", "10.1111/jocd.70510")}
    if {(ref.get("pmid"), ref.get("doi")) for ref in refs if isinstance(ref, dict)} != expected_refs:
        raise ValueError("literature references must match the three declared PMID/DOI pairs")
    if not isinstance(config.get("limitations"), list) or not config["limitations"]:
        raise ValueError("limitations must be a nonempty list")


def _rng(seed: int, stream: int, truth_index: int, system_index: int,
         replicate_index: int | None = None):
    hierarchy = [int(seed), int(stream), int(truth_index), int(system_index)]
    if replicate_index is not None:
        hierarchy.append(int(replicate_index))
    return np.random.default_rng(np.random.SeedSequence(hierarchy))


def _lognormal_effects(rng, specification: dict) -> dict:
    return {name: float(np.exp(rng.normal(0.0, sd))) for name, sd in sorted(specification.items())}


def build_common_draws(config: dict, truth_id: str) -> dict:
    """Return grid-invariant standard-normal and effect draws for one truth case."""
    if truth_id not in TRUTH_IDS:
        raise ValueError(f"unknown truth case {truth_id}")
    truth_index = TRUTH_IDS.index(truth_id)
    system_index = int(config["system"]["system_index"])
    times = np.asarray(config["timepoints_days"], dtype=float)
    noise = config["noise_levels"]
    seed = int(config["seeds"]["master"])
    rho = float(noise["pair_correlation"])
    draws = {}
    for replicate in range(int(config["replicates"])):
        system_effects = _lognormal_effects(
            _rng(seed, STREAM_SYSTEM, truth_index, system_index), noise["system_log_sd"]
        )
        pair_effects = _lognormal_effects(
            _rng(seed, STREAM_PAIR, truth_index, system_index, replicate), noise["pair_log_sd"]
        )
        shared_rng = _rng(seed, STREAM_SHARED_NOISE, truth_index, system_index, replicate)
        shared = {key: shared_rng.normal(size=times.shape) for key in NOISE_KEYS}
        arms = {}
        for arm in ARM_NAMES:
            arm_rng = _rng(seed, ARM_NOISE_STREAM[arm], truth_index, system_index, replicate)
            independent = {key: arm_rng.normal(size=times.shape) for key in NOISE_KEYS}
            noise_z = {
                key: math.sqrt(rho) * shared[key] + math.sqrt(1.0 - rho) * independent[key]
                for key in NOISE_KEYS
            }
            truth = copy.deepcopy(config["truth_cases"][truth_id]["synthetic_ground_truths"][arm])
            for name in set(system_effects) | set(pair_effects):
                if name in truth:
                    truth[name] *= system_effects.get(name, 1.0) * pair_effects.get(name, 1.0)
            simulation = simulate_washout(times, **truth, hill=1.0)
            arms[arm] = {
                "effective_true_parameters": truth,
                "simulation": simulation,
                "noise_z": noise_z,
            }
        draws[replicate] = {
            "system_effects": system_effects,
            "pair_effects": pair_effects,
            "arms": arms,
        }
    return draws


def build_carryover_old_signal(old: np.ndarray, new: np.ndarray, carryover: float,
                               zero_total_threshold: float = 1e-12) -> tuple:
    """Return carryover-heavy fraction and explicit defined mask per timepoint."""
    old = np.asarray(old, dtype=float)
    new = np.asarray(new, dtype=float)
    total = old + new
    defined = total > float(zero_total_threshold)
    signal = np.full(old.shape, np.nan, dtype=float)
    if np.any(defined):
        signal[defined] = (old[defined] + float(carryover) * new[defined]) / total[defined]
    return signal, defined


def _clip_with_flag(values: np.ndarray, low: float, high: float | None) -> tuple[np.ndarray, np.ndarray]:
    if high is None:
        clipped = values < low
        clipped_values = np.clip(values, low, None)
    else:
        clipped = (values < low) | (values > high)
        clipped_values = np.clip(values, low, high)
    return clipped_values, clipped


def build_observation_record(config: dict, draw: dict, arm: str, *, lod: float, loq: float,
                             old_fraction_sd: float, other_readout_multiplier: float,
                             carryover: float) -> dict:
    """Apply grid axes to common draws without resampling any standard normal draw."""
    if arm not in ARM_NAMES:
        raise ValueError(f"unknown arm {arm}")
    lod = _finite_number(lod, "lod", minimum=0.0)
    loq = _finite_number(loq, "loq", minimum=0.0)
    if lod > loq:
        raise ValueError("lod must be <= loq")
    old_fraction_sd = _finite_number(old_fraction_sd, "old_fraction_sd", minimum=0.0)
    multiplier = _finite_number(other_readout_multiplier, "multiplier", positive=True)
    carryover = _finite_number(carryover, "carryover", minimum=0.0)
    if carryover > 1.0:
        raise ValueError("carryover must be <= 1")
    noise = config["noise_levels"]
    obs_rules = config["observation_semantics"]
    arm_draw = draw["arms"][arm]
    simulation = arm_draw["simulation"]
    z = arm_draw["noise_z"]
    total_sd = float(noise["total_sd"]) * multiplier
    compound_sd = float(noise["compound_sd"]) * multiplier
    cell_sd = float(noise["cell_count_sd"]) * multiplier
    raw_cell = 1.0 + cell_sd * z["cell_count"]
    cell_count, cell_clipped = _clip_with_flag(raw_cell, 0.01, None)
    raw_total = simulation["total"] + total_sd * z["total"]
    clipped_total, total_clipped = _clip_with_flag(raw_total, 0.0, None)
    total = clipped_total / cell_count
    raw_compound = simulation["compound"] + compound_sd * z["compound"]
    compound, compound_clipped = _clip_with_flag(raw_compound, 0.0, None)
    signal, defined = build_carryover_old_signal(
        simulation["old"], simulation["new"], carryover,
        float(obs_rules["zero_total_threshold"]),
    )
    inflated_sd = max(old_fraction_sd, 0.5 * loq)
    old_observation = []
    old_preclip = []
    old_status = []
    old_sigma = []
    old_true_signal = []
    old_clipped = []
    for index in range(len(signal)):
        if not bool(defined[index]):
            old_observation.append(None)
            old_preclip.append(None)
            old_status.append("undefined_zero_total")
            old_sigma.append(None)
            old_true_signal.append(None)
            old_clipped.append(False)
            continue
        true_signal = float(signal[index])
        old_true_signal.append(true_signal)
        if true_signal < lod:
            old_observation.append(None)
            old_preclip.append(None)
            old_status.append("below_lod")
            old_sigma.append(None)
            old_clipped.append(False)
        elif true_signal < loq:
            raw = true_signal + inflated_sd * float(z["old_fraction"][index])
            clipped_value, was_clipped = _clip_with_flag(np.asarray([raw]), 0.0, 1.0)
            old_observation.append(float(clipped_value[0]))
            old_preclip.append(float(raw))
            old_status.append("below_loq")
            old_sigma.append(float(inflated_sd))
            old_clipped.append(bool(was_clipped[0]))
        else:
            raw = true_signal + old_fraction_sd * float(z["old_fraction"][index])
            clipped_value, was_clipped = _clip_with_flag(np.asarray([raw]), 0.0, 1.0)
            old_observation.append(float(clipped_value[0]))
            old_preclip.append(float(raw))
            old_status.append("above_loq")
            old_sigma.append(float(old_fraction_sd))
            old_clipped.append(bool(was_clipped[0]))
    total_flags = [bool(flag) for flag in total_clipped]
    compound_flags = [bool(flag) for flag in compound_clipped]
    cell_flags = [bool(flag) for flag in cell_clipped]
    old_flags = [bool(flag) for flag in old_clipped]
    return {
        "time": [float(value) for value in config["timepoints_days"]],
        "total": [float(value) for value in total],
        "compound": [float(value) for value in compound],
        "cell_count": [float(value) for value in cell_count],
        "cell_count_preclip": [float(value) for value in raw_cell],
        "total_preclip": [float(value) for value in raw_total],
        "compound_preclip": [float(value) for value in raw_compound],
        "old_fraction": old_observation,
        "old_fraction_preclip": old_preclip,
        "old_fraction_status": old_status,
        "old_fraction_sigma": old_sigma,
        "old_fraction_true_signal": old_true_signal,
        "old_fraction_clipped": old_flags,
        "clipping": {
            "total_flags": total_flags,
            "compound_flags": compound_flags,
            "cell_count_flags": cell_flags,
            "old_fraction_flags": old_flags,
            "total_timepoints": int(sum(total_flags)),
            "compound_timepoints": int(sum(compound_flags)),
            "cell_count_timepoints": int(sum(cell_flags)),
            "old_fraction_timepoints": int(sum(old_flags)),
            "any_total": bool(any(total_flags)),
            "any_compound": bool(any(compound_flags)),
            "any_cell_count": bool(any(cell_flags)),
            "any_old_fraction": bool(any(old_flags)),
        },
        "lod": lod,
        "loq": loq,
        "old_fraction_sd": old_fraction_sd,
        "below_loq_inflated_sd": float(inflated_sd),
        "other_readout_multiplier": multiplier,
        "carryover": carryover,
    }


def clipping_summary_from_observation(observation: dict) -> dict:
    clipping = observation["clipping"]
    return {
        "total_timepoints": int(clipping["total_timepoints"]),
        "compound_timepoints": int(clipping["compound_timepoints"]),
        "cell_count_timepoints": int(clipping["cell_count_timepoints"]),
        "old_fraction_timepoints": int(clipping["old_fraction_timepoints"]),
        "any_total": bool(clipping["any_total"]),
        "any_compound": bool(clipping["any_compound"]),
        "any_cell_count": bool(clipping["any_cell_count"]),
        "any_old_fraction": bool(clipping["any_old_fraction"]),
    }


def count_observation_statuses(observation: dict) -> dict:
    statuses = observation["old_fraction_status"]
    counts = {status: int(sum(1 for item in statuses if item == status)) for status in OBSERVATION_STATUSES}
    total = len(statuses)
    counted = sum(counts.values())
    if counted != total:
        raise ValueError("observation status count conservation failed")
    clipping = observation["clipping"]
    return {
        "total_old_observations": total,
        "below_lod": counts["below_lod"],
        "below_loq": counts["below_loq"],
        "above_loq": counts["above_loq"],
        "undefined_zero_total": counts["undefined_zero_total"],
        "numeric_old_observations": counts["below_loq"] + counts["above_loq"],
        "clipped_old_fraction_timepoints": int(clipping["old_fraction_timepoints"]),
        "clipped_total_timepoints": int(clipping["total_timepoints"]),
        "clipped_compound_timepoints": int(clipping["compound_timepoints"]),
        "clipped_cell_count_timepoints": int(clipping["cell_count_timepoints"]),
        "status_conserved": counted == total,
    }


def _residual_count(observation: dict) -> int:
    count = len(observation["total"]) + len(observation["compound"])
    count += sum(1 for status in observation["old_fraction_status"] if status != "undefined_zero_total")
    return count


def _predict_heavy_fraction(simulation: dict, carryover: float, zero_total_threshold: float) -> np.ndarray:
    total = simulation["old"] + simulation["new"]
    defined = total > zero_total_threshold
    heavy = np.zeros_like(total)
    if np.any(defined):
        heavy[defined] = (simulation["old"][defined] + carryover * simulation["new"][defined]) / total[defined]
    return heavy


def _residual_vector(params_vector: np.ndarray, config: dict, observation: dict,
                     carryover: float) -> np.ndarray:
    times = np.asarray(observation["time"], dtype=float)
    parameters = {name: float(value) for name, value in zip(PARAM_NAMES, params_vector)}
    settings = config["fit_settings"]
    floor = float(settings["sigma_floor"])
    try:
        simulation = simulate_washout(times, **parameters, hill=1.0)
    except RuntimeError:
        return np.full(_residual_count(observation), 1e6, dtype=float)
    noise = config["noise_levels"]
    multiplier = float(observation["other_readout_multiplier"])
    total_sigma = max(float(noise["total_sd"]) * multiplier, floor)
    compound_sigma = max(float(noise["compound_sd"]) * multiplier, floor)
    residuals = []
    observed_total = np.asarray(observation["total"], dtype=float)
    observed_cell_count = np.asarray(observation["cell_count"], dtype=float)
    residuals.append((observed_total * observed_cell_count - simulation["total"]) / total_sigma)
    residuals.append((np.asarray(observation["compound"], dtype=float) - simulation["compound"]) / compound_sigma)
    heavy_prediction = _predict_heavy_fraction(
        simulation, carryover, float(config["observation_semantics"]["zero_total_threshold"])
    )
    lod = float(observation["lod"])
    loq = float(observation["loq"])
    base_old_sd = float(observation["old_fraction_sd"])
    below_lod_sigma = max(2.0 * base_old_sd, 0.5 * loq, floor)
    for index, status in enumerate(observation["old_fraction_status"]):
        if status == "undefined_zero_total":
            continue
        if status == "below_lod":
            residuals.append(np.asarray([max(0.0, float(heavy_prediction[index]) - lod) / below_lod_sigma]))
        else:
            value = observation["old_fraction"][index]
            sigma = observation["old_fraction_sigma"][index]
            if value is None or sigma is None:
                raise ValueError("numeric old observation status is missing a numeric value or sigma")
            residuals.append(np.asarray([(float(value) - float(heavy_prediction[index])) / max(float(sigma), floor)]))
    return np.concatenate(residuals)


def _derived_day14_recovery(parameters: dict, day: float = 14.0) -> float:
    c0 = float(parameters["c0"])
    k_c = float(parameters["k_c"])
    ic50 = float(parameters["ic50"])
    return 1.0 / (1.0 + (c0 * math.exp(-k_c * day)) / ic50)


def _day14_gradient(parameters: dict, day: float = 14.0) -> np.ndarray:
    c0 = float(parameters["c0"])
    k_c = float(parameters["k_c"])
    ic50 = float(parameters["ic50"])
    compound = c0 * math.exp(-k_c * day)
    q = compound / ic50
    denominator = (1.0 + q) ** 2
    gradient = np.zeros(len(PARAM_NAMES), dtype=float)
    gradient[PARAM_NAMES.index("c0")] = -math.exp(-k_c * day) / (ic50 * denominator)
    gradient[PARAM_NAMES.index("k_c")] = day * compound / (ic50 * denominator)
    gradient[PARAM_NAMES.index("ic50")] = compound / (ic50 ** 2 * denominator)
    return gradient


def classify_fit_status(metrics: dict, config: dict) -> str:
    """Classify a successful covariance fit using declared synthetic cutoffs."""
    cutoffs = config["diagnostic_cutoffs"]
    normalized_widths = [metrics[name]["normalized_ci95_width"] for name in METRIC_NAMES]
    normalized_biases = [metrics[name]["normalized_absolute_bias"] for name in METRIC_NAMES]
    if any(value is None or not math.isfinite(value) for value in normalized_widths + normalized_biases):
        return "not_evaluable_covariance"
    if any(value > float(cutoffs["wide_relative_ci_width_threshold"]) for value in normalized_widths):
        return "practically_non_identifiable_wide_ci"
    if (all(value <= float(cutoffs["narrow_relative_ci_width_threshold"]) for value in normalized_widths)
            and any(
                value > float(cutoffs["bias_relative_threshold"])
                and metrics[name].get("covered_truth") is False
                for name, value in zip(METRIC_NAMES, normalized_biases)
            )):
        return "falsely_precise_narrow_but_biased"
    return "evaluable_descriptively"


def build_metric_record(name: str, estimate: float, truth: float, lower: float,
                        upper: float, normalization_floor: float) -> dict:
    width = float(upper - lower)
    bias = float(estimate - truth)
    absolute_bias = abs(bias)
    denominator = max(abs(float(truth)), float(normalization_floor))
    return {
        "metric": name,
        "estimate": float(estimate),
        "truth": float(truth),
        "ci95_lower": float(lower),
        "ci95_upper": float(upper),
        "ci95_width": width,
        "bias": bias,
        "absolute_bias": absolute_bias,
        "covered_truth": bool(float(lower) <= float(truth) <= float(upper)),
        "normalized_ci95_width": width / denominator,
        "normalized_absolute_bias": absolute_bias / denominator,
        "status": "evaluable_linearized",
    }


def _empty_metric_record(name: str, truth: float) -> dict:
    return {
        "metric": name,
        "estimate": None,
        "truth": float(truth),
        "ci95_lower": None,
        "ci95_upper": None,
        "ci95_width": None,
        "bias": None,
        "absolute_bias": None,
        "covered_truth": None,
        "normalized_ci95_width": None,
        "normalized_absolute_bias": None,
        "status": "not_evaluable",
    }


def fit_observation_record(config: dict, observation: dict, truth_parameters: dict,
                           carryover: float, identifier: dict) -> dict:
    """Fit one arm observation record with explicit bounded/covariance failures."""
    statuses = observation["old_fraction_status"]
    numeric_count = sum(1 for status in statuses if status in NUMERIC_OBSERVATION_STATUSES)
    observation_summary = count_observation_statuses(observation)
    truth_day14 = _derived_day14_recovery(truth_parameters)
    base_record = {
        **identifier,
        "observations": observation,
        "observation_summary": observation_summary,
        "no_numeric_old_observations": numeric_count == 0,
        "all_old_observations_below_lod": bool(statuses) and all(status == "below_lod" for status in statuses),
        "clipping_summary": clipping_summary_from_observation(observation),
        "true_parameters": {name: float(truth_parameters[name]) for name in PARAM_NAMES},
        "true_metrics": {"synthesis_recovery_day_14": truth_day14},
        "fit_attempted": False,
        "fit_summary": None,
        "covariance_status": "not_evaluable",
        "covariance_failure_reason": None,
        "parameters": None,
        "parameter_ci95": None,
        "metrics": {
            "m_old0": _empty_metric_record("m_old0", float(truth_parameters["m_old0"])),
            "m_new0": _empty_metric_record("m_new0", float(truth_parameters["m_new0"])),
            "synthesis_recovery_day_14": _empty_metric_record("synthesis_recovery_day_14", truth_day14),
        },
        "failure": None,
    }

    settings = config["fit_settings"]
    bounds = config["fit_bounds"]
    lower_bounds = np.asarray([bounds[name][0] for name in PARAM_NAMES], dtype=float)
    upper_bounds = np.asarray([bounds[name][1] for name in PARAM_NAMES], dtype=float)
    x0 = np.asarray([config["initial_guess"][name] for name in PARAM_NAMES], dtype=float)
    x0 = np.clip(x0, lower_bounds, upper_bounds)

    def residual(vec):
        return _residual_vector(vec, config, observation, carryover)

    base_record["fit_attempted"] = True
    try:
        result = optimize.least_squares(
            residual, x0, bounds=(lower_bounds, upper_bounds),
            method=settings["method"], max_nfev=int(settings["max_nfev"]),
            jac=settings["jac"],
        )
    except Exception as error:  # explicit fit failure is retained, never imputed
        base_record["status"] = "not_evaluable_fit_failed"
        base_record["failure"] = {"type": type(error).__name__, "message": str(error)}
        return base_record

    params_vector = np.asarray(result.x, dtype=float)
    params = {name: float(value) for name, value in zip(PARAM_NAMES, params_vector)}
    fit_success = (
        bool(result.success)
        and bool(np.all(np.isfinite(params_vector)))
        and bool(np.all(np.isfinite(np.asarray(result.fun, dtype=float))))
        and math.isfinite(float(result.cost))
    )
    base_record["fit_summary"] = {
        "cost": float(result.cost) if math.isfinite(float(result.cost)) else None,
        "nfev": int(result.nfev),
        "njev": None if result.njev is None else int(result.njev),
        "status": int(result.status),
        "message": str(result.message),
        "success": bool(result.success),
        "n_obs": int(result.fun.size),
        "n_param_free": int(np.sum(upper_bounds != lower_bounds)),
        "dof": int(max(1, result.fun.size - int(np.sum(upper_bounds != lower_bounds)))),
    }
    if not fit_success:
        base_record["status"] = "not_evaluable_fit_failed"
        base_record["failure"] = {
            "type": "fit_unsuccessful", "message": str(result.message),
        }
        return base_record

    base_record["parameters"] = params
    dof = max(1, int(result.fun.size - int(np.sum(upper_bounds != lower_bounds))))
    covariance = None
    cov_reason = None
    if result.jac is None:
        cov_reason = "Jacobian unavailable"
    elif not math.isfinite(float(result.cost)) or float(result.cost) <= 0.0:
        cov_reason = "zero or nonfinite fit cost"
    else:
        try:
            jacobian = np.asarray(result.jac, dtype=float)
            if not np.all(np.isfinite(jacobian)):
                cov_reason = "nonfinite Jacobian"
            else:
                jtj = jacobian.T @ jacobian
                if not np.all(np.isfinite(jtj)):
                    cov_reason = "nonfinite J^T J"
                else:
                    condition = float(np.linalg.cond(jtj))
                    if not math.isfinite(condition) or condition >= float(settings["covariance_condition_limit"]):
                        cov_reason = f"J^T J condition number {condition:.3e} at or above limit"
                    else:
                        inverse = np.linalg.inv(jtj)
                        scale = 2.0 * float(result.cost) / float(dof)
                        candidate = scale * inverse
                        if not np.all(np.isfinite(candidate)) or np.any(np.diag(candidate) <= 0.0):
                            cov_reason = "nonfinite or nonpositive covariance diagonal"
                        else:
                            covariance = candidate
        except (np.linalg.LinAlgError, ValueError, FloatingPointError) as error:
            cov_reason = f"covariance failure: {error}"
    if covariance is None:
        base_record["status"] = "not_evaluable_covariance"
        base_record["covariance_failure_reason"] = cov_reason or "covariance failure"
        base_record["failure"] = {"type": "covariance_failure", "message": base_record["covariance_failure_reason"]}
        return base_record

    base_record["covariance_status"] = "evaluable_linearized"
    z95 = float(settings["z_95"])
    stderr = np.sqrt(np.diag(covariance))
    parameter_ci95 = {}
    for index, name in enumerate(PARAM_NAMES):
        parameter_ci95[name] = {
            "lower": float(params[name] - z95 * stderr[index]),
            "upper": float(params[name] + z95 * stderr[index]),
        }
    base_record["parameter_ci95"] = parameter_ci95
    floor = float(config["diagnostic_cutoffs"]["normalization_floor"])
    metrics = {}
    for name in ("m_old0", "m_new0"):
        index = PARAM_NAMES.index(name)
        metrics[name] = build_metric_record(
            name, params[name], float(truth_parameters[name]),
            float(params[name] - z95 * stderr[index]),
            float(params[name] + z95 * stderr[index]), floor,
        )
    day14_value = _derived_day14_recovery(params)
    gradient = _day14_gradient(params)
    variance = float(gradient @ covariance @ gradient)
    if not math.isfinite(variance) or variance < -1e-12:
        base_record["status"] = "not_evaluable_covariance"
        base_record["covariance_status"] = "not_evaluable"
        base_record["covariance_failure_reason"] = "nonfinite or negative day-14 delta-method variance"
        base_record["failure"] = {
            "type": "covariance_failure",
            "message": base_record["covariance_failure_reason"],
        }
        return base_record
    day14_se = math.sqrt(max(0.0, variance))
    metrics["synthesis_recovery_day_14"] = build_metric_record(
        "synthesis_recovery_day_14", day14_value, truth_day14,
        day14_value - z95 * day14_se, day14_value + z95 * day14_se, floor,
    )
    base_record["metrics"] = metrics
    base_record["status"] = classify_fit_status(metrics, config)
    return base_record


def cell_id_for(truth_id: str, pair_id: str, old_fraction_sd: float,
                multiplier: float, carryover: float) -> str:
    return (
        f"{truth_id}__{pair_id}__sd_{old_fraction_sd:.3f}__"
        f"mult_{multiplier:g}__carry_{carryover:.2f}"
    )


def grid_cells(config: dict) -> list[dict]:
    """Return the exact Cartesian grid axis cells in deterministic order."""
    cells = []
    axes = config["grid_axes"]
    for truth_id in TRUTH_IDS:
        for pair in axes["lod_loq_pairs"]:
            for old_sd in axes["old_fraction_sd"]:
                for multiplier in axes["other_readout_multiplier"]:
                    for carryover in axes["carryover"]:
                        cells.append({
                            "cell_id": cell_id_for(truth_id, pair["id"], old_sd, multiplier, carryover),
                            "truth_case": truth_id,
                            "lod_loq_id": pair["id"],
                            "lod": float(pair["lod"]),
                            "loq": float(pair["loq"]),
                            "proposed_gate_0_10_reference_coordinate": bool(pair["proposed_gate_0_10_reference_coordinate"]),
                            "old_fraction_sd": float(old_sd),
                            "other_readout_multiplier": float(multiplier),
                            "carryover": float(carryover),
                        })
    identifiers = [cell["cell_id"] for cell in cells]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("grid cell identifiers are not unique")
    return cells


def descriptive_fraction(count: int, total: int, not_evaluable: int = 0) -> dict:
    _positive_int(count, "count", allow_zero=True)
    _positive_int(total, "total", allow_zero=True)
    _positive_int(not_evaluable, "not_evaluable", allow_zero=True)
    if count > total:
        raise ValueError("count cannot exceed total")
    return {
        "count": int(count),
        "total": int(total),
        "not_evaluable": int(not_evaluable),
        "fraction": (count / total) if total else None,
        "status": "evaluable" if total else "not_evaluable_zero_denominator",
        "interpretation": "descriptive_count_within_declared_stratum_not_a_probability_or_independent_bernoulli_estimate",
    }


def _median_or_none(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.median(np.asarray(values, dtype=float)))


def _arm_metric_summary(fits: list[dict], metric: str) -> dict:
    widths = []
    biases = []
    absolute_biases = []
    covered = 0
    finite_intervals = 0
    for fit in fits:
        entry = fit["metrics"][metric]
        if entry["ci95_width"] is None or entry["ci95_lower"] is None or entry["ci95_upper"] is None:
            continue
        if not (math.isfinite(entry["ci95_width"]) and math.isfinite(entry["ci95_lower"])
                and math.isfinite(entry["ci95_upper"]) and math.isfinite(entry["bias"])):
            continue
        finite_intervals += 1
        widths.append(float(entry["ci95_width"]))
        biases.append(float(entry["bias"]))
        absolute_biases.append(float(entry["absolute_bias"]))
        if entry["covered_truth"] is True:
            covered += 1
    return {
        "metric": metric,
        "n_fits": len(fits),
        "n_evaluable_intervals": finite_intervals,
        "median_ci95_width": _median_or_none(widths),
        "median_bias": _median_or_none(biases),
        "median_absolute_bias": _median_or_none(absolute_biases),
        "coverage": descriptive_fraction(covered, finite_intervals, len(fits) - finite_intervals),
        "reference_relative_width_ratio": None,
        "status": "evaluable_descriptively" if finite_intervals else "not_evaluable_no_finite_intervals",
    }


def _aggregate_censor_counts(fits: list[dict]) -> dict:
    observation_keys = (
        "total_old_observations", "below_lod", "below_loq", "above_loq",
        "undefined_zero_total", "numeric_old_observations",
        "clipped_old_fraction_timepoints", "clipped_total_timepoints",
        "clipped_compound_timepoints", "clipped_cell_count_timepoints",
    )
    fit_clip_keys = {
        "fits_with_any_clipped_old_fraction": "any_old_fraction",
        "fits_with_any_clipped_total": "any_total",
        "fits_with_any_clipped_compound": "any_compound",
        "fits_with_any_clipped_cell_count": "any_cell_count",
    }
    totals = {key: 0 for key in observation_keys}
    totals.update({key: 0 for key in fit_clip_keys})
    for fit in fits:
        summary = fit["observation_summary"]
        for key in observation_keys:
            totals[key] += int(summary[key])
        clipping = fit["clipping_summary"]
        for key, source in fit_clip_keys.items():
            totals[key] += int(bool(clipping[source]))
    totals["status_conserved"] = (
        totals["below_lod"] + totals["below_loq"] + totals["above_loq"]
        + totals["undefined_zero_total"] == totals["total_old_observations"]
    )
    if not totals["status_conserved"]:
        raise ValueError("aggregated censoring status count conservation failed")
    return totals


def summarize_cell(cell: dict, fits: list[dict]) -> dict:
    status_counts = {status: int(sum(1 for fit in fits if fit["status"] == status)) for status in FIT_STATUSES}
    if sum(status_counts.values()) != len(fits):
        raise ValueError("cell fit status count conservation failed")
    per_arm = {}
    for arm in ARM_NAMES:
        arm_fits = [fit for fit in fits if fit["arm"] == arm]
        per_arm[arm] = {
            "n_fits": len(arm_fits),
            "status_counts": {status: int(sum(1 for fit in arm_fits if fit["status"] == status)) for status in FIT_STATUSES},
            "n_no_numeric_old_fits": int(sum(1 for fit in arm_fits if fit["no_numeric_old_observations"])),
            "n_all_below_lod_fits": int(sum(1 for fit in arm_fits if fit["all_old_observations_below_lod"])),
            "censoring_counts": _aggregate_censor_counts(arm_fits),
            "metrics": {metric: _arm_metric_summary(arm_fits, metric) for metric in METRIC_NAMES},
        }
    return {
        "fit_status_counts": status_counts,
        "n_fits": len(fits),
        "n_fit_failed": sum(count for status, count in status_counts.items() if status == "not_evaluable_fit_failed"),
        "n_covariance_failed": sum(count for status, count in status_counts.items() if status == "not_evaluable_covariance"),
        "n_no_numeric_old_fits": int(sum(1 for fit in fits if fit["no_numeric_old_observations"])),
        "n_all_below_lod_fits": int(sum(1 for fit in fits if fit["all_old_observations_below_lod"])),
        "censoring_counts": _aggregate_censor_counts(fits),
        "per_arm": per_arm,
        "reference_relative_width_ratios": {arm: {metric: None for metric in METRIC_NAMES} for arm in ARM_NAMES},
    }


def _cell_matches_axes(cell: dict, reference: dict, axes: dict) -> bool:
    pairs = axes["lod_loq_pairs"]
    matching_pairs = [
        pair for pair in pairs
        if math.isclose(pair["lod"], reference["lod"], abs_tol=1e-12)
        and math.isclose(pair["loq"], reference["loq"], abs_tol=1e-12)
    ]
    return (
        len(matching_pairs) == 1 and cell["lod_loq_id"] == matching_pairs[0]["id"]
        and math.isclose(cell["old_fraction_sd"], reference["old_fraction_sd"], abs_tol=1e-12)
        and math.isclose(cell["other_readout_multiplier"], reference["other_readout_multiplier"], abs_tol=1e-12)
        and math.isclose(cell["carryover"], reference["carryover"], abs_tol=1e-12)
    )


def _annotate_reference_ratios(cells: list[dict], config: dict) -> dict:
    reference_ids = {}
    axes = config["grid_axes"]
    for truth_id in TRUTH_IDS:
        matches = [
            cell for cell in cells if cell["truth_case"] == truth_id
            and _cell_matches_axes(cell, config["reference_cell"], axes)
        ]
        if len(matches) != 1:
            raise ValueError(f"expected exactly one reference cell for {truth_id}, found {len(matches)}")
        reference = matches[0]
        reference_ids[truth_id] = reference["cell_id"]
        reference_summary = reference["summary"]["per_arm"]
        for cell in cells:
            if cell["truth_case"] != truth_id:
                continue
            ratios = cell["summary"]["reference_relative_width_ratios"]
            for arm in ARM_NAMES:
                for metric in METRIC_NAMES:
                    current = cell["summary"]["per_arm"][arm]["metrics"][metric]
                    reference_entry = reference_summary[arm]["metrics"][metric]
                    width = current["median_ci95_width"]
                    reference_width = reference_entry["median_ci95_width"]
                    if (current["n_evaluable_intervals"] == 0 or width is None
                            or reference_width is None or reference_width <= 0.0):
                        ratio = None
                    else:
                        ratio = float(width / reference_width)
                    current["reference_relative_width_ratio"] = ratio
                    ratios[arm][metric] = ratio
    return reference_ids


def _first_crossing(cells: list[dict], axis_key: str, levels: list, condition) -> dict:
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


def summarize_truth_case(truth_id: str, cells: list[dict], config: dict,
                         reference_cell_id: str, reference_truth_slice: list[dict]) -> dict:
    truth_cells = [cell for cell in cells if cell["truth_case"] == truth_id]
    fits = [fit for cell in truth_cells for fit in cell["fits"]]
    status_counts = {status: int(sum(1 for fit in fits if fit["status"] == status)) for status in FIT_STATUSES}
    if sum(status_counts.values()) != len(fits):
        raise ValueError("truth-case fit status count conservation failed")
    axes = config["grid_axes"]
    levels = {
        "lod_loq_id": [pair["id"] for pair in axes["lod_loq_pairs"]],
        "old_fraction_sd": [float(v) for v in axes["old_fraction_sd"]],
        "other_readout_multiplier": [float(v) for v in axes["other_readout_multiplier"]],
        "carryover": [float(v) for v in axes["carryover"]],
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
            crossings[axis_key][condition_name] = _first_crossing(
                truth_cells, axis_key, axis_levels, condition
            )
    false_precision_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "falsely_precise_narrow_but_biased" for fit in cell["fits"])
    })
    wide_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "practically_non_identifiable_wide_ci" for fit in cell["fits"])
    })
    no_numeric_old_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["no_numeric_old_observations"] for fit in cell["fits"])
    })
    all_below_lod_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["all_old_observations_below_lod"] for fit in cell["fits"])
    })
    fit_failed_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "not_evaluable_fit_failed" for fit in cell["fits"])
    })
    covariance_failed_ids = sorted({
        cell["cell_id"] for cell in truth_cells
        if any(fit["status"] == "not_evaluable_covariance" for fit in cell["fits"])
    })
    proposed_cells = [
        cell for cell in truth_cells
        if math.isclose(cell["lod"], 0.10, abs_tol=1e-12) and math.isclose(cell["loq"], 0.20, abs_tol=1e-12)
    ]
    proposed_fits = [fit for cell in proposed_cells for fit in cell["fits"]]
    proposed_status = {
        status: int(sum(1 for fit in proposed_fits if fit["status"] == status)) for status in FIT_STATUSES
    }
    return {
        "truth_case": truth_id,
        "n_cells": len(truth_cells),
        "n_arm_fits": len(fits),
        "n_old_observations": int(sum(fit["observation_summary"]["total_old_observations"] for fit in fits)),
        "arm_fit_status_counts": status_counts,
        "cell_outcome_counts": {
            "cells_with_any_non_evaluable_fit": sum(
                1 for cell in truth_cells
                if any(fit["status"].startswith("not_evaluable") for fit in cell["fits"])
            ),
            "cells_with_any_wide_ci_fit": len(wide_ids),
            "cells_with_any_false_precision_fit": len(false_precision_ids),
            "cells_with_all_fits_evaluable_descriptively": sum(
                1 for cell in truth_cells
                if all(fit["status"] == "evaluable_descriptively" for fit in cell["fits"])
            ),
            "cells_with_any_no_numeric_old_fit": len(no_numeric_old_ids),
            "cells_with_any_all_below_lod_fit": len(all_below_lod_ids),
        },
        "censoring_counts": _aggregate_censor_counts(fits),
        "fit_failures": int(status_counts["not_evaluable_fit_failed"]),
        "covariance_failures": int(status_counts["not_evaluable_covariance"]),
        "no_numeric_old_fits": int(sum(1 for fit in fits if fit["no_numeric_old_observations"])),
        "all_below_lod_fits": int(sum(1 for fit in fits if fit["all_old_observations_below_lod"])),
        "false_precision_cell_ids": false_precision_ids,
        "wide_ci_cell_ids": wide_ids,
        "no_numeric_old_cell_ids": no_numeric_old_ids,
        "all_below_lod_cell_ids": all_below_lod_ids,
        "fit_failed_cell_ids": fit_failed_ids,
        "covariance_failed_cell_ids": covariance_failed_ids,
        "first_grid_crossings": crossings,
        "reference_cell_id": reference_cell_id,
        "lod_slice_at_reference_other_axes": reference_truth_slice,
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


def _reference_lod_slice(cells: list[dict], truth_id: str, config: dict) -> list[dict]:
    reference = config["reference_cell"]
    axes = config["grid_axes"]
    slice_rows = []
    for pair in axes["lod_loq_pairs"]:
        matching = [
            cell for cell in cells if cell["truth_case"] == truth_id
            and cell["lod_loq_id"] == pair["id"]
            and math.isclose(cell["old_fraction_sd"], reference["old_fraction_sd"], abs_tol=1e-12)
            and math.isclose(cell["other_readout_multiplier"], reference["other_readout_multiplier"], abs_tol=1e-12)
            and math.isclose(cell["carryover"], reference["carryover"], abs_tol=1e-12)
        ]
        fits = [fit for cell in matching for fit in cell["fits"]]
        slice_rows.append({
            "lod_loq_id": pair["id"],
            "lod": float(pair["lod"]),
            "loq": float(pair["loq"]),
            "cell_id": matching[0]["cell_id"] if len(matching) == 1 else None,
            "n_fits": len(fits),
            "fit_status_counts": {
                status: int(sum(1 for fit in fits if fit["status"] == status)) for status in FIT_STATUSES
            },
            "n_evaluable_intervals_m_old0": int(sum(
                1 for fit in fits if fit["metrics"]["m_old0"]["ci95_width"] is not None
            )),
            "median_ci95_width_m_old0": _median_or_none([
                float(fit["metrics"]["m_old0"]["ci95_width"]) for fit in fits
                if fit["metrics"]["m_old0"]["ci95_width"] is not None
            ]),
            "median_ci95_width_synthesis_recovery_day_14": _median_or_none([
                float(fit["metrics"]["synthesis_recovery_day_14"]["ci95_width"]) for fit in fits
                if fit["metrics"]["synthesis_recovery_day_14"]["ci95_width"] is not None
            ]),
        })
    return slice_rows


def execute_sweep(config: dict) -> dict:
    """Run the full Cartesian grid separately per truth case without cross-truth pooling."""
    validate_identifiability_assumptions(config)
    axes = config["grid_axes"]
    cells = []
    for truth_id in TRUTH_IDS:
        draws = build_common_draws(config, truth_id)
        truth_cells = [cell for cell in grid_cells(config) if cell["truth_case"] == truth_id]
        for cell_axes in truth_cells:
            arm_fits = []
            for arm in ARM_NAMES:
                for replicate in range(int(config["replicates"])):
                    draw = draws[replicate]
                    observation = build_observation_record(
                        config, draw, arm,
                        lod=cell_axes["lod"], loq=cell_axes["loq"],
                        old_fraction_sd=cell_axes["old_fraction_sd"],
                        other_readout_multiplier=cell_axes["other_readout_multiplier"],
                        carryover=cell_axes["carryover"],
                    )
                    truth_parameters = draw["arms"][arm]["effective_true_parameters"]
                    fit = fit_observation_record(
                        config, observation, truth_parameters, cell_axes["carryover"],
                        identifier={
                            "cell_id": cell_axes["cell_id"],
                            "truth_case": truth_id,
                            "arm": arm,
                            "system": config["system"]["name"],
                            "replicate": int(replicate),
                            "lod_loq_id": cell_axes["lod_loq_id"],
                            "lod": cell_axes["lod"],
                            "loq": cell_axes["loq"],
                            "old_fraction_sd": cell_axes["old_fraction_sd"],
                            "other_readout_multiplier": cell_axes["other_readout_multiplier"],
                            "carryover": cell_axes["carryover"],
                            "effects": {
                                "system": draw["system_effects"],
                                "pair": draw["pair_effects"],
                            },
                        },
                    )
                    fit["replicate"] = int(replicate)
                    arm_fits.append(fit)
            cell = dict(cell_axes)
            cell["fits"] = arm_fits
            cell["summary"] = summarize_cell(cell, arm_fits)
            cells.append(cell)
        # Keep cells ordered by truth case and full grid order.
        del draws
    reference_ids = _annotate_reference_ratios(cells, config)
    truth_summaries = {}
    for truth_id in TRUTH_IDS:
        truth_summaries[truth_id] = summarize_truth_case(
            truth_id, cells, config, reference_ids[truth_id],
            _reference_lod_slice(cells, truth_id, config),
        )
    n_cells = len(cells)
    n_fits = sum(len(cell["fits"]) for cell in cells)
    boundary = copy.deepcopy(config["claim_boundary"])
    results = {
        "schema_version": "washout-identifiability-sweep/1",
        "date": config["date"],
        "data_kind": config["data_kind"],
        "calibration_status": config["calibration_status"],
        "claim_boundary": boundary,
        **boundary,
        "description": config["description"],
        "arms": list(ARM_NAMES),
        "system": copy.deepcopy(config["system"]),
        "replicates": int(config["replicates"]),
        "timepoints_days": list(config["timepoints_days"]),
        "truth_case_order": list(TRUTH_IDS),
        "truth_cases": copy.deepcopy(config["truth_cases"]),
        "grid_axes": copy.deepcopy(config["grid_axes"]),
        "reference_cell": copy.deepcopy(config["reference_cell"]),
        "proposed_reference_coordinate": copy.deepcopy(config["proposed_reference_coordinate"]),
        "reference_cell_ids": reference_ids,
        "seeds": copy.deepcopy(config["seeds"]),
        "noise_levels": copy.deepcopy(config["noise_levels"]),
        "observation_semantics": copy.deepcopy(config["observation_semantics"]),
        "fit_settings": copy.deepcopy(config["fit_settings"]),
        "diagnostic_cutoffs": copy.deepcopy(config["diagnostic_cutoffs"]),
        "literature_boundary": copy.deepcopy(config["literature_boundary"]),
        "limitations": copy.deepcopy(config["limitations"]),
        "grid": {
            "n_truth_cases": len(TRUTH_IDS),
            "n_lod_loq_pairs": len(axes["lod_loq_pairs"]),
            "n_old_fraction_sd": len(axes["old_fraction_sd"]),
            "n_other_readout_multipliers": len(axes["other_readout_multiplier"]),
            "n_carryover": len(axes["carryover"]),
            "n_cells": n_cells,
            "n_arms": len(ARM_NAMES),
            "n_replicates": int(config["replicates"]),
            "fits_per_cell": len(ARM_NAMES) * int(config["replicates"]),
            "n_arm_fits": n_fits,
            "exact_cartesian": n_cells == (
                len(TRUTH_IDS) * len(axes["lod_loq_pairs"]) * len(axes["old_fraction_sd"])
                * len(axes["other_readout_multiplier"]) * len(axes["carryover"])
            ),
        },
        "cross_truth_pooling_performed": False,
        "inference_scope": "descriptive_within_truth_case_and_cell_only; cells_are_not_probability_samples",
        "cells": cells,
        "truth_case_summaries": truth_summaries,
    }
    return results


def json_safe(value: Any, path: str = "results") -> tuple[Any, list[dict]]:
    """Convert NumPy/scalars and replace nonfinite floats with null plus statuses."""
    statuses: list[dict] = []

    def convert(item, location):
        if isinstance(item, np.generic):
            item = item.item()
        if isinstance(item, dict):
            return {str(key): convert(child, f"{location}.{key}") for key, child in item.items()}
        if isinstance(item, (list, tuple)):
            return [convert(child, f"{location}[{index}]") for index, child in enumerate(item)]
        if isinstance(item, float) and not math.isfinite(item):
            statuses.append({"path": location, "status": "null_because_not_evaluable_nonfinite"})
            return None
        return item

    return convert(value, path), statuses
