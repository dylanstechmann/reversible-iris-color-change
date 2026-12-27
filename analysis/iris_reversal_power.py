#!/usr/bin/env python3
"""Deterministic donor-level paired power/MDE and reversal decision-rule module."""
from __future__ import annotations

import json
import math
import re
import unicodedata
from pathlib import Path
from statistics import NormalDist
from typing import Any, Iterable, Mapping, Sequence

CATEGORIES = (
    "attenuation_only",
    "reversible_net_reduction",
    "partially_reversible_net_reduction",
    "persistent_net_reduction",
    "indeterminate",
)
THRESHOLD_KEYS = (
    "eot_meaningful_reduction",
    "washout_meaningful_reduction",
    "eot_no_reduction_equivalence_margin",
    "washout_equivalence_margin",
    "recovery_meaningful_threshold",
    "synthesis_meaningful_lower",
)
REQUIRED_GATES = (
    "positive_control",
    "viability",
    "loq",
    "assay",
)
FORBIDDEN_PRIMARY_METRICS = (
    "DeltaE00",
    "deltaE00",
    "delta-e00",
    "delta_e00",
    "delta_e_00",
    "delta e00",
    "ΔE00",
    "ΔE_00",
    "∆E00",
    "dE00",
    "dE_00",
    "DeltaE2000",
    "ΔE2000",
    "∆E2000",
    "CIEDE2000",
    "deltaé00",
    "DeltaE76",
    "DeltaE94",
    "unsigned_DeltaE00",
    "color_difference_unsigned",
)
UNSIGNED_COLOR_DIFFERENCE_RE = re.compile(
    r"(?:^|_)(?:(?:ciede|delta)_?e(?:_?(?:00|76|94|2000))?|d_?e_?(?:00|76|94|2000)|(?:ciede|cie)_?(?:00|76|94|2000)|e_?(?:00|76|94|2000)|ciede)(?:_|$)"
)
GATE_TIMEPOINTS = ("baseline", "end_of_exposure", "washout")
PUBLISHED_FLOAT_DECIMALS = 4
PUBLISHED_FLOAT_TOLERANCE = 0.5 * 10.0 ** (-PUBLISHED_FLOAT_DECIMALS)
RECOVERY_IDENTITY_ABS_TOL = 1e-6
RECOVERY_IDENTITY_REL_TOL = 1e-9
TOST_CONSISTENCY_ABS_TOL = 1e-6
TOST_CONSISTENCY_REL_TOL = 1e-9
RULE_SCHEMA = "reversible-iris-color-change/reversal-decision-rule/1"
PAYLOAD_SCHEMA = "reversible-iris-color-change/reversal-decision-input/1"


class RuleValidationError(ValueError):
    """Raised when the machine-readable decision rule is structurally invalid."""


def normalize_metric_name(metric: Any) -> str:
    if not isinstance(metric, str):
        return ""
    text = unicodedata.normalize("NFKD", metric)
    text = "".join(ch for ch in text if not unicodedata.combining(ch))
    text = text.replace("Δ", "delta").replace("δ", "delta").replace("∆", "delta")
    return re.sub(r"[^a-z0-9]+", "", text.lower())


def _tokenize_metric_name(metric: Any) -> str:
    if not isinstance(metric, str):
        return ""
    text = unicodedata.normalize("NFKD", metric)
    text = "".join(ch for ch in text if not unicodedata.combining(ch))
    text = text.replace("Δ", "_delta_").replace("δ", "_delta_").replace("∆", "_delta_")
    text = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", text)
    text = re.sub(r"(?<=[A-Z])(?=[A-Z][a-z])", "_", text)
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def is_unsigned_color_difference_metric(metric: Any) -> bool:
    normalized = normalize_metric_name(metric)
    if not normalized:
        return False
    tokenized = _tokenize_metric_name(metric)
    if UNSIGNED_COLOR_DIFFERENCE_RE.search(tokenized):
        return True
    if "deltae" in normalized or "ciede" in normalized:
        return True
    if "unsigned" in tokenized and "color" in tokenized and "difference" in tokenized:
        return True
    return normalized in {
        normalize_metric_name(item) for item in FORBIDDEN_PRIMARY_METRICS
    }


def round_published(value: float, decimals: int = PUBLISHED_FLOAT_DECIMALS) -> float:
    rounded = float(round(float(value), decimals))
    return 0.0 if rounded == 0.0 else rounded


def _require_positive_finite(name: str, value: Any) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite positive number")
    number = float(value)
    if not math.isfinite(number) or number <= 0.0:
        raise ValueError(f"{name} must be a finite positive number")
    return number


def _require_finite(name: str, value: Any) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{name} must be a finite number")
    return number


def _require_donor_n(n: int) -> int:
    if isinstance(n, bool) or not isinstance(n, int) or n < 2:
        raise ValueError("n must be an integer donor count >= 2 for a paired contrast")
    return n


def z_critical_two_sided(alpha: float) -> float:
    alpha = _require_positive_finite("alpha", alpha)
    if alpha >= 1.0:
        raise ValueError("alpha must be in (0, 1)")
    return NormalDist().inv_cdf(1.0 - alpha / 2.0)


def z_power(power: float) -> float:
    power = _require_positive_finite("power", power)
    if power >= 1.0:
        raise ValueError("power must be in (0, 1)")
    return NormalDist().inv_cdf(power)


def normal_mde(sigma_d: float, n: int, alpha: float, power: float) -> float:
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    n = _require_donor_n(n)
    return (z_critical_two_sided(alpha) + z_power(power)) * sigma_d / math.sqrt(n)


def _ceil_tolerant(value: float, rel_tol: float = 1e-9) -> int:
    nearest = round(value)
    if abs(value - nearest) <= rel_tol * max(1.0, abs(value)):
        return int(nearest)
    return int(math.ceil(value))


def normal_sample_size(sigma_d: float, delta: float, alpha: float, power: float) -> int:
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    delta = _require_positive_finite("delta", delta)
    raw = ((z_critical_two_sided(alpha) + z_power(power)) * sigma_d / delta) ** 2
    return max(2, _ceil_tolerant(raw))


def normal_power_for_delta(delta: float, sigma_d: float, n: int, alpha: float) -> float:
    delta = _require_finite("delta", delta)
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    n = _require_donor_n(n)
    ncp = delta * math.sqrt(n) / sigma_d
    zcrit = z_critical_two_sided(alpha)
    dist = NormalDist()
    return dist.cdf(ncp - zcrit) + dist.cdf(-ncp - zcrit)


def log_ratio_r(baseline: float, post: float) -> float:
    baseline = _require_positive_finite("baseline", baseline)
    post = _require_positive_finite("post", post)
    return 100.0 * math.log(baseline / post)


def conventional_reduction_from_r(r: float) -> float:
    r = _require_finite("r", r)
    return 100.0 * (1.0 - math.exp(-r / 100.0))


def vehicle_adjusted_log_ratio_reduction(
    baseline_treated: float,
    post_treated: float,
    baseline_vehicle: float,
    post_vehicle: float,
) -> float:
    return log_ratio_r(baseline_treated, post_treated) - log_ratio_r(baseline_vehicle, post_vehicle)


def mde_to_conventional_reduction(mde_r: float) -> float:
    return conventional_reduction_from_r(mde_r)


def scipy_available() -> bool:
    try:
        import scipy.stats  # noqa: F401
    except Exception:
        return False
    return True


def _scipy_stats():
    if not scipy_available():
        return None
    from scipy import stats

    return stats


def exact_noncentral_t_power(n: int, delta: float, sigma_d: float, alpha: float) -> float:
    stats = _scipy_stats()
    if stats is None:
        raise RuntimeError("SciPy is not available for exact noncentral-t calculations")
    n = _require_donor_n(n)
    delta = _require_finite("delta", delta)
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    alpha = _require_positive_finite("alpha", alpha)
    if alpha >= 1.0:
        raise ValueError("alpha must be in (0, 1)")
    df = n - 1
    ncp = delta * math.sqrt(n) / sigma_d
    crit = float(stats.t.ppf(1.0 - alpha / 2.0, df))
    upper = float(stats.nct.sf(crit, df, ncp))
    if not math.isfinite(upper):
        upper = float(1.0 - stats.nct.cdf(crit, df, ncp))
    lower = float(stats.nct.cdf(-crit, df, ncp))
    if not math.isfinite(lower):
        lower = 0.0
    return max(0.0, min(1.0, upper + lower))


def exact_noncentral_t_mde(sigma_d: float, n: int, alpha: float, power: float) -> float:
    if _scipy_stats() is None:
        raise RuntimeError("SciPy is not available for exact noncentral-t calculations")
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    n = _require_donor_n(n)
    alpha = _require_positive_finite("alpha", alpha)
    power = _require_positive_finite("power", power)
    if alpha >= 1.0 or power >= 1.0:
        raise ValueError("alpha and power must be in (0, 1)")
    if power <= alpha:
        raise ValueError("power must exceed the two-sided alpha level")

    # Solve in dimensionless standardized effect units (delta / sigma_d) so brentq tolerances are scale-invariant.
    def objective(standardized_delta: float) -> float:
        return exact_noncentral_t_power(n, standardized_delta, 1.0, alpha) - power

    upper = normal_mde(1.0, n, alpha, power) * 2.0 + 1.0
    max_doublings = 100
    doublings = 0
    while True:
        if not math.isfinite(upper):
            raise ValueError("exact noncentral-t MDE upper bracket overflowed to non-finite value")
        val = objective(upper)
        if not math.isfinite(val):
            raise ValueError("exact noncentral-t MDE objective became non-finite")
        if val >= 0.0:
            break
        doublings += 1
        if doublings > max_doublings:
            raise ValueError("exact noncentral-t MDE failed to bracket target power within max doublings")
        upper *= 2.0
    from scipy import optimize

    standardized_mde = float(optimize.brentq(objective, 0.0, upper, xtol=1e-12, rtol=1e-12, maxiter=500))
    return standardized_mde * sigma_d


def exact_noncentral_t_sample_size(
    sigma_d: float,
    delta: float,
    alpha: float,
    power: float,
    max_n: int = 100000,
) -> int:
    if not scipy_available():
        raise RuntimeError("SciPy is not available for exact noncentral-t calculations")
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    delta = _require_positive_finite("delta", delta)
    alpha = _require_positive_finite("alpha", alpha)
    power = _require_positive_finite("power", power)
    if alpha >= 1.0 or power >= 1.0:
        raise ValueError("alpha and power must be in (0, 1)")
    if power <= alpha:
        raise ValueError("power must exceed the two-sided alpha level")
    lo, hi = 2, max(2, normal_sample_size(sigma_d, delta, alpha, power))
    while exact_noncentral_t_power(hi, delta, sigma_d, alpha) < power:
        lo = hi + 1
        hi *= 2
        if hi > max_n:
            raise ValueError("required donor count exceeds max_n")
    while lo < hi:
        mid = (lo + hi) // 2
        if exact_noncentral_t_power(mid, delta, sigma_d, alpha) >= power:
            hi = mid
        else:
            lo = mid + 1
    return lo


def tost_equivalence_power_approx(
    n: int,
    sigma_d: float,
    margin: float,
    alpha: float,
    mu: float = 0.0,
) -> float:
    n = _require_donor_n(n)
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    margin = _require_positive_finite("margin", margin)
    alpha = _require_positive_finite("alpha", alpha)
    if alpha >= 0.5:
        raise ValueError("TOST one-sided alpha must be in (0, 0.5)")
    mu = _require_finite("mu", mu)
    sd = sigma_d / math.sqrt(n)
    z = NormalDist().inv_cdf(1.0 - alpha)
    lower = -margin + z * sd
    upper = margin - z * sd
    if upper <= lower:
        return 0.0
    dist = NormalDist()
    return max(0.0, min(1.0, dist.cdf((upper - mu) / sd) - dist.cdf((lower - mu) / sd)))


def tost_min_n_approx(
    sigma_d: float,
    margin: float,
    alpha: float,
    power: float,
    mu: float = 0.0,
    max_n: int = 100000,
) -> int:
    sigma_d = _require_positive_finite("sigma_d", sigma_d)
    margin = _require_positive_finite("margin", margin)
    alpha = _require_positive_finite("alpha", alpha)
    power = _require_positive_finite("power", power)
    if power >= 1.0:
        raise ValueError("power must be in (0, 1)")
    for n in range(2, max_n + 1):
        if tost_equivalence_power_approx(n, sigma_d, margin, alpha, mu=mu) >= power:
            return n
    raise ValueError("required donor count exceeds max_n")


def validate_donor_pairs(rows: Sequence[Mapping[str, Any]], donor_key: str = "donor_id") -> list[str]:
    donors: list[str] = []
    seen: set[str] = set()
    for index, row in enumerate(rows):
        if not isinstance(row, Mapping):
            raise ValueError(f"row {index} must be a mapping")
        donor = row.get(donor_key)
        if not isinstance(donor, str) or not donor:
            raise ValueError(f"row {index} missing non-empty {donor_key}")
        if donor in seen:
            raise ValueError(
                f"duplicate donor {donor!r}; aggregate technical replicates to one donor-level "
                "paired contrast before counting donor n"
            )
        seen.add(donor)
        donors.append(donor)
    return donors


def build_sensitivity_grid(
    donors: Iterable[int],
    paired_sds: Iterable[float],
    alpha: float,
    power: float,
    unit_label: str = "log-ratio reduction units (r = 100 ln(baseline/post))",
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for donor_count in donors:
        donor_count = _require_donor_n(int(donor_count))
        for sd in paired_sds:
            sd_value = _require_positive_finite("paired_sd", sd)
            approx_mde = normal_mde(sd_value, donor_count, alpha, power)
            row: dict[str, Any] = {
                "donors": donor_count,
                "paired_sd": sd_value,
                "unit": unit_label,
                "normal_approx_mde": round_published(approx_mde),
                "normal_approx_mde_conventional_reduction_percent": round_published(
                    mde_to_conventional_reduction(approx_mde)
                ),
                "normal_approx_sample_size_for_observed_delta_not_applicable": "not_estimable",
                "technical_replicates_increment_donor_n": False,
                "assumption_only": True,
                "empirical_power": False,
            }
            if scipy_available():
                exact_mde = exact_noncentral_t_mde(sd_value, donor_count, alpha, power)
                row["exact_noncentral_t_mde"] = round_published(exact_mde)
                row["exact_noncentral_t_mde_conventional_reduction_percent"] = round_published(
                    mde_to_conventional_reduction(exact_mde)
                )
                row["exact_minus_approx_mde"] = round_published(exact_mde - approx_mde)
            else:
                row["exact_noncentral_t_mde"] = "not_available_scipy_missing"
                row["method_label"] = "normal_approximation_only"
            rows.append(row)
    return rows


def tost_recovery_planning(
    sigma_washes: Iterable[float],
    margins: Iterable[float],
    alpha: float,
    power: float,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for sigma in sigma_washes:
        sigma_value = _require_positive_finite("washout_residual_sd", sigma)
        for margin in margins:
            margin_value = _require_positive_finite("equivalence_margin", margin)
            row: dict[str, Any] = {
                "assumed_washout_residual_sd": sigma_value,
                "assumed_equivalence_margin": margin_value,
                "assumed_true_mean_residual": 0.0,
                "one_sided_alpha_each": alpha,
                "target_power": power,
                "method": "normal_approximation_known_sigma_tost",
            }
            try:
                row["min_donors_approx"] = tost_min_n_approx(
                    sigma_value, margin_value, alpha, power, mu=0.0
                )
            except ValueError:
                row["min_donors_approx"] = "not_estimable"
            rows.append(row)
    return rows


def _validate_rule(rule: Any) -> dict[str, Any]:
    if not isinstance(rule, dict):
        raise RuleValidationError("decision rule must be a JSON object")
    if rule.get("schema") != RULE_SCHEMA:
        raise RuleValidationError("unexpected decision rule schema")
    if rule.get("version") != 1:
        raise RuleValidationError("unsupported decision rule version")
    if rule.get("experimental_unit") != "donor":
        raise RuleValidationError("experimental_unit must be donor")
    if rule.get("fail_closed") is not True:
        raise RuleValidationError("rule must declare fail_closed=true")
    if rule.get("no_default_thresholds") is not True:
        raise RuleValidationError("rule must declare no_default_thresholds=true")
    categories = rule.get("categories")
    if not isinstance(categories, dict) or set(categories) != set(CATEGORIES):
        raise RuleValidationError("rule categories must exactly match the supported category set")
    slots = rule.get("threshold_slots")
    if not isinstance(slots, dict) or set(slots) != set(THRESHOLD_KEYS):
        raise RuleValidationError("rule threshold_slots must exactly match supported owner inputs")
    if any(value != "owner_protocol_input" for value in slots.values()):
        raise RuleValidationError("all thresholds must be owner_protocol_input values")
    gates = rule.get("required_gates")
    if not isinstance(gates, list) or gates != list(REQUIRED_GATES):
        raise RuleValidationError("required_gates must exactly match the supported gate list")
    forbidden = rule.get("forbidden_primary_metrics")
    if not isinstance(forbidden, list) or not forbidden:
        raise RuleValidationError("forbidden_primary_metrics must be a non-empty list")
    canonical_forbidden = {normalize_metric_name(metric) for metric in FORBIDDEN_PRIMARY_METRICS}
    if any(
        normalize_metric_name(metric) not in canonical_forbidden
        and not is_unsigned_color_difference_metric(metric)
        for metric in forbidden
    ):
        raise RuleValidationError("forbidden_primary_metrics contains an unknown metric")
    if rule.get("attenuation_requires_verified_active_system") is not True:
        raise RuleValidationError("attenuation must require a verified melanogenesis-active system")
    if rule.get("attenuation_requires_measured_new_synthesis") is not True:
        raise RuleValidationError("attenuation must require measured new synthesis")
    if rule.get("recovery_requires_tost_equivalence") is not True:
        raise RuleValidationError("recovery must require TOST equivalence, not p>0.05")
    if rule.get("persistent_must_rule_out_meaningful_recovery_by_ci") is not True:
        raise RuleValidationError("persistent category must rule out meaningful recovery by CI")
    if rule.get("co_primary_requires_melanin_color_concordance") is not True:
        raise RuleValidationError("co-primary melanin/color concordance must be required")
    context = rule.get("required_input_context")
    if context != {"experimental_unit": "donor", "paired": True, "vehicle_adjusted": True}:
        raise RuleValidationError("rule must require donor-level paired vehicle-adjusted input context")
    mislabeling = rule.get("mislabeling_correction")
    if (
        not isinstance(mislabeling, str)
        or "reversible_net_reduction" not in mislabeling
        or "attenuation_only" not in mislabeling
        or "NOT" not in mislabeling
    ):
        raise RuleValidationError("mislabeling_correction must identify reversible_net_reduction, NOT attenuation_only")
    if rule.get("p_value_nonsignificance_is_not_recovery") is not True:
        raise RuleValidationError("rule must declare p_value_nonsignificance_is_not_recovery=true")
    for name, description in categories.items():
        if not isinstance(description, str) or not description.strip():
            raise RuleValidationError(f"category {name} must have a description")
    return rule


def load_decision_rule(path: str | Path) -> dict[str, Any]:
    rule = json.loads(Path(path).read_text(encoding="utf-8"))
    return _validate_rule(rule)


def _gate_passed(value: Any) -> bool:
    if not isinstance(value, dict) or value.get("passed") is not True:
        return False
    checks = value.get("timepoints")
    if not isinstance(checks, dict):
        return False
    if any(checks.get(timepoint) is not True for timepoint in GATE_TIMEPOINTS):
        return False
    return all(item is True for item in checks.values())


def _metric_is_forbidden(metric: Any, forbidden_metrics: Sequence[str]) -> bool:
    if not isinstance(metric, str) or not metric.strip():
        return True
    normalized = normalize_metric_name(metric)
    forbidden_normalized = {normalize_metric_name(item) for item in forbidden_metrics}
    canonical_forbidden = {normalize_metric_name(item) for item in FORBIDDEN_PRIMARY_METRICS}
    return (
        normalized in forbidden_normalized
        or normalized in canonical_forbidden
        or is_unsigned_color_difference_metric(metric)
    )


def _metric_family(metric: Any) -> str:
    if not isinstance(metric, str) or not metric.strip():
        return "other"
    lowered = metric.lower()
    if "melanin" in lowered:
        return "melanin"
    compact = re.sub(r"[^a-z0-9]+", "", lowered.replace("*", "star"))
    if "color" in lowered or compact.startswith(("lstar", "astar", "bstar")):
        return "color"
    return "other"


def _contrast(payload_contrast: Any, name: str) -> tuple[dict[str, float] | None, str | None]:
    if payload_contrast is None:
        return None, f"missing_contrast:{name}"
    if not isinstance(payload_contrast, dict):
        return None, f"invalid_contrast:{name}"
    try:
        estimate = _require_finite(f"{name}.estimate", payload_contrast.get("estimate"))
        ci_low = _require_finite(f"{name}.ci_low", payload_contrast.get("ci_low"))
        ci_high = _require_finite(f"{name}.ci_high", payload_contrast.get("ci_high"))
    except ValueError as exc:
        return None, f"invalid_contrast:{name}:{exc}"
    if ci_low > ci_high or not (ci_low <= estimate <= ci_high):
        return None, f"inconsistent_ci:{name}"
    return {"estimate": estimate, "ci_low": ci_low, "ci_high": ci_high}, None


def _tost_equivalent(
    tost: Any,
    name: str,
    required_margin: float,
    contrast: Mapping[str, float],
) -> tuple[bool, str | None]:
    if not isinstance(tost, dict):
        return False, None
    if tost.get("equivalent") is not True:
        return False, None
    try:
        margin = _require_finite(f"{name}.margin", tost.get("margin"))
        estimate = _require_finite(f"{name}.estimate", tost.get("estimate"))
        ci_low = _require_finite(f"{name}.ci_low", tost.get("ci_low"))
        ci_high = _require_finite(f"{name}.ci_high", tost.get("ci_high"))
    except ValueError:
        return False, f"invalid_tost:{name}"
    if not math.isclose(margin, required_margin, rel_tol=0.0, abs_tol=1e-12):
        return False, f"tost_margin_mismatch:{name}"
    if ci_low > ci_high or not (ci_low <= estimate <= ci_high):
        return False, f"tost_estimate_outside_tost_ci:{name}"
    if not math.isclose(
        estimate,
        contrast["estimate"],
        rel_tol=TOST_CONSISTENCY_REL_TOL,
        abs_tol=TOST_CONSISTENCY_ABS_TOL,
    ):
        return False, f"tost_estimate_contrast_mismatch:{name}"
    if ci_low < contrast["ci_low"] - TOST_CONSISTENCY_ABS_TOL or ci_high > contrast["ci_high"] + TOST_CONSISTENCY_ABS_TOL:
        return False, f"tost_ci_not_within_contrast_ci:{name}"
    if ci_low < -margin - TOST_CONSISTENCY_ABS_TOL or ci_high > margin + TOST_CONSISTENCY_ABS_TOL:
        return False, f"tost_ci_outside_margin:{name}"
    return True, None


def _thresholds(payload: Any) -> tuple[dict[str, float] | None, list[str]]:
    errors: list[str] = []
    if not isinstance(payload, dict):
        return None, ["payload_not_object"]
    raw = payload.get("thresholds")
    if not isinstance(raw, dict):
        return None, ["thresholds_missing"]
    if set(raw) != set(THRESHOLD_KEYS):
        missing = sorted(set(THRESHOLD_KEYS) - set(raw))
        extra = sorted(set(raw) - set(THRESHOLD_KEYS))
        if missing:
            errors.append(f"thresholds_missing:{','.join(missing)}")
        if extra:
            errors.append(f"thresholds_unexpected:{','.join(extra)}")
        return None, errors
    values: dict[str, float] = {}
    for key in THRESHOLD_KEYS:
        try:
            values[key] = _require_positive_finite(f"thresholds.{key}", raw[key])
        except ValueError as exc:
            errors.append(f"invalid_threshold:{key}:{exc}")
    if errors:
        return None, errors
    if values["eot_no_reduction_equivalence_margin"] >= values["eot_meaningful_reduction"]:
        errors.append("threshold_coherence:eot_no_reduction_equivalence_margin_not_below_meaningful_reduction")
    if values["washout_equivalence_margin"] >= values["washout_meaningful_reduction"]:
        errors.append("threshold_coherence:washout_equivalence_margin_not_below_meaningful_reduction")
    if errors:
        return None, errors
    return values, []


def _gates(payload: Any, required_gates: Sequence[str]) -> tuple[bool, list[str]]:
    raw = payload.get("gates") if isinstance(payload, dict) else None
    if not isinstance(raw, dict):
        return False, ["gates_missing"]
    errors: list[str] = []
    for gate in required_gates:
        if gate not in raw:
            errors.append(f"gate_missing:{gate}")
        elif not _gate_passed(raw[gate]):
            errors.append(f"gate_failed:{gate}")
    return (len(errors) == 0), errors


def _synthesis_state(payload: dict[str, Any], threshold: float) -> dict[str, Any]:
    info: dict[str, Any] = {
        "new_synthesis_measured": False,
        "melanogenesis_active_verified": False,
        "synthesis_contrast_valid": False,
        "synthesis_meaningfully_lower": False,
        "synthesis_error": None,
    }
    raw = payload.get("synthesis")
    if not isinstance(raw, dict):
        info["synthesis_error"] = "synthesis_evidence_missing"
        return info
    measured = raw.get("new_synthesis_measured") is True
    active = raw.get("melanogenesis_active_verified") is True
    info["new_synthesis_measured"] = measured
    info["melanogenesis_active_verified"] = active
    contrast, contrast_error = _contrast(raw.get("reduction_vs_control"), "synthesis.reduction_vs_control")
    if contrast_error:
        info["synthesis_error"] = contrast_error
        return info
    info["synthesis_contrast_valid"] = True
    if measured and active and contrast is not None:
        info["synthesis_meaningfully_lower"] = contrast["ci_low"] > threshold
    return info


def _classify_endpoint(
    metric: str,
    endpoint: Any,
    thresholds: Mapping[str, float],
    synthesis: Mapping[str, Any],
    forbidden_metrics: Sequence[str],
) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if _metric_is_forbidden(metric, forbidden_metrics):
        return "indeterminate", [f"forbidden_or_unsigned_metric:{metric}"]
    if not isinstance(endpoint, dict):
        return "indeterminate", ["endpoint_result_missing"]
    contrasts = endpoint.get("contrasts")
    if not isinstance(contrasts, dict):
        return "indeterminate", ["endpoint_contrasts_missing"]
    tost = endpoint.get("tost")
    if not isinstance(tost, dict):
        tost = {}

    eot, eot_err = _contrast(contrasts.get("eot_net_reduction"), "eot_net_reduction")
    if eot_err:
        reasons.append(eot_err)
    if eot is None:
        return "indeterminate", reasons

    washout_optional: dict[str, float] | None = None
    recovery_optional: dict[str, float] | None = None
    if contrasts.get("washout_residual_reduction") is not None:
        washout_optional, washout_optional_err = _contrast(
            contrasts.get("washout_residual_reduction"),
            "washout_residual_reduction",
        )
        if washout_optional_err:
            reasons.append(washout_optional_err)
    if contrasts.get("recovery_from_eot") is not None:
        recovery_optional, recovery_optional_err = _contrast(
            contrasts.get("recovery_from_eot"),
            "recovery_from_eot",
        )
        if recovery_optional_err:
            reasons.append(recovery_optional_err)
    if reasons:
        return "indeterminate", reasons
    if washout_optional is not None and recovery_optional is not None:
        if not math.isclose(
            eot["estimate"] - washout_optional["estimate"],
            recovery_optional["estimate"],
            rel_tol=RECOVERY_IDENTITY_REL_TOL,
            abs_tol=RECOVERY_IDENTITY_ABS_TOL,
        ):
            return "indeterminate", ["recovery_identity_mismatch"]

    eot_equiv, eot_equiv_err = _tost_equivalent(
        tost.get("eot_no_reduction"),
        "eot_no_reduction",
        thresholds["eot_no_reduction_equivalence_margin"],
        eot,
    )
    if eot_equiv_err:
        reasons.append(eot_equiv_err)
    eot_meaningful = eot["ci_low"] > thresholds["eot_meaningful_reduction"]

    if eot_equiv:
        if not synthesis["new_synthesis_measured"]:
            return "indeterminate", ["attenuation_requires_new_synthesis_measurement"]
        if not synthesis["melanogenesis_active_verified"]:
            return "indeterminate", ["attenuation_requires_verified_melanogenesis_active_system"]
        if not synthesis["synthesis_contrast_valid"]:
            return "indeterminate", [str(synthesis["synthesis_error"])]
        if not synthesis["synthesis_meaningfully_lower"]:
            return "indeterminate", ["synthesis_not_meaningfully_lower"]
        if eot_meaningful:
            return "indeterminate", ["eot_reduction_and_no_reduction_equivalence_conflict"]
        return "attenuation_only", ["synthesis_lower_with_eot_equivalent_to_no_net_reduction"]

    if not eot_meaningful:
        if eot_equiv_err:
            reasons.append("eot_not_meaningful_and_not_equivalent_to_no_reduction")
        else:
            reasons.append("eot_reduction_not_meaningfully_positive_by_ci")
        return "indeterminate", reasons
    if eot_equiv_err:
        return "indeterminate", reasons

    washout = washout_optional
    recovery = recovery_optional
    if washout is None or recovery is None:
        if washout is None:
            reasons.append("washout_missing_or_incomplete")
        if recovery is None:
            reasons.append("recovery_missing_or_incomplete")
        return "indeterminate", reasons

    washout_equiv, washout_equiv_err = _tost_equivalent(
        tost.get("washout_residual_vs_baseline"),
        "washout_residual_vs_baseline",
        thresholds["washout_equivalence_margin"],
        washout,
    )
    if washout_equiv_err:
        reasons.append(washout_equiv_err)
    if washout_equiv:
        if washout["ci_low"] > thresholds["washout_meaningful_reduction"]:
            return "indeterminate", ["washout_equivalence_and_meaningful_residual_conflict"]
        return "reversible_net_reduction", [
            "eot_net_reduction_meaningful",
            "washout_residual_tost_equivalent_to_baseline",
        ]

    washout_meaningful = washout["ci_low"] > thresholds["washout_meaningful_reduction"]
    if not washout_meaningful:
        reasons.append("washout_residual_not_meaningful_and_not_equivalent_to_baseline")
        return "indeterminate", reasons
    if washout_equiv_err:
        return "indeterminate", reasons

    if recovery["ci_low"] > thresholds["recovery_meaningful_threshold"]:
        return "partially_reversible_net_reduction", [
            "eot_and_washout_residual_meaningful",
            "recovery_from_eot_meaningfully_positive_by_ci",
        ]
    if recovery["ci_high"] < thresholds["recovery_meaningful_threshold"]:
        return "persistent_net_reduction", [
            "eot_and_washout_residual_meaningful",
            "meaningful_recovery_ruled_out_by_ci",
        ]
    reasons.append("recovery_ci_neither_meaningfully_positive_nor_rules_out_meaningful_recovery")
    return "indeterminate", reasons


def classify(payload: dict[str, Any], rule: dict[str, Any]) -> dict[str, Any]:
    _validate_rule(rule)
    result: dict[str, Any] = {
        "category": "indeterminate",
        "reasons": [],
        "rule_version": rule.get("version"),
        "thresholds_used": None,
        "gates_passed": False,
        "synthesis_evidence": None,
        "endpoint_categories": {},
        "primary_metric": None,
        "co_primary_required": False,
        "co_primary_concordant": None,
        "discordance_reported": False,
    }
    if not isinstance(payload, dict):
        result["reasons"] = ["payload_not_object"]
        return result
    if payload.get("schema") not in (None, PAYLOAD_SCHEMA):
        result["reasons"] = ["unexpected_payload_schema"]
        return result
    thresholds, threshold_errors = _thresholds(payload)
    if thresholds is None:
        result["reasons"] = threshold_errors
        return result
    result["thresholds_used"] = thresholds

    context = payload.get("analysis_context")
    if not isinstance(context, dict):
        result["reasons"] = ["analysis_context_missing"]
        return result
    if context.get("experimental_unit") != "donor":
        result["reasons"] = ["analysis_context_experimental_unit_must_be_donor"]
        return result
    if context.get("paired") is not True:
        result["reasons"] = ["analysis_context_must_declare_paired_true"]
        return result
    if context.get("vehicle_adjusted") is not True:
        result["reasons"] = ["analysis_context_must_declare_vehicle_adjusted_true"]
        return result

    gates_ok, gate_errors = _gates(payload, rule["required_gates"])
    result["gates_passed"] = gates_ok
    if not gates_ok:
        result["reasons"] = gate_errors
        return result

    synthesis = _synthesis_state(payload, thresholds["synthesis_meaningful_lower"])
    result["synthesis_evidence"] = synthesis

    design = payload.get("endpoint_design")
    if not isinstance(design, dict):
        result["reasons"] = ["endpoint_design_missing"]
        return result
    primary = design.get("primary")
    co_primary = design.get("co_primary", [])
    if not isinstance(primary, str) or not primary:
        result["reasons"] = ["primary_metric_missing"]
        return result
    result["primary_metric"] = primary
    if not isinstance(co_primary, list):
        result["reasons"] = ["co_primary_must_be_list"]
        return result
    endpoints = payload.get("endpoints")
    if not isinstance(endpoints, dict):
        result["reasons"] = ["endpoints_missing"]
        return result

    forbidden = rule["forbidden_primary_metrics"]
    if _metric_is_forbidden(primary, forbidden):
        result["reasons"] = [f"forbidden_or_unsigned_primary_metric:{primary}"]
        return result

    if co_primary:
        result["co_primary_required"] = True
        if any(not isinstance(metric, str) or not metric.strip() for metric in co_primary):
            result["reasons"] = ["co_primary_contains_non_string_metric"]
            return result
        if len(co_primary) != 2 or primary not in co_primary:
            result["reasons"] = ["co_primary_design_must_have_two_metrics_including_primary"]
            return result
        if any(_metric_is_forbidden(metric, forbidden) for metric in co_primary):
            result["reasons"] = ["co_primary_contains_forbidden_unsigned_metric"]
            return result
        families = {_metric_family(metric) for metric in co_primary}
        if families != {"melanin", "color"}:
            result["reasons"] = ["co_primary_must_pair_melanin_and_color_metrics"]
            return result

    metrics_to_classify = list(dict.fromkeys(co_primary if co_primary else [primary]))
    endpoint_categories: dict[str, str] = {}
    endpoint_reasons: dict[str, list[str]] = {}
    for metric in metrics_to_classify:
        category, reasons = _classify_endpoint(
            metric,
            endpoints.get(metric),
            thresholds,
            synthesis,
            forbidden,
        )
        endpoint_categories[metric] = category
        endpoint_reasons[metric] = reasons
    result["endpoint_categories"] = endpoint_categories

    if co_primary:
        if all(category != "indeterminate" for category in endpoint_categories.values()) and len(
            set(endpoint_categories.values())
        ) == 1:
            result["category"] = next(iter(endpoint_categories.values()))
            result["co_primary_concordant"] = True
            result["reasons"] = endpoint_reasons.get(primary, [])
            result["discordance_reported"] = False
        else:
            result["category"] = "indeterminate"
            result["co_primary_concordant"] = False
            result["discordance_reported"] = len(set(endpoint_categories.values())) > 1
            result["reasons"] = ["co_primary_melanin_color_discordance_or_indeterminate"]
            result["endpoint_reasons"] = endpoint_reasons
        return result

    primary_category = endpoint_categories[primary]
    result["category"] = primary_category
    result["reasons"] = endpoint_reasons.get(primary, [])
    secondary = [metric for metric in endpoints if metric != primary]
    if secondary:
        secondary_categories = {}
        for metric in secondary:
            category, reasons = _classify_endpoint(
                metric,
                endpoints.get(metric),
                thresholds,
                synthesis,
                forbidden,
            )
            secondary_categories[metric] = {"category": category, "reasons": reasons}
        result["secondary_endpoint_categories"] = secondary_categories
        result["discordance_reported"] = any(
            item["category"] != primary_category for item in secondary_categories.values()
        )
    return result
