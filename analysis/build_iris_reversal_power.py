#!/usr/bin/env python3
"""Deterministic builder for the additive Wave 25 iris reversal power dossier."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any

ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS_DIR.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import iris_reversal_power as irp

POLICY_REL = "analysis/iris_reversal_power_policy.json"
MODULE_REL = "analysis/iris_reversal_power.py"
BUILDER_REL = "analysis/build_iris_reversal_power.py"
DOSSIER_REL = "analysis/iris-reversal-power-run-2026-12-23"


def json_bytes(payload: Any) -> bytes:
    return (json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def load_policy(repo_root: Path) -> dict[str, Any]:
    return json.loads((repo_root / POLICY_REL).read_text(encoding="utf-8"))


def build_empirical_anchors(policy: dict[str, Any]) -> dict[str, Any]:
    source = policy["empirical_anchors"]
    return {
        "schema": "reversible-iris-color-change/iris-reversal-empirical-anchors/1",
        "wave": policy["wave"],
        "date": policy["date"],
        "adult_human_iris_melanin_variance": "not_estimable",
        "empirical_sample_size_estimable": False,
        "explicit_statement": source["explicit_statement"],
        "no_imputation_rule": "Missing values are recorded as not_estimable, never as zero; plot-derived SD and imputed adult human iris variance are forbidden.",
        "assay_limits": source["assay_limits"],
        "anchors": source["rows"],
    }


def build_sensitivity_grid(policy: dict[str, Any]) -> dict[str, Any]:
    config = policy["sensitivity_grid"]
    donors = config["donors"]
    paired_sds = config["paired_sds"]
    alpha = float(config["alpha_two_sided"])
    power = float(config["target_power"])
    rows = irp.build_sensitivity_grid(donors, paired_sds, alpha, power, config["unit_label"])
    for row in rows:
        row["method_label"] = (
            "normal_approximation_and_exact_noncentral_t"
            if irp.scipy_available()
            else "normal_approximation_only_scipy_missing"
        )
    worked = policy["worked_example"]
    n = int(worked["donors"])
    sd = float(worked["paired_sd_log_ratio_units"])
    worked_alpha = float(worked["alpha_two_sided"])
    worked_power = float(worked["target_power"])
    z_alpha = irp.z_critical_two_sided(worked_alpha)
    z_pow = irp.z_power(worked_power)
    normal_mde = irp.normal_mde(sd, n, worked_alpha, worked_power)
    worked_example: dict[str, Any] = {
        "assumption_only": True,
        "empirical_power": False,
        "description": worked["description"],
        "inputs": {
            "donors": n,
            "paired_sd_log_ratio_units": sd,
            "alpha_two_sided": worked_alpha,
            "target_power": worked_power,
        },
        "formula": "Delta_min=(z_(1-alpha/2)+z_power)*sigma_D/sqrt(n)",
        "z_critical_two_sided": irp.round_published(z_alpha),
        "z_power": irp.round_published(z_pow),
        "sum_z": irp.round_published(z_alpha + z_pow),
        "sqrt_n": irp.round_published(math.sqrt(n)),
        "normal_mde_log_ratio_units": irp.round_published(normal_mde),
        "normal_mde_conventional_reduction_percent": irp.round_published(
            irp.mde_to_conventional_reduction(normal_mde)
        ),
        "n_approx_for_delta_equal_to_normal_mde": irp.normal_sample_size(
            sd, normal_mde, worked_alpha, worked_power
        ),
        "n_approx_rounding_rule": "rounded_up_to_next_integer_donor_count",
        "log_ratio_conversion_example": {
            "rate_definition": "r = 100 * ln(Baseline/Post)",
            "r_log_ratio_units": 10.0,
            "conventional_reduction_percent": irp.round_published(irp.conventional_reduction_from_r(10.0)),
            "formula": "conventional reduction = 100*(1-exp(-r/100))",
        },
        "technical_replicates_increment_donor_n": False,
    }
    if irp.scipy_available():
        exact_mde = irp.exact_noncentral_t_mde(sd, n, worked_alpha, worked_power)
        worked_example["exact_noncentral_t_mde_log_ratio_units"] = irp.round_published(exact_mde)
        worked_example["exact_noncentral_t_mde_conventional_reduction_percent"] = irp.round_published(
            irp.mde_to_conventional_reduction(exact_mde)
        )
        worked_example["exact_minus_normal_mde"] = irp.round_published(exact_mde - normal_mde)
    else:
        worked_example["exact_noncentral_t_mde_log_ratio_units"] = "not_available_scipy_missing"
        worked_example["method_label"] = "normal_approximation_only"

    tost_config = policy["tost_recovery_planning"]
    tost_rows = irp.tost_recovery_planning(
        tost_config["assumed_washout_residual_sds"],
        tost_config["assumed_equivalence_margins"],
        float(tost_config["one_sided_alpha_each"]),
        float(tost_config["target_power"]),
    )
    return {
        "schema": "reversible-iris-color-change/iris-reversal-sensitivity-grid/1",
        "wave": policy["wave"],
        "date": policy["date"],
        "assumption_only": True,
        "empirical_power": False,
        "not_empirical_power": True,
        "disclaimer": config["disclaimer"],
        "planning_parameters": {
            "alpha_two_sided": alpha,
            "target_power": power,
            "donors": donors,
            "paired_sds": paired_sds,
            "unit_label": config["unit_label"],
        },
        "implementation": {
            "normal_approximation_available": True,
            "scipy_available": irp.scipy_available(),
            "exact_noncentral_t_available": irp.scipy_available(),
            "published_float_decimals": irp.PUBLISHED_FLOAT_DECIMALS,
            "published_float_tolerance": irp.PUBLISHED_FLOAT_TOLERANCE,
            "method_label": (
                "normal_approximation_and_exact_noncentral_t"
                if irp.scipy_available()
                else "normal_approximation_only_scipy_missing"
            ),
        },
        "grid": rows,
        "worked_example": worked_example,
        "tost_recovery_planning": {
            "assumption_only": True,
            "empirical": False,
            "disclaimer": tost_config["disclaimer"],
            "assumptions": {
                "known_or_assumed_sigma": True,
                "true_mean_residual": float(tost_config["assumed_true_mean_residual"]),
                "independent_donor_level_paired_contrasts": True,
                "complete_data_no_attrition": True,
                "prespecified_equivalence_margin": True,
                "one_sided_alpha_each": float(tost_config["one_sided_alpha_each"]),
                "target_power": float(tost_config["target_power"]),
                "method": "normal_approximation_known_sigma_tost",
                "p_value_above_alpha_is_not_recovery": True,
            },
            "rows": tost_rows,
        },
    }


def build_decision_rule() -> dict[str, Any]:
    return {
        "schema": irp.RULE_SCHEMA,
        "version": 1,
        "wave": 25,
        "experimental_unit": "donor",
        "required_input_context": {
            "experimental_unit": "donor",
            "paired": True,
            "vehicle_adjusted": True
        },
        "fail_closed": True,
        "no_default_thresholds": True,
        "threshold_source": "owner_protocol_input_required",
        "threshold_slots": {key: "owner_protocol_input" for key in irp.THRESHOLD_KEYS},
        "threshold_notes": {
            "eot_meaningful_reduction": "Net baseline-to-end-of-exposure reduction (vehicle-adjusted, positive means reduction) that is scientifically/medically meaningful; owner prespecifies.",
            "washout_meaningful_reduction": "Post-washout residual baseline reduction that is still meaningful; owner prespecifies.",
            "eot_no_reduction_equivalence_margin": "Positive TOST equivalence margin around zero EOT net reduction used for attenuation_only; must be below eot_meaningful_reduction; owner prespecifies.",
            "washout_equivalence_margin": "Positive TOST equivalence margin around zero post-washout residual reduction used for reversible_net_reduction; must be below washout_meaningful_reduction; owner prespecifies.",
            "recovery_meaningful_threshold": "Prespecified meaningful positive recovery from EOT to washout; CI lower above this is meaningful recovery, CI upper below this rules out meaningful recovery; owner prespecifies.",
            "synthesis_meaningful_lower": "Prespecified meaningful reduction in new synthesis versus vehicle/control (positive means lower synthesis); owner prespecifies."
        },
        "required_gates": list(irp.REQUIRED_GATES),
        "viability_margin_source": "owner_protocol_input_validated_no_universal_threshold",
        "forbidden_primary_metrics": [
            "DeltaE00",
            "deltaE00",
            "delta-e00",
            "delta_e00",
            "delta_e_00",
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
            "color_difference_unsigned"
        ],
        "unsigned_color_difference_alias_regex": irp.UNSIGNED_COLOR_DIFFERENCE_RE.pattern,
        "metric_normalization": "NFKD; Greek Delta, U+2206 INCREMENT, and delta are expanded to 'delta'; combining accents and punctuation/underscores/hyphens are removed before alias matching.",
        "signed_color_coordinate_policy": "Do not apply ratio-scale log-ratio formulas to unsigned DeltaE00; use a prespecified signed coordinate such as L* or mark color power non-estimable.",
        "tost_consistency_rule": "TOST estimate must match the contrast estimate within 1e-6 absolute / 1e-9 relative tolerance, lie inside the TOST CI, and the TOST CI must lie inside the contrast CI. The contrast 95% CI itself must lie inside the prespecified equivalence margin; otherwise the result is indeterminate.",
        "recovery_identity_rule": "recovery_from_eot must equal eot_net_reduction - washout_residual_reduction on the same donor-level scale within 1e-6 absolute / 1e-9 relative tolerance; contradictory triples are indeterminate.",
        "gate_timepoints": list(irp.GATE_TIMEPOINTS),
        "gate_rule": "Every required gate must include passed=true and explicit baseline, end_of_exposure, and washout entries that are all true. Baseline-only or missing timepoint gates are indeterminate.",
        "mislabeling_correction": "Full return to baseline after a demonstrated end-of-exposure net reduction is `reversible_net_reduction`, NOT `attenuation_only`.",
        "categories": {
            "attenuation_only": "In a verified melanogenesis-active system, new synthesis is meaningfully lower than its vehicle/control while baseline-to-EOT net pigment reduction is TOST-equivalent to no net reduction. Missing new-synthesis measurement or unverified melanogenesis-active system makes attenuation indeterminate.",
            "reversible_net_reduction": "Vehicle-adjusted EOT net reduction exceeds the prespecified meaningful threshold with CI lower bound above threshold, and post-washout residual reduction is positively TOST-equivalent to baseline within the prespecified margin, with viability and assay gates passing at relevant times.",
            "partially_reversible_net_reduction": "EOT and washout residual net reductions both remain meaningful, and recovery from EOT to washout is meaningfully positive by CI.",
            "persistent_net_reduction": "EOT and washout residual net reductions remain meaningful, and meaningful recovery is ruled out by CI upper bound below the prespecified recovery meaningful threshold, not by a nonsignificant trend.",
            "indeterminate": "Every other pattern, including wide or discordant CIs, failed positive-control/viability/LOQ/assay gates, missing synthesis evidence for attenuation, missing washout, forbidden unsigned metrics, or unspecified thresholds."
        },
        "evaluation_order": [
            "fail_closed_validate_rule_thresholds_gates_and_endpoint_design",
            "classify_eot_equivalent_to_no_net_reduction_with_synthesis_evidence_as_attenuation_only_or_indeterminate",
            "require_meaningful_eot_net_reduction_for_net_reduction_categories",
            "require_washout_for_net_reduction_categories",
            "classify_washout_tost_equivalent_to_baseline_as_reversible_net_reduction",
            "require_meaningful_washout_residual_and_classify_recovery_ci_as_partial_persistent_or_indeterminate",
            "require_co_primary_melanin_color_concordance_when_both_designated_else_classify_by_primary_and_report_discordance"
        ],
        "attenuation_requires_verified_active_system": True,
        "attenuation_requires_measured_new_synthesis": True,
        "recovery_requires_tost_equivalence": True,
        "p_value_nonsignificance_is_not_recovery": True,
        "persistent_must_rule_out_meaningful_recovery_by_ci": True,
        "co_primary_requires_melanin_color_concordance": True,
        "co_primary_rule": "If melanin and color are both designated co-primary, both must be non-indeterminate and return the same category or the final category is indeterminate with discordance reported. Otherwise classify by the prespecified primary and report any secondary discordance.",
        "synthesis_comparator": "Verified melanogenesis-active system with new synthesis measured against vehicle/control; missing synthesis or unverified active system makes attenuation indeterminate."
    }


def build_raw_data_schema() -> dict[str, Any]:
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "reversible-iris-color-change/iris-reversal-raw-data-schema/1",
        "title": "Wave25 iris reversal donor-arm-time raw data schema",
        "description": "Raw data contract supporting donor-arm-time technical aggregation, new-synthesis measurement, LOQ censoring, viability gates, paired analysis, and distinction of destructive melanin sampling from repeated optical measures.",
        "x-experimental-unit": "donor",
        "x-technical-units-are-not-independent-donors": True,
        "x-aggregation-rule": "Aggregate technical units within donor_id x arm x timepoint x endpoint_metric x specimen_id before computing one donor-level paired contrast; technical replicates never increment donor n.",
        "type": "object",
        "required": ["schema_version", "study_id", "donors", "arms", "measurements", "pairing", "protocol_inputs"],
        "additionalProperties": False,
        "properties": {
            "schema_version": {"const": "reversible-iris-color-change/iris-reversal-raw-data/1"},
            "study_id": {"type": "string", "minLength": 1},
            "protocol_version": {"type": "string", "minLength": 1},
            "arms": {
                "type": "array",
                "minItems": 1,
                "items": {
                    "type": "object",
                    "required": ["arm_id", "arm_type"],
                    "properties": {
                        "arm_id": {"type": "string", "minLength": 1},
                        "arm_type": {"enum": ["vehicle", "test_article", "positive_control", "untreated"]},
                        "randomization_block": {"type": "string"},
                        "blinded_code": {"type": "string"}
                    }
                }
            },
            "donors": {
                "type": "array",
                "minItems": 1,
                "items": {
                    "type": "object",
                    "required": ["donor_id"],
                    "properties": {
                        "donor_id": {"type": "string", "minLength": 1},
                        "pair_id": {"type": "string", "minLength": 1},
                        "specimens": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "required": ["specimen_id", "specimen_type"],
                                "properties": {
                                    "specimen_id": {"type": "string", "minLength": 1},
                                    "specimen_type": {"enum": ["eye", "iris_explant", "cell_culture", "other"]},
                                    "within_donor_role": {"type": "string"}
                                }
                            }
                        }
                    }
                }
            },
            "randomization": {
                "type": "object",
                "properties": {
                    "unit": {"enum": ["donor", "eye", "explant", "well"]},
                    "allocation_method": {"type": "string"},
                    "blocking_factors": {"type": "array", "items": {"type": "string"}},
                    "sequence_generated_before_exposure": {"type": "boolean"},
                    "blinding_level": {"enum": ["open_label", "single_blind", "double_blind", "blinded_reviewer"]},
                    "unblinding_date_recorded": {"type": "boolean"}
                }
            },
            "measurements": {
                "type": "array",
                "minItems": 1,
                "items": {
                    "type": "object",
                    "required": [
                        "donor_id", "arm_id", "timepoint", "endpoint_family", "endpoint_metric",
                        "value", "unit", "batch_id", "technical_unit_type", "technical_unit_id",
                        "measurement_mode", "censoring"
                    ],
                    "allOf": [
                        {
                            "if": {
                                "properties": {"censoring": {"properties": {"status": {"const": "observed"}}, "required": ["status"]}},
                                "required": ["censoring"]
                            },
                            "then": {
                                "required": ["value"],
                                "properties": {"value": {"type": "number"}}
                            }
                        }
                    ],
                    "properties": {
                        "donor_id": {"type": "string", "minLength": 1},
                        "specimen_id": {"type": "string", "minLength": 1},
                        "arm_id": {"type": "string", "minLength": 1},
                        "timepoint": {"enum": ["baseline", "end_of_exposure", "washout", "vehicle_baseline", "vehicle_end_of_exposure", "vehicle_washout"]},
                        "endpoint_family": {"enum": ["melanin_mass", "color", "new_synthesis", "viability", "assay_qc"]},
                        "endpoint_metric": {"type": "string", "minLength": 1},
                        "value": {"type": ["number", "null"]},
                        "unit": {"type": "string", "minLength": 1},
                        "batch_id": {"type": "string", "minLength": 1},
                        "plate_id": {"type": "string"},
                        "instrument_id": {"type": "string"},
                        "operator_id": {"type": "string"},
                        "technical_unit_type": {"enum": ["well", "image", "explant_core", "technical_replicate", "assay_replicate"]},
                        "technical_unit_id": {"type": "string", "minLength": 1},
                        "replicate_group_id": {"type": "string", "minLength": 1},
                        "measurement_mode": {"enum": ["destructive_melanin_mass", "repeated_optical", "biochemical", "viability_assay", "qc_assay"]},
                        "destructive_sampling_event": {"type": "string", "minLength": 1},
                        "optical_repeat_visit": {"type": "string", "minLength": 1},
                        "signed_coordinate": {"enum": ["Lstar", "astar", "bstar", "log_ratio_reduction", "synthesis_reduction", "not_applicable"]},
                        "censoring": {
                            "type": "object",
                            "required": ["status", "imputed"],
                            "properties": {
                                "status": {"enum": ["observed", "below_loq", "above_uloq"]},
                                "imputed": {"const": False},
                                "loq": {"type": ["number", "null"]},
                                "uloq": {"type": ["number", "null"]},
                                "original_value": {"type": ["number", "null"]},
                                "analysis_rule": {"type": "string"}
                            },
                            "allOf": [
                                {
                                    "if": {"properties": {"status": {"const": "below_loq"}}},
                                    "then": {"required": ["loq", "analysis_rule"]}
                                },
                                {
                                    "if": {"properties": {"status": {"const": "above_uloq"}}},
                                    "then": {"required": ["uloq", "analysis_rule"]}
                                }
                            ]
                        },
                        "viability_gate": {"enum": ["pass", "fail", "not_applicable"]},
                        "assay_gate": {"enum": ["pass", "fail", "not_applicable"]},
                        "new_synthesis_window": {"type": "string"},
                        "new_synthesis_marker": {"type": "string"},
                        "new_synthesis_control_arm_id": {"type": "string"},
                        "melanogenesis_active_system_verified": {"type": "boolean"},
                        "exclusion_flag": {"type": "boolean"},
                        "exclusion_reason": {"type": "string"},
                        "raw_file_reference": {"type": "string", "minLength": 1}
                    }
                }
            },
            "pairing": {
                "type": "object",
                "required": ["pairing_key", "within_donor", "donor_level_contrast_direction"],
                "additionalProperties": False,
                "properties": {
                    "pairing_key": {"type": "string", "minLength": 1},
                    "within_donor": {"const": True},
                    "donor_level_contrast_direction": {"type": "string", "minLength": 1},
                    "max_technical_units_per_donor_arm_time": {"type": "integer", "minimum": 1}
                }
            },
            "protocol_inputs": {
                "type": "object",
                "required": ["thresholds", "viability_margin", "loq_policy", "washout_duration", "attrition_plan"],
                "additionalProperties": False,
                "properties": {
                    "thresholds": {
                        "type": "object",
                        "required": list(irp.THRESHOLD_KEYS),
                        "additionalProperties": False,
                        "properties": {
                            key: {"type": "number", "exclusiveMinimum": 0} for key in irp.THRESHOLD_KEYS
                        },
                        "description": "Owner/protocol prespecified positive threshold values matching decision_rule.json; no defaults, no extra keys."
                    },
                    "viability_margin": {"type": "string", "description": "Owner/protocol prespecified and validated viability gate margin; no universal threshold."},
                    "loq_policy": {"type": "string", "description": "Prespecified LOQ censoring and reporting rule; no silent imputation."},
                    "washout_duration": {"type": "string", "description": "Prespecified washout schedule and rationale."},
                    "attrition_plan": {"type": "string", "description": "Prespecified donor attrition handling and missing-data rule."}
                }
            }
        }
    }


def build_analysis_plan() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/iris-reversal-analysis-plan/1",
        "wave": 25,
        "status": "methods_plan_only_no_experiment_executed",
        "experimental_unit": "donor",
        "pairing": {
            "unit": "donor",
            "contrast": "within-donor paired contrast; treated-versus-vehicle adjustment or baseline-to-post within donor",
            "technical_replication": "Technical wells, images, and explants are aggregated to one donor-arm-time value before paired analysis and never increment donor n.",
            "destructive_vs_optical": "Destructive melanin-mass sampling cannot supply repeated within-donor measures at baseline/EOT/washout on the same tissue; repeated optical measures require a separate prespecified schedule and cannot be analyzed with ratio-scale melanin formulas unless justified."
        },
        "thresholds": {
            "source": "owner_protocol_input_required",
            "values": {key: "not_estimable" for key in irp.THRESHOLD_KEYS},
            "no_silent_constants": True
        },
        "endpoint_families": [
            {
                "name": "melanin_mass",
                "role": "primary_nominal",
                "scale": "positive_ratio_scale",
                "contrast": "vehicle-adjusted log-ratio reduction r = 100 ln(Baseline/Post); positive means reduction",
                "destructive": True,
                "ratio_formula_allowed": True
            },
            {
                "name": "color",
                "role": "co_primary_or_secondary_prespecified",
                "scale": "signed_color_coordinate",
                "metric_examples": ["Lstar", "astar", "bstar"],
                "contrast": "prespecified signed coordinate difference; unsigned DeltaE00 is forbidden for ratio/log-ratio formulas and color power is non-estimable for unsigned DeltaE00",
                "destructive": False,
                "ratio_formula_allowed": False
            },
            {
                "name": "new_synthesis",
                "role": "gate_for_attenuation_only",
                "scale": "reduction_vs_control",
                "contrast": "synthesis reduction versus vehicle/control; positive means lower synthesis; required with verified melanogenesis-active system for attenuation_only",
                "destructive": False,
                "ratio_formula_allowed": True
            },
            {
                "name": "washout_recovery",
                "role": "reversal_and_recovery_classification",
                "scale": "paired_contrast",
                "contrast": "washout residual reduction vs baseline assessed by TOST equivalence within prespecified margin; recovery from EOT to washout assessed by CI against prespecified meaningful threshold",
                "destructive": False,
                "ratio_formula_allowed": True
            },
            {
                "name": "gates",
                "role": "fail_closed",
                "required_gates": list(irp.REQUIRED_GATES),
                "details": "positive control, viability, LOQ, and assay gates must pass at relevant times; no universal viability threshold, margin must be prespecified and validated"
            }
        ],
        "gatekeeping": {
            "fail_closed": True,
            "gate_order": ["assay_qc_and_loq", "viability", "positive_control", "co_primary_concordance", "primary_endpoint_classification"],
            "co_primary": "If both melanin and color are designated co-primary, require concordant non-indeterminate categories; otherwise classify by prespecified primary and report discordance.",
            "missing_synthesis_for_attenuation": "indeterminate",
            "failed_gate": "indeterminate",
            "missing_washout_for_net_reduction": "indeterminate"
        },
        "multiplicity": {
            "co_primary_policy": "Prespecify alpha allocation/gatekeeping across co-primary endpoints; if both co-primary require concordance; no post-hoc endpoint selection.",
            "secondary_endpoints": "Reported as supporting only and cannot override primary classification.",
            "multiplicity_correction_owner_input": True
        },
        "recovery_equivalence": {
            "method": "TOST with prespecified equivalence margin",
            "margin_source": "owner_protocol_input",
            "margin_value": "not_estimable",
            "p_value_nonsignificance_is_not_recovery": True,
            "requires_tost_equivalence": True,
            "tost_consistency_rule": "TOST estimate must match the contrast estimate, lie inside the TOST CI, and the TOST CI plus the contrast 95% CI must lie inside the prespecified equivalence margin; any mismatch is indeterminate.",
            "recovery_identity": "recovery_from_eot = eot_net_reduction - washout_residual_reduction within 1e-6 absolute / 1e-9 relative tolerance; contradictory triples are indeterminate.",
            "washout_timing": "Owner prespecifies washout duration and sampling; skin/melanoma washout proxies are not iris recovery evidence."
        },
        "power_and_sample_size": {
            "empirical_adult_human_iris_melanin_variance": "not_estimable",
            "empirical_sample_size_estimable": False,
            "sensitivity_grid": "assumption_only",
            "empirical_power": False,
            "method": "donor-level paired normal approximation plus exact noncentral-t when SciPy is available",
            "formula_normal": "Delta_min=(z_(1-alpha/2)+z_power)*sigma_D/sqrt(n); n_approx=ceil(((z_(1-alpha/2)+z_power)*sigma_D/Delta)^2)",
            "log_ratio": "r=100 ln(Baseline/Post); conventional reduction=100(1-exp(-r/100))",
            "technical_replicates": "never increment donor n"
        },
        "design_elements": {
            "baseline": "Prespecified baseline sampling before exposure; vehicle arm paired at matching time.",
            "end_of_exposure": "Prespecified EOT sampling after exposure; primary net reduction contrast.",
            "washout": "Prespecified post-exposure washout sampling; required for reversible/partial/persistent net-reduction categories.",
            "vehicle_adjustment": "Prespecified donor-paired vehicle adjustment for exposure and washout; raw vehicle and treated values retained.",
            "viability_assay_gates": "Prespecified, validated margins and timepoints; failed gates yield indeterminate.",
            "randomization_blinding_batches": "Prespecify donor/eye randomization, allocation concealment, blinded outcome review, and batch/plate blocking; record batch effects.",
            "multiplicity": "Prespecify co-primary/primary/secondary testing and alpha control.",
            "attrition": "Prespecify donor attrition and missing-data handling; report all exclusions.",
            "raw_data": "Per protocol raw_data_schema.json with donor-arm-time technical aggregation, LOQ censoring, new-synthesis fields, gates, and pairing."
        }
    }


def protocol_markdown(policy: dict[str, Any], anchors: dict[str, Any], grid: dict[str, Any]) -> str:
    lines: list[str] = []
    lines.append("# Wave25 iris reversal power and fail-closed decision protocol — 2026-12-23")
    lines.append("")
    lines.append("**Status:** `REVERSAL_POWER_METHODS_AND_FAIL_CLOSED_DECISION_RULE_NO_NEW_EXPERIMENTS`. Additive methods/planning artifact only. No new experiments, purchases, vendor/facility contact, animal work, or hosted model inference were performed. No clinical claim is made and the study is not animal-ready.")
    lines.append("")
    lines.append("## Rationale and claim boundary")
    lines.append("")
    lines.append(anchors["explicit_statement"])
    lines.append("")
    lines.append("Therefore `adult_human_iris_melanin_variance=not_estimable` and `empirical_sample_size_estimable=false`. Every sensitivity grid cell is explicitly `assumption_only` and must not be called empirical power. Missing values in anchors are `not_estimable`, never zero; missing SD must not be inferred from plots and adult human iris variance must not be imputed.")
    lines.append("")
    lines.append("**Mislabeling correction:** Full return to baseline after a demonstrated end-of-exposure net reduction is `reversible_net_reduction`, NOT `attenuation_only`. `attenuation_only` requires a verified melanogenesis-active system, measured new synthesis meaningfully lower than vehicle/control, and baseline-to-EOT net pigment change TOST-equivalent to no net reduction. If new synthesis is not measured or the system is not melanogenesis-active, attenuation is `indeterminate`.")
    lines.append("")
    lines.append("## Empirical anchors and assay limits")
    lines.append("")
    lines.append("Every row below has `usable_for_adult_human_iris_melanin_power=false`. Optical repeatability, rater agreement, mRNA, analytical HPLC performance, rabbit melanin, mouse melanoma technical RSD, skin/melanoma washout proxies, and non-iris recovery are not adult human iris within-donor melanin-mass variance.")
    lines.append("")
    lines.append("| Source | DOI/URL | Model | Endpoint | n | Verified values | Usable for adult human iris melanin power | Limitations |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for row in anchors["anchors"]:
        values = json.dumps(row["reported_values"], sort_keys=True, ensure_ascii=False)
        limitations = "; ".join(row["limitations"])
        identifier = row["doi"] if row["doi"] != "not_estimable" else f"PMID {row['pmid']}"
        lines.append(
            f"| {row['citation']} | {identifier} ({row['url']}) | {row['model']} | {row['endpoint']} | {row['n']} | {values} | `{str(row['usable_for_adult_human_iris_melanin_power']).lower()}` | {limitations} |"
        )
    lines.append("")
    lines.append("Assay/analytical limits are recorded in `empirical_anchors.json` under `assay_limits`: Takamoto photographic repeatability (mean triplicate %CV 1.0–4.1%, baseline/follow-up mean % difference 1.2–6.3%), Edwards rater ICC (L* .999/.999, a* .999/.997, b* .997/.992, ΔE .985/.985), Di Cecilia reflectance repeatability (n=8; inter-session ±10% dark/±5% light, within-session ±7.5% dark/±4% light), Ito HPLC analytical limits (CV 2.1–12.4%, LOD 5.17–45.7 ng/mL, LOQ 15.7–139 ng/mL), and Chung mouse melanoma technical RSD <15%. None supplies adult human iris melanin-mass variance.")
    lines.append("")
    lines.append("## Experimental unit, sampling, and design")
    lines.append("")
    lines.append("- The **donor is the experimental unit** for paired contrasts and sample size; technical wells, images, and explants are not independent donors. Aggregate technical units within donor × arm × timepoint × endpoint before computing one donor-level paired contrast. Technical replicates never increment donor n.")
    lines.append("- Destructive melanin-mass sampling and repeated optical measures are distinct. Destructive melanin-mass sampling cannot provide repeated baseline/EOT/washout melanin-mass observations from the same tissue unless separate prespecified donor tissue blocks are assigned; repeated optical measures (for example L*) require their own prespecified schedule and cannot substitute for chemical melanin mass.")
    lines.append("- Prespecify **baseline** before exposure, **end-of-exposure (EOT)** after exposure, and **washout** after a prespecified treatment-free period. Prespecify donor-paired **vehicle adjustment** at matching timepoints. Record randomized allocation, blinded outcome assessment, plate/batch blocking, and batch effects.")
    lines.append("- Prespecify **viability and assay gates**, positive-control acceptance, and LOQ censoring rules. Each required gate must include `passed=true` plus explicit entries; baseline, end_of_exposure, and washout gate entries are required and must all be true; baseline-only, missing-timepoint, or failed gates make the outcome indeterminate. No universal viability threshold applies: the margin must be prespecified and validated.")
    lines.append("- Prespecify **multiplicity** for co-primary/primary/secondary endpoints, **attrition** handling (including all exclusions), and raw-data retention. Raw data must follow `raw_data_schema.json`, including donor-arm-time technical aggregation, new-synthesis fields, LOQ censoring, viability gates, and paired analysis. The schema requires top-level `pairing` and `protocol_inputs`, `pairing.within_donor=true`, exactly the six positive owner threshold keys with no extra keys, and a numeric non-null measurement value when `censoring.status=observed`.")
    lines.append("- If melanin and color are both designated co-primary, require melanin/color **concordance** (both non-indeterminate and the same category) or classify as indeterminate and report discordance; otherwise classify by the prespecified primary and report secondary discordance. Unsigned ΔE00 must not be used in ratio-scale log-ratio formulas; use a prespecified signed coordinate such as L* or mark color power non-estimable.")
    lines.append("")
    lines.append("## Donor-paired power, MDE, and assumption-only sensitivity")
    lines.append("")
    lines.append("For a donor-level paired contrast D with paired SD σ_D and n donors, two-sided α, and target power, the normal planning approximation is Δ_min = (z_(1-α/2) + z_power) σ_D / √n, and n_approx = ((z_(1-α/2) + z_power) σ_D / Δ)^2 rounded **up** to an integer donor count. Exact noncentral-t power/MDE/sample-size functions are also implemented because SciPy is available in the repository environment; when SciPy is unavailable the output is explicitly labeled normal approximation only and no network-installed dependency is added.")
    lines.append("")
    worked = grid["worked_example"]
    lines.append(
        f"Worked arithmetic example (assumption-only): n={worked['inputs']['donors']} donors, σ_D={worked['inputs']['paired_sd_log_ratio_units']} log-ratio units, α={worked['inputs']['alpha_two_sided']} two-sided, power={worked['inputs']['target_power']}; z_crit={worked['z_critical_two_sided']:.6f}, z_power={worked['z_power']:.6f}, Δ_min={worked['normal_mde_log_ratio_units']:.6f} log-ratio units, conventional reduction={worked['normal_mde_conventional_reduction_percent']:.4f}%. For ratio-scale melanin use r = 100 ln(Baseline/Post) and conventional reduction = 100(1-exp(-r/100)); e.g. r=10 gives {worked['log_ratio_conversion_example']['conventional_reduction_percent']:.4f}%. Do not apply ratio formulas to unsigned ΔE00."
    )
    lines.append("")
    lines.append("The sensitivity grid (`sensitivity_grid.json`) spans donors 3, 5, 8, 10, 15, 20, 30 and paired SD 5, 10, 20, 30, 50 in the chosen units. It is `assumption_only=true`, `empirical_power=false`, and `not_empirical_power=true`. Technical replicates never increment donor n. Published exact floating-point outputs are rounded to 4 decimal places; this fixed precision is far below optical/assay planning precision and removes observed ~1e-9 cross-version SciPy solver drift. The receipt records the tested SciPy 1.11.4/1.18.1 and NumPy 1.26.4/2.5.4 envelopes and the 0.5e-4 rounding tolerance; byte-identical regeneration is tested under both interpreters without weakening semantic checks.")
    lines.append("")
    lines.append("## Recovery/equivalence planning")
    lines.append("")
    lines.append("`sensitivity_grid.json` includes an approximate TOST/equivalence planning calculation for recovery under explicit assumptions: known/assumed washout residual SD, true mean residual 0, independent donor-level paired contrasts, complete data, one-sided α per test, target power, and a prespecified equivalence margin. These are planning assumptions only and are not empirical iris recovery evidence. A nonsignificant difference from baseline is not recovery; p>0.05 is never treated as recovery. `reversible_net_reduction` requires TOST equivalence within the prespecified margin.")
    lines.append("")
    lines.append("TOST consistency is fail-closed: the TOST estimate must match the contrast estimate and lie inside the TOST CI; the TOST CI must lie inside the contrast CI; and the contrast 95% CI must lie inside the prespecified equivalence margin. Any estimate outside its CI, disjoint or mismatched TOST interval, or contrast interval outside the margin is `indeterminate`. The recovery identity is also enforced on the same donor-level scale: recovery_from_eot = eot_net_reduction - washout_residual_reduction within 1e-6 absolute / 1e-9 relative tolerance, and contradictory triples are `indeterminate`.")
    lines.append("")
    lines.append("## Fail-closed decision rule")
    lines.append("")
    lines.append("`decision_rule.json` plus the executable classifier implement exactly five categories: `attenuation_only`, `reversible_net_reduction`, `partially_reversible_net_reduction`, `persistent_net_reduction`, and `indeterminate`. All thresholds are owner/protocol inputs; no defaults are silently chosen. Failed gates, wide/discordant CIs, missing washout, missing synthesis evidence for attenuation, or missing thresholds fail closed to `indeterminate`.")
    lines.append("")
    lines.append("## Statistical references")
    lines.append("")
    lines.append("These references support planning/equivalence/interpretation methodology and are not iris-specific validation: Dupont & Plummer DOI 10.1016/0197-2456(90)90005-M; Julious DOI 10.1002/sim.1783; Lakens DOI 10.1177/1948550617697177; Schuirmann PMID 3450848; Altman & Bland DOI 10.1136/bmj.311.7003.485; Greenland DOI 10.1016/j.annepidem.2012.02.007; Hoenig & Heisey DOI 10.1198/000313001300339897; Cole & Altman DOI 10.1136/bmj.j3683; Lazic et al DOI 10.1371/journal.pbio.2005282; Lord et al DOI 10.1083/jcb.202001064; FDA 2022 Multiple Endpoints guidance https://www.fda.gov/media/162416/download.")
    lines.append("")
    lines.append("Methods search accounting: 421 assay/measurement result slots plus 95 statistical result slots = 516 total reviewed across two Exa research subagents. These are reviewed result slots, not all validated sources.")
    lines.append("")
    lines.append("Linked without modifying prior receipts: Wave24 review `research/bace2-pmel-prior-art-2026-12-22/PRIOR_ART_REVIEW.md`; Wave23 readiness packet `analysis/bace-assay-readiness-run-2026-12-22/readiness_packet.md`.")
    lines.append("")
    return "\n".join(lines)


def build_receipt(
    repo_root: Path,
    dossier: Path,
    policy: dict[str, Any],
    output_hashes: dict[str, dict[str, Any]],
    sensitivity: dict[str, Any],
    anchors: dict[str, Any],
) -> dict[str, Any]:
    policy_path = repo_root / POLICY_REL
    module_path = repo_root / MODULE_REL
    builder_path = repo_root / BUILDER_REL
    prior = policy["prior_links"]
    prior_actual: dict[str, dict[str, str]] = {}
    for name, spec in prior.items():
        path = repo_root / spec["path"]
        actual_sha = sha256_file(path)
        if actual_sha != spec["sha256"]:
            raise RuntimeError(f"prior artifact hash mismatch for {name}: {actual_sha}")
        prior_actual[name] = {"path": spec["path"], "sha256": actual_sha}
    outputs_sorted = {key: output_hashes[key] for key in sorted(output_hashes)}
    manifest_bytes = json_bytes(outputs_sorted)
    inventory = sorted(list(policy["expected_artifact_files"]) + ["receipt.json"])
    return {
        "schema": "reversible-iris-color-change/iris-reversal-power-receipt/1",
        "wave": 25,
        "date": policy["date"],
        "branch": policy["branch"],
        "base_commit": policy["base_commit"],
        "status": policy["status"],
        "analysis_sources": {
            POLICY_REL: sha256_file(policy_path),
            MODULE_REL: sha256_file(module_path),
            BUILDER_REL: sha256_file(builder_path),
        },
        "policy": POLICY_REL,
        "policy_sha256": sha256_file(policy_path),
        "module": MODULE_REL,
        "module_sha256": sha256_file(module_path),
        "script": BUILDER_REL,
        "script_sha256": sha256_file(builder_path),
        "claim_flags": policy["claim_flags"],
        "claim_flag_definitions": policy["claim_flag_definitions"],
        "methods_search_accounting": policy["methods_search_accounting"],
        "empirical_anchor_summary": {
            "anchor_count": len(anchors["anchors"]),
            "usable_for_adult_human_iris_melanin_power_count": sum(
                1 for row in anchors["anchors"] if row["usable_for_adult_human_iris_melanin_power"] is True
            ),
            "adult_human_iris_melanin_variance": "not_estimable",
            "empirical_sample_size_estimable": False,
            "explicit_statement": anchors["explicit_statement"],
        },
        "sensitivity_summary": {
            "assumption_only": True,
            "empirical_power": False,
            "not_empirical_power": True,
            "grid_rows": len(sensitivity["grid"]),
            "donors": sensitivity["planning_parameters"]["donors"],
            "paired_sds": sensitivity["planning_parameters"]["paired_sds"],
            "scipy_available": sensitivity["implementation"]["scipy_available"],
            "exact_noncentral_t_available": sensitivity["implementation"]["exact_noncentral_t_available"],
            "method_label": sensitivity["implementation"]["method_label"],
            "published_float_decimals": irp.PUBLISHED_FLOAT_DECIMALS,
            "published_float_tolerance": irp.PUBLISHED_FLOAT_TOLERANCE,
            "worked_example_normal_mde": sensitivity["worked_example"]["normal_mde_log_ratio_units"],
            "worked_example_conventional_reduction_percent": sensitivity["worked_example"][
                "normal_mde_conventional_reduction_percent"
            ],
            "tost_planning_rows": len(sensitivity["tost_recovery_planning"]["rows"]),
            "p_value_nonsignificance_is_not_recovery": True,
        },
        "numerical_environment": policy["numerical_environment"],
        "decision_rule_summary": {
            "categories": list(irp.CATEGORIES),
            "threshold_slots": list(irp.THRESHOLD_KEYS),
            "required_gates": list(irp.REQUIRED_GATES),
            "owner_thresholds_required": True,
            "mislabeling_correction": "Full return to baseline after a demonstrated end-of-exposure net reduction is `reversible_net_reduction`, NOT `attenuation_only`.",
            "p_value_nonsignificance_is_not_recovery": True,
        },
        "linked_prior_artifacts": prior_actual,
        "historical_preservation": {
            "prior_receipts_and_packets_unchanged": True,
            "wave24_receipt": prior_actual["wave24_receipt"],
            "wave23_receipt": prior_actual["wave23_receipt"],
            "wave24_review": prior_actual["wave24_review"],
            "wave23_readiness_packet": prior_actual["wave23_readiness_packet"],
            "unified_historical_counts_unchanged": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
            "no_prior_receipt_modified": True,
        },
        "expected_file_inventory": inventory,
        "outputs": outputs_sorted,
        "deterministic_regeneration": {
            "enabled": True,
            "command": f"python3 -B {BUILDER_REL} --out-dir {DOSSIER_REL}",
            "canonical_serialization": "JSON indent=2 sort_keys=True UTF-8 newline; Markdown UTF-8 newline",
            "no_wall_clock_or_environment_fields": True,
            "output_manifest_sha256": sha256_bytes(manifest_bytes),
            "verified_by": "python3 -B analysis/verify_iris_reversal_power.py --offline --receipt-sha256 <pinned> --mutation-tests --json",
        },
        "limitations": [
            "No empirical adult human iris within-donor melanin-mass SD/SE was retrieved; all sample-size and MDE grid outputs are assumption-only planning sensitivity results.",
            "Exact noncentral-t results are available only when SciPy is present; normal approximations are always labeled and no dependency was added.",
            "TOST recovery planning is a normal approximation with explicit assumptions and is not empirical recovery evidence.",
            "All decision thresholds and viability margins remain owner/protocol inputs and are not chosen by this artifact.",
            "No experiments, purchases, vendor contact, animal work, or hosted model inference occurred; no clinical claim is made."
        ],
    }


def build_all(repo_root: Path = REPO_ROOT, out_dir: Path | None = None) -> dict[str, Any]:
    policy = load_policy(repo_root)
    dossier = (out_dir if out_dir is not None else repo_root / DOSSIER_REL).resolve()
    dossier.mkdir(parents=True, exist_ok=True)
    anchors = build_empirical_anchors(policy)
    sensitivity = build_sensitivity_grid(policy)
    decision_rule = build_decision_rule()
    raw_schema = build_raw_data_schema()
    analysis_plan = build_analysis_plan()
    protocol = protocol_markdown(policy, anchors, sensitivity)
    files: dict[str, bytes] = {
        "REVERSAL_POWER_PROTOCOL.md": protocol.encode("utf-8"),
        "analysis_plan.json": json_bytes(analysis_plan),
        "decision_rule.json": json_bytes(decision_rule),
        "empirical_anchors.json": json_bytes(anchors),
        "raw_data_schema.json": json_bytes(raw_schema),
        "sensitivity_grid.json": json_bytes(sensitivity),
    }
    output_hashes: dict[str, dict[str, Any]] = {}
    for name, data in files.items():
        path = dossier / name
        path.write_bytes(data)
        output_hashes[name] = {"bytes": len(data), "sha256": sha256_bytes(data)}
    receipt = build_receipt(repo_root, dossier, policy, output_hashes, sensitivity, anchors)
    receipt_bytes = json_bytes(receipt)
    (dossier / "receipt.json").write_bytes(receipt_bytes)
    return {
        "dossier": str(dossier),
        "files": sorted(list(files) + ["receipt.json"]),
        "receipt_sha256": sha256_bytes(receipt_bytes),
        "status": receipt["status"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    result = build_all(REPO_ROOT, args.out_dir)
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
