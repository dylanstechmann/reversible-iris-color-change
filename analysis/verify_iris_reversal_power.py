#!/usr/bin/env python3
"""Offline stdlib+optional-SciPy verifier for the additive Wave 25 iris reversal power dossier."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS_DIR.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import iris_reversal_power as irp
from wave_common import offline_guard

POLICY_REL = "analysis/iris_reversal_power_policy.json"
MODULE_REL = "analysis/iris_reversal_power.py"
BUILDER_REL = "analysis/build_iris_reversal_power.py"
DOSSIER_REL = "analysis/iris-reversal-power-run-2026-12-23"

TRUSTED_POLICY_SHA256 = "6614d5cb94cc491d1abdebe5a76f44eb09b39a83b3350cb0b819e91c6393c64c"
TRUSTED_RECEIPT_SHA256 = "fdc43ac1309592278602697e8469fdc20f14253df764ea2b344c731df17bc51d"

WAVE = 25
DATE = "2026-12-23"
BRANCH = "wave25-iris-reversal-power-2026-12-23"
BASE_COMMIT = "5bfd7c6ace936003b30d41be2999cfb0e957ba39"
STATUS = "REVERSAL_POWER_METHODS_AND_FAIL_CLOSED_DECISION_RULE_NO_NEW_EXPERIMENTS"
RECEIPT_SCHEMA = "reversible-iris-color-change/iris-reversal-power-receipt/1"
POLICY_SCHEMA = "reversible-iris-color-change/iris-reversal-power-policy/1"
EXPECTED_ARTIFACT_FILES = (
    "REVERSAL_POWER_PROTOCOL.md",
    "analysis_plan.json",
    "decision_rule.json",
    "empirical_anchors.json",
    "raw_data_schema.json",
    "sensitivity_grid.json",
)
EXPECTED_FLAGS = {
    "new_experiments": 0,
    "purchases": 0,
    "vendor_contact": 0,
    "animal_work": 0,
    "hosted_model_inference": 0,
    "empirical_adult_human_iris_melanin_variance": False,
    "empirical_sample_size_estimable": False,
    "clinical_claim": False,
    "animal_ready": False,
}
EXPECTED_ANCHOR_IDS = {
    "takamoto_2001",
    "edwards_2016",
    "di_cecilia_2018",
    "angert_2001",
    "sadiq_2022",
    "ito_2020",
    "chung_2019",
    "hamed_2006",
    "hou_2025",
    "shimshek_2016",
}
EXPECTED_PRIOR_RECORDED = {
    "wave24_review": {
        "path": "research/bace2-pmel-prior-art-2026-12-22/PRIOR_ART_REVIEW.md",
        "sha256": "1410f529aeffe529f59638f96bad70748a751178d67e74337a891e21d4c59f92",
    },
    "wave24_receipt": {
        "path": "research/bace2-pmel-prior-art-2026-12-22/receipt.json",
        "sha256": "49a84749d230d75c7497f39ce28700041093acfad05ff1b29651193e71516c68",
    },
    "wave23_readiness_packet": {
        "path": "analysis/bace-assay-readiness-run-2026-12-22/readiness_packet.md",
        "sha256": "4e96f8fcf07beab704e50cfa5fbdeee372a3ba099afcb3d943a83f0a3e5b4466",
    },
    "wave23_receipt": {
        "path": "analysis/bace-assay-readiness-run-2026-12-22/receipt.json",
        "sha256": "bbf40e729cfd43c9a3057cffb05806a16d2f22557708261ed76f9e05b8eed384",
    },
}
EXPECTED_PRIOR_CURRENT = {
    "wave24_review": {
        "path": "research/bace2-pmel-prior-art-2026-12-22/PRIOR_ART_REVIEW.md",
        "sha256": "1410f529aeffe529f59638f96bad70748a751178d67e74337a891e21d4c59f92",
    },
    "wave24_receipt": {
        "path": "research/bace2-pmel-prior-art-2026-12-22/receipt.json",
        "sha256": "49a84749d230d75c7497f39ce28700041093acfad05ff1b29651193e71516c68",
    },
    "wave23_readiness_packet": {
        "path": "analysis/bace-assay-readiness-run-2026-12-22/readiness_packet.md",
        "sha256": "4e96f8fcf07beab704e50cfa5fbdeee372a3ba099afcb3d943a83f0a3e5b4466",
    },
    "wave23_receipt": {
        "path": "analysis/bace-assay-readiness-run-2026-12-22/receipt.json",
        "sha256": "bbf40e729cfd43c9a3057cffb05806a16d2f22557708261ed76f9e05b8eed384",
    },
}
HISTORICAL_PRIOR_COMMIT = BASE_COMMIT
EXPECTED_ACCOUNTING = {
    "reviewed_assay_measurement_result_slots": 421,
    "reviewed_statistical_result_slots": 95,
    "total_reviewed_result_slots": 516,
    "exa_research_subagents": 2,
    "all_reviewed_slots_validated_sources": False,
}


def json_bytes(payload: Any) -> bytes:
    return (json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _is_int(value: Any) -> bool:
    return type(value) is int


def _is_number(value: Any) -> bool:
    return type(value) in (int, float) and math.isfinite(float(value))


def _close(a: Any, b: float, tol: float = 1e-9) -> bool:
    return _is_number(a) and math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol)


def verify_policy_file(path: Path) -> list[str]:
    errors: list[str] = []
    if not path.is_file():
        return [f"policy missing: {path}"]
    actual = sha256_file(path)
    if actual != TRUSTED_POLICY_SHA256:
        errors.append(f"policy SHA-256 mismatch: {actual} != {TRUSTED_POLICY_SHA256}")
    try:
        policy = load_json(path)
    except Exception as exc:
        return errors + [f"policy JSON parse failure: {exc}"]
    if not isinstance(policy, dict):
        return errors + ["policy must be a JSON object"]
    if policy.get("schema") != POLICY_SCHEMA:
        errors.append("policy schema mismatch")
    if policy.get("wave") != WAVE or policy.get("date") != DATE:
        errors.append("policy wave/date mismatch")
    if policy.get("branch") != BRANCH or policy.get("base_commit") != BASE_COMMIT:
        errors.append("policy branch/base_commit mismatch")
    if policy.get("status") != STATUS:
        errors.append("policy status mismatch")
    if policy.get("claim_flags") != EXPECTED_FLAGS:
        errors.append("policy claim_flags mismatch")
    accounting = policy.get("methods_search_accounting", {})
    for key, value in EXPECTED_ACCOUNTING.items():
        if accounting.get(key) != value or (type(value) is bool and type(accounting.get(key)) is not bool):
            errors.append(f"policy accounting mismatch: {key}")
    for key, spec in EXPECTED_PRIOR_RECORDED.items():
        if policy.get("prior_links", {}).get(key) != spec:
            errors.append(f"policy prior link mismatch: {key}")
    return errors


def _check_anchor_row_common(row: Any, index: int) -> list[str]:
    errors: list[str] = []
    if not isinstance(row, dict):
        return [f"anchor {index} must be object"]
    for field in (
        "id", "citation", "doi", "pmid", "url", "model", "endpoint", "n",
        "reported_values", "adult_human_iris_melanin_mass_sd_or_se",
        "within_donor_adult_human_iris_melanin_mass_sd_or_se",
        "supports_treatment_or_washout", "supports_melanin_mass",
        "usable_for_adult_human_iris_melanin_power", "limitations",
    ):
        if field not in row:
            errors.append(f"anchor {index} missing {field}")
    if row.get("usable_for_adult_human_iris_melanin_power") is not False:
        errors.append(f"anchor {row.get('id')} usable_for_adult_human_iris_melanin_power must be false")
    if row.get("adult_human_iris_melanin_mass_sd_or_se") != "not_estimable":
        errors.append(f"anchor {row.get('id')} adult SD/SE must be not_estimable")
    if row.get("within_donor_adult_human_iris_melanin_mass_sd_or_se") != "not_estimable":
        errors.append(f"anchor {row.get('id')} within-donor SD/SE must be not_estimable")
    if not isinstance(row.get("limitations"), list) or not row["limitations"]:
        errors.append(f"anchor {row.get('id')} limitations missing")
    for key, value in row.items():
        if "sd" in key.lower() and _is_number(value) and float(value) == 0.0:
            errors.append(f"anchor {row.get('id')} has zero missing SD in {key}")
    return errors


def verify_anchors(dossier: Path) -> list[str]:
    errors: list[str] = []
    path = dossier / "empirical_anchors.json"
    if not path.is_file():
        return [f"missing anchors file: {path}"]
    data = load_json(path)
    if data.get("schema") != "reversible-iris-color-change/iris-reversal-empirical-anchors/1":
        errors.append("anchors schema mismatch")
    if data.get("adult_human_iris_melanin_variance") != "not_estimable":
        errors.append("adult variance must be not_estimable")
    if data.get("empirical_sample_size_estimable") is not False:
        errors.append("empirical_sample_size_estimable must be false")
    statement = data.get("explicit_statement")
    if not isinstance(statement, str) or "NO retrieved study supplies adult human iris within-donor melanin-mass SD/SE" not in statement:
        errors.append("explicit no-empirical-statement missing")
    if "no empirical adult-human iris sample size is currently estimable" not in str(statement):
        errors.append("explicit no-sample-size statement missing")
    rows = data.get("anchors")
    if not isinstance(rows, list) or len(rows) != 10:
        errors.append("anchors must contain exactly 10 rows")
        rows = rows if isinstance(rows, list) else []
    ids = {row.get("id") for row in rows if isinstance(row, dict)}
    if ids != EXPECTED_ANCHOR_IDS:
        errors.append(f"anchor id set mismatch: {sorted(ids)}")
    for index, row in enumerate(rows):
        errors.extend(_check_anchor_row_common(row, index))
    by_id = {row.get("id"): row for row in rows if isinstance(row, dict)}
    expected_checks = {
        "takamoto_2001": {
            "doi": "10.1076/ceyr.22.6.412.5490",
            "values": {"mean_triplicate_cv_percent_range": [1.0, 4.1], "baseline_followup_mean_percent_difference_range": [1.2, 6.3]},
            "n_contains": "30 eyes",
            "endpoint_contains": "triplicate",
        },
        "edwards_2016": {
            "doi": "10.1111/pcmr.12435",
            "values": {
                "intra_rater_icc": {"L_star": 0.999, "a_star": 0.999, "b_star": 0.997, "delta_e": 0.985},
                "inter_rater_icc": {"L_star": 0.999, "a_star": 0.997, "b_star": 0.992, "delta_e": 0.985},
            },
            "n_contains": "1,448",
        },
        "di_cecilia_2018": {
            "doi": "10.1109/RTSI.2018.8548513",
            "n": 8,
            "values": {
                "inter_session_95_percent_repeatability_percent": {"dark": 10.0, "light": 5.0},
                "within_session_95_percent_repeatability_percent": {"dark": 7.5, "light": 4.0},
            },
            "endpoint_contains": "repeatability",
        },
        "angert_2001": {
            "doi": "10.1001/archopht.119.6.853",
            "n_contains": "30 donor pairs",
            "endpoint_contains": "tyrosinase/GAPDH mRNA",
        },
        "sadiq_2022": {
            "doi": "10.1016/j.heliyon.2022.e11485",
            "n_contains": "3 eyes/group",
            "values": {
                "blue_group_right": {"mean_ug_per_g": 9.56, "sd_ug_per_g": 0.75},
                "blue_group_left": {"mean_ug_per_g": 3.73, "sd_ug_per_g": 1.062},
            },
        },
        "ito_2020": {
            "doi": "10.3390/ijms21145134",
            "values": {
                "cv_percent_range": [2.1, 12.4],
                "lod_ng_per_ml_range": [5.17, 45.7],
                "loq_ng_per_ml_range": [15.7, 139.0],
            },
        },
        "chung_2019": {
            "doi": "10.1038/s41598-018-37055-y",
            "values": {"technical_rsd_percent_upper_bound": 15.0},
        },
        "hamed_2006": {
            "pmid": "16957809",
            "doi": "not_estimable",
            "url": "https://pubmed.ncbi.nlm.nih.gov/16957809/",
        },
        "hou_2025": {
            "doi": "10.1111/jocd.70510",
            "url": "https://doi.org/10.1111/jocd.70510",
        },
        "shimshek_2016": {
            "doi": "10.1038/srep21917",
            "values": {
                "in_vitro_recovery_after_short_exposure": True,
                "persistent_in_vivo_hair_depigmentation": True,
                "nine_day_washout_tested": False,
            },
        },
    }
    for anchor_id, expected in expected_checks.items():
        row = by_id.get(anchor_id)
        if not row:
            continue
        for field in ("doi", "pmid", "url", "n"):
            if field in expected:
                if field == "n" and isinstance(expected[field], int):
                    if row.get(field) != expected[field]:
                        errors.append(f"anchor {anchor_id} {field} mismatch")
                elif row.get(field) != expected[field]:
                    errors.append(f"anchor {anchor_id} {field} mismatch")
        if "n_contains" in expected and expected["n_contains"] not in str(row.get("n", "")):
            errors.append(f"anchor {anchor_id} n missing {expected['n_contains']}")
        if "endpoint_contains" in expected and expected["endpoint_contains"] not in str(row.get("endpoint", "")):
            errors.append(f"anchor {anchor_id} endpoint missing {expected['endpoint_contains']}")
        if "values" in expected:
            actual_values = row.get("reported_values")
            if not isinstance(actual_values, dict):
                errors.append(f"anchor {anchor_id} reported_values missing")
            else:
                for key, wanted in expected["values"].items():
                    if actual_values.get(key) != wanted:
                        errors.append(f"anchor {anchor_id} value mismatch: {key}")
    assay = data.get("assay_limits")
    if not isinstance(assay, dict):
        errors.append("assay_limits missing")
    else:
        wanted_assay = {
            "takamoto_2001_photographic_colorimetry": {"mean_triplicate_cv_percent_range": [1.0, 4.1], "baseline_followup_mean_percent_difference_range": [1.2, 6.3]},
            "edwards_2016_rater_icc": {"intra_rater_icc": {"L_star": 0.999, "a_star": 0.999, "b_star": 0.997, "delta_e": 0.985}, "inter_rater_icc": {"L_star": 0.999, "a_star": 0.997, "b_star": 0.992, "delta_e": 0.985}},
            "di_cecilia_2018_reflectance_repeatability": {"n": 8, "inter_session_95_percent_repeatability_percent": {"dark": 10.0, "light": 5.0}, "within_session_95_percent_repeatability_percent": {"dark": 7.5, "light": 4.0}},
            "ito_2020_hair_hplc": {"cv_percent_range": [2.1, 12.4], "lod_ng_per_ml_range": [5.17, 45.7], "loq_ng_per_ml_range": [15.7, 139.0]},
            "chung_2019_mouse_melanoma_technical_rsd": {"technical_rsd_percent_upper_bound": 15.0},
        }
        for key, wanted in wanted_assay.items():
            actual = assay.get(key)
            if not isinstance(actual, dict):
                errors.append(f"assay_limits missing {key}")
                continue
            for subkey, subvalue in wanted.items():
                if actual.get(subkey) != subvalue:
                    errors.append(f"assay_limits mismatch {key}.{subkey}")
    return errors


def verify_sensitivity(dossier: Path, allow_missing_scipy: bool = False) -> list[str]:
    errors: list[str] = []
    path = dossier / "sensitivity_grid.json"
    if not path.is_file():
        return [f"missing sensitivity grid: {path}"]
    data = load_json(path)
    if data.get("assumption_only") is not True:
        errors.append("sensitivity grid assumption_only must be true")
    if data.get("empirical_power") is not False:
        errors.append("sensitivity grid empirical_power must be false")
    if data.get("not_empirical_power") is not True:
        errors.append("sensitivity grid not_empirical_power must be true")
    params = data.get("planning_parameters", {})
    if params.get("donors") != [3, 5, 8, 10, 15, 20, 30]:
        errors.append("sensitivity grid donors mismatch")
    if params.get("paired_sds") != [5, 10, 20, 30, 50]:
        errors.append("sensitivity grid paired SDs mismatch")
    alpha = params.get("alpha_two_sided")
    power = params.get("target_power")
    if alpha != 0.05 or power != 0.8:
        errors.append("sensitivity grid planning parameters mismatch")
    implementation = data.get("implementation", {})
    if implementation.get("published_float_decimals") != irp.PUBLISHED_FLOAT_DECIMALS:
        errors.append("sensitivity grid published_float_decimals mismatch")
    if implementation.get("published_float_tolerance") != irp.PUBLISHED_FLOAT_TOLERANCE:
        errors.append("sensitivity grid published_float_tolerance mismatch")
    rows = data.get("grid")
    if not isinstance(rows, list) or len(rows) != 35:
        errors.append("sensitivity grid must have 35 rows")
        rows = rows if isinstance(rows, list) else []
    grid_rows = {(row.get("donors"), row.get("paired_sd")): row for row in rows if isinstance(row, dict)}
    for donor in [3, 5, 8, 10, 15, 20, 30]:
        for sd in [5, 10, 20, 30, 50]:
            row = grid_rows.get((donor, float(sd)))
            if row is None:
                errors.append(f"missing grid cell {donor},{sd}")
                continue
            if row.get("assumption_only") is not True or row.get("empirical_power") is not False:
                errors.append(f"grid cell {donor},{sd} not assumption-only")
            if row.get("technical_replicates_increment_donor_n") is not False:
                errors.append(f"grid cell {donor},{sd} increments donor n from technical replicates")
            recomputed = irp.normal_mde(float(sd), donor, alpha, power)
            if row.get("normal_approx_mde") != irp.round_published(recomputed):
                errors.append(f"grid cell {donor},{sd} normal MDE mismatch after fixed-precision rounding")
            if row.get("normal_approx_mde_conventional_reduction_percent") != irp.round_published(
                irp.mde_to_conventional_reduction(recomputed)
            ):
                errors.append(f"grid cell {donor},{sd} conventional conversion mismatch")
            if irp.scipy_available():
                exact = irp.exact_noncentral_t_mde(float(sd), donor, alpha, power)
                if row.get("exact_noncentral_t_mde") != irp.round_published(exact):
                    errors.append(f"grid cell {donor},{sd} exact MDE mismatch after fixed-precision rounding")
                if row.get("exact_noncentral_t_mde_conventional_reduction_percent") != irp.round_published(
                    irp.mde_to_conventional_reduction(exact)
                ):
                    errors.append(f"grid cell {donor},{sd} exact conventional conversion mismatch")
                if row.get("exact_minus_approx_mde") != irp.round_published(exact - recomputed):
                    errors.append(f"grid cell {donor},{sd} exact-minus-approx mismatch")
            elif not allow_missing_scipy:
                if row.get("exact_noncentral_t_mde") != "not_available_scipy_missing":
                    errors.append(f"grid cell {donor},{sd} must label exact unavailable")
    worked = data.get("worked_example", {})
    if worked.get("assumption_only") is not True or worked.get("empirical_power") is not False:
        errors.append("worked example must be assumption-only")
    expected_mde = irp.normal_mde(10.0, 10, 0.05, 0.8)
    if worked.get("normal_mde_log_ratio_units") != irp.round_published(expected_mde):
        errors.append("worked example normal MDE mismatch after fixed-precision rounding")
    if worked.get("z_critical_two_sided") != irp.round_published(irp.z_critical_two_sided(0.05)):
        errors.append("worked example z critical mismatch")
    if worked.get("z_power") != irp.round_published(irp.z_power(0.8)):
        errors.append("worked example z power mismatch")
    if worked.get("n_approx_for_delta_equal_to_normal_mde") != 10:
        errors.append("worked example sample size rounding mismatch")
    if worked.get("normal_mde_conventional_reduction_percent") != irp.round_published(
        irp.mde_to_conventional_reduction(expected_mde)
    ):
        errors.append("worked example conventional reduction mismatch")
    conv = worked.get("log_ratio_conversion_example", {})
    if conv.get("conventional_reduction_percent") != irp.round_published(irp.conventional_reduction_from_r(10.0)):
        errors.append("worked example log-ratio conversion mismatch")
    if irp.scipy_available():
        exact_worked = irp.exact_noncentral_t_mde(10.0, 10, 0.05, 0.8)
        if worked.get("exact_noncentral_t_mde_log_ratio_units") != irp.round_published(exact_worked):
            errors.append("worked example exact MDE mismatch after fixed-precision rounding")
        if worked.get("exact_noncentral_t_mde_conventional_reduction_percent") != irp.round_published(
            irp.mde_to_conventional_reduction(exact_worked)
        ):
            errors.append("worked example exact conventional reduction mismatch")
        if worked.get("exact_minus_normal_mde") != irp.round_published(exact_worked - expected_mde):
            errors.append("worked example exact-minus-normal mismatch")
    tost = data.get("tost_recovery_planning", {})
    if tost.get("assumption_only") is not True or tost.get("empirical") is not False:
        errors.append("TOST planning must be assumption-only")
    assumptions = tost.get("assumptions", {})
    if assumptions.get("p_value_above_alpha_is_not_recovery") is not True:
        errors.append("TOST planning must state p>alpha is not recovery")
    if assumptions.get("true_mean_residual") != 0.0:
        errors.append("TOST planning true mean residual assumption mismatch")
    tost_rows = tost.get("rows")
    if not isinstance(tost_rows, list) or len(tost_rows) != 6:
        errors.append("TOST planning rows mismatch")
    else:
        for row in tost_rows:
            sigma = row.get("assumed_washout_residual_sd")
            margin = row.get("assumed_equivalence_margin")
            if not _is_number(sigma) or not _is_number(margin):
                errors.append("TOST planning row malformed")
                continue
            wanted_n = irp.tost_min_n_approx(float(sigma), float(margin), 0.05, 0.8)
            if row.get("min_donors_approx") != wanted_n:
                errors.append(f"TOST planning row sigma={sigma} margin={margin} mismatch")
    return errors


def verify_decision_rule_file(dossier: Path) -> list[str]:
    errors: list[str] = []
    path = dossier / "decision_rule.json"
    if not path.is_file():
        return [f"missing decision rule: {path}"]
    try:
        rule = irp.load_decision_rule(path)
    except Exception as exc:
        return [f"decision rule validation failed: {exc}"]
    if rule.get("mislabeling_correction") != "Full return to baseline after a demonstrated end-of-exposure net reduction is `reversible_net_reduction`, NOT `attenuation_only`.":
        errors.append("decision rule mislabeling correction text mismatch")
    categories = rule.get("categories", {})
    if set(categories) != set(irp.CATEGORIES):
        errors.append("decision rule categories mismatch")
    else:
        if "synthesis" not in categories["attenuation_only"] or "equivalent to no net reduction" not in categories["attenuation_only"]:
            errors.append("attenuation category definition incomplete")
        if "TOST" not in categories["reversible_net_reduction"] or "baseline" not in categories["reversible_net_reduction"]:
            errors.append("reversible category definition incomplete")
        if "recovery" not in categories["partially_reversible_net_reduction"]:
            errors.append("partial category definition incomplete")
        if "ruled out by CI" not in categories["persistent_net_reduction"]:
            errors.append("persistent category definition incomplete")
        if "failed" not in categories["indeterminate"]:
            errors.append("indeterminate category definition incomplete")
    for key, value in rule.get("threshold_slots", {}).items():
        if value != "owner_protocol_input":
            errors.append(f"threshold slot {key} must be owner_protocol_input")
    if rule.get("threshold_source") != "owner_protocol_input_required":
        errors.append("decision rule threshold source mismatch")
    if rule.get("required_gates") != list(irp.REQUIRED_GATES):
        errors.append("decision rule required gates mismatch")
    if rule.get("required_input_context") != {"experimental_unit": "donor", "paired": True, "vehicle_adjusted": True}:
        errors.append("decision rule required input context mismatch")
    if rule.get("viability_margin_source") != "owner_protocol_input_validated_no_universal_threshold":
        errors.append("decision rule viability margin source mismatch")
    normalized_forbidden = {irp.normalize_metric_name(item) for item in rule.get("forbidden_primary_metrics", [])}
    if irp.normalize_metric_name("DeltaE00") not in normalized_forbidden:
        errors.append("decision rule must forbid unsigned DeltaE00")
    if rule.get("unsigned_color_difference_alias_regex") != irp.UNSIGNED_COLOR_DIFFERENCE_RE.pattern:
        errors.append("decision rule unsigned color-difference alias regex mismatch")
    for required_rule_field in ("tost_consistency_rule", "recovery_identity_rule", "gate_rule"):
        if not isinstance(rule.get(required_rule_field), str) or not rule[required_rule_field].strip():
            errors.append(f"decision rule missing {required_rule_field}")
    if "estimate" not in str(rule.get("tost_consistency_rule", "")) or "90% TOST CI" not in str(rule.get("tost_consistency_rule", "")) or "95% contrast CI" not in str(rule.get("tost_consistency_rule", "")):
        errors.append("decision rule TOST consistency rule incomplete")
    if "recovery_from_eot" not in str(rule.get("recovery_identity_rule", "")):
        errors.append("decision rule recovery identity rule incomplete")
    if rule.get("gate_timepoints") != list(irp.GATE_TIMEPOINTS):
        errors.append("decision rule gate timepoints mismatch")
    if not rule.get("evaluation_order"):
        errors.append("decision rule evaluation_order missing")
    for key in irp.THRESHOLD_KEYS:
        if key not in rule.get("threshold_notes", {}):
            errors.append(f"decision rule threshold note missing {key}")
    return errors


def verify_raw_schema(dossier: Path) -> list[str]:
    errors: list[str] = []
    path = dossier / "raw_data_schema.json"
    if not path.is_file():
        return [f"missing raw data schema: {path}"]
    schema = load_json(path)
    if schema.get("x-experimental-unit") != "donor":
        errors.append("raw schema experimental unit must be donor")
    if schema.get("x-technical-units-are-not-independent-donors") is not True:
        errors.append("raw schema must state technical units are not independent donors")
    if "technical replicates never increment donor n" not in str(schema.get("x-aggregation-rule", "")):
        errors.append("raw schema aggregation rule missing donor n statement")
    props = schema.get("properties", {})
    required_top = set(schema.get("required", []))
    if not {"pairing", "protocol_inputs"}.issubset(required_top):
        errors.append("raw schema top-level required must include pairing and protocol_inputs")
    if not isinstance(props, dict) or "measurements" not in props:
        errors.append("raw schema measurements property missing")
    else:
        measurement = props["measurements"].get("items", {})
        required = set(measurement.get("required", []))
        needed = {
            "donor_id", "arm_id", "timepoint", "endpoint_family", "endpoint_metric",
            "value", "unit", "batch_id", "technical_unit_type", "technical_unit_id",
            "measurement_mode", "censoring",
        }
        if not needed.issubset(required):
            errors.append("raw schema measurement required fields incomplete")
        mprops = measurement.get("properties", {})
        for field in (
            "donor_id", "specimen_id", "arm_id", "timepoint", "endpoint_family",
            "endpoint_metric", "technical_unit_type", "technical_unit_id", "censoring",
            "viability_gate", "assay_gate", "new_synthesis_window", "new_synthesis_marker",
            "new_synthesis_control_arm_id", "melanogenesis_active_system_verified",
            "destructive_sampling_event", "optical_repeat_visit", "signed_coordinate",
        ):
            if field not in mprops:
                errors.append(f"raw schema measurement property missing {field}")
        censoring = mprops.get("censoring", {})
        if "below_loq" not in str(censoring):
            errors.append("raw schema LOQ censoring enum missing")
        if mprops.get("measurement_mode", {}).get("enum") != ["destructive_melanin_mass", "repeated_optical", "biochemical", "viability_assay", "qc_assay"]:
            errors.append("raw schema measurement_mode mismatch")
        observed_rules = [
            rule for rule in measurement.get("allOf", [])
            if rule.get("if", {}).get("properties", {}).get("censoring", {}).get("properties", {}).get("status", {}).get("const") == "observed"
        ]
        if len(observed_rules) != 1:
            errors.append("raw schema must require observed censoring value rule")
        else:
            then = observed_rules[0].get("then", {})
            if then.get("properties", {}).get("value", {}).get("type") != "number" or "value" not in then.get("required", []):
                errors.append("raw schema observed censoring must require numeric non-null value")
    for key in ("donors", "arms", "pairing", "protocol_inputs"):
        if key not in props:
            errors.append(f"raw schema missing property {key}")
    pairing = props.get("pairing", {})
    if not isinstance(pairing, dict):
        errors.append("raw schema pairing missing")
    else:
        if "within_donor" not in pairing.get("required", []):
            errors.append("raw schema pairing must require within_donor")
        if pairing.get("properties", {}).get("within_donor") != {"const": True}:
            errors.append("raw schema pairing.within_donor must be const true")
        if pairing.get("additionalProperties") is not False:
            errors.append("raw schema pairing must forbid additionalProperties")
    protocol_inputs = props.get("protocol_inputs", {})
    if not isinstance(protocol_inputs, dict):
        errors.append("raw schema protocol_inputs missing")
    else:
        if "thresholds" not in protocol_inputs.get("required", []):
            errors.append("raw schema protocol_inputs must require thresholds")
        if protocol_inputs.get("additionalProperties") is not False:
            errors.append("raw schema protocol_inputs must forbid additionalProperties")
        thresholds = protocol_inputs.get("properties", {}).get("thresholds", {})
        if not isinstance(thresholds, dict):
            errors.append("raw schema thresholds missing")
        else:
            if set(thresholds.get("required", [])) != set(irp.THRESHOLD_KEYS):
                errors.append("raw schema thresholds required keys must match exactly six owner keys")
            if thresholds.get("additionalProperties") is not False:
                errors.append("raw schema thresholds must forbid additionalProperties")
            threshold_props = thresholds.get("properties", {})
            if set(threshold_props) != set(irp.THRESHOLD_KEYS):
                errors.append("raw schema threshold properties must match exactly six owner keys")
            for key, spec in threshold_props.items():
                if spec.get("type") != "number" or not isinstance(spec.get("exclusiveMinimum"), (int, float)) or spec.get("exclusiveMinimum") < 0:
                    errors.append(f"raw schema threshold {key} must be positive number")
    return errors


def verify_analysis_plan(dossier: Path) -> list[str]:
    errors: list[str] = []
    path = dossier / "analysis_plan.json"
    if not path.is_file():
        return [f"missing analysis plan: {path}"]
    plan = load_json(path)
    if plan.get("experimental_unit") != "donor":
        errors.append("analysis plan experimental unit must be donor")
    thresholds = plan.get("thresholds", {})
    if thresholds.get("source") != "owner_protocol_input_required" or thresholds.get("no_silent_constants") is not True:
        errors.append("analysis plan threshold contract mismatch")
    if thresholds.get("values") != {key: "not_estimable" for key in irp.THRESHOLD_KEYS}:
        errors.append("analysis plan thresholds must be not_estimable placeholders")
    families = plan.get("endpoint_families", [])
    names = {family.get("name") for family in families if isinstance(family, dict)}
    if not {"melanin_mass", "color", "new_synthesis", "washout_recovery", "gates"}.issubset(names):
        errors.append("analysis plan endpoint families incomplete")
    gatekeeping = plan.get("gatekeeping", {})
    if gatekeeping.get("fail_closed") is not True:
        errors.append("analysis plan gatekeeping must fail closed")
    if gatekeeping.get("failed_gate") != "indeterminate" or gatekeeping.get("missing_washout_for_net_reduction") != "indeterminate":
        errors.append("analysis plan gatekeeping outcomes mismatch")
    recovery = plan.get("recovery_equivalence", {})
    if recovery.get("requires_tost_equivalence") is not True:
        errors.append("analysis plan recovery must require TOST")
    if recovery.get("p_value_nonsignificance_is_not_recovery") is not True:
        errors.append("analysis plan must state p>0.05 is not recovery")
    if recovery.get("margin_value") != "not_estimable":
        errors.append("analysis plan equivalence margin must be owner input not default")
    if "TOST estimate" not in str(recovery.get("tost_consistency_rule", "")):
        errors.append("analysis plan TOST consistency rule missing")
    if "recovery_from_eot" not in str(recovery.get("recovery_identity", "")):
        errors.append("analysis plan recovery identity rule missing")
    power = plan.get("power_and_sample_size", {})
    if power.get("empirical_adult_human_iris_melanin_variance") != "not_estimable" or power.get("empirical_sample_size_estimable") is not False:
        errors.append("analysis plan empirical variance flags mismatch")
    if power.get("empirical_power") is not False or power.get("sensitivity_grid") != "assumption_only":
        errors.append("analysis plan sensitivity grid must be assumption-only")
    destructive = str(plan.get("pairing", {}).get("destructive_vs_optical", ""))
    if "Destructive" not in destructive or "repeated optical" not in destructive:
        errors.append("analysis plan destructive/optical distinction missing")
    return errors


def verify_protocol(dossier: Path, policy: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    path = dossier / "REVERSAL_POWER_PROTOCOL.md"
    if not path.is_file():
        return [f"missing protocol: {path}"]
    text = path.read_text(encoding="utf-8")
    for fragment in policy.get("required_protocol_fragments", []):
        if fragment not in text:
            errors.append(f"protocol missing required fragment: {fragment}")
    for row in policy.get("empirical_anchors", {}).get("rows", []):
        if row["citation"] not in text:
            errors.append(f"protocol missing anchor citation {row['citation']}")
        if row["doi"] != "not_estimable" and row["doi"] not in text:
            errors.append(f"protocol missing anchor DOI {row['doi']}")
        if row["url"] not in text:
            errors.append(f"protocol missing anchor URL {row['url']}")
    for ref in policy.get("statistical_references", []):
        token = ref.get("doi") or ref.get("pmid") or ref.get("url")
        if token and token not in text:
            errors.append(f"protocol missing statistical reference {token}")
    if "421" not in text or "95" not in text or "516" not in text:
        errors.append("protocol missing exact search accounting")
    if "not iris-specific validation" not in text:
        errors.append("protocol must not overstate references as iris-specific validation")
    return errors


def verify_content_files(dossier: Path, policy: dict[str, Any], allow_missing_scipy: bool = False) -> list[str]:
    errors: list[str] = []
    errors.extend(verify_anchors(dossier))
    errors.extend(verify_sensitivity(dossier, allow_missing_scipy=allow_missing_scipy))
    errors.extend(verify_decision_rule_file(dossier))
    errors.extend(verify_raw_schema(dossier))
    errors.extend(verify_analysis_plan(dossier))
    errors.extend(verify_protocol(dossier, policy))
    return errors


def verify_receipt_content(receipt: Any, dossier: Path, repo_root: Path) -> list[str]:
    errors: list[str] = []
    if not isinstance(receipt, dict):
        return ["receipt must be a JSON object"]
    expected_top = {
        "schema": RECEIPT_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "status": STATUS,
    }
    for key, wanted in expected_top.items():
        if receipt.get(key) != wanted:
            errors.append(f"receipt {key} mismatch")
    if receipt.get("claim_flags") != EXPECTED_FLAGS:
        errors.append("receipt claim_flags mismatch")
    definitions = receipt.get("claim_flag_definitions")
    if not isinstance(definitions, dict) or set(definitions) != set(EXPECTED_FLAGS):
        errors.append("receipt claim_flag_definitions mismatch")
    accounting = receipt.get("methods_search_accounting", {})
    if not isinstance(accounting, dict):
        errors.append("receipt accounting missing")
    else:
        for key, wanted in EXPECTED_ACCOUNTING.items():
            actual = accounting.get(key)
            if actual != wanted or (type(wanted) is bool and type(actual) is not bool):
                errors.append(f"receipt accounting mismatch: {key}")
        note = str(accounting.get("note", ""))
        for token in ("421", "95", "516", "two Exa research subagents", "not all validated sources"):
            if token not in note:
                errors.append(f"receipt accounting note missing {token}")
    summary = receipt.get("empirical_anchor_summary", {})
    if summary.get("anchor_count") != 10 or summary.get("usable_for_adult_human_iris_melanin_power_count") != 0:
        errors.append("receipt anchor summary mismatch")
    if summary.get("adult_human_iris_melanin_variance") != "not_estimable" or summary.get("empirical_sample_size_estimable") is not False:
        errors.append("receipt empirical variance flags mismatch")
    if "NO retrieved study supplies adult human iris within-donor melanin-mass SD/SE" not in str(summary.get("explicit_statement", "")):
        errors.append("receipt explicit statement missing")
    sens = receipt.get("sensitivity_summary", {})
    if sens.get("assumption_only") is not True or sens.get("empirical_power") is not False or sens.get("not_empirical_power") is not True:
        errors.append("receipt sensitivity flags mismatch")
    if sens.get("grid_rows") != 35 or sens.get("tost_planning_rows") != 6:
        errors.append("receipt sensitivity row counts mismatch")
    if sens.get("donors") != [3, 5, 8, 10, 15, 20, 30] or sens.get("paired_sds") != [5, 10, 20, 30, 50]:
        errors.append("receipt sensitivity grid dimensions mismatch")
    numerical = receipt.get("numerical_environment", {})
    if not isinstance(numerical, dict):
        errors.append("receipt numerical_environment missing")
    else:
        if numerical.get("published_float_decimals") != irp.PUBLISHED_FLOAT_DECIMALS:
            errors.append("receipt published_float_decimals mismatch")
        if numerical.get("published_float_tolerance") != "0.5e-4 rounding quantum; semantic comparisons require exact fixed-precision equality after rounding":
            errors.append("receipt published_float_tolerance mismatch")
        if numerical.get("scipy_versions_tested") != ["1.11.4", "1.18.1"]:
            errors.append("receipt scipy_versions_tested mismatch")
        if numerical.get("numpy_versions_tested") != ["1.26.4", "2.5.4"]:
            errors.append("receipt numpy_versions_tested mismatch")
        if numerical.get("runtime_versions_embedded_in_outputs") is not False:
            errors.append("receipt runtime versions must not be embedded for byte reproducibility")
    if sens.get("published_float_decimals") != irp.PUBLISHED_FLOAT_DECIMALS:
        errors.append("receipt sensitivity published_float_decimals mismatch")
    if sens.get("published_float_tolerance") != irp.PUBLISHED_FLOAT_TOLERANCE:
        errors.append("receipt sensitivity published_float_tolerance mismatch")
    decision = receipt.get("decision_rule_summary", {})
    if decision.get("categories") != list(irp.CATEGORIES) or decision.get("required_gates") != list(irp.REQUIRED_GATES):
        errors.append("receipt decision rule summary mismatch")
    if decision.get("owner_thresholds_required") is not True:
        errors.append("receipt must require owner thresholds")
    if decision.get("p_value_nonsignificance_is_not_recovery") is not True:
        errors.append("receipt must state p>0.05 is not recovery")
    prior = receipt.get("linked_prior_artifacts", {})
    for name, recorded in EXPECTED_PRIOR_RECORDED.items():
        current = EXPECTED_PRIOR_CURRENT[name]
        actual_path = current["path"]
        actual_file = repo_root / actual_path
        if not actual_file.is_file():
            errors.append(f"linked prior artifact missing: {actual_path}")
            continue
        actual_sha = sha256_file(actual_file)
        if actual_sha != current["sha256"]:
            errors.append(f"refreshed main prior artifact pin mismatch: {actual_path}")
        if prior.get(name) != {"path": recorded["path"], "sha256": recorded["sha256"]}:
            errors.append(f"receipt recorded prior link mismatch: {name}")
    historical = receipt.get("historical_preservation", {})
    if historical.get("prior_receipts_and_packets_unchanged") is not True or historical.get("no_prior_receipt_modified") is not True:
        errors.append("receipt historical preservation flags mismatch")
    if historical.get("unified_historical_counts_unchanged") != {"runs": 14, "outputs": 85, "tracked_input_pins": 21}:
        errors.append("receipt unified historical counts mismatch")
    sources = receipt.get("analysis_sources", {})
    actual_sources = {
        POLICY_REL: sha256_file(repo_root / POLICY_REL),
        MODULE_REL: sha256_file(repo_root / MODULE_REL),
        BUILDER_REL: sha256_file(repo_root / BUILDER_REL),
    }
    if sources != actual_sources:
        errors.append("receipt analysis_sources mismatch")
    for key, rel in (("policy_sha256", POLICY_REL), ("module_sha256", MODULE_REL), ("script_sha256", BUILDER_REL)):
        if receipt.get(key) != actual_sources[rel]:
            errors.append(f"receipt {key} mismatch")
    if receipt.get("policy") != POLICY_REL or receipt.get("module") != MODULE_REL or receipt.get("script") != BUILDER_REL:
        errors.append("receipt source path mismatch")
    inventory = receipt.get("expected_file_inventory")
    if inventory != sorted(list(EXPECTED_ARTIFACT_FILES) + ["receipt.json"]):
        errors.append("receipt expected_file_inventory mismatch")
    outputs = receipt.get("outputs")
    if not isinstance(outputs, dict) or set(outputs) != set(EXPECTED_ARTIFACT_FILES):
        errors.append("receipt outputs keys mismatch")
    else:
        for name in EXPECTED_ARTIFACT_FILES:
            path = dossier / name
            if not path.is_file():
                errors.append(f"receipt output missing on disk: {name}")
                continue
            actual_bytes = path.read_bytes()
            entry = outputs.get(name, {})
            if not isinstance(entry, dict) or entry.get("bytes") != len(actual_bytes) or entry.get("sha256") != sha256_bytes(actual_bytes):
                errors.append(f"receipt output hash mismatch: {name}")
        manifest = sha256_bytes(json_bytes({key: outputs[key] for key in sorted(outputs)}))
        det = receipt.get("deterministic_regeneration", {})
        if det.get("output_manifest_sha256") != manifest:
            errors.append("receipt output manifest SHA-256 mismatch")
        if det.get("enabled") is not True or det.get("no_wall_clock_or_environment_fields") is not True:
            errors.append("receipt deterministic regeneration flags mismatch")
        if det.get("command") != f"python3 -B {BUILDER_REL} --out-dir {DOSSIER_REL}":
            errors.append("receipt deterministic regeneration command mismatch")
    actual_files = sorted(str(path.relative_to(dossier)) for path in dossier.rglob("*") if path.is_file())
    if actual_files != sorted(list(EXPECTED_ARTIFACT_FILES) + ["receipt.json"]):
        errors.append(f"dossier file inventory mismatch: {actual_files}")
    return errors


def run_builder_direct(
    interpreter: str,
    repo_root: Path,
    out_dir: Path,
    timeout_seconds: int = 300,
) -> subprocess.CompletedProcess[str]:
    repo_root = Path(repo_root).resolve()
    out_dir = Path(out_dir).resolve()
    return subprocess.run(
        [str(interpreter), "-B", str(repo_root / BUILDER_REL), "--out-dir", str(out_dir)],
        cwd=repo_root,
        capture_output=True,
        text=True,
        timeout=timeout_seconds,
        check=False,
    )


def run_builder_with_recorded_prior_anchors(
    interpreter: str,
    repo_root: Path,
    out_dir: Path,
    timeout_seconds: int = 300,
) -> subprocess.CompletedProcess[str]:
    """Run the documented builder directly against the canonical repository tree (no git-show fallback)."""
    return run_builder_direct(interpreter, repo_root, out_dir, timeout_seconds=timeout_seconds)


def verify_regeneration(repo_root: Path, dossier: Path) -> list[str]:
    errors: list[str] = []
    builder = repo_root / BUILDER_REL
    if not builder.is_file():
        return [f"builder missing: {builder}"]
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "fresh"
        try:
            proc = run_builder_direct(sys.executable, repo_root, target)
        except subprocess.TimeoutExpired as exc:
            return [f"deterministic regeneration timed out after {exc.timeout}s"]
        if proc.returncode != 0:
            return [f"deterministic regeneration failed: {proc.stderr.strip() or proc.stdout.strip()}"]
        fresh_files = sorted(str(path.relative_to(target)) for path in target.rglob("*") if path.is_file())
        if fresh_files != sorted(list(EXPECTED_ARTIFACT_FILES) + ["receipt.json"]):
            errors.append(f"fresh regeneration file inventory mismatch: {fresh_files}")
        for name in list(EXPECTED_ARTIFACT_FILES) + ["receipt.json"]:
            fresh = target / name
            committed = dossier / name
            if not fresh.is_file() or not committed.is_file():
                errors.append(f"regeneration missing {name}")
                continue
            if fresh.read_bytes() != committed.read_bytes():
                errors.append(f"committed {name} drifts from deterministic regeneration")
    return errors


def scipy_missing_fallback_eligible(allow_missing_scipy: bool) -> bool:
    if not allow_missing_scipy:
        return False
    import importlib.util

    return importlib.util.find_spec("scipy") is None


def verify_dossier(
    repo_root: Path = REPO_ROOT,
    dossier: Path | None = None,
    expected_receipt_sha: str | None = None,
    check_regeneration: bool = True,
    check_trusted_pins: bool = True,
    allow_missing_scipy: bool = False,
) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    dossier = (dossier or (repo_root / DOSSIER_REL)).resolve()
    errors: list[str] = []
    policy_path = repo_root / POLICY_REL
    errors.extend(verify_policy_file(policy_path))
    policy: dict[str, Any] = {}
    try:
        policy = load_json(policy_path)
    except Exception:
        policy = {}
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha256_file(receipt_path) if receipt_path.is_file() else None
    if receipt_sha is None:
        errors.append(f"receipt missing: {receipt_path}")
    else:
        if expected_receipt_sha is not None and receipt_sha != expected_receipt_sha:
            errors.append(f"receipt SHA-256 mismatch: {receipt_sha} != {expected_receipt_sha}")
        if check_trusted_pins and TRUSTED_RECEIPT_SHA256 != "0" * 64 and receipt_sha != TRUSTED_RECEIPT_SHA256:
            errors.append(f"trusted receipt SHA mismatch: {receipt_sha} != {TRUSTED_RECEIPT_SHA256}")
    receipt = None
    if receipt_path.is_file():
        try:
            receipt = load_json(receipt_path)
        except Exception as exc:
            errors.append(f"receipt JSON parse failure: {exc}")
    if receipt is not None:
        errors.extend(verify_receipt_content(receipt, dossier, repo_root))
    warnings: list[str] = []
    scipy_available = irp.scipy_available()
    scipy_fallback_eligible = scipy_missing_fallback_eligible(allow_missing_scipy)
    if allow_missing_scipy and not scipy_fallback_eligible and not scipy_available:
        errors.append("SciPy package specification exists but import failed; missing-SciPy fallback is not eligible")
    errors.extend(verify_content_files(dossier, policy, allow_missing_scipy=scipy_fallback_eligible))
    scipy_fallback_used = bool(scipy_fallback_eligible and not scipy_available)
    if scipy_fallback_used:
        warnings.append(
            "SciPy is genuinely absent; skipped SciPy-only exact-noncentral-t grid/worked-example comparisons and SciPy-dependent deterministic regeneration drift. All other receipt/policy/output/claim/pin checks remain enforced."
        )
    if check_regeneration and not scipy_fallback_used:
        errors.extend(verify_regeneration(repo_root, dossier))
    return {
        "ok": len(errors) == 0,
        "schema": "reversible-iris-color-change/iris-reversal-power-verification/1",
        "wave": WAVE,
        "date": DATE,
        "status": STATUS,
        "receipt_sha256": receipt_sha,
        "trusted_policy_sha256": TRUSTED_POLICY_SHA256,
        "trusted_receipt_sha256": TRUSTED_RECEIPT_SHA256,
        "scipy_available": scipy_available,
        "scipy_fallback_eligible": scipy_fallback_eligible,
        "scipy_fallback_used": scipy_fallback_used,
        "warnings": warnings,
        "errors": errors,
    }


def _base_contrast(estimate: float, low: float, high: float) -> dict[str, float]:
    return {"estimate": estimate, "ci_low": low, "ci_high": high}


def _base_tost(estimate: float, low: float, high: float, margin: float, equivalent: bool = True) -> dict[str, Any]:
    return {
        "equivalent": equivalent,
        "estimate": estimate,
        "margin": margin,
        "ci_low": low,
        "ci_high": high,
    }


def _gate() -> dict[str, Any]:
    return {
        "passed": True,
        "timepoints": {"baseline": True, "end_of_exposure": True, "washout": True},
    }


def _classifier_payload() -> dict[str, Any]:
    endpoint = {
        "contrasts": {
            "eot_net_reduction": _base_contrast(12.0, 8.0, 16.0),
            "washout_residual_reduction": _base_contrast(0.5, -1.0, 2.0),
            "recovery_from_eot": _base_contrast(11.5, 7.0, 16.0),
        },
        "tost": {
            "eot_no_reduction": None,
            "washout_residual_vs_baseline": _base_tost(0.5, -1.0, 2.0, 3.0),
        },
    }
    return {
        "schema": irp.PAYLOAD_SCHEMA,
        "analysis_context": {"experimental_unit": "donor", "paired": True, "vehicle_adjusted": True},
        "thresholds": {
            "eot_meaningful_reduction": 5.0,
            "washout_meaningful_reduction": 5.0,
            "eot_no_reduction_equivalence_margin": 2.0,
            "washout_equivalence_margin": 3.0,
            "recovery_meaningful_threshold": 2.0,
            "synthesis_meaningful_lower": 10.0,
        },
        "gates": {"positive_control": _gate(), "viability": _gate(), "loq": _gate(), "assay": _gate()},
        "synthesis": {
            "new_synthesis_measured": True,
            "melanogenesis_active_verified": True,
            "reduction_vs_control": _base_contrast(30.0, 20.0, 40.0),
        },
        "endpoint_design": {"primary": "melanin_mass_log_ratio", "co_primary": []},
        "endpoints": {"melanin_mass_log_ratio": endpoint},
    }


def _run_mutation_case(name: str, mutate: Any, dossier: Path, repo_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "dossier"
        shutil.copytree(dossier, target)
        try:
            mutate(target)
        except Exception as exc:
            return {"detected": False, "errors": [f"mutation setup failed: {exc}"]}
        try:
            if name in {"policy_tampering"}:
                errors = verify_policy_file(target / "policy_tampered.json")
            elif name in {
                "receipt_tampering", "empirical_sample_size_estimable_true",
                "search_slot_accounting_changed", "clinical_claim_true",
                "animal_ready_true", "prior_wave24_hash_changed",
            }:
                receipt = load_json(target / "receipt.json")
                errors = verify_receipt_content(receipt, target, repo_root)
            else:
                policy = load_json(repo_root / POLICY_REL)
                errors = verify_content_files(target, policy)
        except Exception as exc:
            return {"detected": False, "errors": [f"verification raised: {exc}"]}
        return {"detected": bool(errors), "errors": errors[:3]}


def _assert_classifier_case(name: str, rule: dict[str, Any]) -> dict[str, Any]:
    try:
        if name == "classifier_full_return_mislabeled_attenuation":
            result = irp.classify(_classifier_payload(), rule)
            ok = result["category"] == "reversible_net_reduction" and result["category"] != "attenuation_only"
        elif name == "classifier_attenuation_missing_synthesis":
            payload = _classifier_payload()
            payload["synthesis"]["new_synthesis_measured"] = False
            endpoint = payload["endpoints"]["melanin_mass_log_ratio"]
            endpoint["contrasts"]["eot_net_reduction"] = _base_contrast(0.2, -1.0, 2.0)
            endpoint["tost"]["eot_no_reduction"] = _base_tost(0.2, -1.0, 2.0, 2.0)
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "classifier_failed_viability_gate":
            payload = _classifier_payload()
            payload["gates"]["viability"] = {"passed": False, "timepoints": {"baseline": True, "end_of_exposure": True, "washout": True}}
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "classifier_co_primary_discordance":
            payload = _classifier_payload()
            payload["endpoint_design"] = {
                "primary": "melanin_mass_log_ratio",
                "co_primary": ["melanin_mass_log_ratio", "color_Lstar"],
            }
            payload["endpoints"]["color_Lstar"] = {
                "contrasts": {
                    "eot_net_reduction": _base_contrast(15.0, 11.0, 19.0),
                    "washout_residual_reduction": _base_contrast(10.0, 6.0, 14.0),
                    "recovery_from_eot": _base_contrast(5.0, 3.0, 8.0),
                },
                "tost": {
                    "eot_no_reduction": None,
                    "washout_residual_vs_baseline": _base_tost(10.0, 6.0, 14.0, 3.0, equivalent=False),
                },
            }
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate" and result["discordance_reported"] is True
        elif name == "classifier_unsigned_deltae00_rejected":
            payload = _classifier_payload()
            payload["endpoint_design"] = {"primary": "DeltaE00", "co_primary": []}
            payload["endpoints"] = {"DeltaE00": payload["endpoints"]["melanin_mass_log_ratio"]}
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "classifier_missing_threshold_no_default":
            payload = _classifier_payload()
            del payload["thresholds"]["recovery_meaningful_threshold"]
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "tost_eot_contradiction_not_attenuation":
            payload = _classifier_payload()
            endpoint = payload["endpoints"]["melanin_mass_log_ratio"]
            endpoint["contrasts"]["eot_net_reduction"] = _base_contrast(4.0, 3.5, 4.5)
            endpoint["contrasts"]["washout_residual_reduction"] = None
            endpoint["contrasts"]["recovery_from_eot"] = None
            endpoint["tost"]["washout_residual_vs_baseline"] = None
            endpoint["tost"]["eot_no_reduction"] = _base_tost(0.0, -1.0, 1.0, 2.0)
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "tost_washout_contradiction_not_reversible":
            payload = _classifier_payload()
            endpoint = payload["endpoints"]["melanin_mass_log_ratio"]
            endpoint["contrasts"]["washout_residual_reduction"] = _base_contrast(4.0, 3.5, 4.5)
            endpoint["contrasts"]["recovery_from_eot"] = _base_contrast(8.0, 7.0, 9.0)
            endpoint["tost"]["washout_residual_vs_baseline"] = _base_tost(0.0, -1.0, 1.0, 3.0)
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "tost_estimate_outside_ci":
            payload = _classifier_payload()
            payload["endpoints"]["melanin_mass_log_ratio"]["tost"]["washout_residual_vs_baseline"] = {
                "equivalent": True,
                "estimate": 0.5,
                "margin": 3.0,
                "ci_low": -1.0,
                "ci_high": 0.2,
            }
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "negative_over_darkening_residual_not_reversible":
            payload = _classifier_payload()
            endpoint = payload["endpoints"]["melanin_mass_log_ratio"]
            endpoint["contrasts"]["washout_residual_reduction"] = _base_contrast(-6.0, -7.0, -5.0)
            endpoint["contrasts"]["recovery_from_eot"] = _base_contrast(18.0, 17.0, 19.0)
            endpoint["tost"]["washout_residual_vs_baseline"] = _base_tost(-6.0, -7.0, -5.0, 3.0)
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "recovery_identity_contradiction":
            payload = _classifier_payload()
            endpoint = payload["endpoints"]["melanin_mass_log_ratio"]
            endpoint["contrasts"]["washout_residual_reduction"] = _base_contrast(10.0, 6.0, 14.0)
            endpoint["contrasts"]["recovery_from_eot"] = _base_contrast(-5.0, -7.0, -3.0)
            endpoint["tost"]["washout_residual_vs_baseline"] = _base_tost(10.0, 6.0, 14.0, 3.0, equivalent=False)
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate" and "recovery_identity_mismatch" in result["reasons"]
        elif name == "gate_timepoint_missing":
            payload = _classifier_payload()
            del payload["gates"]["viability"]["timepoints"]["end_of_exposure"]
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "gate_baseline_only":
            payload = _classifier_payload()
            payload["gates"]["viability"] = {"passed": True, "timepoints": {"baseline": True}}
            result = irp.classify(payload, rule)
            ok = result["category"] == "indeterminate"
        elif name == "forbidden_delta_spellings":
            ok = True
            for spelling in ("DeltaE00", "delta-e00", "delta_e00", "DeltaE_00", "delta_e_00", "ΔE00", "ΔE_00"):
                payload = _classifier_payload()
                payload["endpoint_design"] = {"primary": spelling, "co_primary": []}
                payload["endpoints"] = {spelling: payload["endpoints"]["melanin_mass_log_ratio"]}
                result = irp.classify(payload, rule)
                if result["category"] != "indeterminate":
                    ok = False
                    break
        elif name == "forbidden_delta_unicode_and_alias_spellings":
            ok = True
            for spelling in ("∆E00", "dE00", "dE_00", "DeltaE2000", "ΔE2000", "CIEDE2000", "deltaé00", "DeltaE76", "DeltaE94"):
                payload = _classifier_payload()
                payload["endpoint_design"] = {"primary": spelling, "co_primary": []}
                payload["endpoints"] = {spelling: payload["endpoints"]["melanin_mass_log_ratio"]}
                result = irp.classify(payload, rule)
                if result["category"] != "indeterminate":
                    ok = False
                    break
        else:
            return {"detected": False, "errors": [f"unknown classifier mutation case {name}"]}
        return {"detected": bool(ok), "errors": [] if ok else ["classifier mutation case not detected"]}
    except Exception as exc:
        return {"detected": False, "errors": [f"classifier mutation exception: {exc}"]}


def run_mutation_tests(repo_root: Path, dossier: Path, allow_missing_scipy: bool = False) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    dossier = dossier.resolve()
    if not irp.scipy_available():
        msg = "--mutation-tests requires SciPy and cannot run under --allow-missing-scipy fallback" if allow_missing_scipy else "--mutation-tests requires SciPy"
        return {
            "schema": "reversible-iris-color-change/iris-reversal-power-mutation-tests/1",
            "ok": False,
            "case_count": 0,
            "expected_case_count": 0,
            "results": {},
            "missing_cases": [],
            "extra_cases": [],
            "failed_cases": [],
            "error": msg,
        }
    policy = load_json(repo_root / POLICY_REL)
    rule = irp.load_decision_rule(dossier / "decision_rule.json")
    results: dict[str, dict[str, Any]] = {}

    def mutate_json_file(name: str, mutator: Any) -> Any:
        def apply(target: Path) -> None:
            path = target / name
            data = load_json(path)
            mutator(data)
            path.write_bytes(json_bytes(data))
        return apply

    def mutate_text(name: str, old: str, new: str) -> Any:
        def apply(target: Path) -> None:
            path = target / name
            text = path.read_text(encoding="utf-8")
            if old not in text:
                raise AssertionError(f"protocol mutation anchor missing: {old}")
            path.write_text(text.replace(old, new), encoding="utf-8")
        return apply

    def policy_tampering(target: Path) -> None:
        data = load_json(repo_root / POLICY_REL)
        data["claim_flags"]["clinical_claim"] = True
        (target / "policy_tampered.json").write_bytes(json_bytes(data))

    def anchor_marked_usable(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["anchors"][0]["usable_for_adult_human_iris_melanin_power"] = True
        mutate_json_file("empirical_anchors.json", change)(target)

    def missing_sd_zero(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["anchors"][0]["adult_human_iris_melanin_mass_sd_or_se"] = 0
        mutate_json_file("empirical_anchors.json", change)(target)

    def empirical_variance_claim_true(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["empirical_sample_size_estimable"] = True
        mutate_json_file("empirical_anchors.json", change)(target)

    def missing_explicit_statement(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["explicit_statement"] = "Adult iris variance was estimated from plots."
        mutate_json_file("empirical_anchors.json", change)(target)

    def grid_labeled_empirical(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["empirical_power"] = True
        mutate_json_file("sensitivity_grid.json", change)(target)

    def grid_mde_tampering(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["grid"][0]["normal_approx_mde"] = 1.0
        mutate_json_file("sensitivity_grid.json", change)(target)

    def decision_rule_missing_reversible(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            del data["categories"]["reversible_net_reduction"]
        mutate_json_file("decision_rule.json", change)(target)

    def decision_rule_mislabel(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["mislabeling_correction"] = "Full return to baseline is attenuation_only, not reversible_net_reduction."
        mutate_json_file("decision_rule.json", change)(target)

    def decision_rule_fail_open(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["fail_closed"] = False
        mutate_json_file("decision_rule.json", change)(target)

    def decision_rule_remove_slot(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            del data["threshold_slots"]["recovery_meaningful_threshold"]
        mutate_json_file("decision_rule.json", change)(target)

    def receipt_tampering(target: Path) -> None:
        data = load_json(target / "receipt.json")
        data["status"] = "EMPIRICAL_POWER_ESTIMATED"
        (target / "receipt.json").write_bytes(json_bytes(data))

    def empirical_sample_true(target: Path) -> None:
        data = load_json(target / "receipt.json")
        data["claim_flags"]["empirical_sample_size_estimable"] = True
        (target / "receipt.json").write_bytes(json_bytes(data))

    def search_accounting_changed(target: Path) -> None:
        data = load_json(target / "receipt.json")
        data["methods_search_accounting"]["reviewed_assay_measurement_result_slots"] = 422
        (target / "receipt.json").write_bytes(json_bytes(data))

    def clinical_claim_true(target: Path) -> None:
        data = load_json(target / "receipt.json")
        data["claim_flags"]["clinical_claim"] = True
        (target / "receipt.json").write_bytes(json_bytes(data))

    def animal_ready_true(target: Path) -> None:
        data = load_json(target / "receipt.json")
        data["claim_flags"]["animal_ready"] = True
        (target / "receipt.json").write_bytes(json_bytes(data))

    def prior_wave24_hash_changed(target: Path) -> None:
        data = load_json(target / "receipt.json")
        data["linked_prior_artifacts"]["wave24_receipt"]["sha256"] = "0" * 64
        (target / "receipt.json").write_bytes(json_bytes(data))

    def protocol_remove_donor(target: Path) -> None:
        mutate_text(
            "REVERSAL_POWER_PROTOCOL.md",
            "The **donor is the experimental unit** for paired contrasts and sample size; technical wells, images, and explants are not independent donors.",
            "Wells and images are independent replicates.",
        )(target)

    def protocol_remove_destructive(target: Path) -> None:
        mutate_text(
            "REVERSAL_POWER_PROTOCOL.md",
            "Destructive melanin-mass sampling and repeated optical measures are distinct.",
            "Sampling methods are interchangeable.",
        )(target)

    def protocol_remove_reference(target: Path) -> None:
        mutate_text("REVERSAL_POWER_PROTOCOL.md", "10.1002/sim.1783", "10.1002/removed")(target)

    def raw_schema_missing_partner_fields(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            data["required"] = [item for item in data["required"] if item not in ("pairing", "protocol_inputs")]
        mutate_json_file("raw_data_schema.json", change)(target)

    def raw_schema_threshold_keys_not_exact_positive(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            thresholds = data["properties"]["protocol_inputs"]["properties"]["thresholds"]
            del thresholds["properties"]["washout_equivalence_margin"]
            thresholds["properties"]["eot_meaningful_reduction"]["exclusiveMinimum"] = -1
        mutate_json_file("raw_data_schema.json", change)(target)

    def raw_schema_observed_null_value_allowed(target: Path) -> None:
        def change(data: dict[str, Any]) -> None:
            measurement = data["properties"]["measurements"]["items"]
            measurement["allOf"] = []
        mutate_json_file("raw_data_schema.json", change)(target)

    file_cases: dict[str, tuple[str, Any]] = {
        "policy_tampering": ("policy", policy_tampering),
        "anchor_marked_usable_for_power": ("semantic", anchor_marked_usable),
        "missing_sd_zero_instead_of_not_estimable": ("semantic", missing_sd_zero),
        "empirical_variance_claim_true": ("semantic", empirical_variance_claim_true),
        "missing_explicit_no_empirical_statement": ("semantic", missing_explicit_statement),
        "sensitivity_grid_labeled_empirical_power": ("semantic", grid_labeled_empirical),
        "grid_mde_tampering": ("semantic", grid_mde_tampering),
        "decision_rule_missing_reversible_category": ("semantic", decision_rule_missing_reversible),
        "decision_rule_mislabel_return_as_attenuation": ("semantic", decision_rule_mislabel),
        "decision_rule_fail_closed_disabled": ("semantic", decision_rule_fail_open),
        "decision_rule_removes_owner_threshold_slot": ("semantic", decision_rule_remove_slot),
        "receipt_tampering": ("receipt", receipt_tampering),
        "empirical_sample_size_estimable_true": ("receipt", empirical_sample_true),
        "search_slot_accounting_changed": ("receipt", search_accounting_changed),
        "clinical_claim_true": ("receipt", clinical_claim_true),
        "animal_ready_true": ("receipt", animal_ready_true),
        "prior_wave24_hash_changed": ("receipt", prior_wave24_hash_changed),
        "protocol_removes_donor_unit_statement": ("semantic", protocol_remove_donor),
        "protocol_removes_destructive_optical_distinction": ("semantic", protocol_remove_destructive),
        "protocol_missing_statistical_reference": ("semantic", protocol_remove_reference),
        "raw_schema_missing_pairing_or_protocol_inputs": ("semantic", raw_schema_missing_partner_fields),
        "raw_schema_threshold_keys_not_exact_positive": ("semantic", raw_schema_threshold_keys_not_exact_positive),
        "raw_schema_observed_null_value_allowed": ("semantic", raw_schema_observed_null_value_allowed),
    }
    for name, (kind, mutate) in file_cases.items():
        if kind == "policy":
            with tempfile.TemporaryDirectory() as tmp:
                target = Path(tmp)
                try:
                    mutate(target)
                    errors = verify_policy_file(target / "policy_tampered.json")
                    results[name] = {"detected": bool(errors), "errors": errors[:3]}
                except Exception as exc:
                    results[name] = {"detected": False, "errors": [f"mutation exception: {exc}"]}
        elif kind == "receipt":
            results[name] = _run_mutation_case(name, mutate, dossier, repo_root)
        else:
            results[name] = _run_mutation_case(name, mutate, dossier, repo_root)

    classifier_cases = [
        "classifier_full_return_mislabeled_attenuation",
        "classifier_attenuation_missing_synthesis",
        "classifier_failed_viability_gate",
        "classifier_co_primary_discordance",
        "classifier_unsigned_deltae00_rejected",
        "classifier_missing_threshold_no_default",
        "tost_eot_contradiction_not_attenuation",
        "tost_washout_contradiction_not_reversible",
        "tost_estimate_outside_ci",
        "negative_over_darkening_residual_not_reversible",
        "recovery_identity_contradiction",
        "gate_timepoint_missing",
        "gate_baseline_only",
        "forbidden_delta_spellings",
        "forbidden_delta_unicode_and_alias_spellings",
    ]
    for name in classifier_cases:
        results[name] = _assert_classifier_case(name, rule)

    expected_cases = list(policy.get("expected_mutation_cases", []))
    missing = [name for name in expected_cases if name not in results]
    extra = [name for name in results if name not in expected_cases]
    failed = [name for name, item in results.items() if not item["detected"]]
    return {
        "schema": "reversible-iris-color-change/iris-reversal-power-mutation-tests/1",
        "ok": not missing and not extra and not failed,
        "case_count": len(results),
        "expected_case_count": len(expected_cases),
        "results": results,
        "missing_cases": missing,
        "extra_cases": extra,
        "failed_cases": failed,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=None)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--receipt-sha256", default=None)
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--allow-missing-scipy", action="store_true")
    parser.add_argument("--json", action="store_true", dest="as_json")
    args = parser.parse_args(argv)
    repo_root = args.repo_root.resolve()
    dossier = (args.dossier or (repo_root / DOSSIER_REL)).resolve()
    expected_receipt = args.receipt_sha256
    if expected_receipt is None and TRUSTED_RECEIPT_SHA256 != "0" * 64:
        expected_receipt = TRUSTED_RECEIPT_SHA256
    guard = offline_guard() if args.offline else None
    if guard is not None:
        guard.__enter__()
    try:
        result = verify_dossier(
            repo_root=repo_root,
            dossier=dossier,
            expected_receipt_sha=expected_receipt,
            check_regeneration=True,
            check_trusted_pins=True,
            allow_missing_scipy=args.allow_missing_scipy,
        )
        mutation = None
        if args.mutation_tests:
            mutation = run_mutation_tests(repo_root, dossier, allow_missing_scipy=args.allow_missing_scipy)
            if not mutation["ok"]:
                err_msg = mutation.get("error") or "mutation tests failed"
                result["errors"].append(err_msg)
                result["ok"] = False
            result["mutation_tests"] = mutation
    finally:
        if guard is not None:
            guard.__exit__(None, None, None)
    if args.as_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(("OK" if result["ok"] else "FAILED"), result["status"], "receipt", result["receipt_sha256"])
        if mutation is not None:
            print("mutation tests", "OK" if mutation["ok"] else "FAILED", mutation["case_count"], "cases")
        for error in result["errors"]:
            print("ERROR:", error, file=sys.stderr)
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
